#pragma once

#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#include <fstream>
#include "sim_runner.h"

// ============================================================================
// Representative Clustering for Ensemble Reduction (k-medoids)
//
// Clusters realizations by velocity-CDF / correlation-length similarity and
// selects one representative (medoid) per cluster, so Phase 2 can upscale
// only the representatives and weight-average their results instead of
// upscaling every realization (Phase 1).
//
// Named k-medoids, not k-means: cluster centers are always actual
// realizations (medoids), never a synthetic average of several
// realizations' curves/parameters.
// ============================================================================

struct ClusterInfo {
    int realization_id;                // 1-based representative (medoid)
    std::vector<int> cluster_members;  // All realizations in this cluster (1-based)
    double weight;                     // Cluster weight = size / total
    double cluster_radius = 0.0;       // Max distance from medoid to any member (diagnostic)
};

struct ClusterMetrics {
    int num_clusters = 0;              // ACTUAL number of nonempty clusters produced
    int requested_clusters = 0;        // K as requested by the caller
    int total_realizations = 0;
    double avg_cluster_size = 0.0;
    std::vector<ClusterInfo> clusters;

    // Diagnostics (Task 4)
    std::string metric;
    int iterations_run = 0;
    bool converged = false;

    // Diagnostics (multi-start k-medoids)
    double total_objective = 0.0;      // Sum over all points of distance(point, its medoid)
    double max_cluster_radius = 0.0;   // Max over clusters of cluster_radius
    int best_start_index = -1;         // Which deterministic start produced this result
    int num_starts_tried = 0;
};

// ============================================================================
// Distance Metrics
// ============================================================================

// True (approximate) 1-Wasserstein distance between two velocity inverse-CDFs,
// i.e. quantile functions F1^{-1}(u), F2^{-1}(u) with u in [0,1]:
//
//   W1(F1, F2) = integral_0^1 |F1^{-1}(u) - F2^{-1}(u)| du
//
// Approximated by evaluating both quantile functions (via TimeSeries::interpol,
// which is robust to each series having its own native u-grid) on a shared
// uniform grid and integrating the absolute difference with the trapezoidal
// rule. This replaces the previous implementation, which was mislabeled: it
// only compared points whose native times matched almost exactly (silently
// dropping the rest when grids differed) and took their max absolute
// difference (an L-infinity distance), not an integral.
inline double wasserstein_distance(
    const TimeSeries<double>& invcdf1,
    const TimeSeries<double>& invcdf2,
    int n_quantile_points = 101)
{
    if (invcdf1.size() == 0 || invcdf2.size() == 0)
        return std::numeric_limits<double>::max();
    if (n_quantile_points < 2) n_quantile_points = 2;

    double integral = 0.0;
    double v_prev = std::numeric_limits<double>::quiet_NaN();
    double u_prev = 0.0;

    for (int k = 0; k < n_quantile_points; ++k) {
        const double u = static_cast<double>(k) / (n_quantile_points - 1);
        const double v1 = invcdf1.interpol(u);
        const double v2 = invcdf2.interpol(u);

        if (!std::isfinite(v1) || !std::isfinite(v2)) {
            // A non-finite quantile value anywhere makes the comparison
            // meaningless; report maximal (but finite) dissimilarity instead
            // of propagating NaN into every downstream distance comparison.
            return std::numeric_limits<double>::max() / 4.0;
        }

        const double v = std::abs(v1 - v2);
        if (k > 0) {
            integral += 0.5 * (v + v_prev) * (u - u_prev);
        }
        v_prev = v;
        u_prev = u;
    }
    return integral;
}

// Combined distance: velocity CDF (Wasserstein) + lc + lambda_x/y (relative
// differences). Falls back to a large-but-finite distance if any scalar
// feature is non-finite, instead of letting NaN propagate into comparisons.
inline double combined_distance(
    const TimeSeries<double>& cdf1,
    const TimeSeries<double>& cdf2,
    double lc1, double lc2,
    double lx1, double lx2,
    double ly1, double ly2)
{
    const double sentinel = std::numeric_limits<double>::max() / 4.0;

    auto relative_diff = [sentinel](double a, double b) -> double {
        if (!std::isfinite(a) || !std::isfinite(b)) return sentinel;
        return std::abs(a - b) / (std::abs(a) + std::abs(b) + 1e-10);
    };

    const double w_cdf = wasserstein_distance(cdf1, cdf2);
    const double w_lc  = relative_diff(lc1, lc2);
    const double w_lx  = relative_diff(lx1, lx2);
    const double w_ly  = relative_diff(ly1, ly2);

    // Weighted combination: 50% CDF, 50% spatial params (lc, lx, ly equally).
    return 0.5 * w_cdf + 0.1667 * (w_lc + w_lx + w_ly);
}

// ============================================================================
// "velocity_lc_v2" metric: a normalized, tail-aware alternative to
// "velocity_lc".
//
// Diagnosis (D0_iso, N=20, K=10/15; see
// /home/arash/Dropbox/PETSc/phase2_pilots_n20/D0_iso_metrics_baseline.csv):
// "lc_only" alone is a poor discriminator for this case (>15% relative-L2
// error even at K=15), and because "velocity_lc" blends it in at equal
// weight with lx/ly via an unnormalized relative-difference, it drags an
// otherwise-good velocity-CDF clustering (1.72% at K=15 alone) down to
// 8.59%. Two changes address this:
//
//   1. Quantile distance: evaluate the inverse-CDF on a grid that
//      concentrates points near u=0/1 (Chebyshev-type spacing) instead of a
//      uniform grid, so trapezoidal quadrature naturally upweights tail
//      agreement -- where BTC mismatches matter most -- without an ad hoc
//      weight function. The integral is then divided by a single pooled
//      scale (population std of all inverse-CDF values across every
//      realization) so the result is dimensionless and comparable in
//      magnitude to the feature distance below, instead of carrying raw
//      velocity units.
//   2. Feature distance: lc/lambda_x/lambda_y are z-score normalized
//      (subtract population mean, divide by population std) before forming
//      a Euclidean distance, instead of the old per-pair relative_diff. This
//      keeps a feature with large absolute scale (e.g. lambda_x) from being
//      implicitly up- or down-weighted relative to lc just because of its
//      units, and keeps a noisy/non-discriminative feature from dominating
//      simply because its relative_diff happens to spread out more.
// ============================================================================

struct NormStats {
    double lc_mean = 0.0, lc_std = 1.0;
    double lx_mean = 0.0, lx_std = 1.0;
    double ly_mean = 0.0, ly_std = 1.0;
    double q_scale = 1.0;  // pooled std of inverse-CDF values, for quantile-distance normalization
};

// Tail-concentrated quantile grid: u_k = 0.5 - 0.5*cos(pi*k/(n-1)), k=0..n-1.
// u_0=0, u_{n-1}=1, with node spacing shrinking near both ends.
inline std::vector<double> tail_quantile_grid(int n_points = 101)
{
    std::vector<double> u(n_points);
    for (int k = 0; k < n_points; ++k) {
        u[k] = 0.5 - 0.5 * std::cos(M_PI * static_cast<double>(k) / (n_points - 1));
    }
    return u;
}

// Boundary-refined node grid on [0,1] with a configurable refinement
// strength, built by blending a uniform grid with tail_quantile_grid()'s
// Chebyshev-type clustering:
//   u_k = (1-refine)*k/(n-1) + refine*(0.5 - 0.5*cos(pi*k/(n-1)))
// refine=0 reproduces the uniform grid exactly; refine=1 reproduces
// tail_quantile_grid() exactly. Both terms share the same monotone-in-k
// derivative sign over [0,1], so the blend stays strictly increasing (and
// therefore a valid, non-degenerate node set) for any refine in [0,1].
inline std::vector<double> boundary_refined_grid(int n_points, double refine)
{
    refine = std::max(0.0, std::min(1.0, refine));
    std::vector<double> u(n_points);
    if (n_points <= 1) {
        if (n_points == 1) u[0] = 0.0;
        return u;
    }
    for (int k = 0; k < n_points; ++k) {
        const double t = static_cast<double>(k) / (n_points - 1);
        const double cheb = 0.5 - 0.5 * std::cos(M_PI * t);
        u[k] = (1.0 - refine) * t + refine * cheb;
    }
    // Guard against floating-point round-off so callers that require exact
    // endpoints (e.g. Grid2D::setNonuniformYNodes) always get them.
    u.front() = 0.0;
    u.back()  = 1.0;
    return u;
}

// Evaluate invcdf on the shared tail-concentrated grid once per realization;
// callers cache the result and reuse it for every pairwise distance, instead
// of re-interpolating on every comparison (needed since multi-start
// k-medoids evaluates far more pairs than a single-start run).
inline std::vector<double> evaluate_on_grid(
    const TimeSeries<double>& invcdf,
    const std::vector<double>& u_grid)
{
    std::vector<double> v(u_grid.size());
    for (size_t k = 0; k < u_grid.size(); ++k) {
        v[k] = invcdf.size() > 0 ? invcdf.interpol(u_grid[k])
                                  : std::numeric_limits<double>::quiet_NaN();
    }
    return v;
}

inline double tail_weighted_quantile_distance(
    const std::vector<double>& v1,
    const std::vector<double>& v2,
    const std::vector<double>& u_grid,
    double q_scale)
{
    const double sentinel = std::numeric_limits<double>::max() / 4.0;
    const int n = static_cast<int>(u_grid.size());
    if (n < 2 || v1.size() != u_grid.size() || v2.size() != u_grid.size())
        return sentinel;

    double integral = 0.0;
    for (int k = 0; k < n; ++k) {
        if (!std::isfinite(v1[k]) || !std::isfinite(v2[k])) return sentinel;
        const double d = std::abs(v1[k] - v2[k]);
        if (k > 0) integral += 0.5 * (d + std::abs(v1[k - 1] - v2[k - 1])) * (u_grid[k] - u_grid[k - 1]);
    }
    const double scale = (q_scale > 1e-12) ? q_scale : 1.0;
    return integral / scale;
}

inline double combined_distance_v2(
    const std::vector<double>& q1, const std::vector<double>& q2,
    const std::vector<double>& u_grid, double q_scale,
    double lc1, double lc2,
    double lx1, double lx2,
    double ly1, double ly2,
    const NormStats& norm)
{
    const double sentinel = std::numeric_limits<double>::max() / 4.0;

    auto z = [](double x, double mean, double std_dev) -> double {
        if (!std::isfinite(x)) return std::numeric_limits<double>::quiet_NaN();
        const double s = (std_dev > 1e-12) ? std_dev : 1.0;
        return (x - mean) / s;
    };

    const double zlc = z(lc1, norm.lc_mean, norm.lc_std) - z(lc2, norm.lc_mean, norm.lc_std);
    const double zlx = z(lx1, norm.lx_mean, norm.lx_std) - z(lx2, norm.lx_mean, norm.lx_std);
    const double zly = z(ly1, norm.ly_mean, norm.ly_std) - z(ly2, norm.ly_mean, norm.ly_std);

    if (!std::isfinite(zlc) || !std::isfinite(zlx) || !std::isfinite(zly))
        return sentinel;

    const double d_quantile = tail_weighted_quantile_distance(q1, q2, u_grid, q_scale);
    const double d_features = std::sqrt(zlc * zlc + zlx * zlx + zly * zly) / std::sqrt(3.0);

    return 0.5 * d_quantile + 0.5 * d_features;
}

inline NormStats compute_norm_stats(const FineScaleOutputs& fine_outputs, const std::vector<double>& u_grid)
{
    NormStats s;
    const int n = static_cast<int>(fine_outputs.qx_inverse_cdf_all.size());
    if (n == 0) return s;

    auto mean_std = [](const std::vector<double>& vals, double& mean, double& std_dev) {
        double sum = 0.0;
        int count = 0;
        for (double v : vals) if (std::isfinite(v)) { sum += v; ++count; }
        mean = (count > 0) ? sum / count : 0.0;
        double sq = 0.0;
        for (double v : vals) if (std::isfinite(v)) sq += (v - mean) * (v - mean);
        std_dev = (count > 1) ? std::sqrt(sq / (count - 1)) : 1.0;
        if (!(std_dev > 1e-12)) std_dev = 1.0;
    };

    mean_std(fine_outputs.lc_all, s.lc_mean, s.lc_std);
    mean_std(fine_outputs.velocity_lx_all, s.lx_mean, s.lx_std);
    mean_std(fine_outputs.velocity_ly_all, s.ly_mean, s.ly_std);

    // Pooled std of all inverse-CDF values across every realization and
    // quantile point, used to make the quantile-distance integral
    // dimensionless (comparable in scale to the z-scored feature distance).
    double sum = 0.0;
    long count = 0;
    std::vector<std::vector<double>> cached(n);
    for (int i = 0; i < n; ++i) {
        cached[i] = evaluate_on_grid(fine_outputs.qx_inverse_cdf_all[i], u_grid);
        for (double v : cached[i]) if (std::isfinite(v)) { sum += v; ++count; }
    }
    const double mean = (count > 0) ? sum / count : 0.0;
    double sq = 0.0;
    for (const auto& row : cached)
        for (double v : row) if (std::isfinite(v)) sq += (v - mean) * (v - mean);
    s.q_scale = (count > 1) ? std::sqrt(sq / (count - 1)) : 1.0;
    if (!(s.q_scale > 1e-12)) s.q_scale = 1.0;

    return s;
}

// ============================================================================
// K-medoids Clustering
// ============================================================================

class KMedoidsClustering {
public:
    static ClusterMetrics cluster(
        const FineScaleOutputs& fine_outputs,
        int num_clusters,
        const std::string& metric = "velocity_lc")
    {
        const int n_real = static_cast<int>(fine_outputs.qx_inverse_cdf_all.size());

        ClusterMetrics result;
        result.total_realizations = n_real;
        result.requested_clusters = num_clusters;
        result.metric = metric;

        if (n_real <= 0 || num_clusters <= 0) {
            result.num_clusters = 0;
            return result;
        }

        if (n_real <= num_clusters) {
            // Each realization is its own cluster -- nothing to reduce.
            for (int i = 0; i < n_real; ++i) {
                ClusterInfo ci;
                ci.realization_id = i + 1;
                ci.cluster_members.push_back(i + 1);
                ci.weight = 1.0 / n_real;
                ci.cluster_radius = 0.0;
                result.clusters.push_back(ci);
            }
            result.num_clusters = n_real;
            result.avg_cluster_size = 1.0;
            result.converged = true;
            result.iterations_run = 0;
            result.total_objective = 0.0;
            result.max_cluster_radius = 0.0;
            result.best_start_index = 0;
            result.num_starts_tried = 1;
            return result;
        }

        // Precompute context shared across every distance evaluation and
        // every multi-start attempt: the tail-concentrated quantile grid,
        // each realization's inverse-CDF evaluated on it once, and
        // population normalization stats for "velocity_lc_v2".
        const std::vector<double> u_grid = tail_quantile_grid(101);
        std::vector<std::vector<double>> quantile_cache;
        NormStats norm;
        if (metric == "velocity_lc_v2") {
            norm = compute_norm_stats(fine_outputs, u_grid);
            quantile_cache.resize(n_real);
            for (int i = 0; i < n_real; ++i)
                quantile_cache[i] = evaluate_on_grid(fine_outputs.qx_inverse_cdf_all[i], u_grid);
        }

        auto distance = [&](int i, int j) -> double {
            return compute_distance(fine_outputs, i, j, metric, norm, quantile_cache, u_grid);
        };

        // ---- Deterministic multi-start k-medoids ----
        // Single farthest-first initialization from a fixed start can land in
        // a poor local optimum (observed: "velocity_lc" got WORSE going from
        // K=10 to K=15 on D0_iso, a sign of exactly this). Try several
        // different deterministic starting points -- no RNG, so results stay
        // reproducible -- and keep the run with the lowest total objective
        // (sum of distances from every point to its medoid).
        std::vector<int> start_seeds = {0};
        for (int s = 1; s < 5; ++s) {
            int seed = (s * n_real) / 5;
            if (seed > 0 && seed < n_real &&
                std::find(start_seeds.begin(), start_seeds.end(), seed) == start_seeds.end())
                start_seeds.push_back(seed);
        }

        ClusterMetrics best;
        best.total_objective = std::numeric_limits<double>::max();

        for (size_t s = 0; s < start_seeds.size(); ++s) {
            ClusterMetrics attempt = run_single_start(fine_outputs, num_clusters, metric,
                                                       start_seeds[s], distance);
            if (attempt.clusters.empty()) continue;
            if (attempt.total_objective < best.total_objective) {
                best = attempt;
                best.best_start_index = start_seeds[s];
            }
        }

        best.num_starts_tried = static_cast<int>(start_seeds.size());
        return best;
    }

private:
    // Runs the farthest-first-init + iterative-medoid-update algorithm from
    // one deterministic starting point, then computes objective/radius
    // diagnostics against the final medoids.
    template <typename DistFn>
    static ClusterMetrics run_single_start(
        const FineScaleOutputs& fine_outputs,
        int num_clusters,
        const std::string& metric,
        int start_seed,
        DistFn&& distance)
    {
        const int n_real = static_cast<int>(fine_outputs.qx_inverse_cdf_all.size());

        ClusterMetrics result;
        result.total_realizations = n_real;
        result.requested_clusters = num_clusters;
        result.metric = metric;

        // ---- Deterministic, spread-out initialization (farthest-first) ----
        // Start from start_seed (deterministic, no RNG), then repeatedly add
        // the realization whose distance to its nearest already-chosen
        // center is largest. This spreads the initial medoids across the
        // population instead of clumping them in the first K realizations.
        std::vector<int> center_ids;
        center_ids.push_back(start_seed);
        while (static_cast<int>(center_ids.size()) < num_clusters) {
            int farthest_point = -1;
            double farthest_dist = -1.0;
            for (int i = 0; i < n_real; ++i) {
                if (std::find(center_ids.begin(), center_ids.end(), i) != center_ids.end())
                    continue;
                double min_dist_to_center = std::numeric_limits<double>::max();
                for (int c : center_ids) {
                    const double d = distance(i, c);
                    min_dist_to_center = std::min(min_dist_to_center, d);
                }
                if (min_dist_to_center > farthest_dist) {
                    farthest_dist = min_dist_to_center;
                    farthest_point = i;
                }
            }
            if (farthest_point < 0) break;  // fewer distinct points than requested K
            center_ids.push_back(farthest_point);
        }

        std::vector<int> assignments(n_real, 0);
        auto assign_all = [&](const std::vector<int>& centers) {
            for (int i = 0; i < n_real; ++i) {
                double min_dist = std::numeric_limits<double>::max();
                int best_cluster = 0;
                for (int c = 0; c < (int)centers.size(); ++c) {
                    const double dist = distance(i, centers[c]);
                    if (dist < min_dist) {
                        min_dist = dist;
                        best_cluster = c;
                    }
                }
                assignments[i] = best_cluster;
            }
        };

        bool converged = false;
        const int max_iterations = 20;
        int iteration = 0;

        for (; iteration < max_iterations; ++iteration) {
            assign_all(center_ids);

            // Update cluster centers (pick medoid of each cluster).
            std::vector<int> new_center_ids = center_ids;
            converged = true;

            for (int c = 0; c < (int)center_ids.size(); ++c) {
                std::vector<int> members;
                for (int i = 0; i < n_real; ++i)
                    if (assignments[i] == c) members.push_back(i);

                if (members.empty()) continue;  // handled after reassignment below

                int best_medoid = members[0];
                double best_sum_dist = std::numeric_limits<double>::max();
                for (int medoid : members) {
                    double sum_dist = 0.0;
                    for (int other : members)
                        if (medoid != other) sum_dist += distance(medoid, other);
                    if (sum_dist < best_sum_dist) {
                        best_sum_dist = sum_dist;
                        best_medoid = medoid;
                    }
                }

                if (new_center_ids[c] != best_medoid) {
                    new_center_ids[c] = best_medoid;
                    converged = false;
                }
            }

            center_ids = new_center_ids;
            if (converged) { ++iteration; break; }
        }

        // Recompute final assignments against the FINAL centers. Without this,
        // `assignments` reflects the centers from the start of the last loop
        // iteration, which can be stale relative to `center_ids` whenever the
        // medoids changed on that last pass (in particular whenever the loop
        // exits by hitting max_iterations rather than by converging).
        assign_all(center_ids);

        result.converged = converged;
        result.iterations_run = iteration;

        // Build final clusters, dropping any center that ended up with no
        // members (can happen with farthest-point initialization when two
        // chosen centers turn out to be mutually closer to a third point than
        // to each other after reassignment).
        std::vector<std::vector<int>> final_clusters(center_ids.size());
        for (int i = 0; i < n_real; ++i)
            final_clusters[assignments[i]].push_back(i + 1);

        double total_objective = 0.0;
        double max_radius = 0.0;

        for (int c = 0; c < (int)center_ids.size(); ++c) {
            if (final_clusters[c].empty()) continue;
            ClusterInfo ci;
            ci.realization_id = center_ids[c] + 1;
            ci.cluster_members = final_clusters[c];
            ci.weight = static_cast<double>(final_clusters[c].size()) / n_real;

            double radius = 0.0;
            for (int member_1based : final_clusters[c]) {
                const int member = member_1based - 1;
                const double d = distance(member, center_ids[c]);
                total_objective += d;
                radius = std::max(radius, d);
            }
            ci.cluster_radius = radius;
            max_radius = std::max(max_radius, radius);

            result.clusters.push_back(ci);
        }

        // The reported cluster count is the number of NONEMPTY clusters
        // actually produced, which can be less than the requested K.
        result.num_clusters = static_cast<int>(result.clusters.size());
        result.avg_cluster_size = result.num_clusters > 0
            ? static_cast<double>(n_real) / result.num_clusters
            : 0.0;
        result.total_objective = total_objective;
        result.max_cluster_radius = max_radius;

        return result;
    }

    static double compute_distance(
        const FineScaleOutputs& fine_outputs,
        int real_i,
        int real_j,
        const std::string& metric,
        const NormStats& norm,
        const std::vector<std::vector<double>>& quantile_cache,
        const std::vector<double>& u_grid)
    {
        if (real_i == real_j) return 0.0;
        if (real_i < 0 || real_j < 0 ||
            real_i >= (int)fine_outputs.qx_inverse_cdf_all.size() ||
            real_j >= (int)fine_outputs.qx_inverse_cdf_all.size()) {
            return std::numeric_limits<double>::max() / 4.0;
        }

        const TimeSeries<double>& cdf_i = fine_outputs.qx_inverse_cdf_all[real_i];
        const TimeSeries<double>& cdf_j = fine_outputs.qx_inverse_cdf_all[real_j];

        if (metric == "velocity_lc_v2") {
            return combined_distance_v2(
                quantile_cache[real_i], quantile_cache[real_j], u_grid, norm.q_scale,
                fine_outputs.lc_all[real_i], fine_outputs.lc_all[real_j],
                fine_outputs.velocity_lx_all[real_i], fine_outputs.velocity_lx_all[real_j],
                fine_outputs.velocity_ly_all[real_i], fine_outputs.velocity_ly_all[real_j],
                norm);
        } else if (metric == "velocity_lc") {
            return combined_distance(
                cdf_i, cdf_j,
                fine_outputs.lc_all[real_i], fine_outputs.lc_all[real_j],
                fine_outputs.velocity_lx_all[real_i], fine_outputs.velocity_lx_all[real_j],
                fine_outputs.velocity_ly_all[real_i], fine_outputs.velocity_ly_all[real_j]);
        } else if (metric == "lc_only") {
            const double a = fine_outputs.lc_all[real_i];
            const double b = fine_outputs.lc_all[real_j];
            if (!std::isfinite(a) || !std::isfinite(b))
                return std::numeric_limits<double>::max() / 4.0;
            return std::abs(a - b) / (std::abs(a) + std::abs(b) + 1e-10);
        } else {
            // "velocity" (default): velocity CDF only.
            return wasserstein_distance(cdf_i, cdf_j);
        }
    }
};

// Backward-compatible alias for the one call site that predates the rename.
using KMeansClustering = KMedoidsClustering;

// ============================================================================
// Clustering Output (Task 4: extended diagnostics)
// ============================================================================

inline void write_clustering_summary(
    const std::string& run_dir,
    const ClusterMetrics& metrics,
    double runtime_seconds = -1.0)
{
    const std::string path = run_dir + "clustering_summary.txt";
    std::ofstream f(path);
    if (!f) return;

    double weight_sum = 0.0;
    for (const auto& c : metrics.clusters) weight_sum += c.weight;

    f << "# Realization Clustering Summary\n";
    f << "metric=" << metrics.metric << "\n";
    f << "requested_clusters=" << metrics.requested_clusters << "\n";
    f << "num_clusters=" << metrics.num_clusters << " (actual, nonempty)\n";
    f << "total_realizations=" << metrics.total_realizations << "\n";
    f << "avg_cluster_size=" << metrics.avg_cluster_size << "\n";
    f << "iterations_run=" << metrics.iterations_run << "\n";
    f << "converged=" << (metrics.converged ? "true" : "false") << "\n";
    f << "weight_sum=" << weight_sum
      << " (should be 1.0 within floating-point tolerance)\n";
    f << "total_objective=" << metrics.total_objective
      << " (sum of distances from each realization to its medoid)\n";
    f << "max_cluster_radius=" << metrics.max_cluster_radius
      << " (largest within-cluster medoid-to-member distance)\n";
    f << "best_start_index=" << metrics.best_start_index
      << " (of " << metrics.num_starts_tried << " deterministic multi-starts tried)\n";
    if (runtime_seconds >= 0.0)
        f << "phase2_runtime_seconds=" << runtime_seconds << "\n";

    f << "\n# Cluster Assignments (representative_id, weight, radius, members)\n";
    for (const auto& cluster : metrics.clusters) {
        f << "cluster_representative=" << cluster.realization_id << "\n";
        f << "cluster_weight=" << cluster.weight << "\n";
        f << "cluster_radius=" << cluster.cluster_radius << "\n";
        f << "cluster_size=" << cluster.cluster_members.size() << "\n";
        f << "members=";
        for (size_t i = 0; i < cluster.cluster_members.size(); ++i) {
            if (i > 0) f << ",";
            f << cluster.cluster_members[i];
        }
        f << "\n\n";
    }
}
