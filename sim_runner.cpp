//sim_runner.cpp
#include "sim_runner.h"
#include "sim_helpers.h"
#include "copula_analysis.h"
#include "clustering.h"

#include <mpi.h>

#include <fstream>
#include <iostream>
#include <algorithm>
#include <cstdlib>
#include <map>
#include <sstream>
#include <cctype>
#include <cmath>
#include <limits>
#include <iomanip>
#include <filesystem>
#include <stdexcept>
#include <chrono>
#include <cstdint>
#include <vector>
#include <random>

#include "grid.h"
#include "Pathway.h"
#include "PathwaySet.h"
#include "Matrix.h"

static inline double du_from_nu(int nu)
{
    return (nu > 0) ? (1.0 / double(nu)) : 1.0;
}

// Velocity-rank node positions for the u-direction grid: uniform
// (u_j = j/(nu-1), today's placement) when refine<=0, else
// boundary_refined_grid()'s boundary-clustered nodes over [0,1].
static inline std::vector<double> make_u_nodes(int nu, double refine)
{
    if (refine > 0.0) return boundary_refined_grid(nu, refine);
    std::vector<double> u(nu);
    for (int j = 0; j < nu; ++j)
        u[j] = (nu <= 1) ? 0.0 : static_cast<double>(j) / (nu - 1);
    return u;
}

// ============================================================================
// Forward declarations for file-local helpers (static)
// ============================================================================

static bool build_mean_for_upscaled(
    const SimParams& P,
    const RunOptions& opts,
    const HardcodedMean& H,
    const std::string& run_dir,
    const std::string& resume_run_dir,
    FineScaleOutputs& fine_outputs,
    TimeSeries<double>& invcdf_mean,
    int rank);

static bool run_upscaled(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    double lc_mean,
    double lx_mean,
    double ly_mean,
    double nu_x_mean,
    double nu_y_mean,
    double dt_mean,
    const TimeSeries<double>& invcdf_mean,
    std::string& up_dir_out,
    std::string& up_btc_path_out,
    std::string& up_btc_deriv_path_out,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_BTCs_transport_pdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_BTCs_transport_cdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_PT_pdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_PT_cdf,
    int rank);

// NEW: rebuild/recovery helpers
static bool rebuild_from_existing_btc_files(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    RunOutputs& out,
    int rank);

static double fit_corr_length_from_series(const TimeSeries<double>& ts, const SimParams& P)
{
    if (ts.size() < 2) return std::numeric_limits<double>::quiet_NaN();
    return
        (P.CorrelationModel == SimParams::correlationmode::exponentialfit) ? ts.fitExponentialDecay() :
        (P.CorrelationModel == SimParams::correlationmode::derivative)      ? ts.getTime(0) / (1.0 - ts.getValue(0)) :
        (P.CorrelationModel == SimParams::correlationmode::gaussian)        ? ts.fitGaussianDecay() :
                                                                              ts.fitMaternDecay().second;
}

// ============================================================================
// prepare_run_dir_mpi
// ============================================================================

std::string prepare_run_dir_mpi(
    const std::string& output_dir,
    const std::string& resume_run_dir,
    const RunOptions& opts,
    int rank,
    const std::string& run_tag)
{
    std::string run_dir;

    if (rank == 0) {
        createDirectory(output_dir);

        // IMPORTANT:
        // In upscale-only mode, ALWAYS create a NEW output run_dir.
        // resume_run_dir is treated as INPUT SOURCE only.
        if (opts.upscale_only) {

            if (!opts.hardcoded_mean) {
                if (resume_run_dir.empty()) {
                    std::cerr << "ERROR: --upscale-only (without --hardcoded-mean) requires --run-dir=/path/to/input_run\n";
                    MPI_Abort(PETSC_COMM_WORLD, 1);
                }
                if (!dirExists(resume_run_dir)) {
                    std::cerr << "ERROR: input resume_run_dir does not exist: " << resume_run_dir << "\n";
                    MPI_Abort(PETSC_COMM_WORLD, 2);
                }
            }

            std::string name = "run_" + makeTimestamp();
            if (!run_tag.empty()) name += "_" + run_tag;
            run_dir = joinPath(output_dir, name);
            createDirectory(run_dir);

            if (opts.hardcoded_mean) {
                std::cout << "Hardcoded-mean upscaled-only: created NEW run_dir: "
                          << run_dir << "\n";
            } else {
                std::cout << "Upscale-only: INPUT source = " << resume_run_dir << "\n";
                std::cout << "Upscale-only: OUTPUT run_dir = " << run_dir << "\n";
            }

        } else {
            std::string name = "run_" + makeTimestamp();
            if (!run_tag.empty()) name += "_" + run_tag;
            run_dir = joinPath(output_dir, name);
            createDirectory(run_dir);
            std::cout << "Run directory: " << run_dir << "\n";
        }
    }

    // broadcast run_dir
    int len = 0;
    if (rank == 0) len = (int)run_dir.size();
    MPI_Bcast(&len, 1, MPI_INT, 0, PETSC_COMM_WORLD);
    run_dir.resize(len);
    MPI_Bcast(run_dir.data(), len, MPI_CHAR, 0, PETSC_COMM_WORLD);

    if (!run_dir.empty() && run_dir.back() != '/' && run_dir.back() != '\\') run_dir += "/";
    MPI_Barrier(PETSC_COMM_WORLD);

    return run_dir;
}

// ============================================================================
// small helpers
// ============================================================================


// ============================================================================
// mean_ts switch (driven by RunOptions::mean_ts_mode)
//   - First   : reference grid = first series
//   - Longest : reference grid = longest series
//   - Union   : reference grid = union of all times (unique), interpolate each
//               series only inside its support, then average NaN-safely
// ============================================================================

static inline TimeSeries<double> mean_ts_by_opts(const TimeSeriesSet<double>& set, const RunOptions& opts)
{
    return mean_ts_by_mode(set, static_cast<int>(opts.mean_ts_mode));
}

// ============================================================================
// Robust realization reject helpers (delete folder + log)
// ============================================================================

static bool remove_dir_recursive(const std::string& p)
{
    namespace fs = std::filesystem;
    std::error_code ec;
    if (p.empty()) return true;
    if (!fs::exists(fs::path(p), ec)) return true;
    fs::remove_all(fs::path(p), ec);
    return !ec;
}

static void append_reject_log(const std::string& run_dir,
                              int realization,
                              int attempt,
                              const std::string& stage,
                              const std::string& what)
{
    const std::string path = joinPath(run_dir, "rejected_realizations.csv");
    const bool exists = fileExists(path);

    std::ofstream f(path, std::ios::app);
    if (!f) return;

    if (!exists) f << "realization,attempt,stage,message\n";

    auto esc = [](std::string s){
        std::replace(s.begin(), s.end(), '\n', ' ');
        return s;
    };

    f << realization << "," << attempt << "," << esc(stage) << "," << esc(what) << "\n";
}

static void write_run_manifest(
    const std::string& run_dir,
    const SimParams& P,
    const RunOptions& opts,
    const FineScaleOutputs& fine_outputs,
    int nReal_completed)
{
    const std::string manifest_path = joinPath(run_dir, "run_manifest.txt");
    std::ofstream f(manifest_path);
    if (!f) return;

    f << std::setprecision(15);
    f << "# Run Manifest\n";
    f << "timestamp=" << makeTimestamp() << "\n";
    f << "\n# Simulation Parameters\n";
    f << "nx=" << P.nx << "\n";
    f << "ny=" << P.ny << "\n";
    f << "nu=" << P.nu << "\n";
    f << "nu_boundary_refine=" << P.nu_boundary_refine << "\n";
    f << "Lx=" << P.Lx << "\n";
    f << "Ly=" << P.Ly << "\n";
    f << "correlation_ls_x=" << P.correlation_ls_x << "\n";
    f << "correlation_ls_y=" << P.correlation_ls_y << "\n";
    f << "stdev=" << P.stdev << "\n";
    f << "g_mean=" << P.g_mean << "\n";
    f << "diffusion_factor=" << P.diffusion_factor << "\n";
    f << "Diffusion_coefficient=" << P.Diffusion_coefficient << "\n";
    f << "run_seed=" << P.run_seed << "\n";
    f << "t_end_pdf=" << P.t_end_pdf << "\n";
    f << "num_x_locations=" << P.xLocations.size() << "\n";

    f << "\n# Run Options\n";
    f << "upscale_only=" << (opts.upscale_only ? "true" : "false") << "\n";
    f << "hardcoded_mean=" << (opts.hardcoded_mean ? "true" : "false") << "\n";
    f << "solve_fine_scale_transport=" << (opts.solve_fine_scale_transport ? "true" : "false") << "\n";
    f << "solve_upscale_transport=" << (opts.solve_upscale_transport ? "true" : "false") << "\n";
    f << "upscale_each_realization=" << (opts.upscale_each_realization ? "true" : "false") << "\n";
    f << "control_mode=";
    switch (opts.control_mode) {
        case RunOptions::ControlMode::Standard:
            f << "Standard\n";
            break;
        case RunOptions::ControlMode::MeanVelocityIndividualLc:
            f << "MeanVelocityIndividualLc\n";
            break;
        case RunOptions::ControlMode::IndividualVelocityMeanLc:
            f << "IndividualVelocityMeanLc\n";
            break;
    }
    f << "use_representative_clustering=" << (opts.use_representative_clustering ? "true" : "false") << "\n";
    if (opts.use_representative_clustering) {
        f << "num_representatives=" << opts.num_representatives << "\n";
        f << "clustering_metric=" << opts.clustering_metric << "\n";
    }

    f << "\n# Mean Parameters\n";
    f << "lc_mean=" << fine_outputs.lc_mean << "\n";
    f << "velocity_lx_mean=" << fine_outputs.velocity_lx_mean << "\n";
    f << "velocity_ly_mean=" << fine_outputs.velocity_ly_mean << "\n";
    f << "lambda_K_x_mean=" << fine_outputs.lambda_K_x_mean << "\n";
    f << "lambda_K_y_mean=" << fine_outputs.lambda_K_y_mean << "\n";
    f << "dt_mean=" << fine_outputs.dt_mean << "\n";
    f << "nu_x_mean=" << fine_outputs.nu_x_mean << "\n";
    f << "nu_y_mean=" << fine_outputs.nu_y_mean << "\n";

    f << "\n# Results\n";
    f << "nReal_completed=" << nReal_completed << "\n";
    f << "git_revision="
      << (fine_outputs.git_revision.empty() ? "unknown" : fine_outputs.git_revision)
      << "\n";
}


// ============================================================================
// PT mean-arrival helpers
// ============================================================================

// ============================================================================
// Fine-scale helpers
// ============================================================================

static void generateKField(Grid2D& g, const SimParams& P, unsigned long seed)
{
    if (P.CorrelationModel == SimParams::correlationmode::gaussian) {
        g.generateGaussianRandomField("K_normal_score",
                                      P.correlation_ls_x,
                                      P.correlation_ls_y,
                                      0.0, 1.0, seed);
    }
    else {
        g.makeGaussianFieldSGS("K_normal_score", P.correlation_ls_x, P.correlation_ls_y, 10, seed);
    }
}

// ============================================================================
// Wiener diffusion runner (kept)
// ============================================================================

int runDiffusionSimulation(const RunOptions &opts, int realization, const std::string &output_dir)
{
    std::string m = to_lower_copy(trim_copy(opts.wiener_mode));
    WienerParams wp;
    wp.dt   = opts.wiener_dt;
    wp.D    = opts.wiener_Dx;
    wp.rx   = opts.wiener_rx;
    wp.ry   = opts.wiener_ry;
    wp.seed = opts.wiener_seed + (unsigned long)realization;
    if (m == "1dx")      wp.mode = WienerMode::W1D_X;
    else if (m == "1dy") wp.mode = WienerMode::W1D_Y;
    else                 wp.mode = WienerMode::W2D;

    std::cout << "Running diffusion simulation\n"
              << "  Mode: " << opts.wiener_mode << "\n"
              << "  D = " << wp.D << ", dt = " << wp.dt << "\n"
              << "  Ellipse: rx = " << wp.rx << ", ry = " << wp.ry << "\n"
              << "  Particles: " << realization << "\n";

    PathwaySet pathwaySet;
    pathwaySet.InitializeAtOrigin(realization);

    TimeSeries<double> times = pathwaySet.trackDiffusion(wp.dt, wp.rx, wp.ry, wp.D);
    times.writefile(joinPath(output_dir, "diffusiontimes.csv"));

    double mean     = times.mean();
    double stdev    = times.stddev();
    double meanlog  = times.mean_log();
    double stdevlog = times.log().stddev();
    auto [tmin, tmax] = pathwaySet.travelTimeRange();

    TimeSeries<double> fptDist = times.distribution(100, 0);
    fptDist.writefile(joinPath(output_dir, "FirstPassageTimeDistribution.csv"));

    {
        std::ofstream f(joinPath(output_dir, "diffusion_stats.txt"));
        if (f.is_open()) {
            f << "# First Passage Time Statistics\n"
              << "mode=" << opts.wiener_mode << "\n"
              << "D=" << wp.D << "\n"
              << "dt=" << wp.dt << "\n"
              << "rx=" << wp.rx << "\n"
              << "ry=" << wp.ry << "\n"
              << "seed=" << wp.seed << "\n"
              << "num_particles=" << realization << "\n"
              << "mean=" << mean << "\n"
              << "stdev=" << stdev << "\n"
              << "mean_log=" << meanlog << "\n"
              << "stdev_log=" << stdevlog << "\n"
              << "min=" << tmin << "\n"
              << "max=" << tmax << "\n";
        }
    }

    return 0;
}

// ============================================================================
// Mean correlations + stats helpers
// ============================================================================

static void writeMeanCorrelations(
    const std::string& run_dir,
    const SimParams& P,
    FineScaleOutputs& outputs,
    const RunOptions& opts)
{
    outputs.advective_correlations.write(joinPath(run_dir, "advective_correlations.txt"));
    outputs.advective_correlations.write(joinPath(run_dir, "advective_correlations_x.txt"));
    outputs.advective_correlations_y.write(joinPath(run_dir, "advective_correlations_y.txt"));
    outputs.advective_correlations_r.write(joinPath(run_dir, "advective_correlations_r.txt"));
    outputs.velocity_x_correlations.write(joinPath(run_dir, "diffusion_x_correlations.txt"));
    outputs.velocity_y_correlations.write(joinPath(run_dir, "diffusion_y_correlations.txt"));
    outputs.K_x_correlations.write(joinPath(run_dir, "K_x_correlations.txt"));
    outputs.K_y_correlations.write(joinPath(run_dir, "K_y_correlations.txt"));

    outputs.velocity_rank_selected_correlations_x.write(joinPath(run_dir, "velocity_rank_selected_dependence_x.txt"));
    outputs.velocity_rank_gaussian_correlations_x.write(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_x.txt"));
    outputs.velocity_rank_empirical_correlations_x.write(joinPath(run_dir, "velocity_rank_empirical_correlation_x.txt"));
    outputs.velocity_rank_selected_correlations_y.write(joinPath(run_dir, "velocity_rank_selected_dependence_y.txt"));
    outputs.velocity_rank_gaussian_correlations_y.write(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_y.txt"));
    outputs.velocity_rank_empirical_correlations_y.write(joinPath(run_dir, "velocity_rank_empirical_correlation_y.txt"));
    outputs.velocity_rank_selected_correlations_r.write(joinPath(run_dir, "velocity_rank_selected_dependence_r.txt"));
    outputs.velocity_rank_gaussian_correlations_r.write(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_r.txt"));
    outputs.velocity_rank_empirical_correlations_r.write(joinPath(run_dir, "velocity_rank_empirical_correlation_r.txt"));

    // mean_ts() switch (from main via opts.mean_ts_mode)
    auto mean_corr_a    = mean_ts_by_opts(outputs.advective_correlations, opts);
    auto mean_corr_a_y  = mean_ts_by_opts(outputs.advective_correlations_y, opts);
    auto mean_corr_a_r  = mean_ts_by_opts(outputs.advective_correlations_r, opts);
    auto mean_corr_x    = mean_ts_by_opts(outputs.velocity_x_correlations, opts);
    auto mean_corr_y    = mean_ts_by_opts(outputs.velocity_y_correlations, opts);
    auto mean_K_corr_x  = mean_ts_by_opts(outputs.K_x_correlations, opts);
    auto mean_K_corr_y  = mean_ts_by_opts(outputs.K_y_correlations, opts);

    const bool have_vel_rank_x = outputs.velocity_rank_selected_correlations_x.size() > 0;
    const bool have_vel_rank_y = outputs.velocity_rank_selected_correlations_y.size() > 0;
    const bool have_vel_rank_r = outputs.velocity_rank_selected_correlations_r.size() > 0;

    mean_corr_a.writefile(joinPath(run_dir, "advective_correlations_mean.txt"));
    mean_corr_a.writefile(joinPath(run_dir, "advective_correlations_x_mean.txt"));
    mean_corr_a_y.writefile(joinPath(run_dir, "advective_correlations_y_mean.txt"));
    mean_corr_a_r.writefile(joinPath(run_dir, "advective_correlations_r_mean.txt"));
    mean_corr_x.writefile(joinPath(run_dir, "diffusion_x_correlations_mean.txt"));
    mean_corr_y.writefile(joinPath(run_dir, "diffusion_y_correlations_mean.txt"));
    mean_K_corr_x.writefile(joinPath(run_dir, "K_x_correlations_mean.txt"));
    mean_K_corr_y.writefile(joinPath(run_dir, "K_y_correlations_mean.txt"));

    if (have_vel_rank_x) {
        mean_ts_by_opts(outputs.velocity_rank_selected_correlations_x, opts)
            .writefile(joinPath(run_dir, "velocity_rank_selected_dependence_x_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_gaussian_correlations_x, opts)
            .writefile(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_x_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_empirical_correlations_x, opts)
            .writefile(joinPath(run_dir, "velocity_rank_empirical_correlation_x_mean.txt"));
    }
    if (have_vel_rank_y) {
        mean_ts_by_opts(outputs.velocity_rank_selected_correlations_y, opts)
            .writefile(joinPath(run_dir, "velocity_rank_selected_dependence_y_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_gaussian_correlations_y, opts)
            .writefile(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_y_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_empirical_correlations_y, opts)
            .writefile(joinPath(run_dir, "velocity_rank_empirical_correlation_y_mean.txt"));
    }
    if (have_vel_rank_r) {
        mean_ts_by_opts(outputs.velocity_rank_selected_correlations_r, opts)
            .writefile(joinPath(run_dir, "velocity_rank_selected_dependence_r_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_gaussian_correlations_r, opts)
            .writefile(joinPath(run_dir, "velocity_rank_gaussian_copula_correlation_r_mean.txt"));
        mean_ts_by_opts(outputs.velocity_rank_empirical_correlations_r, opts)
            .writefile(joinPath(run_dir, "velocity_rank_empirical_correlation_r_mean.txt"));
    }

    double l_a = mean_corr_a.fitExponentialDecay();
    TimeSeries<double> fitted_a;
    for (size_t i = 0; i < mean_corr_a.size(); ++i) {
        double r = mean_corr_a.getTime((int)i);
        fitted_a.append(r, std::exp(-r / l_a));
    }
    fitted_a.writefile(joinPath(run_dir, "advective_correlations_mean_fitted.txt"));

    auto fitAndWrite = [&](const TimeSeries<double>& mean_corr,
                           const std::string& filename,
                           double& nu_out) {
        double ell = 0, nu = 0.0;
        if (P.CorrelationModel == SimParams::correlationmode::exponentialfit)
            ell = mean_corr.fitExponentialDecay();
        else if (P.CorrelationModel == SimParams::correlationmode::derivative)
            ell = mean_corr.getTime(0) / (1.0 - mean_corr.getValue(0));
        else if (P.CorrelationModel == SimParams::correlationmode::gaussian)
            ell = mean_corr.fitGaussianDecay();
        else {
            auto pr = mean_corr.fitMaternDecay();
            nu = pr.first; ell = pr.second;
        }

        TimeSeries<double> fitted;
        for (size_t i = 0; i < mean_corr.size(); ++i) {
            double r = mean_corr.getTime((int)i);
            double rho =
                (P.CorrelationModel == SimParams::correlationmode::gaussian) ?
                    std::exp(-(r / ell) * (r / ell)) :
                (P.CorrelationModel == SimParams::correlationmode::matern) ?
                    matern(r, nu, ell) :
                    std::exp(-r / ell);
            fitted.append(r, rho);
        }
        fitted.writefile(joinPath(run_dir, filename));
        nu_out = nu;
        return ell;
    };

    fitAndWrite(mean_corr_x, "diffusion_x_correlations_mean_fitted.txt", outputs.nu_x_mean);
    fitAndWrite(mean_corr_y, "diffusion_y_correlations_mean_fitted.txt", outputs.nu_y_mean);

    auto fitKAndWrite = [&](const TimeSeries<double>& mean_K_corr, const std::string& filename) {
        double ell_K =
            (P.CorrelationModel == SimParams::correlationmode::gaussian)       ? mean_K_corr.fitGaussianDecay() :
            (P.CorrelationModel == SimParams::correlationmode::exponentialfit) ? mean_K_corr.fitExponentialDecay() :
            (P.CorrelationModel == SimParams::correlationmode::derivative)      ? mean_K_corr.getTime(0) / (1.0 - mean_K_corr.getValue(0)) :
                                                                                mean_K_corr.fitMaternDecay().second;

        TimeSeries<double> fitted_K;
        for (size_t i = 0; i < mean_K_corr.size(); ++i) {
            double r = mean_K_corr.getTime((int)i);
            double rho =
                (P.CorrelationModel == SimParams::correlationmode::gaussian) ?
                    std::exp(-(r / ell_K) * (r / ell_K)) :
                    std::exp(-r / ell_K);
            fitted_K.append(r, rho);
        }
        fitted_K.writefile(joinPath(run_dir, filename));
        return ell_K;
    };

    outputs.lambda_K_x_mean = fitKAndWrite(mean_K_corr_x, "K_x_correlations_mean_fitted.txt");
    outputs.lambda_K_y_mean = fitKAndWrite(mean_K_corr_y, "K_y_correlations_mean_fitted.txt");
}

static void computeFinalMeans(FineScaleOutputs& outputs)
{
    // Scalar means across accepted fine realizations.
    // Empty vectors map to 0.0 via mean_of().
    outputs.lc_mean          = mean_of(outputs.lc_all);
    outputs.velocity_lx_mean = mean_of(outputs.velocity_lx_all);
    outputs.velocity_ly_mean = mean_of(outputs.velocity_ly_all);
    outputs.dt_mean          = mean_of(outputs.dt_all);

    // NOTE:
    // outputs.lambda_K_x_mean / lambda_K_y_mean are set in writeMeanCorrelations().
    // In hardcoded mode they may remain NaN unless you explicitly set them.
}

// ============================================================================
// Fine loop (RETRY/REJECT)
//
// Collects:
//   - transport CDF stacks (raw BTCs)
//   - transport PDF stacks (derivatives of BTCs)
//   - PT PDF/CDF stacks
//
// IMPORTANT transport convention used by the latest code:
//
//   Legacy transport outputs written later in main.cpp:
//       x=...BTC_Compare.csv
//       BTC_mean.csv
//
//   now store TRANSPORT PDF, not raw/CDF.
//
//   New explicit transport files also written later:
//       x=...BTC_Compare_pdf.csv
//       x=...BTC_Compare_cdf.csv
//       BTC_mean_pdf.csv
//       BTC_mean_cdf.csv
//
// Internally, this function therefore stores BOTH transport forms:
//   - BTCs_transport_cdf : raw BTC / cumulative-style transport curves
//   - BTCs_transport_pdf : derivative of those BTC curves
// ============================================================================

static bool run_fine_loop_collect(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    FineScaleOutputs& outputs,
    int rank)
{
    const int nx = P.nx, ny = P.ny;
    const double Lx = P.Lx, Ly = P.Ly;

    const std::string stats_csv = joinPath(run_dir, "fine_params_all.csv");
    if (rank == 0) {
        std::ofstream f(stats_csv);
        f << "realization,lc,lambda_x,lambda_y,lambda_K_x,lambda_K_y,dt_opt\n";
    }

    // Ensure stacks exist
    outputs.BTCs_transport_pdf.resize(P.xLocations.size());
    outputs.BTCs_transport_cdf.resize(P.xLocations.size());
    outputs.PT_pdfs.resize(P.xLocations.size());
    outputs.PT_cdfs.resize(P.xLocations.size());

    if (opts.upscale_each_realization || opts.use_representative_clustering) {
        outputs.BTCs_upscaled_pdf.resize(P.xLocations.size());
        outputs.BTCs_upscaled_cdf.resize(P.xLocations.size());
        outputs.PT_upscaled_pdfs.resize(P.xLocations.size());
        outputs.PT_upscaled_cdfs.resize(P.xLocations.size());
    }

    const int nReal = P.nReal_default;

    // Ensemble-average empirical copula accumulators by Delta_x.
    // Each realization contributes a unit-mass normalized binned copula, so
    // averaging these matrices gives equal realization weight.
    MeanCopulaAccumulator qx_mean_empirical_copula;
    MeanCopulaAccumulator qx_mean_empirical_copula_y;
    MeanCopulaAccumulator qx_mean_empirical_copula_r;
    MeanCopulaAccumulator vel_x_mean_empirical_copula;
    MeanCopulaAccumulator vel_y_mean_empirical_copula;
    MeanCopulaAccumulator vel_r_mean_empirical_copula;

    // cap to avoid infinite loop if PETSc is fundamentally failing
    const int MAX_RETRY_PER_REAL = 50;

    int success = 0;
    while (success < nReal) {

        const int r = success + 1; // realization number to produce
        int attempt = 0;

        bool done_this_real = false;

        while (!done_this_real) {
            attempt++;

            const std::string rlab = makeRealLabel(r);
            std::string fine_dir = joinPath(run_dir, makeFineFolder(r));

            if (rank == 0) {
                if (dirExists(fine_dir)) remove_dir_recursive(fine_dir);
                createDirectory(fine_dir);
            }
            MPI_Barrier(PETSC_COMM_WORLD);

            if (!fine_dir.empty() && fine_dir.back() != '/' && fine_dir.back() != '\\') fine_dir += "/";

            const std::string pfx = rlab + "_";

            // ---- locals (do NOT pollute outputs unless we succeed) ----
            TimeSeries<double> K_corr_x, K_corr_y, K_corr_r;
            TimeSeries<double> vel_corr_x, vel_corr_y, vel_corr_r;
            TimeSeries<double> vel_rank_selected_x, vel_rank_selected_y, vel_rank_selected_r;
            TimeSeries<double> vel_rank_gaussian_x, vel_rank_gaussian_y, vel_rank_gaussian_r;
            TimeSeries<double> vel_rank_empirical_x, vel_rank_empirical_y, vel_rank_empirical_r;
            TimeSeries<double> qx_corr_adv;
            TimeSeries<double> qx_corr_adv_y;
            TimeSeries<double> qx_corr_adv_r;
            TimeSeries<double> qx_corr_adv_rank_copula;
            TimeSeries<double> qx_corr_adv_rank_selected;
            TimeSeries<double> qx_corr_adv_rank_gaussian;
            TimeSeries<double> qx_corr_adv_rank_empirical;
            TimeSeries<double> qx_corr_adv_rank_selected_y;
            TimeSeries<double> qx_corr_adv_rank_gaussian_y;
            TimeSeries<double> qx_corr_adv_rank_empirical_y;
            TimeSeries<double> qx_corr_adv_rank_selected_r;
            TimeSeries<double> qx_corr_adv_rank_gaussian_r;
            TimeSeries<double> qx_corr_adv_rank_empirical_r;

            double lambda_K_x_emp = std::numeric_limits<double>::quiet_NaN();
            double lambda_K_y_emp = std::numeric_limits<double>::quiet_NaN();
            double lambda_x_emp   = std::numeric_limits<double>::quiet_NaN();
            double lambda_y_emp   = std::numeric_limits<double>::quiet_NaN();
            double lambda_x_emp_raw = std::numeric_limits<double>::quiet_NaN();
            double lambda_y_emp_raw = std::numeric_limits<double>::quiet_NaN();
            double lambda_x_emp_rank_copula = std::numeric_limits<double>::quiet_NaN();
            double lambda_y_emp_rank_copula = std::numeric_limits<double>::quiet_NaN();
            double lambda_r_emp_raw = std::numeric_limits<double>::quiet_NaN();
            double lambda_r_emp_rank_copula = std::numeric_limits<double>::quiet_NaN();
            double lc_emp         = std::numeric_limits<double>::quiet_NaN();
            double lc_emp_raw_qx  = std::numeric_limits<double>::quiet_NaN();
            double lc_emp_rank_copula = std::numeric_limits<double>::quiet_NaN();
            double dt_optimal     = std::numeric_limits<double>::quiet_NaN();

            TimeSeries<double> qx_inverse_cdf;
            TimeSeries<double> qx_pdf;

            TimeSeriesSet<double> BTCs_FineScaled;
            TimeSeriesSet<double> PT_pdf_local;
            TimeSeriesSet<double> PT_cdf_local;

            std::vector<CopulaDiagnostics> vel_rank_stats_x;
            std::vector<CopulaDiagnostics> vel_rank_stats_y;
            std::vector<CopulaDiagnostics> vel_rank_stats_r;

            try {
                Grid2D g(nx, ny, Lx, Ly);

                // IMPORTANT: change seed on retries so you don't repeat the same failing field
                unsigned long seed =
                    P.run_seed
                    + 1000UL * (unsigned long)r
                    + 1000000UL * (unsigned long)attempt
                    + (unsigned long)rank;

                generateKField(g, P, seed);

                // ---- K correlation sampling (local) ----
                {
                    const int num_deltas = 30;
                    const int num_samples_per_delta = 10000;
                    // Note: There is a bug, samples must be mapped to normal scores (w) for correlation and to uniform score (u) for Copula.
                    for (int i = 0; i < num_deltas; ++i) {
                        double exponent = static_cast<double>(i) / (num_deltas - 1);
                        double delta = P.correlation_x_range.first *
                                       std::pow(P.correlation_x_range.second / P.correlation_x_range.first, exponent);
                        try {
                            TimeSeries<double> samples = g.sampleGaussianPerturbation(
                                "K_normal_score", Grid2D::ArrayKind::Cell,
                                num_samples_per_delta, delta, 0, PerturbDir::XOnly);
                            K_corr_x.append(delta, samples.correlation_tc());
                        } catch (...) {}
                    }
                    K_corr_x.writefile(joinPath(fine_dir, pfx + "K_correlation_x.txt"));

                    for (int i = 0; i < num_deltas; ++i) {
                        double exponent = static_cast<double>(i) / (num_deltas - 1);
                        double delta = P.correlation_y_range.first *
                                       std::pow(P.correlation_y_range.second / P.correlation_y_range.first, exponent);
                        try {
                            TimeSeries<double> samples = g.sampleGaussianPerturbation(
                                "K_normal_score", Grid2D::ArrayKind::Cell,
                                num_samples_per_delta, delta, 0, PerturbDir::YOnly);
                            K_corr_y.append(delta, samples.correlation_tc());
                        } catch (...) {}
                    }
                    K_corr_y.writefile(joinPath(fine_dir, pfx + "K_correlation_y.txt"));

                    for (int i = 0; i < num_deltas; ++i) {
                        double exponent = static_cast<double>(i) / (num_deltas - 1);
                        double delta = P.correlation_x_range.first *
                                       std::pow(P.correlation_x_range.second / P.correlation_x_range.first, exponent);
                        try {
                            TimeSeries<double> samples = g.sampleGaussianPerturbation(
                                "K_normal_score", Grid2D::ArrayKind::Cell,
                                num_samples_per_delta, delta, 0, PerturbDir::Radial);
                            K_corr_r.append(delta, samples.correlation_tc());
                        } catch (...) {}
                    }
                    K_corr_r.writefile(joinPath(fine_dir, pfx + "K_correlation_r.txt"));

                    lambda_K_x_emp =
                        (P.CorrelationModel == SimParams::correlationmode::exponentialfit) ? K_corr_x.fitExponentialDecay() :
                        (P.CorrelationModel == SimParams::correlationmode::derivative)      ? K_corr_x.getTime(0)/(1.0-K_corr_x.getValue(0)) :
                        (P.CorrelationModel == SimParams::correlationmode::gaussian)        ? K_corr_x.fitGaussianDecay() :
                                                                                             K_corr_x.fitMaternDecay().second;

                    lambda_K_y_emp =
                        (P.CorrelationModel == SimParams::correlationmode::exponentialfit) ? K_corr_y.fitExponentialDecay() :
                        (P.CorrelationModel == SimParams::correlationmode::derivative)      ? K_corr_y.getTime(0)/(1.0-K_corr_y.getValue(0)) :
                        (P.CorrelationModel == SimParams::correlationmode::gaussian)        ? K_corr_y.fitGaussianDecay() :
                                                                                             K_corr_y.fitMaternDecay().second;
                }

                g.normalizeField("K_normal_score", Grid2D::ArrayKind::Cell);
                g.writeNamedMatrix("K_normal_score", Grid2D::ArrayKind::Cell, joinPath(fine_dir, pfx + "K_normal_score.txt"));
                //g.writeNamedVTI(// "K_normal_score", Grid2D::ArrayKind::Cell, joinPath(fine_dir, pfx + "K_normal_score.vti"));

                g.createExponentialField("K_normal_score", P.stdev, P.g_mean, "K");
                //g.writeNamedVTI(// "K", Grid2D::ArrayKind::Cell, joinPath(fine_dir, pfx + "K.vti"));

                // ---- PETSc solve: can throw (KSP did not converge) ----
                g.DarcySolve(Lx, 0, "K", "K");

                //g.writeNamedVTI(// "head", Grid2D::ArrayKind::Cell, joinPath(fine_dir, pfx + "Head.vti"));
                //g.writeNamedVTI(// "qx",   Grid2D::ArrayKind::Fx,   joinPath(fine_dir, pfx + "qx.vti"));
                //g.writeNamedVTI(// "qy",   Grid2D::ArrayKind::Fy,   joinPath(fine_dir, pfx + "qy.vti"));

                // ---- velocity normal score + diffusion-side rank/copula correlations (local) ----
                {
                    TimeSeries<double> AllQxValues = g.exportFieldToTimeSeries("qx", Grid2D::ArrayKind::Fx);
                    TimeSeries<double> QxRanks = AllQxValues.ConvertToRanks();
                    TimeSeries<double> QxNormalScores = AllQxValues.ConvertToNormalScore();
                    g.assignFromTimeSeries(QxRanks, "qx_ranks", Grid2D::ArrayKind::Fx);
                    g.assignFromTimeSeries(QxNormalScores, "qx_normal_score", Grid2D::ArrayKind::Fx);
                    //g.writeNamedVTI(// "qx_ranks", Grid2D::ArrayKind::Fx, joinPath(fine_dir, pfx + "qx_ranks.vti"));
                    //g.writeNamedVTI(// "qx_normal_score", Grid2D::ArrayKind::Fx, joinPath(fine_dir, pfx + "qx_normal_score.vti"));

                    const int num_deltas = 30;
                    const int num_samples_per_delta = 10000;

                    auto fit_corr_length = [&](const TimeSeries<double>& ts) {
                        return fit_corr_length_from_series(ts, P);
                    };

                    auto analyze_direction = [&](PerturbDir dir,
                                                 const std::pair<double,double>& delta_range,
                                                 const std::string& tag,
                                                 TimeSeries<double>& raw_corr,
                                                 TimeSeries<double>& selected_corr,
                                                 TimeSeries<double>& gaussian_corr,
                                                 TimeSeries<double>& empirical_corr,
                                                 std::vector<CopulaDiagnostics>& stats_out,
                                                 MeanCopulaAccumulator* mean_empirical_acc)
                    {
                        for (int i = 0; i < num_deltas; ++i) {
                            double exponent = static_cast<double>(i) / (num_deltas - 1);
                            double delta = delta_range.first *
                                           std::pow(delta_range.second / delta_range.first, exponent);
                            try {
                                TimeSeries<double> samples = g.sampleGaussianPerturbation(
                                    "qx_normal_score", Grid2D::ArrayKind::Fx,
                                    num_samples_per_delta, delta, 0, dir);
                                raw_corr.append(delta, samples.correlation_tc());

                                if (opts.analyze_qx_ranks) {
                                    TimeSeries<double> rank_samples = g.sampleGaussianPerturbation(
                                        "qx_ranks", Grid2D::ArrayKind::Fx,
                                        num_samples_per_delta, delta, 0, dir);

                                    std::ostringstream fn;
                                    fn << pfx << "qx_rank_perturb_pairs_" << tag << "_dx_"
                                       << std::fixed << std::setprecision(6) << delta << ".csv";

                                    CopulaAnalysisOptions copts;
                                    copts.compute_diagnostics = opts.analyze_qx_copula_diagnostics;
                                    copts.bootstrap_B = opts.qx_copula_bootstrap;
                                    copts.max_points = opts.qx_copula_max_points;
                                    copts.empirical_copula_bins = opts.empirical_copula_bins;
                                    copts.write_pair_files = opts.analyze_qx_write_pair_files;
                                    copts.dependence_model =
                                        (opts.qx_dependence_model == RunOptions::CopulaDependenceModel::Empirical)
                                            ? CopulaDependenceModel::Empirical
                                            : CopulaDependenceModel::GaussianRank;

                                    CopulaBinnedMatrix empirical_binned_local;
                                    const std::string scatter_csv_path = joinPath(fine_dir, fn.str());
                                    CopulaDiagnostics st = analyze_and_write_sample_pairs(
                                        rank_samples, delta, scatter_csv_path, copts,
                                        mean_empirical_acc ? &empirical_binned_local : nullptr);
                                    if (mean_empirical_acc && opts.empirical_copula_bins > 0 && empirical_binned_local.binCount() > 0) {
                                        mean_empirical_acc->add(i, delta, empirical_binned_local, opts.empirical_copula_bins);

                                        std::ostringstream stem;
                                        stem << pfx << "velocity_empirical_copula_" << tag << "_dx_"
                                             << std::fixed << std::setprecision(6) << delta;
                                        const std::string base = joinPath(fine_dir, stem.str());
                                        write_empirical_copula_matrix_outputs(
                                            empirical_binned_local,
                                            base + ".csv",
                                            base + ".vti",
                                            base + "_summary.csv",
                                            "empirical_copula_velocity_" + tag);
                                    }
                                    stats_out.push_back(st);
                                    selected_corr.append(delta, st.selected_rank_dependence);
                                    gaussian_corr.append(delta, st.gaussian_copula_rho);
                                    empirical_corr.append(delta, st.corr_rank);
                                }
                            } catch (...) {}
                        }
                    };

                    analyze_direction(PerturbDir::XOnly, P.correlation_x_range, "x",
                                      vel_corr_x, vel_rank_selected_x, vel_rank_gaussian_x, vel_rank_empirical_x,
                                      vel_rank_stats_x, &vel_x_mean_empirical_copula);
                    analyze_direction(PerturbDir::YOnly, P.correlation_y_range, "y",
                                      vel_corr_y, vel_rank_selected_y, vel_rank_gaussian_y, vel_rank_empirical_y,
                                      vel_rank_stats_y, &vel_y_mean_empirical_copula);
                    analyze_direction(PerturbDir::Radial, P.correlation_x_range, "r",
                                      vel_corr_r, vel_rank_selected_r, vel_rank_gaussian_r, vel_rank_empirical_r,
                                      vel_rank_stats_r, &vel_r_mean_empirical_copula);

                    vel_corr_x.writefile(joinPath(fine_dir, pfx + "velocity_correlation_x.txt"));
                    vel_corr_y.writefile(joinPath(fine_dir, pfx + "velocity_correlation_y.txt"));
                    vel_corr_r.writefile(joinPath(fine_dir, pfx + "velocity_correlation_r.txt"));

                    if (opts.analyze_qx_ranks) {
                        vel_rank_empirical_x.writefile(joinPath(fine_dir, pfx + "velocity_rank_correlation_x.txt"));
                        vel_rank_empirical_y.writefile(joinPath(fine_dir, pfx + "velocity_rank_correlation_y.txt"));
                        vel_rank_empirical_r.writefile(joinPath(fine_dir, pfx + "velocity_rank_correlation_r.txt"));

                        vel_rank_selected_x.writefile(joinPath(fine_dir, pfx + "velocity_rank_selected_dependence_x.txt"));
                        vel_rank_selected_y.writefile(joinPath(fine_dir, pfx + "velocity_rank_selected_dependence_y.txt"));
                        vel_rank_selected_r.writefile(joinPath(fine_dir, pfx + "velocity_rank_selected_dependence_r.txt"));

                        vel_rank_gaussian_x.writefile(joinPath(fine_dir, pfx + "velocity_rank_gaussian_copula_correlation_x.txt"));
                        vel_rank_gaussian_y.writefile(joinPath(fine_dir, pfx + "velocity_rank_gaussian_copula_correlation_y.txt"));
                        vel_rank_gaussian_r.writefile(joinPath(fine_dir, pfx + "velocity_rank_gaussian_copula_correlation_r.txt"));

                        auto write_stats = [&](const std::string& path, const std::vector<CopulaDiagnostics>& stats) {
                            std::ofstream sf(path);
                            sf << "delta_x,n_pairs,corr_qx,corr_rank,selected_rank_dependence,gaussian_copula_rho,empirical_rank_dependence,kendall_tau,rho_from_tau,mardia_skewness,mardia_kurtosis,gaussian_copula_gof_stat,gaussian_copula_gof_pvalue,empirical_copula_stat,empirical_copula_pvalue,empirical_upper_tail_frac_90,empirical_diagonal_l1\n";
                            sf << std::setprecision(15);
                            for (const auto& st : stats) {
                                sf << st.delta_x << ","
                                   << st.n_pairs << ","
                                   << st.corr_qx << ","
                                   << st.corr_rank << ","
                                   << st.selected_rank_dependence << ","
                                   << st.gaussian_copula_rho << ","
                                   << st.corr_rank << ","
                                   << st.kendall_tau << ","
                                   << st.rho_from_tau << ","
                                   << st.mardia_skewness << ","
                                   << st.mardia_kurtosis << ","
                                   << st.gaussian_copula_gof_stat << ","
                                   << st.gaussian_copula_gof_pvalue << ","
                                   << st.empirical_copula_stat << ","
                                   << st.empirical_copula_pvalue << ","
                                   << st.empirical_upper_tail_frac_90 << ","
                                   << st.empirical_diagonal_l1 << "\n";
                            }
                        };

                        write_stats(joinPath(fine_dir, pfx + "velocity_rank_copula_summary_x.csv"), vel_rank_stats_x);
                        write_stats(joinPath(fine_dir, pfx + "velocity_rank_copula_summary_y.csv"), vel_rank_stats_y);
                        write_stats(joinPath(fine_dir, pfx + "velocity_rank_copula_summary_r.csv"), vel_rank_stats_r);
                    }

                    lambda_x_emp_raw = fit_corr_length(vel_corr_x);
                    lambda_y_emp_raw = fit_corr_length(vel_corr_y);
                    lambda_r_emp_raw = fit_corr_length(vel_corr_r);

                    if (opts.analyze_qx_ranks) {
                        lambda_x_emp_rank_copula = fit_corr_length(vel_rank_selected_x);
                        lambda_y_emp_rank_copula = fit_corr_length(vel_rank_selected_y);
                        lambda_r_emp_rank_copula = fit_corr_length(vel_rank_selected_r);
                    }

                    auto choose_lambda = [&](double raw_val, double rank_val) {
                        if (!opts.analyze_qx_ranks) return raw_val;
                        if (opts.diffusion_corr_source == RunOptions::DiffusionCorrSource::RawGaussian)
                            return raw_val;
                        if (opts.diffusion_corr_source == RunOptions::DiffusionCorrSource::RankCopula)
                            return std::isfinite(rank_val) ? rank_val : raw_val;
                        return std::isfinite(rank_val) ? rank_val : raw_val;
                    };

                    lambda_x_emp = choose_lambda(lambda_x_emp_raw, lambda_x_emp_rank_copula);
                    lambda_y_emp = choose_lambda(lambda_y_emp_raw, lambda_y_emp_rank_copula);

                    if (opts.analyze_qx_ranks) {
                        std::ofstream lxf(joinPath(fine_dir, pfx + "velocity_correlation_lengths_x.csv"));
                        lxf << "lambda_raw_gaussian,lambda_rank_copula,lambda_selected\n";
                        lxf << std::setprecision(15) << lambda_x_emp_raw << "," << lambda_x_emp_rank_copula << "," << lambda_x_emp << "\n";

                        std::ofstream lyf(joinPath(fine_dir, pfx + "velocity_correlation_lengths_y.csv"));
                        lyf << "lambda_raw_gaussian,lambda_rank_copula,lambda_selected\n";
                        lyf << std::setprecision(15) << lambda_y_emp_raw << "," << lambda_y_emp_rank_copula << "," << lambda_y_emp << "\n";

                        std::ofstream lrf(joinPath(fine_dir, pfx + "velocity_correlation_lengths_r.csv"));
                        lrf << "lambda_raw_gaussian,lambda_rank_copula,lambda_selected\n";
                        lrf << std::setprecision(15) << lambda_r_emp_raw << "," << lambda_r_emp_rank_copula << "," << choose_lambda(lambda_r_emp_raw, lambda_r_emp_rank_copula) << "\n";
                    }
                }

                qx_inverse_cdf = g.extractFieldCDF("qx", Grid2D::ArrayKind::Fx, 100, 1e-6);
                qx_pdf         = g.extractFieldPDF("qx", Grid2D::ArrayKind::Fx, 50,  1e-6, true);

                qx_inverse_cdf = (P.nu_boundary_refine > 0.0)
                    ? qx_inverse_cdf.interpol(make_u_nodes(P.nu, P.nu_boundary_refine))
                    : qx_inverse_cdf.make_uniform(du_from_nu(P.nu));
                qx_inverse_cdf.writefile(joinPath(fine_dir, pfx + "qx_inverse_cdf.txt"));
                qx_pdf.writefile(joinPath(fine_dir, pfx + "qx_pdf.txt"));

                dt_optimal = 0.5 * g.dx() / g.fieldMinMax("qx", Grid2D::ArrayKind::Fx).second;

                // ---- Transport (can also throw; reject if it does) ----
                //
                // BTCs_FineScaled is the RAW transport BTC returned by SolveTransport.
                // In the current output convention:
                //   - raw BTC  -> stored into transport CDF stack
                //   - derivative -> stored into transport PDF stack
                //
                // Legacy transport files written later use the PDF stack.
                g.assignConstant("C", Grid2D::ArrayKind::Cell, 0);
                g.SetVal("diffusion", P.Diffusion_coefficient);
                g.SetVal("porosity", 1.0);
                g.SetVal("c_left", 1.0);

                g.setBTCLocations(P.xLocations);

                if (opts.solve_fine_scale_transport) {
                    g.SolveTransport(P.t_end_pdf, std::min(dt_optimal, 0.5 / 10.0),
                                     "transport_", 500, fine_dir, "C", &BTCs_FineScaled, r);

                    // Per-realization diagnostic files:
                    //   BTC_FineScaled.csv            -> raw/CDF-style transport BTC
                    //   BTC_FineScaled_derivative.csv -> PDF-style transport BTC
                    BTCs_FineScaled.write(joinPath(fine_dir, pfx + "BTC_FineScaled.csv"));
                    BTCs_FineScaled.derivative().write(joinPath(fine_dir, pfx + "BTC_FineScaled_derivative.csv"));
                }

                // ---- Advective correlation + PT locals ----
                const bool need_pathway_tracking =
                    opts.perform_particle_tracking || opts.analyze_qx_ranks;

                if (need_pathway_tracking) {
                    PathwaySet pathways;
                    pathways.Initialize(10000, PathwaySet::Weighting::FluxWeighted, &g);
                    pathways.trackAllPathwaysWithDiffusion(&g, 0.01, g.getDiffusion());

                    const std::vector<double>& btc_locations = g.getBTCLocations();
                    if (!btc_locations.empty()) {
                        TimeSeriesSet<double> btc_pdf = pathways.getBreakthroughCurve(
                            btc_locations, true, PathwaySet::BTCType::PDF, 200);
                        btc_pdf.write(joinPath(fine_dir, pfx + "btc_pdf.csv"));

                        TimeSeriesSet<double> btc_cdf = pathways.getBreakthroughCurve(
                            btc_locations, true, PathwaySet::BTCType::CDF);
                        btc_cdf.write(joinPath(fine_dir, pfx + "btc_cdf.csv"));

                        if (opts.perform_particle_tracking) {
                            PT_pdf_local = btc_pdf;
                            PT_cdf_local = btc_cdf;

                            const std::string mean_csv = joinPath(fine_dir, pfx + "PT_mean_arrival_time.csv");
                            std::ofstream mf(mean_csv);
                            mf << "x,mean_arrival_time\n";
                            mf << std::setprecision(15);
                            for (int i = 0; i < (int)btc_locations.size() && i < (int)btc_pdf.size(); ++i) {
                                const double mu = mean_time_from_pdf(btc_pdf[i]);
                                mf << btc_locations[i] << "," << mu << "\n";
                            }
                        }
                    }

                    double Delta_x_min = 0.001, Delta_x_max = 0.5;
                    int num_Delta_x = 30;
                    int num_samples_per_Delta_x = 10000;
                    if (opts.analyze_qx_ranks) {
                        Delta_x_min = opts.qx_rank_delta_x_min;
                        Delta_x_max = opts.qx_rank_delta_x_max;
                        num_Delta_x = std::max(2, opts.qx_rank_num_delta);
                        num_samples_per_Delta_x = std::max(100, opts.qx_rank_num_samples);
                    }

                    std::vector<CopulaDiagnostics> rank_stats;
                    std::vector<CopulaDiagnostics> rank_stats_y;
                    std::vector<CopulaDiagnostics> rank_stats_r;
                    rank_stats.reserve((size_t)num_Delta_x);
                    rank_stats_y.reserve((size_t)num_Delta_x);
                    rank_stats_r.reserve((size_t)num_Delta_x);

                    auto make_copula_options = [&]() {
                        CopulaAnalysisOptions copts;
                        copts.compute_diagnostics = opts.analyze_qx_copula_diagnostics;
                        copts.bootstrap_B = opts.qx_copula_bootstrap;
                        copts.max_points = opts.qx_copula_max_points;
                        copts.empirical_copula_bins = opts.empirical_copula_bins;
                        copts.write_pair_files = opts.analyze_qx_write_pair_files;
                        copts.dependence_model =
                            (opts.qx_dependence_model == RunOptions::CopulaDependenceModel::Empirical)
                                ? CopulaDependenceModel::Empirical
                                : CopulaDependenceModel::GaussianRank;
                        return copts;
                    };

                    auto analyze_advective_direction =
                        [&](PathwaySet::PairSampleDirection direction,
                            const std::string& tag,
                            TimeSeries<double>& raw_corr,
                            TimeSeries<double>& selected_corr,
                            TimeSeries<double>& gaussian_corr,
                            TimeSeries<double>& empirical_corr,
                            std::vector<CopulaDiagnostics>& stats_out,
                            MeanCopulaAccumulator& mean_empirical_acc)
                    {
                        for (int i = 0; i < num_Delta_x; ++i) {
                            const double exponent = static_cast<double>(i) / (num_Delta_x - 1);
                            const double Delta = Delta_x_min * std::pow(Delta_x_max / Delta_x_min, exponent);

                            try {
                                PathwaySet particle_pairs =
                                    pathways.sampleParticlePairsDirectional(
                                        Delta, num_samples_per_Delta_x, direction);

                                const double correlation = particle_pairs.calculateCorrelation(0, 1, "qx");
                                raw_corr.append(Delta, correlation);

                                if (opts.analyze_qx_ranks) {
                                    std::ostringstream fn;
                                    fn << pfx << "qx_rank_pairs_d" << tag << "_"
                                       << std::fixed << std::setprecision(6) << Delta << ".csv";

                                    CopulaBinnedMatrix empirical_binned_local;
                                    const CopulaDiagnostics st = analyze_and_write_rank_pairs(
                                        particle_pairs, Delta, joinPath(fine_dir, fn.str()),
                                        make_copula_options(), &empirical_binned_local);

                                    stats_out.push_back(st);
                                    selected_corr.append(Delta, st.selected_rank_dependence);
                                    gaussian_corr.append(Delta, st.gaussian_copula_rho);
                                    empirical_corr.append(Delta, st.corr_rank);

                                    if (opts.empirical_copula_bins > 0 && empirical_binned_local.binCount() > 0) {
                                        mean_empirical_acc.add(i, Delta, empirical_binned_local, opts.empirical_copula_bins);

                                        std::ostringstream stem;
                                        stem << pfx << "advection_empirical_copula_" << tag << "_d" << tag << "_"
                                             << std::fixed << std::setprecision(6) << Delta;
                                        const std::string base = joinPath(fine_dir, stem.str());
                                        write_empirical_copula_matrix_outputs(
                                            empirical_binned_local,
                                            base + ".csv",
                                            base + ".vti",
                                            base + "_summary.csv",
                                            "empirical_copula_advection_" + tag);
                                    }
                                }
                            } catch (...) {}
                        }
                    };

                    analyze_advective_direction(PathwaySet::PairSampleDirection::XOnly, "x",
                                                qx_corr_adv,
                                                qx_corr_adv_rank_selected,
                                                qx_corr_adv_rank_gaussian,
                                                qx_corr_adv_rank_empirical,
                                                rank_stats,
                                                qx_mean_empirical_copula);

                    analyze_advective_direction(PathwaySet::PairSampleDirection::YOnly, "y",
                                                qx_corr_adv_y,
                                                qx_corr_adv_rank_selected_y,
                                                qx_corr_adv_rank_gaussian_y,
                                                qx_corr_adv_rank_empirical_y,
                                                rank_stats_y,
                                                qx_mean_empirical_copula_y);

                    analyze_advective_direction(PathwaySet::PairSampleDirection::Radial, "r",
                                                qx_corr_adv_r,
                                                qx_corr_adv_rank_selected_r,
                                                qx_corr_adv_rank_gaussian_r,
                                                qx_corr_adv_rank_empirical_r,
                                                rank_stats_r,
                                                qx_mean_empirical_copula_r);

                    qx_corr_adv.writefile(joinPath(fine_dir, pfx + "qx_correlation_vs_distance.txt"));
                    qx_corr_adv.writefile(joinPath(fine_dir, pfx + "qx_correlation_vs_distance_x.txt"));
                    qx_corr_adv_y.writefile(joinPath(fine_dir, pfx + "qx_correlation_vs_distance_y.txt"));
                    qx_corr_adv_r.writefile(joinPath(fine_dir, pfx + "qx_correlation_vs_distance_r.txt"));
                    lc_emp = qx_corr_adv.fitExponentialDecay();
                    lc_emp_raw_qx = lc_emp;

                    if (opts.analyze_qx_ranks) {
                        qx_corr_adv_rank_selected.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_selected_dependence_vs_distance.txt"));
                        qx_corr_adv_rank_gaussian.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_gaussian_copula_correlation_vs_distance.txt"));
                        qx_corr_adv_rank_empirical.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_empirical_correlation_vs_distance.txt"));

                        qx_corr_adv_rank_selected.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_selected_dependence_vs_distance_x.txt"));
                        qx_corr_adv_rank_gaussian.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_gaussian_copula_correlation_vs_distance_x.txt"));
                        qx_corr_adv_rank_empirical.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_empirical_correlation_vs_distance_x.txt"));

                        qx_corr_adv_rank_selected_y.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_selected_dependence_vs_distance_y.txt"));
                        qx_corr_adv_rank_gaussian_y.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_gaussian_copula_correlation_vs_distance_y.txt"));
                        qx_corr_adv_rank_empirical_y.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_empirical_correlation_vs_distance_y.txt"));

                        qx_corr_adv_rank_selected_r.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_selected_dependence_vs_distance_r.txt"));
                        qx_corr_adv_rank_gaussian_r.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_gaussian_copula_correlation_vs_distance_r.txt"));
                        qx_corr_adv_rank_empirical_r.writefile(
                            joinPath(fine_dir, pfx + "qx_rank_empirical_correlation_vs_distance_r.txt"));

                        lc_emp_rank_copula = qx_corr_adv_rank_selected.fitExponentialDecay();
                        if (std::isfinite(lc_emp_rank_copula)) {
                            lc_emp = lc_emp_rank_copula;
                        }
                        if (opts.lc_source == RunOptions::LcSource::RawQx) {
                            lc_emp = lc_emp_raw_qx;
                        } else if (opts.lc_source == RunOptions::LcSource::RankCopula) {
                            if (std::isfinite(lc_emp_rank_copula)) lc_emp = lc_emp_rank_copula;
                            else lc_emp = lc_emp_raw_qx;
                        } else {
                            if (std::isfinite(lc_emp_rank_copula)) lc_emp = lc_emp_rank_copula;
                            else lc_emp = lc_emp_raw_qx;
                        }

                        auto write_adv_rank_summary = [&](const std::string& path,
                                                            const std::vector<CopulaDiagnostics>& stats) {
                            std::ofstream sf(path);
                            sf << "delta,n_pairs,corr_qx,corr_rank,selected_rank_dependence,gaussian_copula_rho,empirical_rank_dependence,kendall_tau,rho_from_tau,mardia_skewness,mardia_kurtosis,gaussian_copula_gof_stat,gaussian_copula_gof_pvalue,empirical_copula_stat,empirical_copula_pvalue,empirical_upper_tail_frac_90,empirical_diagonal_l1\n";
                            sf << std::setprecision(15);
                            for (const auto& st : stats) {
                                sf << st.delta_x << ","
                                   << st.n_pairs << ","
                                   << st.corr_qx << ","
                                   << st.corr_rank << ","
                                   << st.selected_rank_dependence << ","
                                   << st.gaussian_copula_rho << ","
                                   << st.corr_rank << ","
                                   << st.kendall_tau << ","
                                   << st.rho_from_tau << ","
                                   << st.mardia_skewness << ","
                                   << st.mardia_kurtosis << ","
                                   << st.gaussian_copula_gof_stat << ","
                                   << st.gaussian_copula_gof_pvalue << ","
                                   << st.empirical_copula_stat << ","
                                   << st.empirical_copula_pvalue << ","
                                   << st.empirical_upper_tail_frac_90 << ","
                                   << st.empirical_diagonal_l1 << "\n";
                            }
                        };

                        write_adv_rank_summary(joinPath(fine_dir, pfx + "qx_rank_copula_summary.csv"), rank_stats);
                        write_adv_rank_summary(joinPath(fine_dir, pfx + "qx_rank_copula_summary_x.csv"), rank_stats);
                        write_adv_rank_summary(joinPath(fine_dir, pfx + "qx_rank_copula_summary_y.csv"), rank_stats_y);
                        write_adv_rank_summary(joinPath(fine_dir, pfx + "qx_rank_copula_summary_r.csv"), rank_stats_r);

                        std::ofstream lcf(joinPath(fine_dir, pfx + "velocity_correlation_lengths.csv"));
                        lcf << "lc_raw_qx,lc_rank_copula,lc_selected\n";
                        lcf << std::setprecision(15)
                            << lc_emp_raw_qx << ","
                            << lc_emp_rank_copula << ","
                            << lc_emp << "\n";

                        std::ofstream lcsf(joinPath(fine_dir, pfx + "lc_selection_mode.txt"));
                        lcsf << "lc_source=";
                        if (opts.lc_source == RunOptions::LcSource::RawQx) lcsf << "raw_qx\n";
                        else if (opts.lc_source == RunOptions::LcSource::RankCopula) lcsf << "rank_copula\n";
                        else lcsf << "auto_prefer_rank_copula\n";
                        lcsf << "rank_dependence_model=";
                        if (opts.qx_dependence_model == RunOptions::CopulaDependenceModel::Empirical) lcsf << "empirical\n";
                        else lcsf << "gaussian_rank\n";
                        lcsf << "empirical_copula_bins=" << opts.empirical_copula_bins << "\n";
                    }

                    pathways.writeToFile(joinPath(fine_dir, pfx + "pathway_summary.txt"));
                    pathways.writeCombinedVTK(joinPath(fine_dir, pfx + "all_pathways.vtk"), 1000);
                } else {
                    // No pathway tracing requested by options.
                    // Keep downstream statistics valid by reusing velocity
                    // correlation and its fitted decay as fallback proxies.
                    qx_corr_adv = vel_corr_x;
                    qx_corr_adv_y = vel_corr_y;
                    qx_corr_adv_r = vel_corr_r;
                    lc_emp = lambda_x_emp;
                }

                // =========================
                // SUCCESS -> COMMIT to outputs
                // =========================
                outputs.K_x_correlations.append(K_corr_x);
                outputs.K_y_correlations.append(K_corr_y);

                outputs.velocity_x_correlations.append(vel_corr_x, "Realization" + aquiutils::numbertostring(r));
                outputs.velocity_y_correlations.append(vel_corr_y, "Realization" + aquiutils::numbertostring(r));
                outputs.advective_correlations.append(qx_corr_adv, "Realization" + aquiutils::numbertostring(r));
                outputs.advective_correlations_y.append(qx_corr_adv_y, "Realization" + aquiutils::numbertostring(r));
                outputs.advective_correlations_r.append(qx_corr_adv_r, "Realization" + aquiutils::numbertostring(r));

                if (opts.analyze_qx_ranks) {
                    outputs.qx_rank_selected_correlations.append(
                        qx_corr_adv_rank_selected, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_gaussian_correlations.append(
                        qx_corr_adv_rank_gaussian, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_empirical_correlations.append(
                        qx_corr_adv_rank_empirical, "Realization" + aquiutils::numbertostring(r));

                    outputs.qx_rank_selected_correlations_y.append(
                        qx_corr_adv_rank_selected_y, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_gaussian_correlations_y.append(
                        qx_corr_adv_rank_gaussian_y, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_empirical_correlations_y.append(
                        qx_corr_adv_rank_empirical_y, "Realization" + aquiutils::numbertostring(r));

                    outputs.qx_rank_selected_correlations_r.append(
                        qx_corr_adv_rank_selected_r, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_gaussian_correlations_r.append(
                        qx_corr_adv_rank_gaussian_r, "Realization" + aquiutils::numbertostring(r));
                    outputs.qx_rank_empirical_correlations_r.append(
                        qx_corr_adv_rank_empirical_r, "Realization" + aquiutils::numbertostring(r));

                    outputs.velocity_rank_selected_correlations_x.append(
                        vel_rank_selected_x, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_gaussian_correlations_x.append(
                        vel_rank_gaussian_x, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_empirical_correlations_x.append(
                        vel_rank_empirical_x, "Realization" + aquiutils::numbertostring(r));

                    outputs.velocity_rank_selected_correlations_y.append(
                        vel_rank_selected_y, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_gaussian_correlations_y.append(
                        vel_rank_gaussian_y, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_empirical_correlations_y.append(
                        vel_rank_empirical_y, "Realization" + aquiutils::numbertostring(r));

                    outputs.velocity_rank_selected_correlations_r.append(
                        vel_rank_selected_r, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_gaussian_correlations_r.append(
                        vel_rank_gaussian_r, "Realization" + aquiutils::numbertostring(r));
                    outputs.velocity_rank_empirical_correlations_r.append(
                        vel_rank_empirical_r, "Realization" + aquiutils::numbertostring(r));
                }

                outputs.velocity_lx_all.push_back(lambda_x_emp);
                outputs.velocity_ly_all.push_back(lambda_y_emp);
                outputs.K_lx_all.push_back(lambda_K_x_emp);
                outputs.K_ly_all.push_back(lambda_K_y_emp);
                outputs.dt_all.push_back(dt_optimal);
                outputs.lc_all.push_back(lc_emp);

                // Phase 2 (representative clustering) selects representatives from
                // this same per-realization array and then upscales them via
                // run_upscaled_per_realization, exactly like Phase 1 -- so it needs
                // this array populated even when upscale_each_realization is off.
                if (opts.upscale_each_realization || opts.use_representative_clustering) {
                    outputs.qx_inverse_cdf_all.push_back(qx_inverse_cdf);
                }

                if (opts.solve_fine_scale_transport) {
                    TimeSeriesSet<double> BTCs_FineScaled_deriv = BTCs_FineScaled.derivative();

                    // Store RAW transport BTC into explicit CDF stack
                    for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_FineScaled.size(); ++i) {
                        BTCs_FineScaled.setSeriesName(i, fmt_x(P.xLocations[i]));
                        outputs.BTCs_transport_cdf[i].append(BTCs_FineScaled[i], pfx + fmt_x(P.xLocations[i]));
                    }

                    // Store derivative transport BTC into explicit PDF stack
                    for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_FineScaled_deriv.size(); ++i) {
                        BTCs_FineScaled_deriv.setSeriesName(i, fmt_x(P.xLocations[i]));
                        outputs.BTCs_transport_pdf[i].append(BTCs_FineScaled_deriv[i], pfx + fmt_x(P.xLocations[i]));
                    }
                }

                if (opts.perform_particle_tracking) {
                    const int nmin = std::min((int)P.xLocations.size(), (int)PT_pdf_local.size());
                    for (int i = 0; i < nmin; ++i)
                        outputs.PT_pdfs[i].append(PT_pdf_local[i], pfx + fmt_x(P.xLocations[i]));

                    const int nmin2 = std::min((int)P.xLocations.size(), (int)PT_cdf_local.size());
                    for (int i = 0; i < nmin2; ++i)
                        outputs.PT_cdfs[i].append(PT_cdf_local[i], pfx + fmt_x(P.xLocations[i]));
                }

                // Store realization parameters for later per-realization upscaling
                if (opts.upscale_each_realization) {
                    // Store in a temporary container to use after fine loop completes
                    // (we need mean parameters first)
                    // For now, just note that we need to do this after fine loop
                }

                if (rank == 0) {
                    outputs.inverse_qx_cdfs.append(qx_inverse_cdf, "qx_inverse_cdf" + aquiutils::numbertostring(r));
                    outputs.qx_pdfs.append(qx_pdf, "qx_pdf" + aquiutils::numbertostring(r));

                    std::ofstream f(stats_csv, std::ios::app);
                    f << r << "," << lc_emp << "," << lambda_x_emp << "," << lambda_y_emp << ","
                      << lambda_K_x_emp << "," << lambda_K_y_emp << "," << dt_optimal << "\n";
                }

                done_this_real = true;

            } catch (const std::exception& e) {

                if (rank == 0) {
                    std::cerr << "Rejected realization " << r
                              << " (attempt " << attempt << "): " << e.what() << "\n";
                    append_reject_log(run_dir, r, attempt, "exception", e.what());
                    remove_dir_recursive(fine_dir);
                }

                MPI_Barrier(PETSC_COMM_WORLD);

                if (attempt >= MAX_RETRY_PER_REAL) {
                    if (rank == 0) {
                        std::cerr << "ERROR: realization " << r << " failed "
                                  << attempt << " times. Aborting.\n";
                    }
                    MPI_Abort(PETSC_COMM_WORLD, 123);
                    return false;
                }

                continue;

            } catch (...) {

                if (rank == 0) {
                    std::cerr << "Rejected realization " << r
                              << " (attempt " << attempt << "): unknown exception\n";
                    append_reject_log(run_dir, r, attempt, "unknown", "unknown exception");
                    remove_dir_recursive(fine_dir);
                }

                MPI_Barrier(PETSC_COMM_WORLD);

                if (attempt >= MAX_RETRY_PER_REAL) {
                    MPI_Abort(PETSC_COMM_WORLD, 124);
                    return false;
                }

                continue;
            }

            MPI_Barrier(PETSC_COMM_WORLD);
        }

        // only count after success
        success++;
    }

    // Post-processing
    if (rank == 0) {
        outputs.inverse_qx_cdfs.write(joinPath(run_dir, "qx_inverse_cdfs.txt"));
        outputs.qx_pdfs.write(joinPath(run_dir, "qx_pdfs.txt"));

        // mean_ts switch (from main via opts.mean_ts_mode)
        mean_ts_by_opts(outputs.qx_pdfs, opts).writefile(joinPath(run_dir, "qx_mean_pdf.txt"));

        writeMeanCorrelations(run_dir, P, outputs, opts);
        computeFinalMeans(outputs);

        // Write run manifest
        write_run_manifest(run_dir, P, opts, outputs, success);

        if (opts.analyze_qx_ranks && outputs.qx_rank_selected_correlations.size() > 0) {
            const TimeSeries<double> mean_rank_selected = mean_ts_by_opts(outputs.qx_rank_selected_correlations, opts);
            const TimeSeries<double> mean_rank_gaussian = mean_ts_by_opts(outputs.qx_rank_gaussian_correlations, opts);
            const TimeSeries<double> mean_rank_empirical = mean_ts_by_opts(outputs.qx_rank_empirical_correlations, opts);

            mean_rank_selected.writefile(joinPath(run_dir, "qx_rank_selected_dependence_mean.txt"));
            mean_rank_gaussian.writefile(joinPath(run_dir, "qx_rank_gaussian_copula_correlation_mean.txt"));
            mean_rank_empirical.writefile(joinPath(run_dir, "qx_rank_empirical_correlation_mean.txt"));

            mean_rank_selected.writefile(joinPath(run_dir, "qx_rank_selected_dependence_x_mean.txt"));
            mean_rank_gaussian.writefile(joinPath(run_dir, "qx_rank_gaussian_copula_correlation_x_mean.txt"));
            mean_rank_empirical.writefile(joinPath(run_dir, "qx_rank_empirical_correlation_x_mean.txt"));

            if (outputs.qx_rank_selected_correlations_y.size() > 0) {
                mean_ts_by_opts(outputs.qx_rank_selected_correlations_y, opts)
                    .writefile(joinPath(run_dir, "qx_rank_selected_dependence_y_mean.txt"));
                mean_ts_by_opts(outputs.qx_rank_gaussian_correlations_y, opts)
                    .writefile(joinPath(run_dir, "qx_rank_gaussian_copula_correlation_y_mean.txt"));
                mean_ts_by_opts(outputs.qx_rank_empirical_correlations_y, opts)
                    .writefile(joinPath(run_dir, "qx_rank_empirical_correlation_y_mean.txt"));
            }

            if (outputs.qx_rank_selected_correlations_r.size() > 0) {
                mean_ts_by_opts(outputs.qx_rank_selected_correlations_r, opts)
                    .writefile(joinPath(run_dir, "qx_rank_selected_dependence_r_mean.txt"));
                mean_ts_by_opts(outputs.qx_rank_gaussian_correlations_r, opts)
                    .writefile(joinPath(run_dir, "qx_rank_gaussian_copula_correlation_r_mean.txt"));
                mean_ts_by_opts(outputs.qx_rank_empirical_correlations_r, opts)
                    .writefile(joinPath(run_dir, "qx_rank_empirical_correlation_r_mean.txt"));
            }

            const double lc_mean_from_ensemble =
                (mean_rank_selected.size() >= 2)
                    ? mean_rank_selected.fitExponentialDecay()
                    : outputs.lc_mean;

            if (std::isfinite(lc_mean_from_ensemble)) {
                outputs.lc_mean = lc_mean_from_ensemble;
            }

            const bool have_vel_rank_x = outputs.velocity_rank_selected_correlations_x.size() > 0;
            const bool have_vel_rank_y = outputs.velocity_rank_selected_correlations_y.size() > 0;
            const bool have_vel_rank_r = outputs.velocity_rank_selected_correlations_r.size() > 0;

            const double lx_mean_from_ensemble = have_vel_rank_x
                ? fit_corr_length_from_series(mean_ts_by_opts(outputs.velocity_rank_selected_correlations_x, opts), P)
                : outputs.velocity_lx_mean;
            const double ly_mean_from_ensemble = have_vel_rank_y
                ? fit_corr_length_from_series(mean_ts_by_opts(outputs.velocity_rank_selected_correlations_y, opts), P)
                : outputs.velocity_ly_mean;
            const double lr_mean_from_ensemble = have_vel_rank_r
                ? fit_corr_length_from_series(mean_ts_by_opts(outputs.velocity_rank_selected_correlations_r, opts), P)
                : std::numeric_limits<double>::quiet_NaN();

            if (std::isfinite(lx_mean_from_ensemble)) outputs.velocity_lx_mean = lx_mean_from_ensemble;
            if (std::isfinite(ly_mean_from_ensemble)) outputs.velocity_ly_mean = ly_mean_from_ensemble;

            std::ofstream lf(joinPath(run_dir, "copula_ensemble_summary.txt"));
            lf << std::setprecision(15);
            lf << "rank_dependence_model=";
            if (opts.qx_dependence_model == RunOptions::CopulaDependenceModel::Empirical) lf << "empirical\n";
            else lf << "gaussian_rank\n";
            lf << "ensemble_mean_copula_mode=mean_of_normalized_realization_copulas\n";
            lf << "lc_mean_from_mean_selected_rank_curve=" << outputs.lc_mean << "\n";
            lf << "lc_mean_from_mean_of_realization_lc=" << mean_of(outputs.lc_all) << "\n";
            lf << "velocity_lx_mean_from_mean_selected_rank_curve=" << outputs.velocity_lx_mean << "\n";
            lf << "velocity_lx_mean_from_mean_of_realization_lx=" << mean_of(outputs.velocity_lx_all) << "\n";
            lf << "velocity_ly_mean_from_mean_selected_rank_curve=" << outputs.velocity_ly_mean << "\n";
            lf << "velocity_ly_mean_from_mean_of_realization_ly=" << mean_of(outputs.velocity_ly_all) << "\n";
            lf << "velocity_lr_mean_from_mean_selected_rank_curve=" << lr_mean_from_ensemble << "\n";
        }

        if (opts.empirical_copula_bins > 0) {
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula", qx_mean_empirical_copula, "empirical_copula");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_advection_x", qx_mean_empirical_copula, "empirical_copula_advection_x");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_advection_y", qx_mean_empirical_copula_y, "empirical_copula_advection_y");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_advection_r", qx_mean_empirical_copula_r, "empirical_copula_advection_r");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_velocity_x", vel_x_mean_empirical_copula, "empirical_copula_velocity_x");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_velocity_y", vel_y_mean_empirical_copula, "empirical_copula_velocity_y");
            write_mean_empirical_copula_outputs(run_dir, "mean_empirical_copula_velocity_r", vel_r_mean_empirical_copula, "empirical_copula_velocity_r");
        }

        // mean PT arrival time over realizations
        if (opts.perform_particle_tracking) {
            std::vector<double> sum_mu(P.xLocations.size(), 0.0);
            std::vector<int>    cnt_mu(P.xLocations.size(), 0);

            for (int r = 1; r <= nReal; ++r) {
                const std::string rlab = makeRealLabel(r);
                const std::string pfx  = rlab + "_";
                const std::string fine_dir = joinPath(run_dir, makeFineFolder(r));

                const std::string mean_csv = joinPath(fine_dir, pfx + "PT_mean_arrival_time.csv");
                if (!fileExists(mean_csv)) continue;

                std::vector<double> x, mu;
                if (!read_pt_mean_csv(mean_csv, x, mu)) continue;

                const int nmin = std::min((int)P.xLocations.size(), (int)mu.size());
                for (int i = 0; i < nmin; ++i) {
                    if (std::isfinite(mu[i])) {
                        sum_mu[i] += mu[i];
                        cnt_mu[i] += 1;
                    }
                }
            }

            const std::string out_mean_csv = joinPath(run_dir, "PT_mean_arrival_time_mean.csv");
            std::ofstream outm(out_mean_csv);
            outm << "x,mean_arrival_time\n";
            outm << std::setprecision(15);

            for (int i = 0; i < (int)P.xLocations.size(); ++i) {
                const double m = (cnt_mu[i] > 0) ? (sum_mu[i] / (double)cnt_mu[i])
                                                 : std::numeric_limits<double>::quiet_NaN();
                outm << P.xLocations[i] << "," << m << "\n";
            }
        }
    }

    return true;
}

// ============================================================================
// Mean-building helpers
// ============================================================================

static bool loadHardcodedInverseCDF(
    const RunOptions& opts,
    const HardcodedMean& H,
    const std::string& run_cdf_copy_path,
    TimeSeries<double>& invcdf_mean)
{
    bool loaded = false;

    loaded = try_load_hardcoded_invcdf(invcdf_mean, opts.hardcoded_qx_cdf_path);

    if (!loaded && !opts.hardcoded_qx_cdf_path.empty()) {
        const std::string src_dir = dirname_of(opts.hardcoded_qx_cdf_path);
        if (!src_dir.empty()) {
            const std::string meanf = joinPath(src_dir, "mean_qx_inverse_cdf.txt");
            const std::string multi = joinPath(src_dir, "qx_inverse_cdfs.txt");

            if (!fileExists(meanf) && fileExists(multi)) {
                if (build_mean_qx_inverse_cdf_from_multi(multi, meanf)) {
                    loaded = try_load_hardcoded_invcdf(invcdf_mean, meanf);
                }
            }
            if (!loaded && fileExists(meanf)) {
                loaded = try_load_hardcoded_invcdf(invcdf_mean, meanf);
            }
        }
    }

    if (!loaded) {
        build_flat_invcdf(invcdf_mean, H.qx_const);
    }

    invcdf_mean.writefile(run_cdf_copy_path);
    return loaded;
}

static void writeHardcodedMeanParams(
    const std::string& run_dir,
    const FineScaleOutputs& outputs,
    const RunOptions& opts,
    const std::string& run_cdf_copy_path,
    bool cdf_loaded,
    double qx_const)
{
    std::ofstream f(joinPath(run_dir, "mean_params_used.txt"));
    f << "lc_mean=" << outputs.lc_mean << "\n";
    f << "lambda_x_mean=" << outputs.velocity_lx_mean << "\n";
    f << "lambda_y_mean=" << outputs.velocity_ly_mean << "\n";
    f << "lambda_K_x_mean=" << outputs.lambda_K_x_mean << "\n";
    f << "lambda_K_y_mean=" << outputs.lambda_K_y_mean << "\n";
    f << "dt_mean=" << outputs.dt_mean << "\n";
    f << "nu_x_mean=" << outputs.nu_x_mean << "\n";
    f << "nu_y_mean=" << outputs.nu_y_mean << "\n";
    f << "mean_qx_inverse_cdf_written_to=" << run_cdf_copy_path << "\n";
    f << "qx_cdf_preferred_path=" << opts.hardcoded_qx_cdf_path << "\n";
    if (!cdf_loaded) f << "qx_const=" << qx_const << "\n";
}

static void writeComputedMeanParams(
    const std::string& run_dir,
    const SimParams& P,
    const FineScaleOutputs& outputs)
{
    std::ofstream f(joinPath(run_dir, "mean_params.txt"));
    f << "nReal=" << (int)outputs.lc_all.size() << "\n";
    f << "lc_mean=" << outputs.lc_mean << "\n";
    f << "lambda_x_mean=" << outputs.velocity_lx_mean << "\n";
    f << "lambda_y_mean=" << outputs.velocity_ly_mean << "\n";
    f << "lambda_K_x_mean=" << outputs.lambda_K_x_mean << "\n";
    f << "lambda_K_y_mean=" << outputs.lambda_K_y_mean << "\n";
    f << "dt_mean=" << outputs.dt_mean << "\n";
    f << "matern_nu_x_mean=" << outputs.nu_x_mean << "\n";
    f << "matern_nu_y_mean=" << outputs.nu_y_mean << "\n";
    f << "du=" << du_from_nu(P.nu) << "\n";
}

static bool loadMeanParamsForUpscaleOnly_FromInputSource(
    const std::string& input_dir,
    FineScaleOutputs& outputs,
    TimeSeries<double>& invcdf_mean)
{
    const std::string mean_params_path = joinPath(input_dir, "mean_params.txt");
    const std::string mean_cdf_path    = joinPath(input_dir, "mean_qx_inverse_cdf.txt");

    bool ok_params = fileExists(mean_params_path) &&
                     read_mean_params_txt(mean_params_path,
                                          outputs.lc_mean,
                                          outputs.velocity_lx_mean,
                                          outputs.velocity_ly_mean,
                                          outputs.dt_mean,
                                          outputs.nu_x_mean,
                                          outputs.nu_y_mean);

    TimeSeries<double> mean_qx_cdf;
    bool ok_cdf = fileExists(mean_cdf_path) &&
                  read_inverse_cdf_any_format(mean_cdf_path, mean_qx_cdf);

    if (!ok_params || !ok_cdf) {
        std::cerr << "ERROR: --upscale-only requires existing mean_params.txt and mean_qx_inverse_cdf.txt in INPUT folder:\n"
                  << "  " << input_dir << "\n"
                  << "If you don't have them, run with --hardcoded-mean.\n";
        return false;
    }

    invcdf_mean = mean_qx_cdf;
    return true;
}

// Reuse a previously-run fine-scale ensemble for Phase 1 / Phase 2 upscaling
// in --upscale-only mode, instead of re-solving the (expensive) fine loop.
//
// Every value this needs is already written unconditionally at the end of a
// normal ("run fine") pass -- no new cache format was needed:
//   - fine_params_all.csv  : realization,lc,lambda_x,lambda_y,lambda_K_x,lambda_K_y,dt_opt
//                            (one row per realization, in realization order)
//   - qx_inverse_cdfs.txt  : one (t,v) column-pair per realization, same order,
//                            written via TimeSeriesSet::write/read
// This loader reads both back into fine_outputs.lc_all / velocity_lx_all /
// velocity_ly_all / dt_all / qx_inverse_cdf_all, so run_all_realizations_upscaled
// (Phase 1) and run_representative_upscaling (Phase 2) see exactly the same
// per-realization arrays they would after a real fine loop.
static bool loadPerRealizationCacheForUpscaleOnly_FromInputSource(
    const std::string& input_dir,
    FineScaleOutputs& outputs)
{
    const std::string params_path = joinPath(input_dir, "fine_params_all.csv");
    const std::string cdf_path    = joinPath(input_dir, "qx_inverse_cdfs.txt");

    std::ifstream pf(params_path);
    if (!pf.is_open()) {
        std::cerr << "ERROR: --upscale-only with --upscale-each-realization/--representative-clustering "
                  << "requires fine_params_all.csv in INPUT folder:\n  " << input_dir << "\n";
        return false;
    }

    std::vector<double> lc, lx, ly, dt;
    std::string line;
    std::getline(pf, line); // header
    while (std::getline(pf, line)) {
        if (line.empty()) continue;
        std::vector<std::string> tok = aquiutils::split(line, ',');
        if (tok.size() < 7) continue;
        lc.push_back(std::stod(tok[1]));
        lx.push_back(std::stod(tok[2]));
        ly.push_back(std::stod(tok[3]));
        dt.push_back(std::stod(tok[6]));
    }
    if (lc.empty()) {
        std::cerr << "ERROR: fine_params_all.csv in INPUT folder has no realization rows:\n  "
                  << input_dir << "\n";
        return false;
    }

    TimeSeriesSet<double> cdf_set;
    if (!fileExists(cdf_path) || !cdf_set.read(cdf_path, true)) {
        std::cerr << "ERROR: --upscale-only with --upscale-each-realization/--representative-clustering "
                  << "requires qx_inverse_cdfs.txt in INPUT folder:\n  " << input_dir << "\n";
        return false;
    }
    if (cdf_set.size() != lc.size()) {
        std::cerr << "ERROR: fine_params_all.csv (" << lc.size() << " realizations) and "
                  << "qx_inverse_cdfs.txt (" << cdf_set.size() << " realizations) disagree "
                  << "in INPUT folder:\n  " << input_dir << "\n";
        return false;
    }

    outputs.lc_all = lc;
    outputs.velocity_lx_all = lx;
    outputs.velocity_ly_all = ly;
    outputs.dt_all = dt;
    outputs.qx_inverse_cdf_all.assign(cdf_set.begin(), cdf_set.end());
    return true;
}

static bool build_mean_for_upscaled(
    const SimParams& P,
    const RunOptions& opts,
    const HardcodedMean& H,
    const std::string& run_dir,
    const std::string& resume_run_dir,
    FineScaleOutputs& fine_outputs,
    TimeSeries<double>& invcdf_mean,
    int rank)
{
    if (rank != 0) return true; // rank0 builds; broadcast later

    const std::string run_cdf_copy_path = joinPath(run_dir, "mean_qx_inverse_cdf.txt");

    // Ensure these are always defined (even in hardcoded mode)
    fine_outputs.lambda_K_x_mean = std::numeric_limits<double>::quiet_NaN();
    fine_outputs.lambda_K_y_mean = std::numeric_limits<double>::quiet_NaN();

    // Case 1: hardcoded mean
    if (opts.hardcoded_mean) {
        fine_outputs.lc_mean          = H.lc_mean;
        fine_outputs.velocity_lx_mean = H.lx_mean;
        fine_outputs.velocity_ly_mean = H.ly_mean;
        fine_outputs.dt_mean          = H.dt_mean;
        fine_outputs.nu_x_mean        = H.nu_x;
        fine_outputs.nu_y_mean        = H.nu_y;

        bool loaded = loadHardcodedInverseCDF(opts, H, run_cdf_copy_path, invcdf_mean);
        writeHardcodedMeanParams(run_dir, fine_outputs, opts, run_cdf_copy_path, loaded, H.qx_const);
        return true;
    }

    // Case 2: computed from fine loop
    if (!opts.upscale_only) {
        // mean_ts switch (from main via opts.mean_ts_mode)
        invcdf_mean = mean_ts_by_opts(fine_outputs.inverse_qx_cdfs, opts);
        invcdf_mean.writefile(run_cdf_copy_path);
        writeComputedMeanParams(run_dir, P, fine_outputs);
        return true;
    }

    // Case 3: strict upscale-only load from INPUT SOURCE (resume_run_dir)
    if (resume_run_dir.empty()) {
        std::cerr << "ERROR: strict --upscale-only requires resume_run_dir as INPUT source.\n";
        return false;
    }

    if (!loadMeanParamsForUpscaleOnly_FromInputSource(resume_run_dir, fine_outputs, invcdf_mean)) {
        MPI_Abort(PETSC_COMM_WORLD, 99);
        return false;
    }

    // copy mean CDF into OUTPUT run folder
    invcdf_mean.writefile(run_cdf_copy_path);

    // provenance
    {
        std::ofstream f(joinPath(run_dir, "input_source.txt"));
        f << "input_source_run_dir=" << resume_run_dir << "\n";
    }

    return true;
}

static void computeMeanBTCs(
    const std::vector<double>& xLocations,
    const std::vector<TimeSeriesSet<double>>& stacks,
    TimeSeriesSet<double>& mean_out,
    const RunOptions& opts)
{
    // Build one mean curve per x-location using the configured mean_ts mode
    // (first/longest/union grid choice is handled in mean_ts_by_opts()).
    mean_out.clear();
    for (int i = 0; i < (int)xLocations.size(); ++i) {
        const auto m = mean_ts_by_opts(stacks[i], opts);
        mean_out.append(m, fmt_x(xLocations[i]));
    }
}

// -----------------------------------------------------------------------------
// IMPORTANT FIX:
// TimeSeries<double> is NOT guaranteed to be a contiguous double buffer.
// So we broadcast as (times[], values[]) and reconstruct.
// -----------------------------------------------------------------------------
static void broadcastTimeSeries(TimeSeries<double>& ts, int rank)
{
    int n = 0;
    if (rank == 0) n = (int)ts.size();
    MPI_Bcast(&n, 1, MPI_INT, 0, PETSC_COMM_WORLD);

    std::vector<double> tbuf, vbuf;
    if (rank == 0) {
        tbuf.resize(n);
        vbuf.resize(n);
        for (int i = 0; i < n; ++i) {
            tbuf[i] = ts.getTime(i);
            vbuf[i] = ts.getValue(i);
        }
    } else {
        tbuf.resize(n);
        vbuf.resize(n);
    }

    if (n > 0) {
        MPI_Bcast(tbuf.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
        MPI_Bcast(vbuf.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    }

    if (rank != 0) {
        ts.clear();
        for (int i = 0; i < n; ++i) ts.append(tbuf[i], vbuf[i]);
    }
}

static void broadcastMeanParameters(
    FineScaleOutputs& outputs,
    TimeSeries<double>& invcdf_mean,
    int rank)
{
    MPI_Bcast(&outputs.lc_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.velocity_lx_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.velocity_ly_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.dt_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.nu_x_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.nu_y_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.lambda_K_x_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    MPI_Bcast(&outputs.lambda_K_y_mean, 1, MPI_DOUBLE, 0, PETSC_COMM_WORLD);

    broadcastTimeSeries(invcdf_mean, rank);
}

// Broadcast the per-realization arrays loaded by
// loadPerRealizationCacheForUpscaleOnly_FromInputSource() from rank 0 to
// every other rank. Without this, run_all_realizations_upscaled /
// run_representative_upscaling see fine_outputs.qx_inverse_cdf_all (and
// lc_all/velocity_lx_all/velocity_ly_all/dt_all) as empty on every rank
// but 0 whenever -np > 1, which is caught by their existing "array is
// empty" checks -- but those checks return false independently per rank,
// which would desynchronize the collective PETSc/MPI calls inside
// run_upscaled_per_realization (each rank reaching a different point in
// the program). Broadcasting here keeps every rank's control flow
// identical, the same way broadcastMeanParameters already does for the
// mean-only values.
static void broadcastPerRealizationCache(FineScaleOutputs& outputs, int rank)
{
    int n = 0;
    if (rank == 0) n = (int)outputs.qx_inverse_cdf_all.size();
    MPI_Bcast(&n, 1, MPI_INT, 0, PETSC_COMM_WORLD);

    if (rank != 0) {
        outputs.lc_all.resize(n);
        outputs.velocity_lx_all.resize(n);
        outputs.velocity_ly_all.resize(n);
        outputs.dt_all.resize(n);
        outputs.qx_inverse_cdf_all.resize(n);
    }

    if (n > 0) {
        MPI_Bcast(outputs.lc_all.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
        MPI_Bcast(outputs.velocity_lx_all.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
        MPI_Bcast(outputs.velocity_ly_all.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
        MPI_Bcast(outputs.dt_all.data(), n, MPI_DOUBLE, 0, PETSC_COMM_WORLD);
    }

    for (int i = 0; i < n; ++i) {
        broadcastTimeSeries(outputs.qx_inverse_cdf_all[i], rank);
    }
}

// ============================================================================
// Upscaled run (transport + PT separate)
//
// Transport convention used here:
//
//   Raw upscaled BTC   -> explicit transport CDF stack
//   Derivative of BTC  -> explicit transport PDF stack
//
// Later in main.cpp:
//   - legacy transport files use the PDF stack
//   - explicit _pdf/_cdf files use the corresponding explicit stacks
// ============================================================================

// Upscale a single realization with its own parameters
static bool run_upscaled_per_realization(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    int realization,
    double lc_r,
    double lx_r,
    double ly_r,
    double nu_x_r,
    double nu_y_r,
    double dt_r,
    const TimeSeries<double>& invcdf_r,
    double lc_mean,
    const TimeSeries<double>& invcdf_mean,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_pdf,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_cdf,
    int rank)
{
    const int nx = P.nx, nu = P.nu;
    const double Lx = P.Lx;

    // Choose velocity CDF and lc based on control mode
    const TimeSeries<double>& invcdf_use = (opts.control_mode == RunOptions::ControlMode::MeanVelocityIndividualLc)
                                            ? invcdf_mean
                                            : invcdf_r;
    double lc_use = (opts.control_mode == RunOptions::ControlMode::IndividualVelocityMeanLc)
                    ? lc_mean
                    : lc_r;

    std::string up_real_dir = joinPath(run_dir, "upscaled_r" + aquiutils::numbertostring(realization));
    if (rank == 0) createDirectory(up_real_dir);
    MPI_Barrier(PETSC_COMM_WORLD);
    if (!up_real_dir.empty() && up_real_dir.back() != '/' && up_real_dir.back() != '\\')
        up_real_dir += "/";

    // The upscaled model is solved in physical x and velocity-rank u. Its
    // second grid dimension therefore has nu bins over the unit interval.
    Grid2D g_u(nx, nu, Lx, 1.0);

    const std::vector<double> u_nodes = make_u_nodes(nu, P.nu_boundary_refine);
    if (P.nu_boundary_refine > 0.0) g_u.setNonuniformYNodes(u_nodes);

    switch (opts.upscaled_mixing_model) {
    case RunOptions::UpscaledMixingModel::Exponential:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential;
        break;
    case RunOptions::UpscaledMixingModel::ExponentialVDep:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential_vdep;
        break;
    case RunOptions::UpscaledMixingModel::Gaussian:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::gaussian;
        break;
    case RunOptions::UpscaledMixingModel::Matern:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::matern;
        break;
    case RunOptions::UpscaledMixingModel::OneOverSum:
    default:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::oneoversum;
        break;
    }

    g_u.setDiffusionFactor(P.diffusion_factor);

    int qx_size = nu * (nx + 1);
    int qy_size = (nu + 1) * nx;
    auto& qx_u = g_u.flux("qx");
    auto& qy_u = g_u.flux("qy");
    qx_u.resize(qx_size, 0.0);
    qy_u.resize(qy_size, 0.0);

    for (int j = 0; j < nu; ++j) {
        double u = u_nodes[j];
        double v_at_u = invcdf_use.interpol(u);
        for (int i = 0; i < nx + 1; ++i) {
            int id = j * (nx + 1) + i;
            if (id >= qx_size) return false;
            qx_u[id] = v_at_u;
        }
    }

    g_u.setMixingParams(lc_use, lx_r, ly_r, nu_x_r, nu_y_r);
    g_u.SetVal("diffusion", P.Diffusion_coefficient);
    g_u.SetVal("porosity", 1.0);
    g_u.SetVal("c_left", 1.0);
    g_u.computeMixingDiffusionCoefficient();
    g_u.assignConstant("C", Grid2D::ArrayKind::Cell, 0.0);
    g_u.setBTCLocations(P.xLocations);

    if (opts.solve_upscale_transport) {
        TimeSeriesSet<double> BTCs_up;
        g_u.SolveTransport(P.t_end_pdf, dt_r, "transport_", 500, up_real_dir, "C", &BTCs_up);

        TimeSeriesSet<double> BTCs_up_deriv = BTCs_up.derivative();

        std::string mode_tag;
        if (opts.control_mode == RunOptions::ControlMode::MeanVelocityIndividualLc)
            mode_tag = "meanvel_";
        else if (opts.control_mode == RunOptions::ControlMode::IndividualVelocityMeanLc)
            mode_tag = "meanLC_";
        else
            mode_tag = "";

        std::string pfx = mode_tag + "r" + aquiutils::numbertostring(realization) + "_";

        // Store raw BTC in CDF stack, derivative in PDF stack
        for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_up.size(); ++i) {
            BTCs_up.setSeriesName(i, fmt_x(P.xLocations[i]));
            BTCs_upscaled_cdf[i].append(BTCs_up[i], pfx + fmt_x(P.xLocations[i]));
        }

        for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_up_deriv.size(); ++i) {
            BTCs_up_deriv.setSeriesName(i, fmt_x(P.xLocations[i]));
            BTCs_upscaled_pdf[i].append(BTCs_up_deriv[i], pfx + fmt_x(P.xLocations[i]));
        }
    }

    return true;
}

static bool run_upscaled(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    double lc_mean,
    double lx_mean,
    double ly_mean,
    double nu_x_mean,
    double nu_y_mean,
    double dt_mean,
    const TimeSeries<double>& invcdf_mean,
    std::string& up_dir_out,
    std::string& up_btc_path_out,
    std::string& up_btc_deriv_path_out,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_BTCs_transport_pdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_BTCs_transport_cdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_PT_pdf,
    std::vector<TimeSeriesSet<double>>& Fine_Scale_PT_cdf,
    int rank)
{
    const int nx = P.nx, nu = P.nu;
    const double Lx = P.Lx;

    std::string up_dir = joinPath(run_dir, "upscaled_mean");
    if (rank == 0) createDirectory(up_dir);
    MPI_Barrier(PETSC_COMM_WORLD);
    if (!up_dir.empty() && up_dir.back() != '/' && up_dir.back() != '\\') up_dir += "/";

    const std::string up_pfx = "upscaled_";

    // The upscaled model's second dimension is velocity-rank u, not physical y.
    Grid2D g_u(nx, nu, Lx, 1.0);

    const std::vector<double> u_nodes = make_u_nodes(nu, P.nu_boundary_refine);
    if (P.nu_boundary_refine > 0.0) g_u.setNonuniformYNodes(u_nodes);

    switch (opts.upscaled_mixing_model) {
    case RunOptions::UpscaledMixingModel::Exponential:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential;
        break;
    case RunOptions::UpscaledMixingModel::ExponentialVDep:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential_vdep;
        break;
    case RunOptions::UpscaledMixingModel::Gaussian:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::gaussian;
        break;
    case RunOptions::UpscaledMixingModel::Matern:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::matern;
        break;
    case RunOptions::UpscaledMixingModel::OneOverSum:
    default:
        g_u.VelocityCorrelationModel = Grid2D::velocity_correlation_model::oneoversum;
        break;
    }

    g_u.setDiffusionFactor(P.diffusion_factor);

    int qx_size = nu * (nx + 1);
    int qy_size = (nu + 1) * nx;

    auto& qx_u = g_u.flux("qx");
    auto& qy_u = g_u.flux("qy");

    qx_u.resize(qx_size, 0.0);
    qy_u.resize(qy_size, 0.0);

    for (int j = 0; j < nu; ++j) {
        double u = u_nodes[j];
        double v_at_u = invcdf_mean.interpol(u);

        for (int i = 0; i < nx + 1; ++i) {
            int id = j * (nx + 1) + i;
            if (id >= qx_size) return false;
            qx_u[id] = v_at_u;
        }
    }

    //g_u.writeNamedVTI(// "qx", Grid2D::ArrayKind::Fx, joinPath(up_dir, up_pfx + "qx_u_initial.vti"));
    //g_u.writeNamedVTI(// "qy", Grid2D::ArrayKind::Fy, joinPath(up_dir, up_pfx + "qy_u_initial.vti"));

    g_u.setMixingParams(lc_mean, lx_mean, ly_mean, nu_x_mean, nu_y_mean);

    g_u.SetVal("diffusion", P.Diffusion_coefficient);
    g_u.SetVal("porosity", 1.0);
    g_u.SetVal("c_left", 1.0);

    g_u.computeMixingDiffusionCoefficient();
    //g_u.writeNamedVTI(// "D_y", Grid2D::ArrayKind::Fy, joinPath(up_dir, up_pfx + "D_y.vti"));

    // FIX: SolveTransport below uses "Cu" -> make sure it exists/initialized
    g_u.assignConstant("C", Grid2D::ArrayKind::Cell, 0.0);

    g_u.setBTCLocations(P.xLocations);

    TimeSeriesSet<double> BTCs_Upscaled;
    const std::string up_btc_path       = joinPath(up_dir, up_pfx + "BTC_Upscaled.csv");
    const std::string up_btc_deriv_path = joinPath(up_dir, up_pfx + "BTC_Upscaled_derivative.csv");

    if (opts.solve_upscale_transport) {
        g_u.SolveTransport(P.t_end_pdf, dt_mean, "transport_", 500, up_dir, "C", &BTCs_Upscaled);

        TimeSeriesSet<double> BTCs_Upscaled_deriv = BTCs_Upscaled.derivative();

        // Append RAW upscaled transport BTC to explicit CDF stack
        for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_Upscaled.size(); ++i) {
            BTCs_Upscaled.setSeriesName(i, fmt_x(P.xLocations[i]));
            Fine_Scale_BTCs_transport_cdf[i].append(BTCs_Upscaled[i], "Upscaled" + fmt_x(P.xLocations[i]));
        }

        // Append derivative upscaled transport BTC to explicit PDF stack
        for (int i = 0; i < (int)P.xLocations.size() && i < (int)BTCs_Upscaled_deriv.size(); ++i) {
            BTCs_Upscaled_deriv.setSeriesName(i, fmt_x(P.xLocations[i]));
            Fine_Scale_BTCs_transport_pdf[i].append(BTCs_Upscaled_deriv[i], "Upscaled" + fmt_x(P.xLocations[i]));
        }

        // Per-upscaled-run transport files:
        //   BTC_Upscaled.csv            -> raw/CDF-style transport BTC
        //   BTC_Upscaled_derivative.csv -> PDF-style transport BTC
        BTCs_Upscaled.write(up_btc_path);
        BTCs_Upscaled.derivative().write(up_btc_deriv_path);
    }

    // PT (SEPARATE)
    if (opts.perform_upscaled_PT) {
        const int n_particles = 100000;
        const double dx_step = 0.01;

        PathwaySet pathways;
        pathways.Initialize(n_particles, PathwaySet::Weighting::FluxWeighted, &g_u);
        pathways.trackAllPathwaysWithDiffusion(&g_u, dx_step, g_u.getDiffusion());

        const std::vector<double>& btc_locations = g_u.getBTCLocations();
        if (!btc_locations.empty()) {
            TimeSeriesSet<double> btc_pdf = pathways.getBreakthroughCurve(
                btc_locations, true, PathwaySet::BTCType::PDF, 200);
            btc_pdf.write(joinPath(up_dir, up_pfx + "PT_btc_pdf.csv"));

            TimeSeriesSet<double> btc_cdf = pathways.getBreakthroughCurve(
                btc_locations, true, PathwaySet::BTCType::CDF);
            btc_cdf.write(joinPath(up_dir, up_pfx + "PT_btc_cdf.csv"));

            const int nmin = std::min((int)P.xLocations.size(), (int)btc_pdf.size());
            for (int i = 0; i < nmin; ++i)
                Fine_Scale_PT_pdf[i].append(btc_pdf[i], "Upscaled_PT" + fmt_x(P.xLocations[i]));

            const int nmin2 = std::min((int)P.xLocations.size(), (int)btc_cdf.size());
            for (int i = 0; i < nmin2; ++i)
                Fine_Scale_PT_cdf[i].append(btc_cdf[i], "Upscaled_PT" + fmt_x(P.xLocations[i]));
        }
    }

    up_dir_out = up_dir;
    up_btc_path_out = up_btc_path;
    up_btc_deriv_path_out = up_btc_deriv_path;
    return true;
}

// ============================================================================
// Run per-realization upscaling after fine loop
// ============================================================================

static bool run_all_realizations_upscaled(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    const FineScaleOutputs& fine_outputs,
    const TimeSeries<double>& invcdf_mean,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_pdf,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_cdf,
    int rank)
{
    if (!opts.upscale_each_realization) return true;
    if (fine_outputs.qx_inverse_cdf_all.empty()) {
        if (rank == 0) {
            std::cerr << "ERROR: upscale_each_realization=true but "
                      << "qx_inverse_cdf_all is empty -- no fine-scale realization "
                      << "succeeded, so there is nothing to upscale per-realization.\n";
        }
        return false;
    }

    const size_t n = fine_outputs.qx_inverse_cdf_all.size();
    if (fine_outputs.lc_all.size() != n ||
        fine_outputs.velocity_lx_all.size() != n ||
        fine_outputs.velocity_ly_all.size() != n ||
        fine_outputs.dt_all.size() != n) {
        if (rank == 0) {
            std::cerr << "ERROR: incomplete per-realization parameter arrays; "
                      << "cannot run matched upscaled realizations.\n";
        }
        return false;
    }

    if (rank == 0) {
        std::cout << "Running per-realization upscaling for "
                  << fine_outputs.qx_inverse_cdf_all.size() << " realizations\n";
    }

    bool all_ok = true;
    for (size_t r = 0; r < n; ++r) {
        int realization = r + 1;

        if (!run_upscaled_per_realization(
            P, opts, run_dir, realization,
            fine_outputs.lc_all[r],
            fine_outputs.velocity_lx_all[r],
            fine_outputs.velocity_ly_all[r],
            fine_outputs.nu_x_mean,
            fine_outputs.nu_y_mean,
            fine_outputs.dt_all[r],
            fine_outputs.qx_inverse_cdf_all[r],
            fine_outputs.lc_mean,
            invcdf_mean,
            BTCs_upscaled_pdf,
            BTCs_upscaled_cdf,
            rank)) {
            all_ok = false;
            if (rank == 0) {
                std::cerr << "WARNING: per-realization upscaling failed for r=" << realization << "\n";
            }
        }
    }

    return all_ok;
}

// ============================================================================
// Phase 2: Representative clustering upscaling
//
// Behavior when Phase 1 (upscale_each_realization) and Phase 2
// (use_representative_clustering) are BOTH requested: they run
// independently and do not share work. Phase 1 upscales every realization
// and contributes the full-ensemble mean-of-upscaled curve plus one
// diagnostic column per realization. Phase 2 clusters the same
// qx_inverse_cdf_all into K representatives, upscales only those, and
// contributes (a) one diagnostic column per representative and (b) a
// separately-named weighted-aggregate curve (see below). Running both does
// re-upscale the realizations that happen to be chosen as representatives
// a second time; that redundant compute was judged simpler and safer than
// trying to splice Phase 1's per-realization results into Phase 2's
// cluster weighting, and is only paid when a caller explicitly asks for
// both at once.
//
// Weighted aggregation (Task 3): the aggregate at each BTC location is
// computed explicitly as sum(cluster_weight_k * representative_curve_k(t))
// on a common time grid, NOT by averaging already-weighted series and NOT
// by reusing the unweighted per-representative diagnostic curves as the
// answer. It is written to its own x=..._representative_weighted_{pdf,cdf}
// files, kept out of the fine-scale ensemble mean (appended to the
// comparison stacks only after computeMeanBTCs has already run, same as
// the existing per-representative diagnostics), and given an unambiguous
// series name ("representative_weighted_x=...").
// ============================================================================

namespace {

// Interpolate `curve` at time t, clamping to its own endpoints outside its
// native range (consistent with TimeSeries::interpol's own behavior for
// in-range queries; representative curves can end at different times
// because each realization keeps its own optimal dt).
double interp_clamped(const TimeSeries<double>& curve, double t)
{
    if (curve.size() == 0) return 0.0;
    const double t0 = curve.getTime(0);
    const double t1 = curve.getTime(curve.size() - 1);
    if (t <= t0) return curve.getValue(0);
    if (t >= t1) return curve.getValue(curve.size() - 1);
    return curve.interpol(t);
}

// sum(weight_k * curve_k(t)) over a common uniform time grid spanning
// [0, t_end]. Each curve is resampled independently via interp_clamped, so
// curves with different native time grids (different dt_r) combine
// correctly.
TimeSeries<double> weighted_sum_curve(
    const std::vector<std::pair<double, TimeSeries<double>>>& weighted_curves,
    double t_end,
    int n_points = 2001)
{
    TimeSeries<double> result;
    if (weighted_curves.empty() || t_end <= 0.0) return result;
    for (int k = 0; k < n_points; ++k) {
        const double t = t_end * static_cast<double>(k) / (n_points - 1);
        double v = 0.0;
        for (const auto& wc : weighted_curves) v += wc.first * interp_clamped(wc.second, t);
        result.addPoint(t, v);
    }
    return result;
}

} // namespace

static bool run_representative_upscaling(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    const FineScaleOutputs& fine_outputs,
    const TimeSeries<double>& invcdf_mean,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_pdf,
    std::vector<TimeSeriesSet<double>>& BTCs_upscaled_cdf,
    int rank)
{
    if (!opts.use_representative_clustering) return true;

    if (fine_outputs.qx_inverse_cdf_all.empty()) {
        if (rank == 0) {
            std::cerr << "ERROR: use_representative_clustering=true but "
                      << "qx_inverse_cdf_all is empty -- no fine-scale realization "
                      << "succeeded, so there is nothing to cluster or upscale.\n";
        }
        return false;
    }

    const int n_real = static_cast<int>(fine_outputs.qx_inverse_cdf_all.size());
    if (opts.num_representatives < 1 || opts.num_representatives > n_real) {
        if (rank == 0) {
            std::cerr << "ERROR: num_representatives=" << opts.num_representatives
                      << " is out of range; must satisfy 1 <= N <= "
                      << n_real << " (the number of successful realizations).\n";
        }
        return false;
    }

    const auto t_start = std::chrono::steady_clock::now();

    // Cluster realizations by velocity CDF + correlation length (k-medoids).
    ClusterMetrics clusters = KMedoidsClustering::cluster(
        fine_outputs,
        opts.num_representatives,
        opts.clustering_metric);

    if (clusters.clusters.empty()) {
        if (rank == 0) {
            std::cerr << "ERROR: clustering produced zero nonempty clusters "
                      << "for " << n_real << " realizations, K="
                      << opts.num_representatives << ".\n";
        }
        return false;
    }

    if (rank == 0) {
        std::cout << "Phase 2: Clustering complete. "
                  << clusters.num_clusters << " representatives (requested "
                  << opts.num_representatives << ") from "
                  << n_real << " realizations.\n";
    }

    // Per-location (weight, representative curve) pairs, built up as each
    // representative is upscaled, used afterward for the explicit weighted
    // sum. Kept separate from BTCs_upscaled_pdf/cdf (the unweighted,
    // individually-named diagnostic columns) per Task 3.
    std::vector<std::vector<std::pair<double, TimeSeries<double>>>>
        weighted_pdf_curves(P.xLocations.size()), weighted_cdf_curves(P.xLocations.size());

    bool all_ok = true;
    for (const auto& cluster_info : clusters.clusters) {
        int rep_idx = cluster_info.realization_id - 1;  // Convert to 0-based
        if (rep_idx < 0 || rep_idx >= n_real) continue;

        const double weight = cluster_info.weight;
        const int realization = cluster_info.realization_id;

        std::vector<TimeSeriesSet<double>> rep_btc_pdf(P.xLocations.size());
        std::vector<TimeSeriesSet<double>> rep_btc_cdf(P.xLocations.size());

        if (!run_upscaled_per_realization(
            P, opts, run_dir, realization,
            fine_outputs.lc_all[rep_idx],
            fine_outputs.velocity_lx_all[rep_idx],
            fine_outputs.velocity_ly_all[rep_idx],
            fine_outputs.nu_x_mean,
            fine_outputs.nu_y_mean,
            fine_outputs.dt_all[rep_idx],
            fine_outputs.qx_inverse_cdf_all[rep_idx],
            fine_outputs.lc_mean,
            invcdf_mean,
            rep_btc_pdf,
            rep_btc_cdf,
            rank)) {
            all_ok = false;
            if (rank == 0) {
                std::cerr << "WARNING: representative upscaling failed for r=" << realization << "\n";
            }
            continue;
        }

        // Diagnostic: each representative's own (unweighted) curve, under
        // its own name -- unchanged from before.
        for (int i = 0; i < (int)P.xLocations.size(); ++i) {
            for (size_t j = 0; j < rep_btc_pdf[i].size(); ++j) {
                BTCs_upscaled_pdf[i].append(rep_btc_pdf[i][j], rep_btc_pdf[i][j].name());
                weighted_pdf_curves[i].push_back({weight, rep_btc_pdf[i][j]});
            }
            for (size_t j = 0; j < rep_btc_cdf[i].size(); ++j) {
                BTCs_upscaled_cdf[i].append(rep_btc_cdf[i][j], rep_btc_cdf[i][j].name());
                weighted_cdf_curves[i].push_back({weight, rep_btc_cdf[i][j]});
            }
        }
    }

    // Explicit weighted aggregate: sum(weight_k * curve_k(t)), not an
    // average of already-weighted series.
    for (int i = 0; i < (int)P.xLocations.size(); ++i) {
        if (weighted_pdf_curves[i].empty()) continue;
        TimeSeries<double> agg_pdf = weighted_sum_curve(weighted_pdf_curves[i], P.t_end_pdf);
        TimeSeries<double> agg_cdf = weighted_sum_curve(weighted_cdf_curves[i], P.t_end_pdf);

        const std::string name = "representative_weighted_" + fmt_x(P.xLocations[i]);
        BTCs_upscaled_pdf[i].append(agg_pdf, name);
        BTCs_upscaled_cdf[i].append(agg_cdf, name);

        if (rank == 0) {
            TimeSeriesSet<double> single_pdf, single_cdf;
            single_pdf.append(agg_pdf, name);
            single_cdf.append(agg_cdf, name);
            single_pdf.write(joinPath(run_dir, fmt_x(P.xLocations[i]) + "_representative_weighted_pdf.csv"));
            single_cdf.write(joinPath(run_dir, fmt_x(P.xLocations[i]) + "_representative_weighted_cdf.csv"));
        }
    }

    const double runtime_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_start).count();

    if (rank == 0) {
        write_clustering_summary(run_dir + "/", clusters, runtime_seconds);
    }

    return all_ok;
}

// ============================================================================
// Rebuild from existing BTC/PT files (no re-solve)
// ============================================================================

static bool rebuild_from_existing_btc_files(
    const SimParams& P,
    const RunOptions& opts,
    const std::string& run_dir,
    RunOutputs& out,
    int rank)
{
    if (rank == 0) {
        std::cout << "Rebuild mode: reading BTC/PT from existing files in:\n"
                  << "  " << run_dir << "\n";
    }

    // -----------------------------
    // Fine-scale folders
    // -----------------------------
    const std::vector<std::string> fine_dirs = list_fine_dirs_sorted(run_dir);

    for (const auto& fine_dir_raw : fine_dirs) {
        std::string rlab;
        if (!fine_dir_to_rlab(fine_dir_raw, rlab)) continue;

        std::string fine_dir = fine_dir_raw;
        if (!fine_dir.empty() && fine_dir.back() != '/' && fine_dir.back() != '\\') fine_dir += "/";

        const std::string pfx = rlab + "_";

        TimeSeriesSet<double> btc_raw;
        TimeSeriesSet<double> btc_deriv;

        const std::string btc_raw_path   = joinPath(fine_dir, pfx + "BTC_FineScaled.csv");
        const std::string btc_deriv_path = joinPath(fine_dir, pfx + "BTC_FineScaled_derivative.csv");

        const bool has_btc_raw   = read_tsset_file_if_exists(btc_raw_path, btc_raw);
        const bool has_btc_deriv = read_tsset_file_if_exists(btc_deriv_path, btc_deriv);

        if (has_btc_raw || has_btc_deriv) {
            if (!has_btc_raw && has_btc_deriv) {
                if (rank == 0) {
                    std::cerr << "WARNING: raw fine BTC missing; skipping CDF append for " << fine_dir << "\n";
                }
            }
            if (has_btc_raw && !has_btc_deriv) {
                btc_deriv = btc_raw.derivative();
            }

            if (has_btc_raw) {
                for (int i = 0; i < (int)P.xLocations.size() && i < (int)btc_raw.size(); ++i) {
                    btc_raw.setSeriesName(i, fmt_x(P.xLocations[i]));
                    out.Fine_Scale_BTCs_cdf[i].append(btc_raw[i], pfx + fmt_x(P.xLocations[i]));
                }
            }

            for (int i = 0; i < (int)P.xLocations.size() && i < (int)btc_deriv.size(); ++i) {
                btc_deriv.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_BTCs_pdf[i].append(btc_deriv[i], pfx + fmt_x(P.xLocations[i]));
            }
        }

        // optional PT
        TimeSeriesSet<double> pt_pdf, pt_cdf;
        const std::string pt_pdf_path = joinPath(fine_dir, pfx + "btc_pdf.csv");
        const std::string pt_cdf_path = joinPath(fine_dir, pfx + "btc_cdf.csv");

        if (read_tsset_file_if_exists(pt_pdf_path, pt_pdf)) {
            for (int i = 0; i < (int)P.xLocations.size() && i < (int)pt_pdf.size(); ++i) {
                pt_pdf.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_PT_pdf[i].append(pt_pdf[i], pfx + fmt_x(P.xLocations[i]));
            }
        }

        if (read_tsset_file_if_exists(pt_cdf_path, pt_cdf)) {
            for (int i = 0; i < (int)P.xLocations.size() && i < (int)pt_cdf.size(); ++i) {
                pt_cdf.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_PT_cdf[i].append(pt_cdf[i], pfx + fmt_x(P.xLocations[i]));
            }
        }
    }

    // -----------------------------
    // Upscaled files
    // -----------------------------
    const std::string up_dir = joinPath(run_dir, "upscaled_mean");
    const std::string up_btc_path       = joinPath(up_dir, "upscaled_BTC_Upscaled.csv");
    const std::string up_btc_deriv_path = joinPath(up_dir, "upscaled_BTC_Upscaled_derivative.csv");

    TimeSeriesSet<double> up_btc_raw;
    TimeSeriesSet<double> up_btc_deriv;

    const bool has_up_btc_raw   = read_tsset_file_if_exists(up_btc_path, up_btc_raw);
    const bool has_up_btc_deriv = read_tsset_file_if_exists(up_btc_deriv_path, up_btc_deriv);

    if (has_up_btc_raw || has_up_btc_deriv) {
        if (!has_up_btc_raw && has_up_btc_deriv) {
            if (rank == 0) {
                std::cerr << "WARNING: raw upscaled BTC missing; skipping upscaled CDF append.\n";
            }
        }
        if (has_up_btc_raw && !has_up_btc_deriv) {
            up_btc_deriv = up_btc_raw.derivative();
        }

        if (has_up_btc_raw) {
            for (int i = 0; i < (int)P.xLocations.size() && i < (int)up_btc_raw.size(); ++i) {
                up_btc_raw.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_BTCs_cdf[i].append(up_btc_raw[i], "Upscaled" + fmt_x(P.xLocations[i]));
            }
        }

        for (int i = 0; i < (int)P.xLocations.size() && i < (int)up_btc_deriv.size(); ++i) {
            up_btc_deriv.setSeriesName(i, fmt_x(P.xLocations[i]));
            out.Fine_Scale_BTCs_pdf[i].append(up_btc_deriv[i], "Upscaled" + fmt_x(P.xLocations[i]));
        }
    }

    // optional upscaled PT
    {
        TimeSeriesSet<double> up_pt_pdf, up_pt_cdf;
        const std::string up_pt_pdf_path = joinPath(up_dir, "upscaled_PT_btc_pdf.csv");
        const std::string up_pt_cdf_path = joinPath(up_dir, "upscaled_PT_btc_cdf.csv");

        if (read_tsset_file_if_exists(up_pt_pdf_path, up_pt_pdf)) {
            for (int i = 0; i < (int)P.xLocations.size() && i < (int)up_pt_pdf.size(); ++i) {
                up_pt_pdf.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_PT_pdf[i].append(up_pt_pdf[i], "Upscaled_PT" + fmt_x(P.xLocations[i]));
            }
        }

        if (read_tsset_file_if_exists(up_pt_cdf_path, up_pt_cdf)) {
            for (int i = 0; i < (int)P.xLocations.size() && i < (int)up_pt_cdf.size(); ++i) {
                up_pt_cdf.setSeriesName(i, fmt_x(P.xLocations[i]));
                out.Fine_Scale_PT_cdf[i].append(up_pt_cdf[i], "Upscaled_PT" + fmt_x(P.xLocations[i]));
            }
        }
    }

    out.Fine_Scale_BTCs = out.Fine_Scale_BTCs_pdf;

    computeMeanBTCs(P.xLocations, out.Fine_Scale_BTCs_pdf, out.mean_transport_pdf, opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_BTCs_cdf, out.mean_transport_cdf, opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_PT_pdf,   out.mean_pt_pdf,        opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_PT_cdf,   out.mean_pt_cdf,        opts);

    out.mean_transport_full = out.mean_transport_pdf;
    out.mean_BTCs = out.mean_transport_pdf;

    out.up_dir = up_dir;
    out.up_btc_path = up_btc_path;
    out.up_btc_deriv_path = up_btc_deriv_path;

    return true;
}

// ============================================================================
// Main orchestrator
//
// Transport convention propagated to RunOutputs:
//
//   Explicit stacks:
//     Fine_Scale_BTCs_pdf  -> PDF transport compare stack
//     Fine_Scale_BTCs_cdf  -> CDF/raw transport compare stack
//
//   Legacy stack:
//     Fine_Scale_BTCs      -> alias to PDF transport stack
//
//   Explicit means:
//     mean_transport_pdf
//     mean_transport_cdf
//
//   Legacy means:
//     mean_BTCs            -> alias to PDF transport mean
//     mean_transport_full  -> currently also alias to PDF transport mean
//
// This preserves old filenames while changing their content to PDF.
// ============================================================================

bool run_simulation_blocks(
    const SimParams& P,
    const RunOptions& opts,
    const HardcodedMean& H,
    const std::string& resume_run_dir,
    RunOutputs& out,
    int rank)
{
    // Transport compare (legacy names should map to PDF later in main)
    out.Fine_Scale_BTCs.clear();
    out.Fine_Scale_BTCs.resize(P.xLocations.size());

    // Explicit transport split
    out.Fine_Scale_BTCs_pdf.clear();
    out.Fine_Scale_BTCs_cdf.clear();
    out.Fine_Scale_BTCs_pdf.resize(P.xLocations.size());
    out.Fine_Scale_BTCs_cdf.resize(P.xLocations.size());

    // PT compare (separate)
    out.Fine_Scale_PT_pdf.clear();
    out.Fine_Scale_PT_cdf.clear();
    out.Fine_Scale_PT_pdf.resize(P.xLocations.size());
    out.Fine_Scale_PT_cdf.resize(P.xLocations.size());

    // NEW: rebuild/recovery mode from already-written files
    if (opts.read_btc_from_files) {
        const bool ok_rebuild = rebuild_from_existing_btc_files(P, opts, resume_run_dir, out, rank);
        if (!ok_rebuild) return false;

        if (rank == 0) {
            for (int i = 0; i < (int)P.xLocations.size(); ++i) {
                out.Fine_Scale_PT_pdf[i].write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "PT_Compare_pdf.csv"));
                out.Fine_Scale_PT_cdf[i].write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "PT_Compare_cdf.csv"));
            }
        }
        return true;
    }

    FineScaleOutputs fine_outputs;
    fine_outputs.BTCs_transport_pdf.resize(P.xLocations.size());
    fine_outputs.BTCs_transport_cdf.resize(P.xLocations.size());
    fine_outputs.PT_pdfs.resize(P.xLocations.size());
    fine_outputs.PT_cdfs.resize(P.xLocations.size());

    if (!opts.upscale_only) {
        const bool ok = run_fine_loop_collect(P, opts, out.run_dir, fine_outputs, rank);
        if (!ok) return false;
    }

    out.Fine_Scale_BTCs_pdf = fine_outputs.BTCs_transport_pdf;
    out.Fine_Scale_BTCs_cdf = fine_outputs.BTCs_transport_cdf;

    // Legacy transport compare now points to PDF stack
    out.Fine_Scale_BTCs = out.Fine_Scale_BTCs_pdf;

    out.Fine_Scale_PT_pdf = fine_outputs.PT_pdfs;
    out.Fine_Scale_PT_cdf = fine_outputs.PT_cdfs;

    TimeSeries<double> invcdf_mean;
    const bool ok_mean = build_mean_for_upscaled(P, opts, H, out.run_dir, resume_run_dir, fine_outputs, invcdf_mean, rank);
    if (!ok_mean) return false;

    broadcastMeanParameters(fine_outputs, invcdf_mean, rank);

    // Per-realization and/or representative upscaling (if enabled).
    //
    // Phase 1 (upscale_each_realization) and Phase 2
    // (use_representative_clustering) are independent and both run if both
    // are requested -- see the comment above run_representative_upscaling
    // for why they are not merged into a single pass.
    //
    // In --upscale-only mode there is no fine loop to populate
    // qx_inverse_cdf_all/lc_all/velocity_lx_all/velocity_ly_all/dt_all, so
    // load them from the INPUT run's already-written fine_params_all.csv +
    // qx_inverse_cdfs.txt (see loadPerRealizationCacheForUpscaleOnly_FromInputSource).
    // This lets a single fine-scale ensemble be reused across baseline,
    // Phase 1, and Phase 2 runs without re-solving it each time.
    if (opts.upscale_only &&
        (opts.upscale_each_realization || opts.use_representative_clustering)) {
        int load_ok = 1;
        if (rank == 0) {
            load_ok = loadPerRealizationCacheForUpscaleOnly_FromInputSource(resume_run_dir, fine_outputs) ? 1 : 0;
        }
        // Every rank must agree before proceeding: loadPerRealizationCacheForUpscaleOnly_FromInputSource
        // only runs on rank 0, so without this broadcast a load failure would
        // make rank 0 return false while every other rank kept going into
        // the collective PETSc/MPI calls below, deadlocking under -np > 1.
        MPI_Bcast(&load_ok, 1, MPI_INT, 0, PETSC_COMM_WORLD);
        if (!load_ok) return false;
        broadcastPerRealizationCache(fine_outputs, rank);
    }
    // run_fine_loop_collect() writes run_manifest.txt (so it records
    // use_representative_clustering/num_representatives/clustering_metric)
    // right after the fine loop in the normal path; --upscale-only skips
    // that function entirely, so write it here instead, with the same
    // final opts/fine_outputs state.
    if (opts.upscale_only && rank == 0) {
        write_run_manifest(out.run_dir, P, opts, fine_outputs, (int)fine_outputs.qx_inverse_cdf_all.size());
    }
    {
        if (opts.upscale_each_realization) {
            // Phase 1: Run all realizations separately
            const auto t0 = std::chrono::steady_clock::now();
            fine_outputs.BTCs_upscaled_pdf.resize(P.xLocations.size());
            fine_outputs.BTCs_upscaled_cdf.resize(P.xLocations.size());
            const bool ok_per_real = run_all_realizations_upscaled(
                P, opts, out.run_dir, fine_outputs, invcdf_mean,
                fine_outputs.BTCs_upscaled_pdf,
                fine_outputs.BTCs_upscaled_cdf,
                rank
            );
            if (!ok_per_real) return false;
            out.phase1_upscale_seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
            if (rank == 0)
                std::cout << "TIMING: phase1_upscale_seconds=" << out.phase1_upscale_seconds << "\n";

            // Explicit Phase 1 aggregate: the equal-weighted mean of every
            // per-realization upscaled curve (sum((1/n) * curve_k(t)), same
            // weighted_sum_curve machinery Phase 2 uses for its weighted
            // aggregate, just with uniform weights). This is the curve the
            // K-vs-Phase-1 comparison in Task 5's validation is actually
            // measured against, so it is written out explicitly here rather
            // than only existing implicitly inside an external analysis
            // script -- the package that ships these results can be
            // independently checked against this file.
            if (rank == 0) {
                for (int i = 0; i < (int)P.xLocations.size(); ++i) {
                    const size_t n_curves = fine_outputs.BTCs_upscaled_pdf[i].size();
                    if (n_curves == 0) continue;
                    const double w = 1.0 / static_cast<double>(n_curves);

                    std::vector<std::pair<double, TimeSeries<double>>> wpdf, wcdf;
                    for (size_t j = 0; j < fine_outputs.BTCs_upscaled_pdf[i].size(); ++j)
                        wpdf.push_back({w, fine_outputs.BTCs_upscaled_pdf[i][j]});
                    for (size_t j = 0; j < fine_outputs.BTCs_upscaled_cdf[i].size(); ++j)
                        wcdf.push_back({w, fine_outputs.BTCs_upscaled_cdf[i][j]});

                    TimeSeries<double> agg_pdf = weighted_sum_curve(wpdf, P.t_end_pdf);
                    TimeSeries<double> agg_cdf = weighted_sum_curve(wcdf, P.t_end_pdf);

                    const std::string name = "phase1_mean_" + fmt_x(P.xLocations[i]);
                    fine_outputs.BTCs_upscaled_pdf[i].append(agg_pdf, name);
                    fine_outputs.BTCs_upscaled_cdf[i].append(agg_cdf, name);

                    TimeSeriesSet<double> single_pdf, single_cdf;
                    single_pdf.append(agg_pdf, name);
                    single_cdf.append(agg_cdf, name);
                    single_pdf.write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "_phase1_mean_pdf.csv"));
                    single_cdf.write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "_phase1_mean_cdf.csv"));
                }
            }
        }
        if (opts.use_representative_clustering) {
            // Phase 2: Cluster and run representatives only. Appends into
            // the SAME stacks Phase 1 may have just populated, so if both
            // ran, BTCs_upscaled_pdf/cdf end up holding both the full set of
            // per-realization curves and the per-representative +
            // weighted-aggregate curves, each under its own distinct name.
            const auto t0 = std::chrono::steady_clock::now();
            if (fine_outputs.BTCs_upscaled_pdf.empty())
                fine_outputs.BTCs_upscaled_pdf.resize(P.xLocations.size());
            if (fine_outputs.BTCs_upscaled_cdf.empty())
                fine_outputs.BTCs_upscaled_cdf.resize(P.xLocations.size());
            const bool ok_rep = run_representative_upscaling(
                P, opts, out.run_dir, fine_outputs, invcdf_mean,
                fine_outputs.BTCs_upscaled_pdf,
                fine_outputs.BTCs_upscaled_cdf,
                rank
            );
            if (!ok_rep) return false;
            out.phase2_upscale_seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
            if (rank == 0)
                std::cout << "TIMING: phase2_upscale_seconds=" << out.phase2_upscale_seconds << "\n";
        }

        // Write results for both Phase 1 and Phase 2
        if (rank == 0 &&
            fine_outputs.BTCs_upscaled_pdf.size() == P.xLocations.size() &&
            fine_outputs.BTCs_upscaled_cdf.size() == P.xLocations.size()) {
            for (int i = 0; i < (int)P.xLocations.size(); ++i) {
                fine_outputs.BTCs_upscaled_pdf[i].write(
                    joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "_upscaled_per_real_pdf.csv"));
                fine_outputs.BTCs_upscaled_cdf[i].write(
                    joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "_upscaled_per_real_cdf.csv"));
            }
        }
    }

    std::string up_dir, up_btc_path, up_btc_deriv_path;
    const auto t0_baseline = std::chrono::steady_clock::now();
    const bool ok_up = run_upscaled(
        P, opts, out.run_dir,
        fine_outputs.lc_mean,
        fine_outputs.velocity_lx_mean,
        fine_outputs.velocity_ly_mean,
        fine_outputs.nu_x_mean,
        fine_outputs.nu_y_mean,
        fine_outputs.dt_mean,
        invcdf_mean,
        up_dir, up_btc_path, up_btc_deriv_path,
        out.Fine_Scale_BTCs_pdf,
        out.Fine_Scale_BTCs_cdf,
        out.Fine_Scale_PT_pdf,
        out.Fine_Scale_PT_cdf,
        rank
    );
    if (!ok_up) return false;
    out.baseline_upscale_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t0_baseline).count();
    if (rank == 0)
        std::cout << "TIMING: baseline_upscale_seconds=" << out.baseline_upscale_seconds << "\n";

    // Legacy transport compare now points to PDF stack after upscaled append too
    out.Fine_Scale_BTCs = out.Fine_Scale_BTCs_pdf;

    out.up_dir = up_dir;
    out.up_btc_path = up_btc_path;
    out.up_btc_deriv_path = up_btc_deriv_path;

    // Means (SEPARATED) — switchable via opts.mean_ts_mode
    computeMeanBTCs(P.xLocations, out.Fine_Scale_BTCs_pdf, out.mean_transport_pdf, opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_BTCs_cdf, out.mean_transport_cdf, opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_PT_pdf,   out.mean_pt_pdf,        opts);
    computeMeanBTCs(P.xLocations, out.Fine_Scale_PT_cdf,   out.mean_pt_cdf,        opts);

    // Add per-realization/representative upscaled curves to the comparison files only after
    // computing the fine/mean-upscaled summaries. Otherwise these extra curves
    // would change the ensemble means that they are intended to diagnose.
    if ((opts.upscale_each_realization || opts.use_representative_clustering) &&
        fine_outputs.BTCs_upscaled_pdf.size() == P.xLocations.size() &&
        fine_outputs.BTCs_upscaled_cdf.size() == P.xLocations.size()) {
        for (int i = 0; i < (int)P.xLocations.size(); ++i) {
            for (size_t j = 0; j < fine_outputs.BTCs_upscaled_pdf[i].size(); ++j) {
                out.Fine_Scale_BTCs_pdf[i].append(
                    fine_outputs.BTCs_upscaled_pdf[i][j],
                    fine_outputs.BTCs_upscaled_pdf[i][j].name());
            }
            for (size_t j = 0; j < fine_outputs.BTCs_upscaled_cdf[i].size(); ++j) {
                out.Fine_Scale_BTCs_cdf[i].append(
                    fine_outputs.BTCs_upscaled_cdf[i][j],
                    fine_outputs.BTCs_upscaled_cdf[i][j].name());
            }
        }
    }

    // Legacy transport mean now points to PDF mean
    out.mean_transport_full = out.mean_transport_pdf;
    out.mean_BTCs = out.mean_transport_pdf;
    out.Fine_Scale_BTCs = out.Fine_Scale_BTCs_pdf;

    // Write per-x PT compare files
    //
    // Transport compare files are intentionally NOT written here.
    // They are written in main.cpp so that:
    //   - legacy transport names can point to PDF
    //   - explicit transport _pdf/_cdf files can both be written
    if (rank == 0) {
        for (int i = 0; i < (int)P.xLocations.size(); ++i) {
            out.Fine_Scale_PT_pdf[i].write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "PT_Compare_pdf.csv"));
            out.Fine_Scale_PT_cdf[i].write(joinPath(out.run_dir, fmt_x(P.xLocations[i]) + "PT_Compare_cdf.csv"));
        }
    }

    return true;
}
