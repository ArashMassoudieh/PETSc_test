//sim_runner.h
#pragma once

#include <string>
#include <vector>
#include <utility>   // std::pair

// Keep sim_runner.h LIGHT.
// Do NOT include grid.h here (heavy include chain / incomplete type issues).
#include "TimeSeries.h"
#include "TimeSeriesSet.h"

// Forward declare clustering structures
struct ClusterMetrics;
struct ClusterInfo;

// -----------------------------
// Simulation switches / options
// -----------------------------
struct RunOptions
{
    // run modes
    bool upscale_only   = false;   // skip fine loop; do only upscaled (requires input dir unless hardcoded_mean)
    bool hardcoded_mean = false;   // use hardcoded lc/lx/ly/dt; and optionally load qx inverse-CDF from file

    // NEW: recovery/rebuild mode
    // Read fine/upscaled BTC/PT from files already written in an existing run dir
    // and rebuild BTC_mean... outputs without re-solving.
    bool read_btc_from_files = false;

    // transport toggles
    bool solve_fine_scale_transport = true;
    bool solve_upscale_transport    = true;

    // particle tracking toggles
    bool perform_particle_tracking  = true; // fine-scale PT (per realization)
    bool perform_upscaled_PT        = true; // upscaled PT

    // Velocity-rank (q_x rank copula) analysis along pathways.
    // When enabled, rank-pair samples are generated for logarithmically-spaced
    // projected separations Delta_x and written under each realization folder.
    bool analyze_qx_ranks = true;

    // When analyze_qx_ranks is on, the per-delta rank/copula analysis still
    // computes every correlation length, summary statistic, and inverse-CDF
    // value it always has -- this flag only controls whether the raw
    // per-delta scatter-pair files (qx_rank_perturb_pairs_*.csv/.vtp,
    // qx_rank_pairs_*.csv/.vtp) are also written to disk. Those raw-pair
    // files are the dominant disk cost of qx-rank analysis (>95% of it,
    // measured: ~540MB of ~562MB per realization at a 60x20/nu=20 grid) and
    // are not needed to reproduce any of the summary outputs (correlation
    // lengths, rank-copula summaries, binned empirical copula matrices).
    // Default true preserves the original behavior exactly.
    bool analyze_qx_write_pair_files = true;

    bool analyze_qx_copula_diagnostics = false; // expensive GOF + moment diagnostics
    int  qx_copula_bootstrap = 50;
    int  qx_copula_max_points = 1200;

    // Keep the existing Gaussian-rank copula path, but allow a switch
    // to an empirical-copula-based dependence mode.
    enum class CopulaDependenceModel {
        GaussianRank,
        Empirical
    };
    CopulaDependenceModel qx_dependence_model = CopulaDependenceModel::GaussianRank;
    int  empirical_copula_bins = 20;

    int  qx_rank_num_delta = 30;
    int  qx_rank_num_samples = 10000;
    double qx_rank_delta_x_min = 0.001;
    double qx_rank_delta_x_max = 0.5;
    enum class LcSource {
        AutoPreferRankCopula,
        RawQx,
        RankCopula
    };
    LcSource lc_source = LcSource::AutoPreferRankCopula;

    enum class DiffusionCorrSource {
        AutoPreferRankCopula,
        RawGaussian,
        RankCopula
    };
    DiffusionCorrSource diffusion_corr_source = DiffusionCorrSource::AutoPreferRankCopula;

    // When hardcoded_mean=true, you can supply a qx inverse-CDF file (u,v).
    // Priority used by sim_runner.cpp (hardcoded_mean case):
    //   1) load mean_qx_inverse_cdf.txt from this path (if exists / valid)
    //   2) else, if "qx_inverse_cdfs.txt" exists next to it, compute mean_qx_inverse_cdf.txt and load it
    //   3) else fallback to HardcodedMean::qx_const
    //
    // NOTE: sim_runner.cpp will ALSO copy/write mean_qx_inverse_cdf.txt into the new run_dir.
    std::string hardcoded_qx_cdf_path;

    // -----------------------------
    // NEW: mean_ts mode (loaded in main; no helpers added there)
    // -----------------------------
    enum class MeanTSMode { First, Longest, Union };
    MeanTSMode mean_ts_mode = MeanTSMode::Longest;

    // -----------------------------
    // NEW: upscaled mixing model selection
    // -----------------------------
    enum class UpscaledMixingModel {
        Exponential,
        ExponentialVDep,
        Gaussian,
        Matern,
        OneOverSum
    };
    UpscaledMixingModel upscaled_mixing_model = UpscaledMixingModel::ExponentialVDep;

    // -----------------------------
    // Wiener particle tracker (1D/2D)
    // -----------------------------
    bool wiener_enable = false;          // default OFF
    std::string wiener_mode = "2d";      // "1dx" | "1dy" | "2d"
    double wiener_Dx = 0.0;
    double wiener_rx = 0.0;
    double wiener_ry = 0.0;
    double wiener_dt = 1e-3;
    unsigned long wiener_seed = 12345UL;
    std::string wiener_release = "left-flux"; // "left-uniform" | "left-flux" | "center"

    // Per-realization upscaling control
    // ----------------------------------
    bool upscale_each_realization = false;  // run upscaled transport for each realization separately
    enum class ControlMode {
        Standard,                    // individual params for each realization (default)
        MeanVelocityIndividualLc,   // use mean velocity CDF with individual lc
        IndividualVelocityMeanLc,   // use individual velocity CDF with mean lc
    };
    ControlMode control_mode = ControlMode::Standard;

    // Representative clustering (for fast production runs)
    // ---------------------------------------------------
    // TODO: Implement clustering in a future phase
    // - Cluster realizations by: velocity inverse CDF, lc, lambda_x/y
    // - Select representatives and weight by cluster size
    // - Run upscaling on representatives, weight average the BTCs
    bool use_representative_clustering = false;
    int num_representatives = 10;  // if clustering enabled, cluster into this many representatives
    std::string clustering_metric = "velocity_lc"; // "velocity_lc", "lc_only", "velocity", "velocity_lc_v2"
};

// -----------------------------
// Fine-scale outputs (collected + aggregated)
// -----------------------------
struct FineScaleOutputs
{
    // Correlation time series sets (all realizations)
    TimeSeriesSet<double> velocity_x_correlations;
    TimeSeriesSet<double> velocity_y_correlations;
    TimeSeriesSet<double> advective_correlations;
    TimeSeriesSet<double> K_x_correlations;
    TimeSeriesSet<double> K_y_correlations;

    // Rank/copula dependence-vs-distance curves (all realizations).
    // X is the legacy advection/pathway direction used for lc selection.
    // Y and R are saved for diagnostics/mean copula analysis.
    TimeSeriesSet<double> qx_rank_selected_correlations;
    TimeSeriesSet<double> qx_rank_gaussian_correlations;
    TimeSeriesSet<double> qx_rank_empirical_correlations;
    TimeSeriesSet<double> qx_rank_selected_correlations_y;
    TimeSeriesSet<double> qx_rank_gaussian_correlations_y;
    TimeSeriesSet<double> qx_rank_empirical_correlations_y;
    TimeSeriesSet<double> qx_rank_selected_correlations_r;
    TimeSeriesSet<double> qx_rank_gaussian_correlations_r;
    TimeSeriesSet<double> qx_rank_empirical_correlations_r;

    // Raw advection/pathway qx correlations for Y/R directions.
    // The existing advective_correlations member remains the X direction.
    TimeSeriesSet<double> advective_correlations_y;
    TimeSeriesSet<double> advective_correlations_r;

    // Diffusion-side rank/copula dependence-vs-distance curves from
    // perturbation pairs sampled from qx_ranks.
    TimeSeriesSet<double> velocity_rank_selected_correlations_x;
    TimeSeriesSet<double> velocity_rank_gaussian_correlations_x;
    TimeSeriesSet<double> velocity_rank_empirical_correlations_x;
    TimeSeriesSet<double> velocity_rank_selected_correlations_y;
    TimeSeriesSet<double> velocity_rank_gaussian_correlations_y;
    TimeSeriesSet<double> velocity_rank_empirical_correlations_y;
    TimeSeriesSet<double> velocity_rank_selected_correlations_r;
    TimeSeriesSet<double> velocity_rank_gaussian_correlations_r;
    TimeSeriesSet<double> velocity_rank_empirical_correlations_r;

    // Inverse CDFs and PDFs
    TimeSeriesSet<double> inverse_qx_cdfs;
    TimeSeriesSet<double> qx_pdfs;

    // Fitted parameters per realization
    std::vector<double> lc_all;
    std::vector<double> velocity_lx_all;
    std::vector<double> velocity_ly_all;
    std::vector<double> K_lx_all;
    std::vector<double> K_ly_all;
    std::vector<double> dt_all;

    // Velocity inverse CDFs per realization (for per-realization upscaling)
    std::vector<TimeSeries<double>> qx_inverse_cdf_all;

    // Mean parameters (filled after fine loop OR via hardcoded/input-source load)
    double nu_x_mean = 1.5;
    double nu_y_mean = 1.5;
    double lambda_K_x_mean = 0.0;
    double lambda_K_y_mean = 0.0;
    double lc_mean = 0.0;
    double velocity_lx_mean = 0.0;
    double velocity_ly_mean = 0.0;
    double dt_mean = 0.0;

    // TRANSPORT compare stacks (per-x), SEPARATED
    // legacy transport outputs now map to PDF in main.cpp
    std::vector<TimeSeriesSet<double>> BTCs_transport_pdf;
    std::vector<TimeSeriesSet<double>> BTCs_transport_cdf;

    // PT compare stacks (SEPARATE)
    std::vector<TimeSeriesSet<double>> PT_pdfs;
    std::vector<TimeSeriesSet<double>> PT_cdfs;

    // Per-realization upscaled transport stacks (when upscale_each_realization=true)
    std::vector<TimeSeriesSet<double>> BTCs_upscaled_pdf;
    std::vector<TimeSeriesSet<double>> BTCs_upscaled_cdf;
    std::vector<TimeSeriesSet<double>> PT_upscaled_pdfs;
    std::vector<TimeSeriesSet<double>> PT_upscaled_cdfs;

    // Metadata for reproducibility
    std::string git_revision;       // git commit hash
    double run_time_seconds = 0.0;
};

// -----------------------------
// Hardcoded mean parameters
// -----------------------------
struct HardcodedMean
{
    double lc_mean = 0.0;
    double lx_mean = 0.0;
    double ly_mean = 0.0;
    double dt_mean = 0.0;
    double nu_x = 0.0;
    double nu_y = 0.0;

    // fallback only when RunOptions::hardcoded_qx_cdf_path is not provided or load fails
    double qx_const = 0.0;
};

// -----------------------------
// Simulation parameters
// -----------------------------
struct SimParams
{
    int nx = 0;
    int ny = 0;
    int nu = 0;

    // Velocity-rank (u) grid refinement toward u=0/u=1, where the mixing
    // diffusion coefficient degenerates. 0 = uniform u-grid (default,
    // today's behavior). In (0,1], nodes follow boundary_refined_grid()
    // (clustering.h): 1.0 reproduces its full Chebyshev-type clustering.
    double nu_boundary_refine = 0.0;

    double Lx = 0.0;
    double Ly = 0.0;

    int nReal_default = 20;

    // random field params
    double correlation_ls_x = 0.0;
    double correlation_ls_y = 0.0;
    double stdev = 0.0;
    double g_mean = 0.0;
    double diffusion_factor = 1.0;

    unsigned long run_seed = 0UL;

    // transport / BTC params
    double Diffusion_coefficient = 0.0;
    double t_end_pdf = 0.0;

    std::vector<double> xLocations;

    enum class correlationmode { exponentialfit, derivative, gaussian, matern, oneoversums }
        CorrelationModel = correlationmode::derivative;

    std::pair<double,double> correlation_x_range = {0.001, 0.02};
    std::pair<double,double> correlation_y_range = {0.001, 0.02};
};

// -----------------------------
// Outputs written/returned by runner
// -----------------------------
struct RunOutputs
{
    std::string run_dir;

    // Wall-clock timing of each upscaling stage (seconds), for Task 5's
    // speedup measurements. -1 means that stage did not run.
    double baseline_upscale_seconds = -1.0;
    double phase1_upscale_seconds   = -1.0;
    double phase2_upscale_seconds   = -1.0;

    // TRANSPORT compare stacks (per-x)
    // Legacy transport compare now maps to PDF
    std::vector<TimeSeriesSet<double>> Fine_Scale_BTCs;

    // Explicit transport split
    std::vector<TimeSeriesSet<double>> Fine_Scale_BTCs_pdf;
    std::vector<TimeSeriesSet<double>> Fine_Scale_BTCs_cdf;

    // Backward-compatible mean container (legacy transport mean -> PDF)
    TimeSeriesSet<double> mean_BTCs;

    // Explicit transport means
    TimeSeriesSet<double> mean_transport_full; // kept for compatibility; currently same as PDF mean
    TimeSeriesSet<double> mean_transport_pdf;
    TimeSeriesSet<double> mean_transport_cdf;

    // PT compare stacks (SEPARATE)
    std::vector<TimeSeriesSet<double>> Fine_Scale_PT_pdf;
    std::vector<TimeSeriesSet<double>> Fine_Scale_PT_cdf;

    // PT means (per-x)
    TimeSeriesSet<double> mean_pt_pdf;
    TimeSeriesSet<double> mean_pt_cdf;

    // upscaled outputs (paths)
    std::string up_dir;
    std::string up_btc_path;
    std::string up_btc_deriv_path;
};

// Creates/chooses a run directory (rank0 decides; broadcasts to all ranks).
// NOTE: In upscale-only mode, sim_runner.cpp ALWAYS creates a NEW output run_dir.
//       resume_run_dir is treated as INPUT source only.
std::string prepare_run_dir_mpi(
    const std::string& output_dir,
    const std::string& resume_run_dir,
    const RunOptions& opts,
    int rank,
    const std::string& run_tag = "");

// Runs fine loop (unless upscale_only) + mean building + upscaled run.
// IMPORTANT: For strict upscale-only (hardcoded_mean==false), mean files are loaded
//            from resume_run_dir (INPUT SOURCE), outputs are written to out.run_dir (NEW folder).
bool run_simulation_blocks(
    const SimParams& P,
    const RunOptions& opts,
    const HardcodedMean& H,
    const std::string& resume_run_dir,
    RunOutputs& out,
    int rank);

// Optional Wiener diffusion runner
int runDiffusionSimulation(const RunOptions &opts, int realization, const std::string &output_dir);
