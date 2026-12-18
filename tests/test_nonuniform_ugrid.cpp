// Correctness + convergence test for Grid2D::setNonuniformYNodes() (the
// boundary-refined velocity-rank u-grid added for the OU/Fokker-Planck
// upscaling PDE). Exercises the generalized addTransportYTerms() stencil
// and computeMixingDiffusionCoefficient() directly, bypassing the full
// sim_runner/upscaling pipeline.
//
// Checks:
//
//  1. Neumann-cosine-mode convergence: pure diffusion (D constant, no
//     advection) of C(y,0)=cos(pi*y) on [0,1] with zero-flux boundaries is
//     solved exactly by C(y,t) = exp(-D*pi^2*t)*cos(pi*y) (cosine modes are
//     eigenfunctions of the Neumann Laplacian). Checked for both an evenly
//     spaced non-uniform-API grid and a boundary-clustered one, at
//     increasing resolution, confirming the new stencil converges to the
//     known analytical solution in both layouts.
//
//  2. Mass conservation: an arbitrary smooth initial profile under pure
//     Neumann diffusion must conserve total probability mass (integral of C
//     over u) exactly over time; this is a strong, shape-independent check
//     that the FV stencil's signs/coefficients are conservative.
//
//  3. computeMixingDiffusionCoefficient() face-position check: verifies the
//     D_y face values it produces (phi(Phi^-1(u))^2 * kappa) sit at the
//     correct physical u for both the uniform and non-uniform face
//     conventions.
//
//  4. Boundary-refinement sanity check (not a correctness test): with the
//     real degenerate D_u(u) = phi(Phi^-1(u))^2*kappa shape and a narrow
//     initial bump near u=0 (mimicking the fast-velocity tail that controls
//     the early breakthrough peak), compares a uniform grid against a
//     boundary-refined grid of the *same* node count against a
//     high-resolution reference, near the degenerate boundary.
//
// Build (from the repository root, reusing build-fix's already-built
// objects for everything except the new main):
//   mpicxx -std=gnu++1z -O2 -DGSL -DArash -DARMA_USE_LAPACK -DARMA_USE_BLAS
//       -I. -IUtilities -I/home/arash/petsc/include
//       -I/home/arash/petsc/arch-linux-c-debug/include
//       -c tests/test_nonuniform_ugrid.cpp -o /tmp/test_nonuniform_ugrid.o
//   mpicxx -Wl,-rpath,/home/arash/petsc/arch-linux-c-debug/lib
//       -o /tmp/test_nonuniform_ugrid /tmp/test_nonuniform_ugrid.o
//       build-fix/grid.o build-fix/petscmatrix.o build-fix/petscvector.o
//       build-fix/petscsolver.o build-fix/Matrix_arma.o build-fix/Vector_arma.o
//       build-fix/Matrix.o build-fix/Vector.o build-fix/NormalDist.o
//       build-fix/QuickSort.o build-fix/Utilities.o
//       -L/home/arash/petsc/arch-linux-c-debug/lib
//       -lpetsc -lmpi -larmadillo -llapack -lblas -lgsl -lfftw3
//   mpirun -np 1 /tmp/test_nonuniform_ugrid
//
// Exits 0 and prints "ALL TESTS PASSED" on success; aborts (via assert) on
// the first failing check otherwise.

#include "petsc_init.h"
#include "grid.h"
#include "clustering.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <functional>
#include <iostream>
#include <vector>

namespace {

std::vector<double> linspace_nodes(int n)
{
    std::vector<double> u(n);
    for (int j = 0; j < n; ++j)
        u[j] = static_cast<double>(j) / (n - 1);
    return u;
}

// Independent re-derivation (not calling into Grid2D's private arrays) of
// the node-centered control-volume widths, for computing a proper du-norm
// error / mass integral in this test.
std::vector<double> cell_widths(const std::vector<double>& nodes, double Ly)
{
    const int n = static_cast<int>(nodes.size());
    std::vector<double> faceMid(n - 1);
    for (int j = 0; j < n - 1; ++j)
        faceMid[j] = 0.5 * (nodes[j] + nodes[j + 1]);

    std::vector<double> w(n);
    w[0] = faceMid[0] - 0.0;
    for (int j = 1; j < n - 1; ++j)
        w[j] = faceMid[j] - faceMid[j - 1];
    w[n - 1] = Ly - faceMid[n - 2];
    return w;
}

// Interior face midpoints (same convention Grid2D uses internally for the
// non-uniform face-u position in computeMixingDiffusionCoefficient).
std::vector<double> face_mids(const std::vector<double>& nodes)
{
    const int n = static_cast<int>(nodes.size());
    std::vector<double> faceMid(n - 1);
    for (int j = 0; j < n - 1; ++j)
        faceMid[j] = 0.5 * (nodes[j] + nodes[j + 1]);
    return faceMid;
}

// Piecewise-linear lookup of a (sorted) reference curve at an arbitrary x.
double interp1(const std::vector<double>& xs, const std::vector<double>& ys, double x)
{
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back())  return ys.back();
    auto it = std::upper_bound(xs.begin(), xs.end(), x);
    const size_t k = static_cast<size_t>(it - xs.begin());
    const double t = (x - xs[k - 1]) / (xs[k] - xs[k - 1]);
    return ys[k - 1] + t * (ys[k] - ys[k - 1]);
}

// Builds a 1-column (nx=1) grid with the given y-nodes, constant diffusion
// D0, zero advection, and initial field "C" = f(y_j). Runs pure-diffusion
// backward-Euler transport to t_end and returns the final "C" field.
std::vector<double> run_diffusion(const std::vector<double>& nodes,
                                   double D0, double t_end, int nsteps,
                                   const std::function<double(double)>& f0)
{
    const int N = static_cast<int>(nodes.size());
    Grid2D g(1, N, 1.0, 1.0);
    g.setNonuniformYNodes(nodes);

    g.addFlux("qx", g.FxSize(), 0.0);
    g.addFlux("qy", g.FySize(), 0.0);
    g.addFlux("D_y", g.FySize(), D0); // FySize() == nx*(ny+1) == N+1

    g.SetVal("diffusion", 0.0);
    g.SetVal("porosity", 1.0);
    g.SetVal("c_left", 0.0);

    auto& C = g.field("C");
    for (int j = 0; j < N; ++j) C[j] = f0(nodes[j]);

    const double dt = t_end / nsteps;
    g.SolveTransport(t_end, dt, nullptr, 0, "", "", nullptr);

    const auto& Cfinal = g.field("C");
    return std::vector<double>(Cfinal.begin(), Cfinal.end());
}

double weighted_l2_error(const std::vector<double>& num,
                          const std::vector<double>& exact,
                          const std::vector<double>& w)
{
    double num2 = 0.0, wsum = 0.0;
    for (size_t j = 0; j < num.size(); ++j) {
        const double d = num[j] - exact[j];
        num2 += w[j] * d * d;
        wsum += w[j];
    }
    return std::sqrt(num2 / wsum);
}

double weighted_sum(const std::vector<double>& v, const std::vector<double>& w)
{
    double s = 0.0;
    for (size_t j = 0; j < v.size(); ++j) s += v[j] * w[j];
    return s;
}

void test_cosine_mode_convergence(double refine, const char* label)
{
    const double D0 = 0.05;
    const double t_end = 1.0;
    const int nsteps = 500;
    const double decay = std::exp(-D0 * M_PI * M_PI * t_end);

    std::vector<int> Ns = {11, 21, 41, 81};
    std::vector<double> errs;

    for (int N : Ns) {
        std::vector<double> nodes = (refine > 0.0) ? boundary_refined_grid(N, refine)
                                                     : linspace_nodes(N);
        auto w = cell_widths(nodes, 1.0);

        auto numeric = run_diffusion(nodes, D0, t_end, nsteps,
                                      [](double y){ return std::cos(M_PI * y); });

        std::vector<double> exact(N);
        for (int j = 0; j < N; ++j) exact[j] = decay * std::cos(M_PI * nodes[j]);

        const double err = weighted_l2_error(numeric, exact, w);
        errs.push_back(err);
        std::cout << "  [" << label << "] N=" << N << "  weighted-L2 error=" << err << "\n";
    }

    // Convergence: error at the finest resolution must be well below the
    // coarsest, and must not increase anywhere (monotone improvement for
    // this smooth, well-resolved test case).
    for (size_t k = 1; k < errs.size(); ++k) {
        assert(errs[k] < errs[k - 1] + 1e-12 && "error must not grow with resolution");
    }
    assert(errs.back() < 0.01 && "finest-resolution error should be small");
    assert(errs.back() < 0.25 * errs.front() && "error should shrink substantially with resolution");
}

void test_mass_conservation(double refine, const char* label)
{
    const double D0 = 0.05;
    const double t_end = 2.0;
    const int nsteps = 300;
    const int N = 31;

    std::vector<double> nodes = (refine > 0.0) ? boundary_refined_grid(N, refine)
                                                 : linspace_nodes(N);
    auto w = cell_widths(nodes, 1.0);

    auto f0 = [](double y){ return std::exp(-50.0 * (y - 0.3) * (y - 0.3)); };

    std::vector<double> initial(N);
    for (int j = 0; j < N; ++j) initial[j] = f0(nodes[j]);
    const double mass0 = weighted_sum(initial, w);

    auto final_ = run_diffusion(nodes, D0, t_end, nsteps, f0);
    const double mass1 = weighted_sum(final_, w);

    const double rel_drift = std::fabs(mass1 - mass0) / mass0;
    std::cout << "  [" << label << "] mass0=" << mass0 << "  mass_final=" << mass1
              << "  relative drift=" << rel_drift << "\n";
    assert(rel_drift < 1e-8 && "pure Neumann diffusion must conserve mass");
}

// Checks that computeMixingDiffusionCoefficient() (the real production
// function that builds D_u(u) = phi(Phi^-1(u))^2 * kappa(v,...)) places its
// interior face values at the correct physical u: j/ny() for the uniform
// grid, and the midpoint between the two bracketing rows' node positions
// for a non-uniform one.
void test_D_y_face_positions(double refine, const char* label)
{
    const int N = 15;
    std::vector<double> nodes = (refine > 0.0) ? boundary_refined_grid(N, refine)
                                                 : linspace_nodes(N);

    Grid2D g(1, N, 1.0, 1.0);
    if (refine > 0.0) g.setNonuniformYNodes(nodes);

    g.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential;
    g.addFlux("qx", g.FxSize(), 0.0); // v=0 everywhere -> kappa reduces to a constant
    g.addFlux("qy", g.FySize(), 0.0);

    const double lc = 1.0, lambda_x = 0.1, lambda_y = 0.1, D = 0.02;
    g.setMixingParams(lc, lambda_x, lambda_y, 1.5, 1.5);
    g.SetVal("diffusion", D);
    g.SetVal("porosity", 1.0);
    g.computeMixingDiffusionCoefficient();

    const double kappa_const = D / (lambda_x * lambda_x) + D / (lambda_y * lambda_y);
    const auto& D_y = g.flux("D_y"); // size nx*(ny+1) == N+1, nx==1

    const bool nonuniform = (refine > 0.0);
    const std::vector<double> fmid = nonuniform ? face_mids(nodes) : std::vector<double>();

    double max_rel_err = 0.0;
    for (int j = 1; j < N; ++j) { // interior faces only; j=0,N are boundaries (D=0 by construction)
        const double u_face = nonuniform ? fmid[j - 1] : static_cast<double>(j) / N;
        const double expected = Grid2D::phi(Grid2D::Phi_inv(u_face));
        const double expected_D = expected * expected * kappa_const;
        const double got = D_y[j];
        const double rel = std::fabs(got - expected_D) / std::max(1e-12, std::fabs(expected_D));
        max_rel_err = std::max(max_rel_err, rel);
    }
    std::cout << "  [" << label << "] D_y face-position max relative error=" << max_rel_err << "\n";
    assert(max_rel_err < 1e-9 && "D_y faces must sit at the correct physical u");

    // Boundary faces (u=0, u=1) must be exactly zero in both conventions.
    assert(D_y[0] == 0.0 && D_y[N] == 0.0);
}

// Builds a 1-column grid with the *real* degenerate mixing diffusion
// coefficient D_u(u) = phi(Phi^-1(u))^2 * kappa (via the production
// computeMixingDiffusionCoefficient(), not a hand-rolled copy), zero
// advection, and initial field "C" = f0(node). Runs pure diffusion to
// t_end and returns the final "C" field.
std::vector<double> run_degenerate_diffusion(const std::vector<double>& nodes,
                                              double t_end, int nsteps,
                                              const std::function<double(double)>& f0)
{
    const int N = static_cast<int>(nodes.size());
    Grid2D g(1, N, 1.0, 1.0);
    g.setNonuniformYNodes(nodes);

    g.VelocityCorrelationModel = Grid2D::velocity_correlation_model::exponential;
    g.addFlux("qx", g.FxSize(), 0.0);
    g.addFlux("qy", g.FySize(), 0.0);

    g.setMixingParams(/*lc=*/1.0, /*lambda_x=*/0.1, /*lambda_y=*/0.1, /*nu_x=*/1.5, /*nu_y=*/1.5);
    g.SetVal("diffusion", 0.02);
    g.SetVal("porosity", 1.0);
    g.SetVal("c_left", 0.0);
    g.computeMixingDiffusionCoefficient();

    auto& C = g.field("C");
    for (int j = 0; j < N; ++j) C[j] = f0(nodes[j]);

    const double dt = t_end / nsteps;
    g.SolveTransport(t_end, dt, nullptr, 0, "", "", nullptr);

    const auto& Cfinal = g.field("C");
    return std::vector<double>(Cfinal.begin(), Cfinal.end());
}

// Not a correctness test: a quick sanity check (task item #7) that, with
// the real degenerate D_u(u) shape and a narrow initial bump near u=0
// (mimicking the fast-velocity tail that controls the early breakthrough
// peak), a boundary-refined grid is more accurate near u=0 than a uniform
// grid with the *same* total node count, against a high-resolution
// reference (same scheme, much finer evenly spaced grid).
void test_boundary_refinement_sanity_check()
{
    const double t_end = 0.5;
    const int nsteps = 400;
    auto f0 = [](double y) {
        const double d = (y - 0.02) / 0.03;
        return std::exp(-d * d);
    };

    const int N_truth = 801;
    std::vector<double> truth_nodes = linspace_nodes(N_truth);
    auto truth = run_degenerate_diffusion(truth_nodes, t_end, nsteps, f0);

    const int N = 21;
    std::vector<double> uniform_nodes = linspace_nodes(N);
    std::vector<double> refined_nodes = boundary_refined_grid(N, 0.85);

    auto uniform_num = run_degenerate_diffusion(uniform_nodes, t_end, nsteps, f0);
    auto refined_num = run_degenerate_diffusion(refined_nodes, t_end, nsteps, f0);

    auto w_uniform = cell_widths(uniform_nodes, 1.0);
    auto w_refined = cell_widths(refined_nodes, 1.0);

    auto near_boundary_error = [&](const std::vector<double>& nodes,
                                    const std::vector<double>& num,
                                    const std::vector<double>& w,
                                    double u_cut) {
        double num2 = 0.0, wsum = 0.0;
        for (size_t j = 0; j < nodes.size(); ++j) {
            if (nodes[j] > u_cut) continue;
            const double truth_here = interp1(truth_nodes, truth, nodes[j]);
            const double d = num[j] - truth_here;
            num2 += w[j] * d * d;
            wsum += w[j];
        }
        return (wsum > 0.0) ? std::sqrt(num2 / wsum) : 0.0;
    };

    auto global_error = [&](const std::vector<double>& nodes,
                             const std::vector<double>& num,
                             const std::vector<double>& w) {
        std::vector<double> truth_here(nodes.size());
        for (size_t j = 0; j < nodes.size(); ++j) truth_here[j] = interp1(truth_nodes, truth, nodes[j]);
        return weighted_l2_error(num, truth_here, w);
    };

    const double uni_near = near_boundary_error(uniform_nodes, uniform_num, w_uniform, 0.15);
    const double ref_near = near_boundary_error(refined_nodes, refined_num, w_refined, 0.15);
    const double uni_glob = global_error(uniform_nodes, uniform_num, w_uniform);
    const double ref_glob = global_error(refined_nodes, refined_num, w_refined);

    std::cout << "  N=" << N << " nodes each.\n"
              << "  near-boundary (u<0.15) weighted-L2: uniform=" << uni_near
              << "  boundary-refined=" << ref_near
              << "  (refined/uniform=" << (ref_near / uni_near) << ")\n"
              << "  global weighted-L2:                 uniform=" << uni_glob
              << "  boundary-refined=" << ref_glob
              << "  (refined/uniform=" << (ref_glob / uni_glob) << ")\n";

    assert(ref_near < 0.8 * uni_near &&
           "boundary-refined grid should be noticeably more accurate near the degenerate boundary");
}

} // namespace

int main(int argc, char** argv)
{
    PETScInit petsc(argc, argv);

    std::cout << "=== Cosine-mode convergence (evenly spaced non-uniform-API nodes) ===\n";
    test_cosine_mode_convergence(0.0, "uniform");

    std::cout << "=== Cosine-mode convergence (boundary-clustered nodes, refine=0.7) ===\n";
    test_cosine_mode_convergence(0.7, "clustered");

    std::cout << "=== Mass conservation (evenly spaced) ===\n";
    test_mass_conservation(0.0, "uniform");

    std::cout << "=== Mass conservation (boundary-clustered, refine=0.7) ===\n";
    test_mass_conservation(0.7, "clustered");

    std::cout << "=== D_y face-position check (uniform) ===\n";
    test_D_y_face_positions(0.0, "uniform");

    std::cout << "=== D_y face-position check (boundary-clustered, refine=0.7) ===\n";
    test_D_y_face_positions(0.7, "clustered");

    std::cout << "=== Boundary-refinement sanity check (task item #7) ===\n";
    test_boundary_refinement_sanity_check();

    std::cout << "ALL TESTS PASSED\n";
    return 0;
}
