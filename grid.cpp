// File overview: grid.cpp is part of the PETSc_test simulation/analysis workflow.
#include "grid.h"
#include <algorithm> // std::transform
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_sf_erf.h>
#include <cmath>
#include <random>
#include <limits>
#include "Matrix_arma.h"
#include "Vector_arma.h"
#include <fstream>
#include <iomanip>
#include "petscmatrix.h"
#include "petscvector.h"
#include "TimeSeries.h"
#include <fftw3.h>

#ifdef GRID_USE_VTK
#include <vtkSmartPointer.h>
#include <vtkImageData.h>
#include <vtkDoubleArray.h>
#include <vtkCellData.h>
#include <vtkXMLImageDataWriter.h>
#endif

// If you want PETSc interop, include your wrappers here:
#include "petscvector.h" // adjust include path to your project

// Add to grid.cpp constructor (Grid2D::Grid2D):

Grid2D::Grid2D(int nx, int ny, double Lx, double Ly)
    : nx_(nx), ny_(ny), Lx_(Lx), Ly_(Ly),
    dx_(Lx/nx), dy_(Ly/ny),
    diffusion_coeff_(0.0),
    porosity_(1.0),
    c_left_(0.0),
    lc_(1.0),
    lambda_x_(0.1),
    lambda_y_(0.1),
    pdf_field_name_("c_u"),
    A(nullptr)
{
}

void Grid2D::setNonuniformYNodes(const std::vector<double>& nodes)
{
    if (static_cast<int>(nodes.size()) != ny_)
        throw std::invalid_argument("setNonuniformYNodes: nodes.size() must equal ny()");
    if (ny_ < 2)
        throw std::invalid_argument("setNonuniformYNodes: ny() must be >= 2");

    const double tol = 1e-9 * std::max(1.0, Ly_);
    if (std::fabs(nodes.front() - 0.0) > tol || std::fabs(nodes.back() - Ly_) > tol)
        throw std::invalid_argument("setNonuniformYNodes: nodes must span exactly [0, Ly()]");
    for (int j = 1; j < ny_; ++j)
        if (!(nodes[j] > nodes[j - 1]))
            throw std::invalid_argument("setNonuniformYNodes: nodes must be strictly increasing");

    yNode_ = nodes;
    yNode_.front() = 0.0;
    yNode_.back()  = Ly_;

    yFaceMid_.assign(ny_ - 1, 0.0);
    for (int j = 0; j < ny_ - 1; ++j)
        yFaceMid_[j] = 0.5 * (yNode_[j] + yNode_[j + 1]);

    // Node-centered control volumes: row j spans from the previous interior
    // face to the next one, with the two boundary rows' volumes extending
    // out to the domain edges (y=0 and y=Ly_) rather than to a neighbor.
    yCellWidth_.assign(ny_, 0.0);
    yCellWidth_[0] = yFaceMid_[0] - 0.0;
    for (int j = 1; j < ny_ - 1; ++j)
        yCellWidth_[j] = yFaceMid_[j] - yFaceMid_[j - 1];
    yCellWidth_[ny_ - 1] = Ly_ - yFaceMid_[ny_ - 2];

    nonuniformY_ = true;
}

void Grid2D::forEachCell(const std::function<void(int,int)>& f) const {
    for (int j=0; j<ny_; ++j)
        for (int i=0; i<nx_; ++i)
            f(i,j);
}

void Grid2D::forEachInterior(const std::function<void(int,int)>& f) const {
    for (int j=1; j<ny_-1; ++j)
        for (int i=1; i<nx_-1; ++i)
            f(i,j);
}

void Grid2D::forEachFx(const std::function<void(int,int)>& f) const {
    for (int j=0; j<ny_; ++j)
        for (int i=1; i<nx_; ++i)
            f(i,j);
}

void Grid2D::forEachFy(const std::function<void(int,int)>& f) const {
    for (int j=1; j<ny_; ++j)
        for (int i=0; i<nx_; ++i)
            f(i,j);
}

void Grid2D::computeFacePropertyFromCell(const std::string& KcellName,
                                         std::vector<double>& KxFace,
                                         std::vector<double>& KyFace) const
{
    const auto it = fields_.find(KcellName);
    assert(it != fields_.end() && "Cell property field not found");
    const auto& Kc = it->second;

    KxFace.resize(FxSize());
    KyFace.resize(FySize());

    // vertical faces (between (i-1,j) and (i,j))
    forEachFx([&](int i, int j){
        const std::size_t I_L = cellIndex(i-1,j);
        const std::size_t I_R = cellIndex(i  ,j);
        const double k = harmonic(Kc[I_L], Kc[I_R]);
        KxFace[FxIndex(i,j)] = k;
    });

    // horizontal faces (between (i,j-1) and (i,j))
    forEachFy([&](int i, int j){
        const std::size_t I_D = cellIndex(i,j-1);
        const std::size_t I_U = cellIndex(i,j  );
        const double k = harmonic(Kc[I_D], Kc[I_U]);
        KyFace[FyIndex(i,j)] = k;
    });
}

// --------- PETSc interop (uses your PETScVector wrapper) ---------

void Grid2D::packFieldToPETSc(const std::string& fieldName, PETScVector& v) const {
    const auto it = fields_.find(fieldName);
    assert(it != fields_.end() && "Field not found");
    const auto& F = it->second;

    // v must already be created with global size = numCells()
    // We use VecSetValues with ADD/INSERT? The wrapper has setValue/assemble.
    // Simpler: set by indices [0..N-1].
    v.set(0.0);
    for (std::size_t I = 0; I < F.size(); ++I)
        v.setValue(static_cast<PetscInt>(I), static_cast<PetscScalar>(F[I]), INSERT_VALUES);
    v.assemble();
}

void Grid2D::unpackFieldFromPETSc(const PETScVector& v, const std::string& fieldName) {
    auto& F = field(fieldName); // creates if missing
    F.resize(numCells());

    // Pull values [0..N-1]
    const std::size_t N = F.size();
    std::vector<PetscInt> idx(N);
    for (std::size_t I=0; I<N; ++I) idx[I] = static_cast<PetscInt>(I);
    std::vector<PetscScalar> vals(N);
    // We rely on your PETScVector::raw() + VecGetValues in your project;
    // doing it directly here to keep dependency minimal:

    Vec rv = v.raw();
    PetscErrorCode ierr = VecGetValues(rv, static_cast<PetscInt>(N), idx.data(), vals.data());
    (void)ierr; // in your project, wrap with PetscCallAbort
    for (std::size_t I=0; I<N; ++I) F[I] = static_cast<double>(vals[I]);
}

// separable exponential covariance with unit variance (sill = 1)
static inline double cov_exp_sep(double dx, double dy, double lx, double ly) {
    // Guard tiny length scales
    const double eps = 1e-15;
    lx = (lx > eps ? lx : eps);
    ly = (ly > eps ? ly : eps);
    return std::exp(-std::sqrt(std::pow(dx,2)/pow(lx,2) + std::pow(dy,2)/pow(ly,2)));
}

// metric consistent with the covariance for nearest-neighbor sorting
static inline double metric_sep(double dx, double dy, double lx, double ly) {
    const double eps = 1e-15;
    lx = (lx > eps ? lx : eps);
    ly = (ly > eps ? ly : eps);
    return std::pow(dx,2)/pow(lx,2) + std::pow(dy,2)/pow(ly,2);
}

#include "grid.h"
#include <armadillo>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <algorithm>
#include <random>
#include <chrono>

// ---- helper already provided earlier (member) ----
// Grid2D::NeighborSet Grid2D::gatherNeighbors(...)
// (Use the version from my previous message; it enforces "same-row if exists".)

void Grid2D::makeGaussianFieldSGS(const std::string& name,
                                  double lx, double ly,
                                  int nneigh,
                                  unsigned long seed,
                                  double nugget,
                                  int max_ring,
                                  double tol_var0)
{
    // --- guards ---
    if (nx_ <= 0 || ny_ <= 0) throw std::runtime_error("SGS: empty grid");
    if (nneigh < 0) nneigh = 0;
    if (lx <= 0.0 || ly <= 0.0) throw std::runtime_error("SGS: lx,ly must be > 0");

    // --- ensure field storage ---
    auto& F = fields_[name];
    F.assign(static_cast<std::size_t>(nx_)*ny_, 0.0);

    // --- known bitmap ---
    std::vector<unsigned char> known(F.size(), 0);

    // --- RNGs ---
    gsl_rng* grng = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(grng, seed ? seed : 12345UL);

    std::mt19937_64 path_rng(seed ? seed ^ 0x9e3779b97f4a7c15ULL : 0xC001D00D);
    std::uniform_int_distribution<int> Ui(0, nx_ - 1), Uj(0, ny_ - 1);

    // --- index helpers / coordinates ---
    auto I  = [&](int i,int j)->std::size_t { return static_cast<std::size_t>(j)*nx_ + i; };
    auto xy = [&](int i,int j,double& x,double& y){ cellCenter(i,j,x,y); };

    // covariance (anisotropic exponential, Euclidean metric)
    auto cov_exp_sep = [&](double dx, double dy)->double {
        const double rx = dx / lx;
        const double ry = dy / ly;
        const double r  = std::sqrt(rx*rx + ry*ry);
        return std::exp(-r);
    };

    // --- simulation path: random permutation of all cells ---
    std::vector<std::size_t> order(F.size());
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), path_rng);

    // --- seed the first site with N(0,1) ---
    {
        std::size_t s0 = order[0];
        F[s0] = gsl_ran_gaussian(grng, 1.0);
        known[s0] = 1;
    }

    // --- iterate remaining sites ---
    for (std::size_t t = 1; t < order.size(); ++t) {
        const std::size_t s   = order[t];
        const int it = static_cast<int>(s % nx_);
        const int jt = static_cast<int>(s / nx_);

        // gather neighbors (determined cells) near (it,jt)
        NeighborSet nbrs = gatherNeighbors(it, jt, nneigh, lx, ly, max_ring, known, /*ensure_same_row=*/true);
        const int m = static_cast<int>(nbrs.idx.size());

        double xt, yt; xy(it, jt, xt, yt);

        double mu = 0.0, sigma2 = 1.0;

        if (m == 0) {
            // No conditioning points yet (should only happen very early)
            mu = 0.0; sigma2 = 1.0;
        } else {
            // Build K (m×m), k (m), z (m)
            CMatrix_arma K(m, m);
            CVector_arma k(m);
            CVector_arma z(m);

            for (int a = 0; a < m; ++a) {
                const std::size_t sa = nbrs.idx[a];
                const int ia = static_cast<int>(sa % nx_), ja = static_cast<int>(sa / nx_);
                double xa, ya; xy(ia, ja, xa, ya);

                z(a) = F[sa];
                k(a) = cov_exp_sep(xa - xt, ya - yt);

                for (int b = 0; b < m; ++b) {
                    const std::size_t sb = nbrs.idx[b];
                    const int ib = static_cast<int>(sb % nx_), jb = static_cast<int>(sb / nx_);
                    double xb, yb; xy(ib, jb, xb, yb);
                    K(a,b) = cov_exp_sep(xa - xb, ya - yb);
                }
            }

            if (nugget > 0.0) {
                for (int a = 0; a < m; ++a) K(a,a) += nugget;
            }

            // Solve K w = k   (avoid forming K^{-1})
            arma::vec w;
            bool ok = arma::solve(w, K, k, arma::solve_opts::fast + arma::solve_opts::likely_sympd);
            if (!ok) {
                // small fallback jitter if needed
                arma::mat K2 = K;
                for (int a = 0; a < m; ++a) K2(a,a) += (nugget > 0.0 ? nugget : 1e-12);
                ok = arma::solve(w, K2, k, arma::solve_opts::fast + arma::solve_opts::likely_sympd);
                if (!ok) throw std::runtime_error("SGS: solve failed (K nearly singular)");
            }

            mu     = dotproduct(w, z);
            sigma2 = std::max(0.0, 1.0 - dotproduct(k, w));  // C(0)=1 for standardized field
        }

        // Draw (or clamp)
        double val;
        if (sigma2 < tol_var0) {
            val = mu;  // deterministic if variance is (near) zero
        } else {
            const double stddev = std::sqrt(sigma2);
            val = mu + stddev * gsl_ran_gaussian(grng, 1.0);
        }

        F[s] = val;
        known[s] = 1;
    }

    gsl_rng_free(grng);
}


void Grid2D::writeNamedMatrix(const std::string& name, ArrayKind kind,
                              const std::string& filename,
                              char delimiter, int precision,
                              bool include_header, bool flipY) const
{
    const std::vector<double>* src = nullptr;
    int rows = 0, cols = 0;

    switch (kind) {
    case ArrayKind::Cell: {
        auto it = fields_.find(name);
        if (it == fields_.end()) throw std::runtime_error("cell field not found: " + name);
        src = &it->second;
        rows = ny_; cols = nx_;
        if (src->size() != static_cast<std::size_t>(rows * cols))
            throw std::runtime_error("size mismatch for field '" + name + "'");
    } break;

    case ArrayKind::Fx: { // vertical faces: rows=ny, cols=nx+1
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("flux not found: " + name);
        src = &it->second;
        rows = ny_; cols = nx_ + 1;
        if (src->size() != static_cast<std::size_t>(rows * cols))
            throw std::runtime_error("size mismatch for Fx '" + name + "' (expect ny*(nx+1))");
    } break;

    case ArrayKind::Fy: { // horizontal faces: rows=ny+1, cols=nx
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("flux not found: " + name);
        src = &it->second;
        rows = ny_ + 1; cols = nx_;
        if (src->size() != static_cast<std::size_t>(rows * cols))
            throw std::runtime_error("size mismatch for Fy '" + name + "' (expect (ny+1)*nx)");
    } break;
    }

    writeMatrixRaw(*src, rows, cols, name, filename, delimiter, precision, include_header, flipY);
}

void Grid2D::writeNamedMatrixAuto(const std::string& name,
                                  const std::string& filename,
                                  char delimiter,
                                  int precision,
                                  bool include_header,
                                  bool flipY) const
{
    // --- Check for cell field ---
    auto itF = fields_.find(name);
    if (itF != fields_.end()) {
        const auto& f = itF->second;
        if (f.size() != static_cast<std::size_t>(nx_ * ny_))
            throw std::runtime_error("field '" + name + "' size mismatch (expected nx*ny)");
        writeMatrixRaw(f, ny_, nx_, name, filename, delimiter, precision,
                       include_header, flipY, Grid2D::ArrayKind::Cell);
        return;
    }

    // --- Check for flux ---
    auto itX = fluxes_.find(name);
    if (itX != fluxes_.end()) {
        const auto& f = itX->second;
        const std::size_t sz = f.size();

        if (sz == FxSize()) {
            // Fx = ny rows, nx+1 cols
            if (sz != static_cast<std::size_t>((nx_+1)*ny_))
                throw std::runtime_error("flux '" + name + "' Fx size mismatch");
            writeMatrixRaw(f, ny_, nx_+1, name, filename, delimiter, precision,
                           include_header, flipY, Grid2D::ArrayKind::Fx);
            return;
        }
        if (sz == FySize()) {
            // Fy = ny+1 rows, nx cols
            if (sz != static_cast<std::size_t>(nx_*(ny_+1)))
                throw std::runtime_error("flux '" + name + "' Fy size mismatch");
            writeMatrixRaw(f, ny_+1, nx_, name, filename, delimiter, precision,
                           include_header, flipY, Grid2D::ArrayKind::Fy);
            return;
        }

        throw std::runtime_error("flux '" + name + "' unexpected size = " +
                                 std::to_string(sz));
    }

    throw std::runtime_error("'" + name + "' not found in fields or fluxes");
}


void Grid2D::writeMatrixRaw(const std::vector<double>& data,
                            int rows, int cols,
                            const std::string& name,
                            const std::string& filename,
                            char delimiter,
                            int precision,
                            bool include_header,
                            bool flipY,
                            ArrayKind kind) const
{
    if (rows <= 0 || cols <= 0)
        throw std::runtime_error("writeMatrixRaw: nonpositive rows/cols");
    if (static_cast<std::size_t>(rows) * static_cast<std::size_t>(cols) != data.size())
        throw std::runtime_error("writeMatrixRaw: size mismatch for '" + name + "'");

    std::ofstream ofs(filename, std::ios::out | std::ios::trunc);
    if (!ofs) throw std::runtime_error("writeMatrixRaw: cannot open '" + filename + "'");

    if (include_header) {
        ofs << "# name=" << name
            << " kind=matrix"
            << " nx=" << nx_ << " ny=" << ny_
            << " Lx=" << std::setprecision(17) << Lx_
            << " Ly=" << std::setprecision(17) << Ly_
            << " dx=" << dx_ << " dy=" << dy_ << "\n";
    }

    ofs << std::setprecision(precision) << std::scientific;

    auto idxRC = [&](int r, int c) -> std::size_t {
        switch (kind) {
        case ArrayKind::Cell: return static_cast<std::size_t>(r)*nx_ + c;
        case ArrayKind::Fx:   return static_cast<std::size_t>(r)*(nx_+1) + c;
        case ArrayKind::Fy:   return static_cast<std::size_t>(r)*nx_ + c;
        default: throw std::runtime_error("Unknown ArrayKind in writeMatrixRaw");
        }
    };

    if (!flipY) {
        for (int r = 0; r < rows; ++r) {
            for (int c = 0; c < cols; ++c) {
                ofs << data[idxRC(r,c)];
                if (c + 1 < cols) ofs << delimiter;
            }
            ofs << '\n';
        }
    } else {
        for (int r = rows-1; r >= 0; --r) {
            for (int c = 0; c < cols; ++c) {
                ofs << data[idxRC(r,c)];
                if (c + 1 < cols) ofs << delimiter;
            }
            ofs << '\n';
        }
    }

    ofs.flush();
    if (!ofs) throw std::runtime_error("writeMatrixRaw: write failed for '" + filename + "'");
}


#ifdef GRID_USE_VTK

static void FillVTKCellArray(vtkDoubleArray* arr,
                             const std::vector<double>& data,
                             int cx, int cy, bool flipY)
{
    arr->SetNumberOfComponents(1);
    vtkIdType nT = static_cast<vtkIdType>(cx) * static_cast<vtkIdType>(cy);
    arr->SetNumberOfTuples(nT);

    vtkIdType id = 0;
    if (!flipY) {
        for (int j = 0; j < cy; ++j) {
            const std::size_t off = static_cast<std::size_t>(j) * cx;
            for (int i = 0; i < cx; ++i, ++id)
                arr->SetValue(id, data[off + i]);
        }
    } else {
        for (int j = cy - 1; j >= 0; --j) {
            const std::size_t off = static_cast<std::size_t>(j) * cx;
            for (int i = 0; i < cx; ++i, ++id)
                arr->SetValue(id, data[off + i]);
        }
    }
}

void Grid2D::writeNamedVTI(const std::string& name,
                           ArrayKind kind,
                           const std::string& filename,
                           const std::string& arrayName,
                           bool flipY) const
{
    // Select source and cell grid size
    const std::vector<double>* src = nullptr;
    int cellsX = 0, cellsY = 0;

    switch (kind) {
    case ArrayKind::Cell: {
        auto it = fields_.find(name);
        if (it == fields_.end()) throw std::runtime_error("Field not found: " + name);
        src = &it->second;
        cellsX = nx_; cellsY = ny_;
        if (src->size() != static_cast<std::size_t>(cellsX * cellsY))
            throw std::runtime_error("Field size mismatch for " + name);
    } break;

    case ArrayKind::Fx: {
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("Flux not found: " + name);
        src = &it->second;
        cellsX = nx_ + 1; cellsY = ny_;
        if (src->size() != static_cast<std::size_t>(cellsX * cellsY))
            throw std::runtime_error("Fx size mismatch for " + name);
    } break;

    case ArrayKind::Fy: {
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("Flux not found: " + name);
        src = &it->second;
        cellsX = nx_; cellsY = ny_ + 1;
        if (src->size() != static_cast<std::size_t>(cellsX * cellsY))
            throw std::runtime_error("Fy size mismatch for " + name);
    } break;
    }

    // Points = cells + 1 (inclusive extents in POINT indices)
    const int ptsX = cellsX + 1;
    const int ptsY = cellsY + 1;

    auto img = vtkSmartPointer<vtkImageData>::New();
    img->SetOrigin(0.0, 0.0, 0.0);
    img->SetSpacing(dx_, dy_, 1.0);
    // Extent is inclusive in POINTS: to get ptsX points, use 0..ptsX-1
    img->SetExtent(0, ptsX - 1, 0, ptsY - 1, 0, 0);

    auto arr = vtkSmartPointer<vtkDoubleArray>::New();
    arr->SetName(arrayName.empty() ? name.c_str() : arrayName.c_str());
    FillVTKCellArray(arr, *src, cellsX, cellsY, flipY);
    img->GetCellData()->SetScalars(arr);

    auto w = vtkSmartPointer<vtkXMLImageDataWriter>::New();
    w->SetFileName(filename.c_str());
    w->SetInputData(img);
    // Force ASCII to avoid any binary/appended encoding issues:
    w->SetDataModeToAscii();
    // (Optional) w->EncodeAppendedDataOff(); // not used in ASCII mode
    if (w->Write() == 0) {
        throw std::runtime_error("VTK failed to write: " + filename);
    }
}

void Grid2D::writeNamedVTI_Auto(const std::string& name,
                                const std::string& filename,
                                const std::string& arrayName,
                                bool flipY) const
{
    auto itF = fields_.find(name);
    if (itF != fields_.end()) {
        if (itF->second.size() != static_cast<std::size_t>(nx_ * ny_))
            throw std::runtime_error("Field size mismatch for " + name);
        writeNamedVTI(name, ArrayKind::Cell, filename, arrayName, flipY);
        return;
    }
    auto itX = fluxes_.find(name);
    if (itX != fluxes_.end()) {
        const auto sz = itX->second.size();
        if (sz == FxSize()) { writeNamedVTI(name, ArrayKind::Fx, filename, arrayName, flipY); return; }
        if (sz == FySize()) { writeNamedVTI(name, ArrayKind::Fy, filename, arrayName, flipY); return; }
        throw std::runtime_error("Flux '"+name+"' has unexpected size");
    }
    throw std::runtime_error("Name '"+name+"' not found in fields or fluxes");
}
#endif // GRID_USE_VTK


Grid2D::NeighborSet Grid2D::gatherNeighbors(int it, int jt,
                                            int nneigh,
                                            double lx, double ly,
                                            int max_ring,
                                            const std::vector<unsigned char>& known,
                                            bool ensure_same_row) const
{
    NeighborSet out;
    if (nneigh <= 0) return out;

    // metric consistent with your covariance (monotone in sqrt'd version)
    auto metric_sep = [&](double dx, double dy) -> double {
        const double eps = 1e-15;
        lx = (lx > eps ? lx : eps);
        ly = (ly > eps ? ly : eps);
        return (dx*dx)/(lx*lx) + (dy*dy)/(ly*ly);
    };

    // helpers
    auto I  = [&](int i,int j) -> std::size_t { return static_cast<std::size_t>(j)*nx_ + i; };
    auto xy = [&](int i,int j, double& x,double& y){ cellCenter(i,j,x,y); };

    const int ring_cap = (max_ring > 0 ? max_ring : std::max(nx_, ny_));

    double xt, yt; xy(it, jt, xt, yt);

    std::vector<std::size_t> cand;
    cand.reserve(std::min(nneigh*4, nx_*ny_)); // heuristic

    auto push_if_known = [&](int ii, int jj) {
        const std::size_t s = I(ii, jj);
        if (known[s]) cand.push_back(s);
    };

    // Does the target row contain any known cells at all?
    auto row_has_known = [&]()->bool{
        for (int ii = 0; ii < nx_; ++ii) if (known[I(ii,jt)]) return true;
        return false;
    }();

    auto col_has_known = [&]()->bool {
        for (int jj = 0; jj < ny_; ++jj) {
            if (known[I(it, jj)]) return true;
        }
        return false;
    }();

    auto has_same_row_in = [&](const std::vector<std::size_t>& v)->bool{
        for (auto s : v) { int ii = s % nx_, jj = s / nx_; if (jj == jt) return true; }
        return false;
    };

    auto has_same_col_in = [&](const std::vector<std::size_t>& v)->bool{
        for (auto s : v) { int ii = s % nx_, jj = s / nx_; if (ii == it) return true; }
        return false;
    };

    // Expand rings; do NOT break merely on count—also ensure same-row presence if required
    for (int r = 1; r <= ring_cap; ++r) {
        const int i0 = std::max(0, it - r), i1 = std::min(nx_-1, it + r);
        const int j0 = std::max(0, jt - r), j1 = std::min(ny_-1, jt + r);

        // top and bottom edges
        for (int i=i0; i<=i1; ++i) push_if_known(i, j0);
        if (j1 != j0) for (int i=i0; i<=i1; ++i) push_if_known(i, j1);

        // left and right edges (interior only)
        for (int j=j0+1; j<=j1-1; ++j) push_if_known(i0, j);
        if (i1 != i0) for (int j=j0+1; j<=j1-1; ++j) push_if_known(i1, j);

        // stop once we have enough AND (if needed) a same-row candidate
        if ((int)cand.size() >= nneigh) {
            bool ok_row = !ensure_same_row || !row_has_known || has_same_row_in(cand);
            bool ok_col = !ensure_same_row || !col_has_known || has_same_col_in(cand);
            if (ok_row && ok_col)
                break;
        }
    }

    // De-duplicate (ring expansion won’t normally dup within a ring, but safe)
    std::sort(cand.begin(), cand.end());
    cand.erase(std::unique(cand.begin(), cand.end()), cand.end());

    if (cand.empty()) return out;

    // Compute distances once
    std::vector<double> dist(cand.size());
    for (std::size_t k=0; k<cand.size(); ++k) {
        int ii = cand[k] % nx_, jj = cand[k] / nx_;
        double x,y; xy(ii,jj,x,y);
        dist[k] = metric_sep(x - xt, y - yt);
    }

    // Keep true top-n by metric (partial select over an index indirection)
    if ((int)cand.size() > nneigh) {
        std::vector<std::size_t> idx(cand.size());
        std::iota(idx.begin(), idx.end(), 0);
        auto cmp = [&](std::size_t a, std::size_t b){ return dist[a] < dist[b]; };
        std::nth_element(idx.begin(), idx.begin()+nneigh, idx.end(), cmp);

        NeighborSet sel;
        sel.idx.reserve(nneigh);
        sel.dist.reserve(nneigh);
        for (int k=0; k<nneigh; ++k) {
            sel.idx.push_back(cand[idx[k]]);
            sel.dist.push_back(dist[idx[k]]);
        }
        return sel;
    } else {
        out.idx = std::move(cand);
        out.dist = std::move(dist);
        return out;
    }
}

static inline double harm(double a, double b) {
    // harmonic average, guarding zeros
    if (a <= 0 && b <= 0) return 0.0;
    if (a <= 0) return b;
    if (b <= 0) return a;
    return 2.0*a*b/(a+b);
}


void Grid2D::DarcySolve(double H_west, double H_east, const std::string &kx_field, const std::string &ky_field, const char* ksp_prefix)
{
    if (!hasField(kx_field) || !hasField(ky_field))
        throw std::runtime_error("DarcySolve: missing Kx and/or Ky fields");
    const auto& Kx = field(kx_field);  // size nx*ny
    const auto& Ky = field(ky_field);  // size nx*ny

    const int NX = nx(), NY = ny();
    const double DX = dx(), DY = dy();

    // FV transmissibility scalings on rectangles:
    //   T_x(face) = Kx_face * (DY/DX)
    //   T_y(face) = Ky_face * (DX/DY)
    const double sx = DY / DX;
    const double sy = DX / DY;

    auto I = [&](int i,int j)->PetscInt { return static_cast<PetscInt>(j*NX + i); };
    auto kx_at = [&](int i,int j)->double { return Kx[static_cast<std::size_t>(j)*NX + i]; };
    auto ky_at = [&](int i,int j)->double { return Ky[static_cast<std::size_t>(j)*NX + i]; };

    const PetscInt N = static_cast<PetscInt>(NX*NY);
    PETScMatrix A(N, N, /*nzPerRow=*/5);
    PETScVector b(N); b.set(0.0);

    PetscInt Istart=0, Iend=0;
    A.ownershipRange(Istart, Iend);

    for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
        const int j = static_cast<int>(Irow / NX);
        const int i = static_cast<int>(Irow - j*NX);

        double diag = 0.0;
        double rhs  = 0.0;

        // ---- X faces ----
        if (i == 0) {
            // West boundary: Dirichlet at x=0 -> half-cell face to boundary.
            // Transmissibility from cell center to boundary:
            //   T_W^D = Kx(i,j) * DY / (DX/2) = 2*Kx(i,j)*(DY/DX) = 2*Kx*sx
            const double TWD = 2.0 * kx_at(i,j) * sx;
            diag += TWD * 1.0;                 // contributes 1*TWD on the diagonal twice (see below)
            rhs  += TWD * H_west * 1.0;        // RHS gets 1*TWD*H_west twice


            // East interior face
            const int iE = i+1;
            const double kxE = harm(kx_at(i,j), kx_at(iE,j));
            const double TE  = kxE * sx;
            diag += TE;
            const PetscInt colE = I(iE,j);
            A.setValue(Irow, colE, -TE, ADD_VALUES);

        } else if (i == NX-1) {
            // East boundary: Dirichlet at x=DX -> half-cell face
            const double TED = 2.0 * kx_at(i,j) * sx;
            diag += TED;
            rhs  += TED * H_east;

            // West interior face
            const int iW = i-1;
            const double kxW = harm(kx_at(i,j), kx_at(iW,j));
            const double TW  = kxW * sx;
            diag += TW;
            const PetscInt colW = I(iW,j);
            A.setValue(Irow, colW, -TW, ADD_VALUES);


        } else {
            // Interior in x: both west and east faces exist
            const int iW = i-1, iE = i+1;
            const double kxW = harm(kx_at(i,j), kx_at(iW,j));
            const double kxE = harm(kx_at(i,j), kx_at(iE,j));
            const double TW  = kxW * sx;
            const double TE  = kxE * sx;

            diag += TW + TE;

            const PetscInt cols[2] = { I(iW,j), I(iE,j) };
            const PetscScalar vals[2] = { -TW, -TE };
            A.setValues(1, &Irow, 2, cols, vals, ADD_VALUES);
        }

        // ---- Y faces (no-flux top/bottom => omit exterior faces) ----
        if (j > 0) {
            const int jS = j-1;
            const double kyS = harm(ky_at(i,j), ky_at(i,jS));
            const double TS  = kyS * sy;
            diag += TS;
            const PetscInt colS = I(i,jS);
            A.setValue(Irow, colS, -TS, ADD_VALUES);


        }
        if (j < NY-1) {
            const int jN = j+1;
            const double kyN = harm(ky_at(i,j), ky_at(i,jN));
            const double TN  = kyN * sy;
            diag += TN;
            const PetscInt colN = I(i,jN);
            A.setValue(Irow, colN, -TN, ADD_VALUES);

        }

        // finalize diagonal & RHS for this row
        A.setValue(Irow, Irow, diag, ADD_VALUES);
        if (rhs != 0.0)
            b.setValue(Irow, rhs, ADD_VALUES);
    }

    A.assemble();
    b.assemble();

    PetscCallAbort(PETSC_COMM_WORLD, MatSetOption(A.raw(), MAT_SPD, PETSC_TRUE));
    PetscCallAbort(PETSC_COMM_WORLD, MatSetOption(A.raw(), MAT_SYMMETRIC, PETSC_TRUE));
    PetscCallAbort(PETSC_COMM_WORLD, MatSetOption(A.raw(), MAT_SYMMETRY_ETERNAL, PETSC_TRUE));

    PETScVector h = (ksp_prefix ? A.solveNew(b, ksp_prefix) : (A / b));

    // --- store head field ---
    auto& HEAD = field("head");
    HEAD.assign(static_cast<std::size_t>(NX)*NY, 0.0);
    {
        PetscInt Istart=0, Iend=0;
        A.ownershipRange(Istart, Iend);
        for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
            PetscScalar v;
            PetscCallAbort(PETSC_COMM_WORLD, VecGetValues(h.raw(), 1, &Irow, &v));
            HEAD[static_cast<std::size_t>(Irow)] = static_cast<double>(v);
        }
    }

    // --- compute fluxes (unchanged; consistent with BCs) ---
    auto& QX = flux("qx"); QX.assign(FxSize(), 0.0);
    auto& QY = flux("qy"); QY.assign(FySize(), 0.0);
    auto head_at = [&](int i,int j)->double { return HEAD[static_cast<std::size_t>(j)*NX + i]; };

    // --- vertical faces (QX) ---
    for (int j=0; j<NY; ++j) {
        // Left boundary face (Dirichlet head at west boundary)
        {
            const int i = 0;
            const double kface = kx_at(i,j);
            const double grad  = (head_at(i,j) - H_west) / (0.5*DX);
            QX[FxIndex(0, j)] = -kface * grad;
        }

        // Interior vertical faces
        for (int i=1; i<NX; ++i) {  // strictly < NX
            const double kface = harm(kx_at(i-1,j), kx_at(i,j));
            const double grad  = (head_at(i,j) - head_at(i-1,j)) / DX;
            QX[FxIndex(i, j)] = -kface * grad;
        }

        // Right boundary face (Dirichlet head at east boundary)
        {
            const int i = NX-1;
            const double kface = kx_at(i,j);
            const double grad  = (H_east - head_at(i,j)) / (0.5*DX);
            QX[FxIndex(NX, j)] = -kface * grad;
        }
    }

    // --- horizontal faces (QY) ---
    // --- horizontal faces (QY) ---
    for (int i=0; i<NX; ++i) {
        // Interior horizontal faces
        for (int j=1; j<NY; ++j) {
            const double kface = harm(ky_at(i,j-1), ky_at(i,j));
            const double grad  = (head_at(i,j) - head_at(i,j-1)) / DY;
            QY[FyIndex(i, j)] = -kface * grad;
        }
    }

    // Enforce no-flux at boundaries AFTER filling everything
    for (int i=0; i<NX; ++i) {
        QY[FyIndex(i, 0)]  = 0.0;   // bottom boundary
        QY[FyIndex(i, NY)] = 0.0;   // top boundary
    }

}

void Grid2D::createExponentialField(const std::string& inputFieldName,
                            double a, double b,
                            const std::string& outputFieldName) {
    auto it = fields_.find(inputFieldName);
    if (it == fields_.end()) {
        throw std::runtime_error("Input field not found: " + inputFieldName);
    }

    const std::vector<double>& input = it->second;
    std::vector<double> output;
    output.reserve(input.size());

    for (double x : input) {
        output.push_back(std::exp(a * x + b));
    }

    // Overwrite if the output field already exists
    fields_[outputFieldName] = std::move(output);
}

TimeSeries<double> Grid2D::toSeries(const std::string& inputFieldName) const {
    auto it = fields_.find(inputFieldName);
    if (it == fields_.end()) {
        throw std::runtime_error("Input field not found: " + inputFieldName);
    }

    const std::vector<double>& input = it->second;
    TimeSeries<double> output;


    int counter = 0;
    for (double x : input) {
        output.append(counter, x);
    }

    return output;

}

void Grid2D::assignFromTimeSeries(
    const TimeSeries<double>& ts,
    const std::string& fieldName,
    ArrayKind kind
    )
{
    std::size_t expectedSize = 0;
    switch (kind) {
    case ArrayKind::Cell:
        expectedSize = static_cast<std::size_t>(nx_) * ny_;
        break;
    case ArrayKind::Fx:
        expectedSize = static_cast<std::size_t>(nx_ + 1) * ny_;
        break;
    case ArrayKind::Fy:
        expectedSize = static_cast<std::size_t>(nx_) * (ny_ + 1);
        break;
    default:
        throw std::runtime_error("assignFromTimeSeries: invalid ArrayKind");
    }

    if (ts.size() != expectedSize) {
        throw std::runtime_error(
            "assignFromTimeSeries: size mismatch (ts.size=" +
            std::to_string(ts.size()) + ", expected=" +
            std::to_string(expectedSize) + ")"
            );
    }

    std::vector<double>* target = nullptr;

    if (kind == ArrayKind::Cell) {
        auto& f = fields_[fieldName];
        f.resize(expectedSize);
        target = &f;
    } else {
        auto& f = flux(fieldName);
        f.resize(expectedSize);
        target = &f;
    }

    for (std::size_t i = 0; i < expectedSize; ++i) {
        (*target)[i] = ts[i].c;   // take the “c” values
    }
}

double Grid2D::interpolate(const std::string& name, ArrayKind kind,
                           double x, double y, bool clamp) const
{
    if (nonuniformY_)
        throw std::runtime_error("Grid2D::interpolate: not implemented for a non-uniform y-grid "
                                  "(setNonuniformYNodes was called); use getFieldValueAt/getAverageAlongY instead");

    const double Lx = nx_ * dx_;
    const double Ly = ny_ * dy_;

    auto clamp01 = [](double v, double lo, double hi) {
        return (v < lo ? lo : (v > hi ? hi : v));
    };

    // Clamp or reject outside-domain queries
    if (clamp) {
        x = clamp01(x, 0.0, Lx);
        y = clamp01(y, 0.0, Ly);
    } else {
        if (x < 0.0 || x > Lx || y < 0.0 || y > Ly)
            throw std::out_of_range("interpolate(): (x,y) outside domain");
    }

    // Accessors
    auto const& A_cell = (kind == ArrayKind::Cell) ? field(name)
                         : (kind == ArrayKind::Fx)  ? flux(name)
                                                   :                            flux(name); // Fy also in flux()
    // indexers
    auto idx_cell = [&](int i,int j) -> std::size_t {
        return static_cast<std::size_t>(j)*nx_ + static_cast<std::size_t>(i);
    };
    auto idx_fx = [&](int i,int j) -> std::size_t { // (nx+1)*ny
        return static_cast<std::size_t>(j)*(nx_+1) + static_cast<std::size_t>(i);
    };
    auto idx_fy = [&](int i,int j) -> std::size_t { // nx*(ny+1)
        return static_cast<std::size_t>(j)*nx_ + static_cast<std::size_t>(i);
    };

    // Bilinear helper
    auto bilerp = [](double v00, double v10, double v01, double v11,
                     double sx, double sy) -> double {
        // sx,sy in [0,1]; (0,0)=lower-left, (1,1)=upper-right
        const double vx0 = v00*(1.0 - sx) + v10*sx;
        const double vx1 = v01*(1.0 - sx) + v11*sx;
        return vx0*(1.0 - sy) + vx1*sy;
    };

    // Compute discrete coordinates and neighbors per kind
    if (kind == ArrayKind::Cell) {
        // logical coords in cell-center lattice
        double xi = x / dx_ - 0.5;          // i + frac; cell centers
        double yi = y / dy_ - 0.5;          // j + frac

        // For bilinear, base index must allow +1 neighbor
        int i0 = static_cast<int>(std::floor(xi));
        int j0 = static_cast<int>(std::floor(yi));

        // Clamp to interior so i1<=nx_-1, j1<=ny_-1
        i0 = std::max(0, std::min(nx_ - 2, i0));
        j0 = std::max(0, std::min(ny_ - 2, j0));

        const int i1 = i0 + 1;
        const int j1 = j0 + 1;

        const double sx = xi - i0;          // in [0,1]
        const double sy = yi - j0;

        const double v00 = field(name)[idx_cell(i0, j0)];
        const double v10 = field(name)[idx_cell(i1, j0)];
        const double v01 = field(name)[idx_cell(i0, j1)];
        const double v11 = field(name)[idx_cell(i1, j1)];

        return bilerp(v00, v10, v01, v11, sx, sy);
    }
    else if (kind == ArrayKind::Fx) {
        // vertical faces at x = i*dx (i=0..nx_), y = (j+0.5)dy (j=0..ny_-1)
        double ui = x / dx_;                // face index i with fractional
        double vj = y / dy_ - 0.5;          // row index j (cell-centered in y)

        // Base indices: i in [0..nx_-1] so i+1 exists; j in [0..ny_-2] so j+1 exists
        int i0 = static_cast<int>(std::floor(ui));
        int j0 = static_cast<int>(std::floor(vj));

        i0 = std::max(0, std::min(nx_ - 1, i0));    // note: faces go to nx_, but for bilinear we keep base <= nx_-1
        j0 = std::max(0, std::min(ny_ - 2, j0));

        const int i1 = std::min(nx_, i0 + 1);       // neighbor face to the right; clamp at nx_
        const int j1 = j0 + 1;

        const double sx = ui - i0;                  // [0,1]
        const double sy = vj - j0;

        const auto& FX = flux(name);                // (nx_+1)*ny_
        const double v00 = FX[idx_fx(i0, j0)];
        const double v10 = FX[idx_fx(i1, j0)];
        const double v01 = FX[idx_fx(i0, j1)];
        const double v11 = FX[idx_fx(i1, j1)];

        return bilerp(v00, v10, v01, v11, sx, sy);
    }
    else { // ArrayKind::Fy
        // horizontal faces at x = (i+0.5)dx (i=0..nx_-1), y = j*dy (j=0..ny_)
        double ui = x / dx_ - 0.5;          // column index i (cell-centered in x)
        double vj = y / dy_;                // face row j with fractional

        int i0 = static_cast<int>(std::floor(ui));
        int j0 = static_cast<int>(std::floor(vj));

        i0 = std::max(0, std::min(nx_ - 2, i0));
        j0 = std::max(0, std::min(ny_ - 1, j0));    // base <= ny_-1

        const int i1 = i0 + 1;
        const int j1 = std::min(ny_, j0 + 1);

        const double sx = ui - i0;
        const double sy = vj - j0;

        const auto& FY = flux(name);                // nx_*(ny_+1)
        const double v00 = FY[idx_fy(i0, j0)];
        const double v10 = FY[idx_fy(i1, j0)];
        const double v01 = FY[idx_fy(i0, j1)];
        const double v11 = FY[idx_fy(i1, j1)];

        return bilerp(v00, v10, v01, v11, sx, sy);
    }
}

double Grid2D::fieldMean(const std::string& name, ArrayKind kind) const
{
    const std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        A = &field(name);
        N = static_cast<std::size_t>(nx_) * ny_;
    } else if (kind == ArrayKind::Fx) {
        A = &flux(name);
        N = static_cast<std::size_t>(nx_ + 1) * ny_;
    } else { // ArrayKind::Fy
        A = &flux(name);
        N = static_cast<std::size_t>(nx_) * (ny_ + 1);
    }

    double sum = 0.0;
    for (std::size_t i = 0; i < N; ++i)
        sum += (*A)[i];

    return (N > 0 ? sum / static_cast<double>(N) : 0.0);
}

double Grid2D::fieldStdDev(const std::string& name, ArrayKind kind) const
{
    const std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        A = &field(name);
        N = static_cast<std::size_t>(nx_) * ny_;
    } else if (kind == ArrayKind::Fx) {
        A = &flux(name);
        N = static_cast<std::size_t>(nx_ + 1) * ny_;
    } else { // ArrayKind::Fy
        A = &flux(name);
        N = static_cast<std::size_t>(nx_) * (ny_ + 1);
    }

    if (N == 0) return 0.0;

    // First pass: mean
    double mean = 0.0;
    for (std::size_t i = 0; i < N; ++i)
        mean += (*A)[i];
    mean /= static_cast<double>(N);

    // Second pass: variance
    double var = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        double d = (*A)[i] - mean;
        var += d * d;
    }
    var /= static_cast<double>(N);

    return std::sqrt(var);
}

void Grid2D::normalizeField(const std::string& name, ArrayKind kind, double a, double b)
{
    if (b == 0.0)
        throw std::runtime_error("normalizeField: divisor b cannot be zero");

    std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        A = &field(name);
        N = static_cast<std::size_t>(nx_) * ny_;
    } else if (kind == ArrayKind::Fx) {
        A = &flux(name);
        N = static_cast<std::size_t>(nx_ + 1) * ny_;
    } else { // ArrayKind::Fy
        A = &flux(name);
        N = static_cast<std::size_t>(nx_) * (ny_ + 1);
    }

    for (std::size_t i = 0; i < N; ++i)
        (*A)[i] = ((*A)[i] - a) / b;
}

void Grid2D::normalizeField(const std::string& name, ArrayKind kind)
{
    double a = fieldMean(name, kind);
    double b = fieldStdDev(name,kind);

    std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        A = &field(name);
        N = static_cast<std::size_t>(nx_) * ny_;
    } else if (kind == ArrayKind::Fx) {
        A = &flux(name);
        N = static_cast<std::size_t>(nx_ + 1) * ny_;
    } else { // ArrayKind::Fy
        A = &flux(name);
        N = static_cast<std::size_t>(nx_) * (ny_ + 1);
    }

    for (std::size_t i = 0; i < N; ++i)
        (*A)[i] = ((*A)[i] - a) / b;
}

double Grid2D::fieldAverageAtX(const std::string& name, double x) const
{
    if (!hasField(name))
        throw std::runtime_error("fieldAverageAtX: missing field " + name);

    const auto& F = field(name);
    if (F.size() != static_cast<std::size_t>(nx_ * ny_))
        throw std::runtime_error("fieldAverageAtX: only works with cell-centered fields");

    // map x to column index
    int i = static_cast<int>(std::floor(x / dx_));
    if (i < 0) i = 0;
    if (i > nx_-1) i = nx_-1;

    double sum = 0.0;
    for (int j=0; j<ny_; ++j)
        sum += F[static_cast<std::size_t>(j)*nx_ + i];

    return sum / static_cast<double>(ny_);
}

// Utility functions for transport matrix assembly
double Grid2D::getVelocityX(int i, int j, double porosity) const {
    // u at vertical face (i,j): between cells (i-1,j) and (i,j)
    const auto& qx = flux("qx");
    const std::size_t idx = static_cast<std::size_t>(j) * (nx_ + 1) + i;
    return qx[idx] / porosity;
}

double Grid2D::getVelocityY(int i, int j, double porosity) const {
    // v at horizontal face (i,j): between cells (i,j-1) and (i,j)
    const auto& qy = flux("qy");
    const std::size_t idx = static_cast<std::size_t>(j) * nx_ + i;
    return qy[idx] / porosity;
}

PetscInt Grid2D::cellToPetscIndex(int i, int j) const {
    return static_cast<PetscInt>(j * nx_ + i);
}


// -----------------------------
// X-direction contributions
// -----------------------------
void Grid2D::addTransportXTerms(int i, int j, double dt, double D, double porosity,
                                double& diag,
                                std::vector<PetscInt>& cols,
                                std::vector<PetscScalar>& vals) const
{
    const int NX = nx();
    const double DX = dx();
    const double inv_dx  = 1.0 / DX;
    const double inv_dx2 = 1.0 / (DX*DX);

    // face velocities
    double u_west = (i > 0) ? getVelocityX(i, j, porosity)
                            : getVelocityX(0, j, porosity);
    double u_east = (i < NX - 1) ? getVelocityX(i+1, j, porosity) : 0.0;

    // ---- Interior ----
    if (i > 0 && i < NX-1) {
        double aW = std::max(u_west,0.0) * inv_dx + D*inv_dx2;
        double aE = -std::min(u_east,0.0) * inv_dx + D*inv_dx2;

        diag += aW + aE;

        cols.push_back(cellToPetscIndex(i-1,j));
        vals.push_back(-aW);

        cols.push_back(cellToPetscIndex(i+1,j));
        vals.push_back(-aE);
    }
    // --------------------
    // West boundary (i=0)
    // --------------------
    else if (i == 0) {
        // Diagonal: east outflow + contribution from ghost (-c0 term) + diffusion
        diag += std::max(u_east, 0.0) * inv_dx          // outflow east
                + std::max(u_west, 0.0) * inv_dx        // inflow from boundary (factor of 1 for advection!)
                - std::min(u_west, 0.0) * inv_dx        // outflow to west (reverse flow)
                + 3.0 * D * inv_dx2;                    // diffusion (factor of 2 applies here)

        // East neighbor (negative)
        if (NX > 1) {
            double coeff_east = - ( -std::min(u_east, 0.0) * inv_dx + D * inv_dx2 );
            cols.push_back(cellToPetscIndex(i+1, j));
            vals.push_back(coeff_east);
        }

        // NOTE: the constant source term from ghost (2*u_west/dx * c_left + 2*D/dx^2 * c_left)
        // is NOT added here — it must be added in assembleTransportRHS.
    }
    // ---- East boundary ----
    else if (i == NX-1) {
        double aW = std::max(u_west,0.0) * inv_dx + D*inv_dx2;
        diag += aW;
        cols.push_back(cellToPetscIndex(i-1,j));
        vals.push_back(-aW);
        // no east neighbor (outflow)
    }
}

// -----------------------------
// Y-direction contributions
// -----------------------------
void Grid2D::addTransportYTerms(int i, int j, double dt, double D, double porosity,
                                double& diag,
                                std::vector<PetscInt>& cols,
                                std::vector<PetscScalar>& vals) const
{
    const int NY = ny();

    // Check if variable diffusion field exists
    bool has_D_y = hasFlux("D_y");

    // Get diffusion coefficients at faces
    double D_south = D;  // default
    double D_north = D;  // default

    if (has_D_y) {
        const auto& D_y_field = flux("D_y");
        // D_y is stored at vertical faces: index = j * nx + i
        if (j > 0) {
            D_south = D_y_field[j * nx() + i];
        }
        if (j < NY) {
            D_north = D_y_field[(j + 1) * nx() + i];
        }
    }

    // face velocities
    double v_south = (j > 0)     ? getVelocityY(i, j, porosity)   : 0.0;
    double v_north = (j < NY-1)  ? getVelocityY(i, j+1, porosity) : 0.0;

    if (!nonuniformY_) {
        // ---- Uniform-grid stencil (unchanged) ----
        const double DY = dy();
        const double inv_dy  = 1.0 / DY;
        const double inv_dy2 = 1.0 / (DY*DY);

        // ---- Interior ----
        if (j > 0 && j < NY-1) {
            double aS = std::max(v_south, 0.0) * inv_dy + D_south * inv_dy2;
            double aN = -std::min(v_north, 0.0) * inv_dy + D_north * inv_dy2;
            diag += aS + aN;
            cols.push_back(cellToPetscIndex(i, j-1));
            vals.push_back(-aS);
            cols.push_back(cellToPetscIndex(i, j+1));
            vals.push_back(-aN);
        }
        // ---- Bottom boundary ----
        else if (j == 0) {
            double aN = -std::min(v_north, 0.0) * inv_dy + D_north * inv_dy2;
            diag += aN;
            if (NY > 1) {
                cols.push_back(cellToPetscIndex(i, j+1));
                vals.push_back(-aN);
            }
            // no south face (Neumann)
        }
        // ---- Top boundary ----
        else if (j == NY-1) {
            double aS = std::max(v_south, 0.0) * inv_dy + D_south * inv_dy2;
            diag += aS;
            cols.push_back(cellToPetscIndex(i, j-1));
            vals.push_back(-aS);
            // no north face (Neumann)
        }
        return;
    }

    // ---- Non-uniform grid: node-centered finite-volume stencil ----
    //
    // Conservative FV on a node-centered mesh: the flux between rows j and
    // j+1 is divided by the distance between their node positions (for the
    // gradient) and, separately, by the *local* control-volume width w_j
    // (for the volume-to-rate conversion). The two coincide only when the
    // mesh is uniform, which is exactly when this reduces to the inv_dy /
    // inv_dy^2 formulas above.
    const double w_j = yCellWidth_[j];
    const double inv_wj = 1.0 / w_j;

    // ---- Interior ----
    if (j > 0 && j < NY-1) {
        const double d_south = yNode_[j] - yNode_[j-1];
        const double d_north = yNode_[j+1] - yNode_[j];
        double aS = std::max(v_south, 0.0) * inv_wj + D_south / (d_south * w_j);
        double aN = -std::min(v_north, 0.0) * inv_wj + D_north / (d_north * w_j);
        diag += aS + aN;
        cols.push_back(cellToPetscIndex(i, j-1));
        vals.push_back(-aS);
        cols.push_back(cellToPetscIndex(i, j+1));
        vals.push_back(-aN);
    }
    // ---- Bottom boundary ----
    else if (j == 0) {
        const double d_north = yNode_[j+1] - yNode_[j];
        double aN = -std::min(v_north, 0.0) * inv_wj + D_north / (d_north * w_j);
        diag += aN;
        if (NY > 1) {
            cols.push_back(cellToPetscIndex(i, j+1));
            vals.push_back(-aN);
        }
        // no south face (Neumann)
    }
    // ---- Top boundary ----
    else if (j == NY-1) {
        const double d_south = yNode_[j] - yNode_[j-1];
        double aS = std::max(v_south, 0.0) * inv_wj + D_south / (d_south * w_j);
        diag += aS;
        cols.push_back(cellToPetscIndex(i, j-1));
        vals.push_back(-aS);
        // no north face (Neumann)
    }
}

void Grid2D::assembleTransportMatrix(PETScMatrix *A, double dt) const
{
    if (!hasFlux("qx") || !hasFlux("qy"))
        throw std::runtime_error("assembleTransportMatrix: missing velocity fields qx, qy");

    const int NX = nx(), NY = ny();
    const double inv_dt = 1.0 / dt;

    PetscInt Istart, Iend;
    A->ownershipRange(Istart, Iend);

    for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
        const int j = static_cast<int>(Irow / NX);
        const int i = static_cast<int>(Irow - j * NX);

        double diag = inv_dt;
        std::vector<PetscInt> cols;
        std::vector<PetscScalar> vals;

        addTransportXTerms(i, j, dt, diffusion_coeff_, porosity_, diag, cols, vals);
        addTransportYTerms(i, j, dt, diffusion_coeff_, porosity_, diag, cols, vals);

        if (!cols.empty()) {
            A->setValues(1, &Irow,
                         static_cast<PetscInt>(cols.size()),
                         cols.data(), vals.data(), ADD_VALUES);
        }
        A->setValue(Irow, Irow, diag, ADD_VALUES);

        /* -------- DEBUG PRINT --------
        if (NX <= 6 && NY <= 6) { // only for small grids
            double sum = diag;
            std::ostringstream oss;
            oss << "Row(" << i << "," << j << "): diag=" << diag;
            for (std::size_t k = 0; k < cols.size(); ++k) {
                sum += vals[k];
                oss << " , N" << k << "=" << vals[k] << "(col " << cols[k] << ")";
            }
            oss << " , RowSum=" << sum << " , ShouldBe=" << inv_dt;
            std::cout << oss.str() << std::endl;
        }
        /* -----------------------------*/
    }

    A->assemble();
}

void Grid2D::assembleTransportRHS(PETScVector& b,
                                  const std::string& c_field,
                                  double dt) const
{
    if (!hasField(c_field))
        throw std::runtime_error("assembleTransportRHS: missing concentration field " + c_field);

    const auto& C = field(c_field);
    const int NX = nx(), NY = ny();
    const double inv_dt = 1.0 / dt;
    const double DX = dx();
    const double inv_dx  = 1.0 / DX;
    const double inv_dx2 = 1.0 / (DX * DX);

    PetscInt Istart, Iend;
    b.ownershipRange(Istart, Iend);

    for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
        const int j = static_cast<int>(Irow / NX);
        const int i = static_cast<int>(Irow - j * NX);
        const std::size_t cell_idx = static_cast<std::size_t>(j) * NX + i;

        double rhs = C[cell_idx] * inv_dt;

        // --- West boundary: inject boundary concentration ---
        if (i == 0) {
            double u_west = getVelocityX(0, j, porosity_);
            // Advection inflow contribution
            // rhs += (std::max(u_west,0.0) * inv_dx) * c_left_; old
            rhs += (std::max(u_west,0.0) * inv_dx) * c_left_;
            // Diffusion ghost contribution
            if (diffusion_coeff_ > 0.0) {
                rhs += (2.0 * diffusion_coeff_ * inv_dx2) * c_left_;
            }
        }

        b.setValue(Irow, rhs, INSERT_VALUES);
    }

    b.assemble();
}

void Grid2D::assembleTransportRHS(PETScVector& b,
                                  const PETScVector& c_old,
                                  double dt) const
{
    const int NX = nx(), NY = ny();
    const double inv_dt = 1.0 / dt;
    const double DX = dx();
    const double inv_dx  = 1.0 / DX;
    const double inv_dx2 = 1.0 / (DX * DX);

    // Get array access to c_old (stays on GPU if possible)
    const PetscScalar* c_array;
    VecGetArrayRead(c_old.raw(), &c_array);

    PetscInt Istart, Iend;
    b.ownershipRange(Istart, Iend);

    for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
        const int j = static_cast<int>(Irow / NX);
        const int i = static_cast<int>(Irow - j * NX);
        const std::size_t cell_idx = static_cast<std::size_t>(j) * NX + i;

        double rhs = c_array[cell_idx] * inv_dt;

        // --- West boundary: inject boundary concentration ---
        if (i == 0) {
            double u_west = getVelocityX(0, j, porosity_);
            rhs += (2.0 * std::max(u_west,0.0) * inv_dx) * c_left_;
            if (diffusion_coeff_ > 0.0) {
                rhs += (2.0 * diffusion_coeff_ * inv_dx2) * c_left_;
            }
        }
        b.setValue(Irow, rhs, INSERT_VALUES);
    }

    VecRestoreArrayRead(c_old.raw(), &c_array);
    b.assemble();
}

void Grid2D::transportStep(double dt, const char* ksp_prefix)
{
    if (!hasFlux("qx") || !hasFlux("qy"))
        throw std::runtime_error("transportStep: must solve flow first (missing qx, qy fluxes)");

    const int N = nx() * ny();

    // Initialize concentration field if it doesn't exist
    if (!hasField("C")) {
        auto& C = field("C");
        C.assign(static_cast<std::size_t>(N), 0.0);  // Initialize with zeros
    }

    // Add this in transportStep before matrix assembly:
    double u_boundary = getVelocityX(0, 0, porosity_);
    //std::cout << "Boundary velocity u[0,0] = " << u_boundary << std::endl;

    // Assemble RHS vector b
    PETScVector b(N);
    assembleTransportRHS(b, "C", dt);

    //b.saveToFile("RHS.txt");
    // Solve A * C^{n+1} = b
    PETScVector c_new = ksp_prefix ? A->solveNew(b, ksp_prefix) : (A->operator/(b));

    // Extract solution back to field "C" - get ALL values
    auto& C = field("C");
    PetscInt n;
    PetscCallAbort(PETSC_COMM_WORLD, VecGetSize(c_new.raw(), &n));

    std::vector<PetscInt> indices(n);
    std::vector<PetscScalar> values(n);
    for (PetscInt i = 0; i < n; ++i) indices[i] = i;

    PetscCallAbort(PETSC_COMM_WORLD, VecGetValues(c_new.raw(), n, indices.data(), values.data()));

    for (PetscInt i = 0; i < n; ++i) {
        C[static_cast<std::size_t>(i)] = static_cast<double>(values[i]);
    }
    //writeNamedMatrixAuto("C", "C.txt");
}

void Grid2D::SetVal(const std::string& prop, const double& value) {
    if (prop == "diffusion" || prop == "D") {
        if (value < 0.0) throw std::runtime_error("SetVal: diffusion coefficient must be non-negative");
        diffusion_coeff_ = value;
    }
    else if (prop == "porosity") {
        if (value <= 0.0 || value > 1.0)
            throw std::runtime_error("SetVal: porosity must be in range (0,1]");
        porosity_ = value;
    }
    else if (prop == "c_left" || prop == "left_bc") {
        c_left_ = value;
    }
    else {
        throw std::runtime_error("SetVal: unknown property '" + prop + "'. "
                                                                       "Valid properties: 'diffusion'/'D', 'porosity', 'c_left'/'left_bc'");
    }
}

void Grid2D::SolveTransport(const double& t_end,
                            const double& dt,
                            const char* ksp_prefix,
                            int output_interval,
                            const std::string& output_dir,
                            const std::string& filename,
                            TimeSeriesSet<double>* btc_data,   // <-- existing
                            int realization /* = -1 */)        // <-- NEW (optional)
{
    if (t_end <= 0.0) throw std::runtime_error("SolveTransport: t_end must be positive");
    if (dt <= 0.0) throw std::runtime_error("SolveTransport: dt must be positive");
    if (dt > t_end) throw std::runtime_error("SolveTransport: dt cannot be larger than t_end");
    if (!hasFlux("qx") || !hasFlux("qy"))
        throw std::runtime_error("SolveTransport: must call DarcySolve() first");

    const bool use_realization = (realization >= 0);

    // Helper: format realization tag (e.g., r0003)
    auto realizationTag = [&]() -> std::string {
        if (!use_realization) return "";
        std::ostringstream os;
        os << "r" << std::setw(4) << std::setfill('0') << realization;
        return os.str();
    };

    // Helper: build VTI filename for a given step (keeps old naming when realization is off)
    auto makeVtiName = [&](const std::string& base, int step) -> std::string {
        std::ostringstream os;

        if (!use_realization) {
            // OLD behavior: transport_C0000.vti
            os << base << std::setw(4) << std::setfill('0') << step << ".vti";
        } else {
            // NEW behavior: transport_C_r0003_0000.vti
            os << base << "_" << realizationTag() << "_"
               << std::setw(4) << std::setfill('0') << step << ".vti";
        }
        return os.str();
    };

    std::cout << "Transport parameters:\n"
              << "  c_left = " << c_left_ << "\n"
              << "  diffusion = " << diffusion_coeff_ << "\n"
              << "  porosity = " << porosity_ << "\n\n";

    // Initialize breakthrough curve recording if requested
    bool record_btc = (btc_data != nullptr && !BTCLocations_.empty());
    if (record_btc) {
        btc_data->resize(BTCLocations_.size());

        // Set names for each series based on x-location (+ optional realization tag)
        for (size_t i = 0; i < BTCLocations_.size(); i++) {
            std::ostringstream name;
            if (use_realization) {
                name << realizationTag() << "_";
            }
            name << "x=" << std::fixed << std::setprecision(2) << BTCLocations_[i];
            btc_data->setSeriesName(i, name.str());
        }

        std::cout << "Recording breakthrough curves at " << BTCLocations_.size()
                  << " locations\n";
    }

    double current_time = 0.0;
    int step_count = 0;
    const int total_steps = static_cast<int>(std::ceil(t_end / dt));

    std::cout << "Starting transport simulation:\n"
              << "  End time: " << t_end << "\n"
              << "  Time step: " << dt << "\n"
              << "  Total steps: " << total_steps << "\n"
              << "  Diffusion coeff: " << diffusion_coeff_ << "\n"
              << "  Porosity: " << porosity_ << "\n"
              << "  Left BC: " << c_left_ << "\n\n";

    // Assemble transport matrix A
    const int N = nx() * ny();
    A = new PETScMatrix(N, N, 5);
    assembleTransportMatrix(A, dt);

    std::string filename_;
    if (filename == "")
        filename_ = "transport_C";
    else
        filename_ = filename;

    if (output_interval > 0) {
        //writeNamedVTI_Auto("C", output_dir + "/" + makeVtiName(filename_, 0));  // VTK output disabled
    }

    // Record initial BTC values (t=0)
    if (record_btc) {
        std::vector<double> btc_values;
        btc_values.reserve(BTCLocations_.size());

        for (size_t i = 0; i < BTCLocations_.size(); i++) {
            double avg = getAverageAlongY("C", BTCLocations_[i]);
            btc_values.push_back(avg);
        }
        btc_data->append(current_time, btc_values);
    }

    while (current_time < t_end) {
        double this_dt = dt;

        try {
            transportStepGPU(this_dt, ksp_prefix);
            step_count++;
            current_time += this_dt;

            // Record breakthrough curves at this timestep
            if (record_btc) {
                std::vector<double> btc_values;
                btc_values.reserve(BTCLocations_.size());

                for (size_t i = 0; i < BTCLocations_.size(); i++) {
                    double avg = getAverageAlongYFromGPU(BTCLocations_[i]);
                    btc_values.push_back(avg);
                }
                btc_data->append(current_time, btc_values);
            }



            // Write snapshots
            if (output_interval > 0 && step_count % output_interval == 0) {
                const int progress_interval = std::max(1, std::min(100, total_steps / 10));
                if (step_count % progress_interval == 0 || current_time >= t_end) {
                    extractConcentrationToCPU();
                    double progress = (current_time / t_end) * 100.0;
                    std::cout << "Step " << step_count << "/" << total_steps
                              << ", Time: " << std::fixed << std::setprecision(6) << current_time
                              << " (" << std::setprecision(1) << progress << "%)\n";
                    std::cout << "   Samples: ";
                    printSampleC({{0,50}, {10,50}, {50,50}, {100,50}, {200,50}, {299,50}});
                }

                //writeNamedVTI_Auto("C", output_dir + "/" + makeVtiName(filename_, step_count));  // VTK output disabled
            }
        } catch (const std::exception& e) {
            std::cerr << "Error in transport step " << step_count
                      << " at time " << current_time << ": " << e.what() << std::endl;
            throw;
        }


    }

    extractConcentrationToCPU();

    std::cout << "\nTransport simulation completed successfully!\n"
              << "Final time: " << current_time << "\n"
              << "Total steps taken: " << step_count << "\n";

    if (record_btc) {
        std::cout << "Recorded " << (*btc_data)[0].size()
                  << " time points for breakthrough curves\n";
    }

    if (hasField("C")) {
        const double mean_c = fieldMean("C", ArrayKind::Cell);
        const double std_c  = fieldStdDev("C", ArrayKind::Cell);
        std::cout << "Final concentration - Mean: " << std::scientific
                  << std::setprecision(4) << mean_c
                  << ", Std Dev: " << std_c << "\n";
    }
}


void Grid2D::printSampleC(const std::vector<std::pair<int,int>>& pts) const {
    if (!hasField("C")) return;
    const auto& C = field("C");
    for (auto [i,j] : pts) {
        if (i>=0 && i<nx_ && j>=0 && j<ny_) {
            std::size_t idx = static_cast<std::size_t>(j)*nx_ + i;
            std::cout << "C(" << i << "," << j << ")=" << C[idx] << "  ";
        }
    }
    std::cout << "\n";
}

std::pair<double,double> Grid2D::fieldMinMax(const std::string& name, ArrayKind kind) const
{
    const std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        auto it = fields_.find(name);
        if (it == fields_.end()) throw std::runtime_error("fieldMinMax: field not found " + name);
        A = &it->second;
        N = static_cast<std::size_t>(nx_) * ny_;
    }
    else if (kind == ArrayKind::Fx) {
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("fieldMinMax: flux not found " + name);
        A = &it->second;
        N = static_cast<std::size_t>(nx_ + 1) * ny_;
    }
    else if (kind == ArrayKind::Fy) {
        auto it = fluxes_.find(name);
        if (it == fluxes_.end()) throw std::runtime_error("fieldMinMax: flux not found " + name);
        A = &it->second;
        N = static_cast<std::size_t>(nx_) * (ny_ + 1);
    }
    else {
        throw std::runtime_error("fieldMinMax: unknown ArrayKind");
    }

    if (N == 0) throw std::runtime_error("fieldMinMax: field is empty");

    auto [minIt, maxIt] = std::minmax_element(A->begin(), A->end());
    return { *minIt, *maxIt };
}

void Grid2D::assignConstant(const std::string& name, ArrayKind kind, double value)
{
    std::vector<double>* A = nullptr;
    std::size_t N = 0;

    if (kind == ArrayKind::Cell) {
        auto& f = field(name);  // creates if missing
        f.resize(static_cast<std::size_t>(nx_) * ny_);
        A = &f;
        N = A->size();
    }
    else if (kind == ArrayKind::Fx) {
        auto& f = flux(name);  // creates if missing
        f.resize(static_cast<std::size_t>(nx_ + 1) * ny_);
        A = &f;
        N = A->size();
    }
    else if (kind == ArrayKind::Fy) {
        auto& f = flux(name);
        f.resize(static_cast<std::size_t>(nx_) * (ny_ + 1));
        A = &f;
        N = A->size();
    }
    else {
        throw std::runtime_error("assignConstant: unknown ArrayKind");
    }

    std::fill(A->begin(), A->end(), value);

    if (kind == ArrayKind::Cell && name == "C") {
        c_current_.reset();
    }
}

void Grid2D::computeMassBalanceError(const std::string& fieldName) {
    const int NX = nx();
    const int NY = ny();

    // allocate/overwrite field
    auto& MB = field(fieldName);
    MB.assign(static_cast<std::size_t>(NX)*NY, 0.0);

    const auto& QX = flux("qx"); // size: (NX+1)*NY
    const auto& QY = flux("qy"); // size: NX*(NY+1)

    for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            // fluxes at the four faces of cell (i,j)
            double q_west  = QX[j*(NX+1) + i];     // inflow (+ into cell)
            double q_east  = QX[j*(NX+1) + (i+1)]; // outflow (+ out of cell)
            double q_south = QY[j*NX + i];         // inflow (+ into cell)
            double q_north = QY[(j+1)*NX + i];     // outflow (+ out of cell)

            // net divergence = inflows - outflows
            double balance = (q_west - q_east) + (q_south - q_north);

            MB[static_cast<std::size_t>(j)*NX + i] = balance;
        }
    }
}

void Grid2D::computeRowSumErrorField(PETScMatrix* A,
                                     double dt,
                                     const std::string& fieldName)
{
    const int NX = nx(), NY = ny();
    const PetscInt N = NX * NY;

    auto& ERR = field(fieldName);
    ERR.assign(static_cast<std::size_t>(N), 0.0);

    PetscInt Istart, Iend;
    A->ownershipRange(Istart, Iend);

    const double inv_dt = 1.0 / dt;

    for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
        PetscInt ncols;
        const PetscInt *cols;
        const PetscScalar *vals;

        // Grab nonzeros in this row
        PetscErrorCode ierr = MatGetRow(A->raw(), Irow, &ncols, &cols, &vals);
        if (ierr) throw std::runtime_error("MatGetRow failed");

        double sum = 0.0;
        for (PetscInt k = 0; k < ncols; ++k) {
            sum += static_cast<double>(vals[k]);
        }

        // Compare to expected 1/dt
        ERR[static_cast<std::size_t>(Irow)] = sum - inv_dt;

        MatRestoreRow(A->raw(), Irow, &ncols, &cols, &vals);
    }
}

TimeSeries<double> Grid2D::sampleSecondDerivative(
    const std::string& fieldName,
    ArrayKind kind,
    DerivDir dir,
    int nPoints,
    double delta,
    unsigned long seed) const
{
    if (!hasField(fieldName) && !hasFlux(fieldName)) {
        throw std::runtime_error("Field/flux not found: " + fieldName);
    }

    std::mt19937_64 rng(seed ? seed : std::random_device{}());
    std::uniform_real_distribution<double> Ux(0.0, Lx_);
    std::uniform_real_distribution<double> Uy(0.0, Ly_);

    TimeSeries<double> ts;

    for (int k = 0; k < nPoints; ++k) {
        double x = Ux(rng);
        double y = Uy(rng);

        // central location
        double g0 = interpolate(fieldName, kind, x, y, /*clamp=*/true);

        double gplus, gminus;
        if (dir == DerivDir::X) {
            gplus  = interpolate(fieldName, kind, x+delta, y, true);
            gminus = interpolate(fieldName, kind, x-delta, y, true);
        } else {
            gplus  = interpolate(fieldName, kind, x, y+delta, true);
            gminus = interpolate(fieldName, kind, x, y-delta, true);
        }

        double secondDeriv = (gminus - 2.0*g0 + gplus) / (delta*delta);

        ts.append(g0, secondDeriv);
    }

    return ts;
}

TimeSeries<double> Grid2D::exportFieldToTimeSeries(
    const std::string& fieldName,
    ArrayKind kind
    ) const
{
    const std::vector<double>* src = nullptr;

    if (kind == ArrayKind::Cell) {
        src = &field(fieldName);
    }
    else if (kind == ArrayKind::Fx || kind == ArrayKind::Fy) {
        src = &flux(fieldName);
    }
    else {
        throw std::runtime_error("exportFieldToTimeSeries: unknown ArrayKind");
    }

    TimeSeries<double> ts;

    for (std::size_t i = 0; i < src->size(); ++i) {
        ts.append(static_cast<double>(i), (*src)[i]);
    }

    return ts;
}


TimeSeries<double> Grid2D::sampleGaussianPerturbation(
    const std::string& fieldName,
    ArrayKind kind,
    int nSamples,
    double delta,
    unsigned long seed,
    PerturbDir dir  // new argument
    ) const {
    if (!hasField(fieldName) && !hasFlux(fieldName)) {
        throw std::runtime_error("sampleGaussianPerturbation: field/flux not found: " + fieldName);
    }

    // RNGs
    std::mt19937_64 rng(seed ? seed : std::random_device{}());
    std::uniform_real_distribution<double> Ux(0.0, Lx_);
    std::uniform_real_distribution<double> Uy(0.0, Ly_);
    std::uniform_real_distribution<double> Utheta(0.0, 2.0 * M_PI);
    std::normal_distribution<double> N01(0.0, 1.0);

    TimeSeries<double> ts;

    for (int k = 0; k < nSamples; ++k) {
        // 1. Random location
        double x0 = Ux(rng);
        double y0 = Uy(rng);

        // 2. Original field value
        double v0 = interpolate(fieldName, kind, x0, y0, /*clamp=*/true);

        // 3. Random Gaussian perturbation
        double eps = N01(rng);

        // 4. Direction handling
        double dx = 0.0, dy = 0.0;
        switch (dir) {
        case PerturbDir::Radial: {
            double theta = Utheta(rng);
            dx = delta * eps * std::cos(theta);
            dy = delta * eps * std::sin(theta);
            break;
        }
        case PerturbDir::XOnly:
            dx = delta * eps;
            dy = 0.0;
            break;
        case PerturbDir::YOnly:
            dx = 0.0;
            dy = delta * eps;
            break;
        }

        // 5. Perturbed coordinates
        double x1 = std::max(0.0, std::min(Lx_, x0 + dx));
        double y1 = std::max(0.0, std::min(Ly_, y0 + dy));

        // 6. Perturbed field value
        double v1 = interpolate(fieldName, kind, x1, y1, /*clamp=*/true);

        // 7. Add to TimeSeries (t = v0, c = v1)
        ts.append(v0, v1);
    }

    return ts;
}

// Add to grid.cpp
std::pair<double, double> Grid2D::getVelocityAt(double x, double y,
                                                const std::string& qx_name,
                                                const std::string& qy_name) const
{
    // Check bounds
    if (x < 0.0 || x > Lx_ || y < 0.0 || y > Ly_) {
        throw std::runtime_error("getVelocityAt: point (" + std::to_string(x) + ", "
                                 + std::to_string(y) + ") is outside domain");
    }

    // Check if flux fields exist
    if (!hasFlux(qx_name)) {
        throw std::runtime_error("getVelocityAt: flux field '" + qx_name + "' not found");
    }
    if (!hasFlux(qy_name)) {
        throw std::runtime_error("getVelocityAt: flux field '" + qy_name + "' not found");
    }

    // Get flux arrays - changed from const double* to const std::vector<double>&
    const std::vector<double>& qx = flux(qx_name);
    const std::vector<double>& qy = flux(qy_name);

    // Find cell indices (which cell contains this point)
    // Cell (i,j) has corners at (i*dx, j*dy) and ((i+1)*dx, (j+1)*dy)
    int i = static_cast<int>(x / dx_);
    int j = static_cast<int>(y / dy_);

    // Clamp to valid cell indices
    i = std::min(i, nx_ - 1);
    j = std::min(j, ny_ - 1);

    // Local coordinates within the cell [0,1] x [0,1]
    double xi = (x - i * dx_) / dx_;   // normalized x position in cell
    double eta = (y - j * dy_) / dy_;  // normalized y position in cell

    // Clamp to [0,1] to handle boundary cases
    xi = std::max(0.0, std::min(1.0, xi));
    eta = std::max(0.0, std::min(1.0, eta));

    // Interpolate qx (defined at x-faces)
    // qx is defined at faces: left face of cell (i,j) and right face
    // For cell (i,j):
    //   - qx at left face (x = i*dx) has index: j*(nx_+1) + i
    //   - qx at right face (x = (i+1)*dx) has index: j*(nx_+1) + (i+1)

    double vx = 0.0;
    if (i < nx_) {
        // Bilinear interpolation for qx
        // We need 4 qx values at the corners of a cell-centered grid
        int idx_left = j * (nx_ + 1) + i;
        int idx_right = j * (nx_ + 1) + (i + 1);

        if (j < ny_ - 1) {
            int idx_left_top = (j + 1) * (nx_ + 1) + i;
            int idx_right_top = (j + 1) * (nx_ + 1) + (i + 1);

            // Bilinear interpolation in eta direction first, then xi
            double qx_bottom = (1.0 - xi) * qx[idx_left] + xi * qx[idx_right];
            double qx_top = (1.0 - xi) * qx[idx_left_top] + xi * qx[idx_right_top];
            vx = (1.0 - eta) * qx_bottom + eta * qx_top;
        } else {
            // On top boundary, only interpolate in xi direction
            vx = (1.0 - xi) * qx[idx_left] + xi * qx[idx_right];
        }
    }

    // Interpolate qy (defined at y-faces)
    // qy is defined at faces: bottom face of cell (i,j) and top face
    // For cell (i,j):
    //   - qy at bottom face (y = j*dy) has index: j*nx_ + i
    //   - qy at top face (y = (j+1)*dy) has index: (j+1)*nx_ + i

    double vy = 0.0;
    if (j < ny_) {
        // Bilinear interpolation for qy
        int idx_bottom = j * nx_ + i;
        int idx_top = (j + 1) * nx_ + i;

        if (i < nx_ - 1) {
            int idx_bottom_right = j * nx_ + (i + 1);
            int idx_top_right = (j + 1) * nx_ + (i + 1);

            // Bilinear interpolation in xi direction first, then eta
            double qy_left = (1.0 - eta) * qy[idx_bottom] + eta * qy[idx_top];
            double qy_right = (1.0 - eta) * qy[idx_bottom_right] + eta * qy[idx_top_right];
            vy = (1.0 - xi) * qy_left + xi * qy_right;
        } else {
            // On right boundary, only interpolate in eta direction
            vy = (1.0 - eta) * qy[idx_bottom] + eta * qy[idx_top];
        }
    }

    return std::make_pair(vx, vy);
}

// Standard normal PDF
double Grid2D::phi(double z)
{
    return gsl_ran_gaussian_pdf(z, 1.0);
}

// Standard normal CDF
double Grid2D::Phi(double z)
{
    return gsl_cdf_gaussian_P(z, 1.0);
}

// Inverse standard normal CDF (probit function)
double Grid2D::Phi_inv(double u)
{
    // Clamp u to valid range (0, 1) to avoid numerical issues
    if (u <= 0.0) u = 1e-10;
    if (u >= 1.0) u = 1.0 - 1e-10;

    return gsl_cdf_gaussian_Pinv(u, 1.0);
}

// Matérn exchange-rate factor: nu/(nu-1), derived from rho''(0).
//   nu <= 0.5  ->  exponential limit, factor = 1
//   0.5 < nu <= 1 ->  rho''(0) diverges; clamp to 1 as safeguard (does not arise in practice)
//   nu > 1     ->  nu / (nu - 1)
static double matern_exchange_factor(double nu)
{
    if (nu <= 1.0) return 1.0;
    return nu / (nu - 1.0);
}

// Mixing kernel: κ(v) = v/lc + factor_x * D/λ_x² + factor_y * D/λ_y²
//
// The factor per direction is -rho''(0) * ell², i.e. the second-derivative
// prefactor of the correlation model used to fit that direction:
//   exponential:  1
//   gaussian:     2
//   matern:       nu_i / (nu_i - 1)      [per direction]
double Grid2D::kappa(double v, double lc, double lambda_x, double lambda_y) const
{
    double D = diffusion_coeff_;

    // Advective contribution (common to all models)
    double term_adv = v / lc;

    // Pure advection: no diffusive exchange
    if (D <= 0.0) return term_adv;

    // Diffusive exchange
    switch (VelocityCorrelationModel) {

    case velocity_correlation_model::exponential_vdep: {
        // Velocity-dependent exchange rate (Eq. A.17):
        //   kappa(v) = v/lc + (D/lam_x^2)*h(D*lc/(v*lam_x^2))
        //                   + (D/lam_y^2)*h(D*lc/(v*lam_y^2))
        double v_safe = std::max(v, 1.0e-30);
        double alpha_x = D * diffusionfactor_*lc / (v_safe * lambda_x * lambda_x);
        double alpha_y = D * diffusionfactor_*lc / (v_safe * lambda_y * lambda_y);
        return term_adv
               + (D / (lambda_x * lambda_x)) * h_exchange(alpha_x)
               + (D / (lambda_y * lambda_y)) * h_exchange(alpha_y);
    }

    case velocity_correlation_model::gaussian: {
        return term_adv
               + 2.0 * D / (lambda_x * lambda_x)
               + 2.0 * D / (lambda_y * lambda_y);
    }

    case velocity_correlation_model::matern: {
        return term_adv
               + matern_exchange_factor(nu_x_) * D / (lambda_x * lambda_x)
               + matern_exchange_factor(nu_y_) * D / (lambda_y * lambda_y);
    }

    case velocity_correlation_model::oneoversum: {
        return term_adv + D / (lambda_x * lambda_x + lambda_y * lambda_y);
    }

    case velocity_correlation_model::exponential:
    default: {
        return term_adv
               + diffusionfactor_ * D / (lambda_x * lambda_x)
               + diffusionfactor_ * D / (lambda_y * lambda_y);
    }

    }
}


void Grid2D::setMixingParams(double lc, double lambda_x, double lambda_y,
                             double nu_x, double nu_y)
{
    if (lc <= 0.0 || lambda_x <= 0.0 || lambda_y <= 0.0) {
        throw std::runtime_error("setMixingParams: all parameters must be positive");
    }

    lc_       = lc;
    lambda_x_ = lambda_x;
    lambda_y_ = lambda_y;
    nu_x_     = nu_x;
    nu_y_     = nu_y;

    std::cout << "Mixing parameters set:\n"
              << "  lc = "       << lc_       << "\n"
              << "  lambda_x = " << lambda_x_ << "\n"
              << "  lambda_y = " << lambda_y_ << "\n";

    if (VelocityCorrelationModel == velocity_correlation_model::matern) {
        std::cout << "  nu_x = "     << nu_x_     << "  (factor = " << matern_exchange_factor(nu_x_) << ")\n"
                  << "  nu_y = "     << nu_y_     << "  (factor = " << matern_exchange_factor(nu_y_) << ")\n";
    }
}

void Grid2D::setDiffusionFactor(const double &df)
{
    diffusionfactor_ = df;
}

// Add to grid.cpp:

void Grid2D::convertToUniformScore(const std::string& c_field_name,
                                   const std::string& u_field_name)
{
    const auto& c_field = field(c_field_name);
    auto& u_field = field(u_field_name);

    if (c_field.empty()) {
        throw std::runtime_error("convertToUniformScore: field " + c_field_name + " is empty");
    }

    const int N = numCells();

    // Create sorted indices for ranking
    std::vector<std::pair<double, int>> sorted_vals;
    sorted_vals.reserve(N);

    for (int i = 0; i < N; ++i) {
        sorted_vals.push_back({c_field[i], i});
    }

    // Sort by concentration value
    std::sort(sorted_vals.begin(), sorted_vals.end());

    // Assign uniform scores based on rank
    for (int rank = 0; rank < N; ++rank) {
        int idx = sorted_vals[rank].second;
        // Use (rank + 0.5) / N to avoid exactly 0 or 1
        u_field[idx] = (rank + 0.5) / N;
    }

    std::cout << "Converted " << c_field_name << " to uniform scores in "
              << u_field_name << std::endl;
}

void Grid2D::convertFromUniformScore(const std::string& u_field_name,
                                     const std::string& c_field_name)
{
    const auto& u_field = field(u_field_name);
    auto& c_field = field(c_field_name);

    if (u_field.empty()) {
        throw std::runtime_error("convertFromUniformScore: field " + u_field_name + " is empty");
    }

    const int N = numCells();

    // For now, just convert using normal scores
    // In practice, you'd need to store the original marginal distribution
    for (int i = 0; i < N; ++i) {
        double u = u_field[i];
        // Clamp to valid range
        u = std::max(1e-10, std::min(1.0 - 1e-10, u));

        // Convert to normal score
        c_field[i] = Phi_inv(u);
    }

    std::cout << "Converted uniform scores " << u_field_name
              << " back to " << c_field_name << std::endl;
}

double Grid2D::velocityAtU(double x, double u) const
{
    // This requires interpolation from the flux field
    // For now, we'll assume a simple approach where we find the y-location
    // corresponding to u and then get velocity at (x, y)

    // This is a placeholder - you'll need to implement proper interpolation
    // based on your specific needs

    throw std::runtime_error("velocityAtU: not yet implemented - need to map u to y");
}


TimeSeries<double> Grid2D::extractFieldCDF(const std::string& field_name,
                                           ArrayKind kind,
                                           int num_bins,
                                           double threshold) const
{
    // Export field to TimeSeries
    TimeSeries<double> field_data = exportFieldToTimeSeries(field_name, kind);

    // Collect values above threshold
    std::vector<double> sorted_values;
    sorted_values.reserve(field_data.size());
    for (size_t i = 0; i < field_data.size(); ++i) {
        double val = field_data[i].c;
        if (val >= threshold) {
            sorted_values.push_back(val);
        }
    }

    if (sorted_values.empty()) return TimeSeries<double>();

    std::sort(sorted_values.begin(), sorted_values.end());

    // Create inverse CDF from the filtered data
    TimeSeries<double> inverse_cdf;
    size_t n = sorted_values.size();

    // ALWAYS start at u=0 with the minimum value (>= threshold)
    inverse_cdf.addPoint(0.0, sorted_values[0]);

    // Add intermediate points
    if (num_bins > 0 && n > 1) {
        size_t step = std::max(1UL, n / static_cast<size_t>(num_bins));

        for (size_t i = step; i < n - 1; i += step) {  // Stop before n-1
            double u = static_cast<double>(i) / static_cast<double>(n - 1);
            inverse_cdf.addPoint(u, sorted_values[i]);
        }
    }

    // ALWAYS end at u=1.0 with the maximum value
    if (n > 1) {
        inverse_cdf.addPoint(1.0, sorted_values[n - 1]);
    }

    return inverse_cdf;
}

TimeSeries<double> Grid2D::extractFieldPDF(const std::string& field_name,
                                           ArrayKind kind,
                                           int num_bins,
                                           double threshold,
                                           bool use_log_bins) const
{
    // Export field to TimeSeries
    TimeSeries<double> field_data = exportFieldToTimeSeries(field_name, kind);

    // Filter values above threshold
    TimeSeries<double> filtered_data;
    for (size_t i = 0; i < field_data.size(); ++i) {
        if (field_data[i].c >= threshold) {
            filtered_data.append(field_data[i].t, field_data[i].c);
        }
    }

    if (filtered_data.size() == 0) return TimeSeries<double>();

    // Use the existing distribution functions
    TimeSeries<double> pdf;
    if (use_log_bins) {
        pdf = filtered_data.distributionLog(num_bins, 0);
    } else {
        pdf = filtered_data.distribution(num_bins, 0);
    }

    return pdf;
}

double Grid2D::getFieldValueAtCDF(const std::string& field_name, ArrayKind kind, double u) const
{
    TimeSeries<double> inverse_cdf = extractFieldCDF(field_name, kind);
    return inverse_cdf.interpol(u);
}

void Grid2D::computeMixingDiffusionCoefficient()
{
    // Create or get the D_y flux array
    // D_y is located at vertical faces: (nx) × (ny+1)
    if (!hasFlux("D_y")) {
        std::vector<double> D_y_data(nx_ * (ny_ + 1), 0.0);
        fluxes_["D_y"] = D_y_data;
    }
    auto& D_y = flux("D_y");

    // For each vertical face
    for (int j = 0; j <= ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            int idx = j * nx_ + i;

            // At boundaries u=0 and u=1, phi(Phi^{-1}(u)) = 0, so D_y = 0
            if (j == 0 || j == ny_) {
                D_y[idx] = 0.0;
                continue;
            }

            // Compute u at this face: face j sits between rows j-1 and j.
            // Uniform grid: evenly spaced at u = j/ny_. Non-uniform grid:
            // the midpoint between the two rows' actual node positions.
            double u = nonuniformY_
                           ? (yFaceMid_[j - 1] / Ly_)
                           : (static_cast<double>(j) / static_cast<double>(ny_));

            // Get velocity at this location (average from neighboring cells)
            double vx;
            if (i == 0) {
                // At left boundary, use velocity from first cell
                int idx_qx = j * (nx_ + 1);
                vx = flux("qx")[idx_qx];
            } else if (i == nx_ - 1) {
                // At right boundary, use velocity from last cell
                int idx_qx = j * (nx_ + 1) + nx_;
                vx = flux("qx")[idx_qx];
            } else {
                // Interior: average from left and right faces
                int idx_qx_left = j * (nx_ + 1) + i;
                int idx_qx_right = j * (nx_ + 1) + i + 1;
                vx = 0.5 * (flux("qx")[idx_qx_left] + flux("qx")[idx_qx_right]);
            }

            // Compute phi(Phi^{-1}(u))
            double z = Phi_inv(u);
            double phi_z = phi(z);
            double phi_z_sq = phi_z * phi_z;

            // Compute kappa(v)
            double kappa_v = kappa(vx, lc_, lambda_x_, lambda_y_);

            // Compute D_y = phi^2(z) * kappa(v)
            D_y[idx] = phi_z_sq * kappa_v;
        }
    }
}

double Grid2D::getFieldValueAt(const std::string& field_name, double x, double y) const
{
    // Check if field exists
    auto it = fields_.find(field_name);
    if (it == fields_.end()) {
        throw std::runtime_error("Field '" + field_name + "' not found");
    }

    // Check bounds
    if (x < 0.0 || x > Lx_ || y < 0.0 || y > Ly_) {
        throw std::out_of_range("Coordinates out of domain range in getFieldValueAt");
    }

    // Find grid indices that bracket (x,y)
    double xi = x / dx_;

    int i0 = static_cast<int>(std::floor(xi));
    int i1 = std::min(i0 + 1, nx_ - 1);
    double alpha_x = xi - i0;

    int j0, j1;
    double alpha_y;
    if (!nonuniformY_) {
        double yj = y / dy_;
        j0 = static_cast<int>(std::floor(yj));
        j1 = std::min(j0 + 1, ny_ - 1);
        alpha_y = yj - j0;
    } else {
        // Binary search for the node interval bracketing y.
        auto it_y = std::upper_bound(yNode_.begin(), yNode_.end(), y);
        int k = static_cast<int>(it_y - yNode_.begin());
        j0 = std::max(0, std::min(ny_ - 2, k - 1));
        j1 = j0 + 1;
        const double span = yNode_[j1] - yNode_[j0];
        alpha_y = (span > 0.0) ? (y - yNode_[j0]) / span : 0.0;
    }

    // Bilinear interpolation
    const auto& field = it->second;
    double val00 = field[idx(i0, j0)];
    double val10 = field[idx(i1, j0)];
    double val01 = field[idx(i0, j1)];
    double val11 = field[idx(i1, j1)];

    double val_y0 = (1.0 - alpha_x) * val00 + alpha_x * val10;
    double val_y1 = (1.0 - alpha_x) * val01 + alpha_x * val11;

    return (1.0 - alpha_y) * val_y0 + alpha_y * val_y1;
}

double Grid2D::getAverageAlongY(const std::string& field_name, double x) const
{
    // Check if field exists
    auto it = fields_.find(field_name);
    if (it == fields_.end()) {
        throw std::runtime_error("Field '" + field_name + "' not found");
    }

    // Check x bounds
    if (x < 0.0 || x > Lx_) {
        throw std::out_of_range("x coordinate out of domain range in getAverageAlongY");
    }

    // Sample along y at ny_ points
    double sum = 0.0;

    if (!nonuniformY_) {
        for (int j = 0; j < ny_; j++) {
            double y = j * dy_;
            sum += getFieldValueAt(field_name, x, y);
        }
        return sum / static_cast<double>(ny_);
    }

    // Non-uniform: weight each row by its control-volume width so the
    // result is still a proper du-average (sum of widths == Ly_).
    for (int j = 0; j < ny_; j++) {
        sum += getFieldValueAt(field_name, x, yNode_[j]) * yCellWidth_[j];
    }
    return sum / Ly_;
}

double Grid2D::getAverageAlongYFromGPU(double x) const
{
    if (!c_current_) {
        throw std::runtime_error("getAverageAlongYFromGPU: no current GPU concentration available");
    }

    // Check x bounds
    if (x < 0.0 || x > Lx_) {
        throw std::out_of_range("x coordinate out of domain range in getAverageAlongYFromGPU");
    }

    const int NX = nx();
    const int NY = ny();

    // Find the grid column index for this x coordinate
    int i = static_cast<int>(x / dx());
    if (i >= NX) i = NX - 1;  // Clamp to last column

    // Get read access to GPU vector
    const PetscScalar* c_array;
    VecGetArrayRead(c_current_->raw(), &c_array);

    // Sum all values in this column
    double sum = 0.0;
    if (!nonuniformY_) {
        for (int j = 0; j < NY; j++) {
            int global_idx = j * NX + i;
            sum += c_array[global_idx];
        }
    } else {
        for (int j = 0; j < NY; j++) {
            int global_idx = j * NX + i;
            sum += c_array[global_idx] * yCellWidth_[j];
        }
    }

    VecRestoreArrayRead(c_current_->raw(), &c_array);

    return nonuniformY_ ? (sum / Ly_) : (sum / static_cast<double>(NY));
}
void Grid2D::setBTCLocations(const std::vector<double>& locations)
{
    BTCLocations_ = locations;
}

const std::vector<double>& Grid2D::getBTCLocations() const
{
    return BTCLocations_;
}

std::vector<double>& Grid2D::getBTCLocations()
{
    return BTCLocations_;
}

void Grid2D::transportStepGPU(double dt, const char* ksp_prefix) {
    if (!hasFlux("qx") || !hasFlux("qy"))
        throw std::runtime_error("transportStep: must solve flow first");

    const int N = nx() * ny();

    // Initialize c_current_ if this is the first call
    if (!c_current_) {
        c_current_ = std::make_unique<PETScVector>(N);

        // Initialize from field("C") if it exists, otherwise zero
        if (hasField("C")) {
            auto& C = field("C");
            PetscScalar* c_array;
            VecGetArray(c_current_->raw(), &c_array);
            for (int i = 0; i < N; ++i) {
                c_array[i] = C[i];
            }
            VecRestoreArray(c_current_->raw(), &c_array);
        } else {
            VecSet(c_current_->raw(), 0.0);
            // Also create the CPU field for later use
            auto& C = field("C");
            C.assign(static_cast<std::size_t>(N), 0.0);
        }
    }

    // Assemble RHS using current GPU vector
    PETScVector b(N);
    assembleTransportRHS(b, *c_current_, dt);

    // Solve and update c_current_
    if (ksp_prefix) {
        *c_current_ = A->solveNew(b, ksp_prefix);
    } else {
        *c_current_ = A->operator/(b);
    }
    // Solution stays on GPU!
}

void Grid2D::extractConcentrationToCPU() {
    if (!c_current_) return;

    auto& C = field("C");
    PetscInt n;
    VecGetSize(c_current_->raw(), &n);

    const PetscScalar* c_array;
    VecGetArrayRead(c_current_->raw(), &c_array);
    for (PetscInt i = 0; i < n; ++i) {
        C[i] = static_cast<double>(c_array[i]);
    }
    VecRestoreArrayRead(c_current_->raw(), &c_array);
}

void Grid2D::generateGaussianRandomField(const std::string& field_name,
                                         double lambda_x,
                                         double lambda_y,
                                         double mean,
                                         double variance,
                                         unsigned int seed)
{
    // Create or get the field
    auto& field = this->field(field_name);

    // Setup random number generator
    gsl_rng* rng = gsl_rng_alloc(gsl_rng_mt19937);
    if (seed == 0) {
        // Use time-based seed
        gsl_rng_set(rng, static_cast<unsigned long>(time(nullptr)));
    } else {
        gsl_rng_set(rng, seed);
    }

    // Allocate real-space array for white noise
    const int N = nx_ * ny_;
    double* noise = fftw_alloc_real(N);

    // Generate white noise with standard normal distribution
    for (int i = 0; i < N; i++) {
        noise[i] = gsl_ran_gaussian(rng, 1.0);
    }

    // Allocate complex array for FFT output
    // For real-to-complex FFT, output size is nx * (ny/2 + 1) complex numbers
    const int ny_complex = ny_ / 2 + 1;
    fftw_complex* fft_data = fftw_alloc_complex(nx_ * ny_complex);

    // Create forward FFT plan (real to complex)
    // Note: FFTW uses row-major order, matching our grid layout
    fftw_plan forward = fftw_plan_dft_r2c_2d(nx_, ny_, noise, fft_data, FFTW_ESTIMATE);

    // Execute forward FFT
    fftw_execute(forward);

    // Apply filter in frequency domain
    // For each wave vector k, multiply by sqrt(S(k))
    // S(kx, ky) = π·λx·λy · exp(-λx²·kx²/4 - λy²·ky²/4)

    const double kx_factor = 2.0 * M_PI / Lx_;
    const double ky_factor = 2.0 * M_PI / Ly_;

    for (int ix = 0; ix < nx_; ix++) {
        for (int iy = 0; iy < ny_complex; iy++) {
            // Compute wave numbers
            // kx ranges from 0 to (nx-1), wrapping at Nyquist
            double kx = (ix <= nx_/2) ? ix * kx_factor : (ix - nx_) * kx_factor;

            // ky ranges from 0 to ny/2 (only positive frequencies for r2c transform)
            double ky = iy * ky_factor;

            // Power spectrum with Gaussian correlation
            double k2_scaled = 0.25 * (lambda_x * lambda_x * kx * kx +
                                       lambda_y * lambda_y * ky * ky);
            double filter = sqrt(M_PI * lambda_x * lambda_y) * exp(-k2_scaled);

            // Apply filter to both real and imaginary parts
            int idx = ix * ny_complex + iy;
            fft_data[idx][0] *= filter;  // real part
            fft_data[idx][1] *= filter;  // imaginary part
        }
    }

    // Allocate output array for inverse FFT
    double* output = fftw_alloc_real(N);

    // Create inverse FFT plan (complex to real)
    fftw_plan backward = fftw_plan_dft_c2r_2d(nx_, ny_, fft_data, output, FFTW_ESTIMATE);

    // Execute inverse FFT
    fftw_execute(backward);

    // Normalize and apply mean/variance
    // FFTW doesn't normalize, so we need to divide by N
    // Also scale to desired variance and add mean
    const double normalization = 1.0 / N;
    const double sigma = sqrt(variance);

    for (int j = 0; j < ny_; j++) {
        for (int i = 0; i < nx_; i++) {
            int idx_fftw = i * ny_ + j;  // FFTW row-major
            int idx_grid = cellIndex(i, j);  // Grid row-major: j*nx + i

            // Normalize, scale to variance, and add mean
            field[idx_grid] = mean + sigma * output[idx_fftw] * normalization;
        }
    }

    // Cleanup
    fftw_destroy_plan(forward);
    fftw_destroy_plan(backward);
    fftw_free(noise);
    fftw_free(fft_data);
    fftw_free(output);
    gsl_rng_free(rng);
}

void Grid2D::generateLogNormalK(const std::string& K_field_name,
                                double lambda_x,
                                double lambda_y,
                                double mean_log,
                                double var_log,
                                unsigned int seed)
{
    // Generate Gaussian field Y = ln(K)
    std::string Y_field_name = K_field_name + "_log";
    generateGaussianRandomField(Y_field_name, lambda_x, lambda_y, mean_log, var_log, seed);

    // Transform to log-normal: K = exp(Y)
    auto& Y_field = field(Y_field_name);
    auto& K_field = field(K_field_name);

    for (size_t i = 0; i < numCells(); i++) {
        K_field[i] = exp(Y_field[i]);
    }

    // Optionally remove the intermediate log field
    dropField(Y_field_name);
}

static double h_exchange(double alpha)
{
    if (alpha <= 0.0) return 0.0;
    if (alpha < 1.0e-8) {
        return 2.0 / std::sqrt(M_PI * alpha);
    }
    // h(alpha) = -1 - ln(erfc(sqrt(alpha))) / alpha
    double log_erfc = gsl_sf_log_erfc(std::sqrt(alpha));
    return -1.0 - log_erfc / alpha;
}

// -----------------------------------------------------------------------
// copula_transport.cpp
//
// Implementations of:
//   Grid2D::loadCopulaCSV()
//   Grid2D::SolveCopulaTransport()
//
// Add this file to the PETSc_test build alongside grid.cpp.
// -----------------------------------------------------------------------

#include "grid.h"
#include "Matrix.h"

#include <fstream>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <algorithm>

#include "petscmatrix.h"
#include "petscvector.h"

// -----------------------------------------------------------------------
// Internal helpers (translation-unit scope)
// -----------------------------------------------------------------------
namespace {

/// Global PETSc row index for cell (i_x, j_u) on an (NX x nu) grid.
/// Layout: x varies slowest, u varies fastest.
///   global = i_x * nu + j_u
inline PetscInt gIdx(int i_x, int j_u, int nu)
{
    return static_cast<PetscInt>(i_x) * nu + j_u;
}



/// Upper bound on non-zeros per row:
///   2 x-neighbours + nu u-couplings + 1 diagonal + small margin
inline int nnzPerRow(int nu) { return nu + 4; }

} // anonymous namespace


/// Verify that every row of a copula matrix sums to approximately
/// Delta_u = 1/n_u.  Emits a warning (not an error) for noisy
/// empirical matrices.
void Grid2D::checkNormalisation(const CMatrix& T, const std::string& label)
{
    const int nu = T.getnumrows();
    if (nu == 0 || T.getnumcols() != nu)
        throw std::runtime_error("checkNormalisation: " + label
                                 + " must be a non-empty square matrix");

    const double expected = 1.0;
    for (int j = 0; j < nu; ++j) {
        double s = 0.0;
        for (int k = 0; k < nu; ++k) s += T(j, k);
        if (std::abs(s - expected) > 0.05 * expected + 1e-12)
            std::cerr << "[warn] " << label << " row " << j
                      << " sums to " << s
                      << " (expected " << expected << ")\n";
    }
}

// -----------------------------------------------------------------------
// Grid2D::loadCopulaCSV
// -----------------------------------------------------------------------
CMatrix Grid2D::loadCopulaCSV(const std::string& filename)
{
    std::ifstream f(filename);
    if (!f.is_open())
        throw std::runtime_error("loadCopulaCSV: cannot open '" + filename + "'");

    // Parse comma-separated rows into a temporary buffer
    std::vector<std::vector<double>> raw;
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::vector<double> row;
        std::stringstream ss(line);
        std::string token;
        while (std::getline(ss, token, ',')) {
            // strip whitespace
            const auto first = token.find_first_not_of(" \t\r\n");
            if (first == std::string::npos) continue;
            token = token.substr(first, token.find_last_not_of(" \t\r\n") - first + 1);
            row.push_back(std::stod(token));
        }
        if (!row.empty()) raw.push_back(std::move(row));
    }

    const int nu = static_cast<int>(raw.size());
    if (nu == 0)
        throw std::runtime_error("loadCopulaCSV: no data found in '" + filename + "'");

    for (int j = 0; j < nu; ++j)
        if (static_cast<int>(raw[j].size()) != nu)
            throw std::runtime_error("loadCopulaCSV: non-square matrix in '"
                                     + filename + "'");

    // Fill CMatrix
    CMatrix T(nu, nu);
    for (int j = 0; j < nu; ++j)
        for (int k = 0; k < nu; ++k)
            T(j, k) = raw[j][k];

    // Symmetrise:  T <- (T + T^T) / 2
    for (int j = 0; j < nu; ++j)
        for (int k = j + 1; k < nu; ++k) {
            const double sym = 0.5 * (T(j, k) + T(k, j));
            T(j, k) = T(k, j) = sym;
        }

    std::cout << "loadCopulaCSV: loaded " << nu << "x" << nu
              << " matrix from '" << filename << "' (symmetrised)\n";
    return T;
}


// -----------------------------------------------------------------------
// Grid2D::SolveCopulaTransport
// -----------------------------------------------------------------------
void Grid2D::SolveCopulaTransport(
    double                               t_end,
    double                               dt,
    const CMatrix&                       theta_adv,
    const CMatrix&                       theta_diff,
    double                               lambda_a,
    double                               lambda_d,
    const std::function<double(double)>& v_of_u,
    const char*                          ksp_prefix,
    TimeSeriesSet<double>*               btc_data,
    int                                  output_interval,
    const std::string&                   output_dir)
{
    // ----------------------------------------------------------------
    // 0.  Input validation
    // ----------------------------------------------------------------
    if (t_end    <= 0.0) throw std::runtime_error("SolveCopulaTransport: t_end <= 0");
    if (dt       <= 0.0) throw std::runtime_error("SolveCopulaTransport: dt <= 0");
    if (dt > t_end)      throw std::runtime_error("SolveCopulaTransport: dt > t_end");
    if (lambda_a <= 0.0) throw std::runtime_error("SolveCopulaTransport: lambda_a <= 0");
    if (lambda_d <= 0.0) throw std::runtime_error("SolveCopulaTransport: lambda_d <= 0");

    const int nu = theta_adv.getnumrows();
    if (nu == 0)
        throw std::runtime_error("SolveCopulaTransport: theta_adv is empty");
    if (theta_diff.getnumrows() != nu || theta_diff.getnumcols() != nu)
        throw std::runtime_error("SolveCopulaTransport: "
                                 "theta_adv and theta_diff must be the same size");

    checkNormalisation(theta_adv,  "theta_adv");
    checkNormalisation(theta_diff, "theta_diff");

    // ----------------------------------------------------------------
    // 1.  Grid and transport constants
    // ----------------------------------------------------------------
    const int    NX      = nx();
    const double DX      = dx();
    const double inv_dx  = 1.0 / DX;
    const double inv_dx2 = inv_dx * inv_dx;
    const double D       = diffusion_coeff_;
    const double inv_dt  = 1.0 / dt;
    const double du      = 1.0 / nu;    // uniform bin width in u
    const int    N       = NX * nu;     // total degrees of freedom

    // Layout: x-fastest, so flat index = j_u * NX + i_x.  This matches
    // VTK ImageData convention so writeNamedVTI_Auto works directly.
    auto gIdxXfast = [NX](int i_x, int j_u) -> PetscInt {
        return static_cast<PetscInt>(j_u) * NX + i_x;
    };

    // Diffusive exchange rate from extraction distance:  r_diff = 2D / lambda_d^2
    const double r_diff = 2.0 * D / (lambda_d * lambda_d);

    // ----------------------------------------------------------------
    // 2.  Bin-centre velocities  v_j = v(u_j),  u_j = (j + 0.5) * du
    // ----------------------------------------------------------------
    std::vector<double> v(nu);
    for (int j = 0; j < nu; ++j)
        v[j] = v_of_u((j + 0.5) * du);

    // ----------------------------------------------------------------
    // 3.  Combined exchange kernel K (nu x nu)
    //
    //   K(j,k) = ( <v_j, v_k> / lambda_a ) * theta_adv (j,k)
    //          + ( 2D  / lambda_d^2     ) * theta_diff(j,k)
    //
    //   <v_j, v_k> is the arithmetic mean (v_j + v_k)/2, which makes the
    //   advective exchange rate symmetric in (j,k) -- required by
    //   detailed balance / second-law symmetry of f(v, v') in Massoudieh
    //   & Dentz (2020), Eq. 6.  With v_j/lambda_a alone, slow ranks act
    //   as one-way traps (no escape mechanism), which produces a
    //   spuriously heavy tail.
    //
    //   theta matrices store theta*du, so row sums = 1.
    //   K_diag[j] is the off-diagonal row sum:
    //     K_diag[j] = sum over k!=j of K(j, k)
    //   This is the rate of mass leaving bin j (mass-conservative).
    // ----------------------------------------------------------------
    CMatrix K(nu, nu);
    std::vector<double> K_diag(nu, 0.0);

    for (int j = 0; j < nu; ++j) {
        double row_sum_off = 0.0;
        for (int k = 0; k < nu; ++k) {
            const double v_pair = 0.5 * (v[j] + v[k]);          // symmetric average
            const double r_adv  = v_pair / lambda_a;
            const double val    = r_adv  * theta_adv (j, k)
                               + r_diff * theta_diff(j, k);
            K(j, k) = val;
            if (k != j) row_sum_off += val;
        }
        K_diag[j] = row_sum_off;
    }
    // ----------------------------------------------------------------
    // 4.  Print parameters
    // ----------------------------------------------------------------
    std::cout << "\n=== SolveCopulaTransport ===\n"
              << "  Grid:       " << NX << " (x) x " << nu << " (u)"
              << "   N = " << N << "\n"
              << "  Layout:     x-fastest (j_u * NX + i_x)\n"
              << "  t_end:      " << t_end    << "\n"
              << "  dt:         " << dt       << "\n"
              << "  D:          " << D        << "\n"
              << "  lambda_a:   " << lambda_a << "\n"
              << "  lambda_d:   " << lambda_d << "\n"
              << "  r_diff:     " << r_diff   << "  (= 2D/lambda_d^2)\n"
              << "  c_left:     " << c_left_  << "\n"
              << "  v range:    ["
              << *std::min_element(v.begin(), v.end()) << ", "
              << *std::max_element(v.begin(), v.end()) << "]\n\n";

    // ----------------------------------------------------------------
    // 5.  Initialise concentration field c_u = 0
    // ----------------------------------------------------------------
    const std::string fieldName = "c_u";
    auto& cu = field(fieldName);
    cu.assign(static_cast<std::size_t>(N), 0.0);

    // ----------------------------------------------------------------
    // 6.  Assemble system matrix A  (built once; fully implicit)
    //
    //  With x-fastest storage, row index Irow = j_u * NX + i_x, so:
    //    j_u = Irow / NX,  i_x = Irow % NX
    //
    //  DIAGONAL:
    //    inv_dt                          time derivative
    //    + v_j * inv_dx                  upwind advection (assumes v_j >= 0)
    //    + face diffusion losses: 2D/dx^2 at the inlet (half-cell
    //      Dirichlet distance), D/dx^2 per interior face, zero at outlet
    //    + K_diag[j_u]                   exchange loss (both copulas)
    //
    //  OFF-DIAGONAL IN x  (same j_u):
    //    -(v_j*inv_dx + D*inv_dx2)  at (i_x-1, j_u)   west
    //    -(D*inv_dx2)               at (i_x+1, j_u)   east
    //
    //  OFF-DIAGONAL IN u  (same i_x, k != j_u):
    //    -K(j_u, k)                 at (i_x, k)
    //
    //  BOUNDARY RULES:
    //    i_x == 0:     no west column entry; ghost-cell BC goes in RHS
    //    i_x == NX-1:  zero-gradient east BC; no east column entry
    // ----------------------------------------------------------------
    PETScMatrix* Amat = new PETScMatrix(N, N, nnzPerRow(nu));

    {
        PetscInt Istart, Iend;
        Amat->ownershipRange(Istart, Iend);

        for (PetscInt Irow = Istart; Irow < Iend; ++Irow) {
            const int    j_u = static_cast<int>(Irow) / NX;
            const int    i_x = static_cast<int>(Irow) % NX;
            const double vj  = v[j_u];

            // ---- diagonal ----
            double diag = inv_dt
                          + vj * inv_dx
                          + K_diag[j_u];

            if (D > 0.0) {
                const double west = (i_x == 0) ? 2.0 : 1.0;
                const double east = (i_x < NX - 1) ? 1.0 : 0.0;
                diag += (west + east) * D * inv_dx2;
            }

            // ---- west neighbour ----
            if (i_x > 0) {
                const PetscInt col  = gIdxXfast(i_x - 1, j_u);
                const double   coef = -(vj * inv_dx
                                      + (D > 0.0 ? D * inv_dx2 : 0.0));
                Amat->setValue(Irow, col, coef, ADD_VALUES);
            }

            // ---- east neighbour ----
            if (D > 0.0 && i_x < NX - 1) {
                const PetscInt col  = gIdxXfast(i_x + 1, j_u);
                const double   coef = -(D * inv_dx2);
                Amat->setValue(Irow, col, coef, ADD_VALUES);
            }

            // ---- u-exchange gain from all other bins ----
            for (int k = 0; k < nu; ++k) {
                if (k == j_u) continue;
                const PetscInt col  = gIdxXfast(i_x, k);
                const double   coef = -K(j_u, k);
                Amat->setValue(Irow, col, coef, ADD_VALUES);
            }

            // ---- diagonal ----
            Amat->setValue(Irow, Irow, diag, ADD_VALUES);
        }

        Amat->assemble();
    }

    // ----------------------------------------------------------------
    // 7.  BTC bookkeeping
    // ----------------------------------------------------------------
    const bool record_btc = (btc_data != nullptr && !BTCLocations_.empty());
    if (record_btc) {
        btc_data->resize(BTCLocations_.size());
        for (size_t b = 0; b < BTCLocations_.size(); ++b) {
            std::ostringstream nm;
            nm << "x=" << std::fixed << std::setprecision(2) << BTCLocations_[b];
            btc_data->setSeriesName(b, nm.str());
        }
        std::cout << "Recording BTCs at " << BTCLocations_.size() << " locations\n";
    }

    // Mean concentration at a given x-location:
    //   C(x,t) = INT_0^1 c_u du  ~=  SUM_j c_u_j * du
    // With x-fastest storage, flat index = j * NX + i_x.
    auto meanAtX = [&](const std::vector<double>& cu_vec, double x_loc) -> double
    {
        int i_x = static_cast<int>(x_loc / DX);
        i_x = std::max(0, std::min(NX - 1, i_x));
        double sum = 0.0;
        for (int j = 0; j < nu; ++j)
            sum += cu_vec[static_cast<std::size_t>(j) * NX + i_x];
        return sum * du;
    };

    // ----------------------------------------------------------------
    // 8.  Time loop
    // ----------------------------------------------------------------
    const int total_steps = static_cast<int>(std::ceil(t_end / dt));
    double    current_time = 0.0;
    int       step_count   = 0;

    // Record initial (t = 0) BTC values
    if (record_btc) {
        std::vector<double> vals(BTCLocations_.size());
        for (size_t b = 0; b < BTCLocations_.size(); ++b)
            vals[b] = meanAtX(cu, BTCLocations_[b]);
        btc_data->append(current_time, vals);
    }

    PETScVector c_vec(N);
    PETScVector b_vec(N);

    while (current_time < t_end - 1e-14 * t_end) {

        // ---- Pack cu[] into PETSc vector ----
        {
            std::vector<PetscInt>    idx_v(N);
            std::vector<PetscScalar> val_v(N);
            for (int k = 0; k < N; ++k) {
                idx_v[k] = k;
                val_v[k] = static_cast<PetscScalar>(cu[k]);
            }
            VecSetValues(c_vec.raw(), N, idx_v.data(), val_v.data(), INSERT_VALUES);
            VecAssemblyBegin(c_vec.raw());
            VecAssemblyEnd  (c_vec.raw());
        }

        // ---- Build RHS:  b_j = (1/dt) * c_old_j  +  left-BC ghost terms ----
        {
            PetscInt bs, be;
            b_vec.ownershipRange(bs, be);

            const PetscScalar* c_arr;
            VecGetArrayRead(c_vec.raw(), &c_arr);

            for (PetscInt Irow = bs; Irow < be; ++Irow) {
                const int    j_u = static_cast<int>(Irow) / NX;
                const int    i_x = static_cast<int>(Irow) % NX;
                const double vj  = v[j_u];

                double rhs = static_cast<double>(c_arr[Irow]) * inv_dt;

                // Inlet lies half a cell from the first cell centre.
                if (i_x == 0) {
                    rhs += vj * inv_dx * c_left_;          // advection
                    if (D > 0.0)
                        rhs += 2.0 * D * inv_dx2 * c_left_; // diffusion
                }

                b_vec.setValue(Irow, rhs, INSERT_VALUES);
            }

            VecRestoreArrayRead(c_vec.raw(), &c_arr);
        }
        b_vec.assemble();

        // ---- Solve  A * c_new = b ----
        PETScVector c_new = ksp_prefix ? Amat->solveNew(b_vec, ksp_prefix)
                                       : ((*Amat) / b_vec);

        // ---- Unpack solution ----
        {
            std::vector<PetscInt>    idx_v(N);
            std::vector<PetscScalar> val_v(N);
            for (int k = 0; k < N; ++k) idx_v[k] = k;
            VecGetValues(c_new.raw(), N, idx_v.data(), val_v.data());
            for (int k = 0; k < N; ++k)
                cu[static_cast<std::size_t>(k)] = static_cast<double>(val_v[k]);
        }

        ++step_count;
        current_time += dt;

        // ---- BTC recording ----
        if (record_btc) {
            std::vector<double> vals(BTCLocations_.size());
            for (size_t b = 0; b < BTCLocations_.size(); ++b)
                vals[b] = meanAtX(cu, BTCLocations_[b]);
            btc_data->append(current_time, vals);
        }

        // ---- Progress and optional VTI snapshot ----
        if (output_interval > 0 && step_count % output_interval == 0) {
            std::cout << "  step " << std::setw(6) << step_count
                      << " / "    << total_steps
                      << "   t = " << std::fixed    << std::setprecision(4)
                      << current_time
                      << "  ("    << std::setprecision(1)
                      << 100.0 * current_time / t_end << "%)\n";

            if (!output_dir.empty()) {
                std::ostringstream fname;
                fname << output_dir << "/copula_cu_"
                      << std::setw(5) << std::setfill('0') << step_count
                      << ".vti";
                //writeNamedVTI_Auto(fieldName, fname.str());  // VTK output disabled for Phase 2 testing
            }
        }
    }

    // ----------------------------------------------------------------
    // 9.  Cleanup and summary
    // ----------------------------------------------------------------
    delete Amat;

    std::cout << "\n=== SolveCopulaTransport complete ===\n"
              << "  Final time:  " << current_time << "\n"
              << "  Steps taken: " << step_count   << "\n";
    if (record_btc)
        std::cout << "  BTC points:  " << (*btc_data)[0].size() << "\n";
}
