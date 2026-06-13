// cavity3d.cpp — 3D lid-driven cavity, incompressible Navier-Stokes, HPC edition
// ---------------------------------------------------------------------------
//  Domain : unit cube [0,L]^3 (L = 1 m)
//  Lid    : top face (z = L) moves in +x at U = 1 m/s, all other walls no-slip
//  Solids : 3 small cubes embedded in the domain (immersed no-slip obstacles)
//
//  Numerics
//  --------
//   * MAC staggered grid: u on x-faces, v on y-faces, w on z-faces, p in centres.
//     -> exact discrete divergence/gradient duality, no pressure checkerboard.
//   * Chorin projection (fractional step):
//        1. u* = u^n + dt*(-(u.grad)u + nu*lap u)         (explicit, 2nd-order central)
//        2. lap p = (1/dt) div u*                          (pressure Poisson)
//        3. u^{n+1} = u* - dt grad p                       (divergence-free correction)
//   * Pressure Poisson solved with red-black SOR (colour split -> data-parallel).
//   * Obstacles & walls enter the Poisson as closed faces (homogeneous Neumann).
//
//  HPC
//  ---
//   * OpenMP over the grid with collapse(2); red-black colouring removes the
//     loop-carried dependency that plain Gauss-Seidel has.
//   * First-touch initialisation so pages land on the NUMA node that uses them.
//   * Flat std::vector<double>, i fastest -> unit-stride inner loops, SIMD-friendly.
//
//  Build:  see CMakeLists.txt   (g++ -std=c++20 -O3 -march=native -fopenmp)
//  Usage:  ./cavity3d [N] [Re] [nsteps] [out_every]
// ---------------------------------------------------------------------------
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <span>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// --------------------------------------------------------------------------
// Flat 3D field, row-major with i (x) fastest -> unit stride inner loop.
// --------------------------------------------------------------------------
struct Field {
    int nx, ny, nz;
    std::vector<double> a;

    Field(int x, int y, int z) : nx(x), ny(y), nz(z), a(std::size_t(x) * y * z) {
        // First-touch: zero in parallel so each page is faulted in by the
        // thread (and NUMA node) that will later own it.
        const std::size_t n = a.size();
        double* p = a.data();
#pragma omp parallel for schedule(static)
        for (std::size_t t = 0; t < n; ++t) p[t] = 0.0;
    }

    [[nodiscard]] std::size_t idx(int i, int j, int k) const {
        return (std::size_t(k) * ny + j) * nx + i;
    }
    double&       operator()(int i, int j, int k)       { return a[idx(i, j, k)]; }
    double        operator()(int i, int j, int k) const { return a[idx(i, j, k)]; }
};

// --------------------------------------------------------------------------
// Ghost-cell accessors. The MAC arrays store only the real faces; tangential
// values just outside a wall are produced on the fly so the central stencils
// stay branch-light in the hot loop.
//   - No-slip wall: ghost = -interior  (linear extrapolation to 0 at the wall)
//   - Moving lid (top, x-velocity = U): ghost = 2U - interior
// We only ever step +/-1 in a SINGLE direction from an interior face, so the
// single-branch corner handling below is exact for every stencil we evaluate.
// --------------------------------------------------------------------------
inline double Uget(const Field& u, int i, int j, int k, int ny, int nz, double Ulid) {
    if (j < 0)    return -u(i, 0, k);          // y=0 wall
    if (j >= ny)  return -u(i, ny - 1, k);     // y=L wall
    if (k < 0)    return -u(i, j, 0);          // z=0 wall
    if (k >= nz)  return 2.0 * Ulid - u(i, j, nz - 1);  // moving lid
    return u(i, j, k);
}
inline double Vget(const Field& v, int i, int j, int k, int nx, int nz) {
    if (i < 0)    return -v(0, j, k);
    if (i >= nx)  return -v(nx - 1, j, k);
    if (k < 0)    return -v(i, j, 0);
    if (k >= nz)  return -v(i, j, nz - 1);     // lid has no y-velocity
    return v(i, j, k);
}
inline double Wget(const Field& w, int i, int j, int k, int nx, int ny) {
    if (i < 0)    return -w(0, j, k);
    if (i >= nx)  return -w(nx - 1, j, k);
    if (j < 0)    return -w(i, 0, k);
    if (j >= ny)  return -w(i, ny - 1, k);
    return w(i, j, k);
}

// --------------------------------------------------------------------------
// Simulation
// --------------------------------------------------------------------------
struct Cavity {
    int    N;          // cells per side (cubic grid)
    double L = 1.0;    // domain size [m]
    double U = 1.0;    // lid velocity [m/s]
    double Re;         // Reynolds number -> nu = U*L/Re
    double nu, h, dt;

    Field u, v, w;     // velocities on staggered faces
    Field us, vs, ws;  // intermediate (starred) velocities
    Field p, rhs;      // pressure, Poisson RHS
    std::vector<char> solid;  // cell mask: 1 = solid obstacle

    Cavity(int n, double re)
        : N(n), Re(re),
          u(n + 1, n, n), v(n, n + 1, n), w(n, n, n + 1),
          us(n + 1, n, n), vs(n, n + 1, n), ws(n, n, n + 1),
          p(n, n, n), rhs(n, n, n),
          solid(std::size_t(n) * n * n, 0) {
        nu = U * L / Re;
        h  = L / N;
        // Stable explicit dt: convective (CFL) and diffusive limits, with margin.
        const double Vchar  = 3.0 * U;                 // headroom for local speed-up
        const double dt_cfl = h / Vchar;
        const double dt_dif = h * h / (6.0 * nu);
        dt = 0.5 * std::min(dt_cfl, dt_dif);
        build_obstacles();
    }

    [[nodiscard]] std::size_t cidx(int i, int j, int k) const {
        return (std::size_t(k) * N + j) * N + i;
    }
    [[nodiscard]] bool is_solid(int i, int j, int k) const {
        return solid[cidx(i, j, k)] != 0;
    }

    // Three solid cubes placed inside the cavity (centres + half-width, metres).
    void build_obstacles() {
        struct Cube { double cx, cy, cz, half; };
        const Cube cubes[3] = {
            {0.30, 0.30, 0.30, 0.09},
            {0.62, 0.60, 0.42, 0.08},
            {0.45, 0.32, 0.70, 0.07},
        };
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    const double x = (i + 0.5) * h, y = (j + 0.5) * h, z = (k + 0.5) * h;
                    for (const auto& c : cubes)
                        if (std::abs(x - c.cx) <= c.half &&
                            std::abs(y - c.cy) <= c.half &&
                            std::abs(z - c.cz) <= c.half) {
                            solid[cidx(i, j, k)] = 1;
                            break;
                        }
                }
    }

    // Is an interior velocity face a fluid face (both adjacent cells fluid)?
    [[nodiscard]] bool fluidU(int i, int j, int k) const {  // x-face, 1<=i<=N-1
        return !is_solid(i - 1, j, k) && !is_solid(i, j, k);
    }
    [[nodiscard]] bool fluidV(int i, int j, int k) const {  // y-face, 1<=j<=N-1
        return !is_solid(i, j - 1, k) && !is_solid(i, j, k);
    }
    [[nodiscard]] bool fluidW(int i, int j, int k) const {  // z-face, 1<=k<=N-1
        return !is_solid(i, j, k - 1) && !is_solid(i, j, k);
    }

    // ----------------------------------------------------------------------
    // Step 1: intermediate velocities u* = u + dt(-(u.grad)u + nu lap u).
    // Only interior fluid faces are updated; wall/solid faces stay 0 (no-slip).
    // ----------------------------------------------------------------------
    void predictor() {
        const double hi = 1.0 / h, h2i = 1.0 / (h * h);

        // --- u-momentum (x-faces) ---
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 1; i < N; ++i) {
                    if (!fluidU(i, j, k)) { us(i, j, k) = 0.0; continue; }
                    const double uc = u(i, j, k);
                    const double vbar = 0.25 * (v(i - 1, j, k) + v(i, j, k) +
                                                v(i - 1, j + 1, k) + v(i, j + 1, k));
                    const double wbar = 0.25 * (w(i - 1, j, k) + w(i, j, k) +
                                                w(i - 1, j, k + 1) + w(i, j, k + 1));
                    const double uxp = u(i + 1, j, k), uxm = u(i - 1, j, k);
                    const double uyp = Uget(u, i, j + 1, k, N, N, U);
                    const double uym = Uget(u, i, j - 1, k, N, N, U);
                    const double uzp = Uget(u, i, j, k + 1, N, N, U);
                    const double uzm = Uget(u, i, j, k - 1, N, N, U);
                    const double adv = uc * (uxp - uxm) * 0.5 * hi +
                                       vbar * (uyp - uym) * 0.5 * hi +
                                       wbar * (uzp - uzm) * 0.5 * hi;
                    const double lap = (uxp + uxm + uyp + uym + uzp + uzm - 6.0 * uc) * h2i;
                    us(i, j, k) = uc + dt * (-adv + nu * lap);
                }

        // --- v-momentum (y-faces) ---
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 1; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (!fluidV(i, j, k)) { vs(i, j, k) = 0.0; continue; }
                    const double vc = v(i, j, k);
                    const double ubar = 0.25 * (u(i, j - 1, k) + u(i + 1, j - 1, k) +
                                                u(i, j, k) + u(i + 1, j, k));
                    const double wbar = 0.25 * (w(i, j - 1, k) + w(i, j, k) +
                                                w(i, j - 1, k + 1) + w(i, j, k + 1));
                    const double vyp = v(i, j + 1, k), vym = v(i, j - 1, k);
                    const double vxp = Vget(v, i + 1, j, k, N, N);
                    const double vxm = Vget(v, i - 1, j, k, N, N);
                    const double vzp = Vget(v, i, j, k + 1, N, N);
                    const double vzm = Vget(v, i, j, k - 1, N, N);
                    const double adv = ubar * (vxp - vxm) * 0.5 * hi +
                                       vc * (vyp - vym) * 0.5 * hi +
                                       wbar * (vzp - vzm) * 0.5 * hi;
                    const double lap = (vxp + vxm + vyp + vym + vzp + vzm - 6.0 * vc) * h2i;
                    vs(i, j, k) = vc + dt * (-adv + nu * lap);
                }

        // --- w-momentum (z-faces) ---
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 1; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (!fluidW(i, j, k)) { ws(i, j, k) = 0.0; continue; }
                    const double wc = w(i, j, k);
                    const double ubar = 0.25 * (u(i, j, k - 1) + u(i + 1, j, k - 1) +
                                                u(i, j, k) + u(i + 1, j, k));
                    const double vbar = 0.25 * (v(i, j, k - 1) + v(i, j + 1, k - 1) +
                                                v(i, j, k) + v(i, j + 1, k));
                    const double wzp = w(i, j, k + 1), wzm = w(i, j, k - 1);
                    const double wxp = Wget(w, i + 1, j, k, N, N);
                    const double wxm = Wget(w, i - 1, j, k, N, N);
                    const double wyp = Wget(w, i, j + 1, k, N, N);
                    const double wym = Wget(w, i, j - 1, k, N, N);
                    const double adv = ubar * (wxp - wxm) * 0.5 * hi +
                                       vbar * (wyp - wym) * 0.5 * hi +
                                       wc * (wzp - wzm) * 0.5 * hi;
                    const double lap = (wxp + wxm + wyp + wym + wzp + wzm - 6.0 * wc) * h2i;
                    ws(i, j, k) = wc + dt * (-adv + nu * lap);
                }
    }

    // ----------------------------------------------------------------------
    // Step 2: pressure Poisson  lap p = (1/dt) div u*  via red-black SOR.
    // Closed faces (walls, solids) -> dropped from the stencil = Neumann BC.
    // ----------------------------------------------------------------------
    void pressure_poisson(int max_sweeps, double tol) {
        const double hi = 1.0 / h, h2 = h * h;

        // RHS = div(u*) / dt  on fluid cells.
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (is_solid(i, j, k)) { rhs(i, j, k) = 0.0; continue; }
                    const double div = (us(i + 1, j, k) - us(i, j, k) +
                                        vs(i, j + 1, k) - vs(i, j, k) +
                                        ws(i, j, k + 1) - ws(i, j, k)) * hi;
                    rhs(i, j, k) = div / dt;
                }

        const double omega = 1.7;  // over-relaxation
        for (int sweep = 0; sweep < max_sweeps; ++sweep) {
            double resmax = 0.0;
            for (int colour = 0; colour < 2; ++colour) {
#pragma omp parallel for collapse(2) schedule(static) reduction(max : resmax)
                for (int k = 0; k < N; ++k)
                    for (int j = 0; j < N; ++j)
                        for (int i = 0; i < N; ++i) {
                            if (((i + j + k) & 1) != colour) continue;
                            if (is_solid(i, j, k)) continue;
                            // Open (fluid) neighbour faces only.
                            double sum = 0.0;
                            int    cnt = 0;
                            if (i + 1 < N && !is_solid(i + 1, j, k)) { sum += p(i + 1, j, k); ++cnt; }
                            if (i - 1 >= 0 && !is_solid(i - 1, j, k)) { sum += p(i - 1, j, k); ++cnt; }
                            if (j + 1 < N && !is_solid(i, j + 1, k)) { sum += p(i, j + 1, k); ++cnt; }
                            if (j - 1 >= 0 && !is_solid(i, j - 1, k)) { sum += p(i, j - 1, k); ++cnt; }
                            if (k + 1 < N && !is_solid(i, j, k + 1)) { sum += p(i, j, k + 1); ++cnt; }
                            if (k - 1 >= 0 && !is_solid(i, j, k - 1)) { sum += p(i, j, k - 1); ++cnt; }
                            if (cnt == 0) continue;
                            const double pnew = (sum - h2 * rhs(i, j, k)) / cnt;
                            const double pold = p(i, j, k);
                            p(i, j, k) = pold + omega * (pnew - pold);
                            const double r = std::abs(pnew - pold);
                            if (r > resmax) resmax = r;
                        }
            }
            if (resmax < tol) break;
        }
    }

    // ----------------------------------------------------------------------
    // Step 3: correct velocities to make them divergence-free.
    // ----------------------------------------------------------------------
    void corrector() {
        const double hi = 1.0 / h;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 1; i < N; ++i)
                    if (fluidU(i, j, k))
                        u(i, j, k) = us(i, j, k) - dt * (p(i, j, k) - p(i - 1, j, k)) * hi;
                    else
                        u(i, j, k) = 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 1; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    if (fluidV(i, j, k))
                        v(i, j, k) = vs(i, j, k) - dt * (p(i, j, k) - p(i, j - 1, k)) * hi;
                    else
                        v(i, j, k) = 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 1; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    if (fluidW(i, j, k))
                        w(i, j, k) = ws(i, j, k) - dt * (p(i, j, k) - p(i, j, k - 1)) * hi;
                    else
                        w(i, j, k) = 0.0;
    }

    // Max |divergence| over fluid cells — the health check of the projection.
    [[nodiscard]] double max_divergence() const {
        double dmax = 0.0;
        const double hi = 1.0 / h;
#pragma omp parallel for collapse(2) schedule(static) reduction(max : dmax)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (is_solid(i, j, k)) continue;
                    const double d = std::abs((u(i + 1, j, k) - u(i, j, k) +
                                               v(i, j + 1, k) - v(i, j, k) +
                                               w(i, j, k + 1) - w(i, j, k)) * hi);
                    if (d > dmax) dmax = d;
                }
        return dmax;
    }

    void step(int poisson_sweeps) {
        predictor();
        pressure_poisson(poisson_sweeps, 1e-6);
        corrector();
    }

    // Legacy VTK STRUCTURED_POINTS, cell data: pressure, solid mask, velocity.
    void write_vtk(const std::string& fname) const {
        std::ofstream f(fname);
        f << "# vtk DataFile Version 3.0\n3D lid-driven cavity\nASCII\n";
        f << "DATASET STRUCTURED_POINTS\n";
        f << "DIMENSIONS " << N + 1 << ' ' << N + 1 << ' ' << N + 1 << '\n';
        f << "ORIGIN 0 0 0\nSPACING " << h << ' ' << h << ' ' << h << '\n';
        f << "CELL_DATA " << std::size_t(N) * N * N << '\n';

        f << "SCALARS pressure double 1\nLOOKUP_TABLE default\n";
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) f << p(i, j, k) << '\n';

        f << "SCALARS solid double 1\nLOOKUP_TABLE default\n";
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) f << (is_solid(i, j, k) ? 1.0 : 0.0) << '\n';

        f << "VECTORS velocity double\n";
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    // Interpolate staggered faces to the cell centre.
                    const double uc = 0.5 * (u(i, j, k) + u(i + 1, j, k));
                    const double vc = 0.5 * (v(i, j, k) + v(i, j + 1, k));
                    const double wc = 0.5 * (w(i, j, k) + w(i, j, k + 1));
                    f << uc << ' ' << vc << ' ' << wc << '\n';
                }
    }
};

int main(int argc, char** argv) {
    const int    N         = (argc > 1) ? std::atoi(argv[1]) : 64;
    const double Re        = (argc > 2) ? std::atof(argv[2]) : 100.0;
    const int    nsteps    = (argc > 3) ? std::atoi(argv[3]) : 4000;
    const int    out_every = (argc > 4) ? std::atoi(argv[4]) : 1000;
    const int    poisson_sweeps = 60;

    // Line-buffer stdout so progress is visible live when piped (e.g. the Qt GUI).
    std::setvbuf(stdout, nullptr, _IOLBF, 0);

    Cavity sim(N, Re);

    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    std::size_t nsolid = 0;
    for (char s : sim.solid) nsolid += (s != 0);

    std::printf("=== 3D lid-driven cavity (MAC projection, OpenMP) ===\n");
    std::printf("grid      : %d^3 = %zu cells   (%zu solid)\n",
                N, std::size_t(N) * N * N, nsolid);
    std::printf("Re        : %.1f   nu = %.3e   h = %.4e\n", Re, sim.nu, sim.h);
    std::printf("dt        : %.4e   steps = %d\n", sim.dt, nsteps);
    std::printf("threads   : %d\n\n", nthreads);

    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();

    const int mon_every = std::max(1, out_every / 20);  // residual monitor: finer than VTK
    for (int s = 1; s <= nsteps; ++s) {
        sim.step(poisson_sweeps);
        if (s % out_every == 0 || s == nsteps)
            sim.write_vtk("cavity_" + std::to_string(s) + ".vtk");  // write BEFORE printing
        if (s % mon_every == 0 || s == nsteps) {
            const double divmax = sim.max_divergence();
            const double elapsed = std::chrono::duration<double>(clock::now() - t0).count();
            const double mlups = double(s) * std::size_t(N) * N * N / 1e6 / elapsed;
            std::printf("step %6d   t = %8.4f s   max|div| = %.3e   %.1f MLUPS\n",
                        s, s * sim.dt, divmax, mlups);
        }
    }

    const double total = std::chrono::duration<double>(clock::now() - t0).count();
    std::printf("\ndone in %.2f s  ->  %.1f MLUPS (lattice-cell updates / s)\n",
                total, double(nsteps) * std::size_t(N) * N * N / 1e6 / total);
    return 0;
}
