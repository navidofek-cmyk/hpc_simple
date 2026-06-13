// cavity3d_mpi.cpp — 3D lid-driven cavity, MPI + OpenMP HYBRID
// ---------------------------------------------------------------------------
// Same physics & MAC projection as cavity3d.cpp, distributed across MPI ranks
// with a 1D slab decomposition along z (the slowest-varying index, so each
// z-plane is a single contiguous block in memory -> halo exchange is one cheap
// MPI_Sendrecv of nx*ny doubles, no packing).
//
// Per rank:
//   * owns nzl cell-layers (global k in [kb, kb+nzl)), plus ONE ghost layer of
//     cells on each z-side (local index lk: 1..nzl owned, 0 and nzl+1 ghost).
//   * fields carry z-ghosts; the generic exchange() routine swaps boundary
//     planes with the rank below/above (MPI_PROC_NULL = no-op at the domain ends).
//   * OpenMP parallelises the loops inside each rank (hybrid MPI+OpenMP).
//
// Pressure Poisson: distributed red-black SOR. Each colour reads the other
// colour's interface values, so the p-halo is exchanged BETWEEN colours. The
// pure-Neumann null space is removed with a global mean (MPI_Allreduce).
//
// Output: each rank interpolates its slab to cell centres; rank 0 gathers
// (MPI_Gatherv, slabs concatenate in rank order = global order) and writes one
// VTK identical in format to the serial solver, so results are directly diffable.
//
// Build:  mpic++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mpi.cpp -o cavity3d_mpi
// Run:    mpirun -np 4 ./cavity3d_mpi [N] [Re] [nsteps] [out_every]
//         OMP_NUM_THREADS=3 mpirun -np 4 ./cavity3d_mpi 64 100 4000 1000   # hybrid
// ---------------------------------------------------------------------------
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#include <mpi.h>
#ifdef _OPENMP
#include <omp.h>
#endif

// Local field with one z-ghost layer on each side: z-size = nzl+2.
// A z-plane (fixed lk) is contiguous: [lk*nx*ny, (lk+1)*nx*ny).
struct Field {
    int nx, ny, nzl;
    std::vector<double> a;
    Field(int x, int y, int nz) : nx(x), ny(y), nzl(nz), a(std::size_t(x) * y * (nz + 2), 0.0) {}
    [[nodiscard]] std::size_t id(int i, int j, int lk) const { return (std::size_t(lk) * ny + j) * nx + i; }
    double&       operator()(int i, int j, int lk)       { return a[id(i, j, lk)]; }
    double        operator()(int i, int j, int lk) const { return a[id(i, j, lk)]; }
    double*       plane(int lk)       { return a.data() + std::size_t(lk) * nx * ny; }
    const double* plane(int lk) const { return a.data() + std::size_t(lk) * nx * ny; }
};

// Swap boundary z-planes with neighbours. Owned: lk=1..nzl; ghosts: 0, nzl+1.
//   to/from above: send lk=nzl, recv into lk=nzl+1
//   to/from below: send lk=1,   recv into lk=0
static void exchange(Field& f, int below, int above, MPI_Comm comm) {
    const int plane = f.nx * f.ny;
    MPI_Sendrecv(f.plane(f.nzl), plane, MPI_DOUBLE, above, 0,
                 f.plane(f.nzl + 1), plane, MPI_DOUBLE, above, 1, comm, MPI_STATUS_IGNORE);
    MPI_Sendrecv(f.plane(1), plane, MPI_DOUBLE, below, 1,
                 f.plane(0), plane, MPI_DOUBLE, below, 0, comm, MPI_STATUS_IGNORE);
}

struct Cavity {
    int    N, P, rank, kb, nzl, below, above;
    bool   isBot, isTop;
    double L = 1.0, U = 1.0, Re, nu, h, dt;
    MPI_Comm comm;

    Field u, v, w, us, vs, ws, p, rhs;
    std::vector<char> solid;  // z-size nzl+2 (incl. ghosts), filled from global coords

    Cavity(int n, double re, int p, int r, MPI_Comm c)
        : N(n), P(p), rank(r), Re(re), comm(c),
          u(n + 1, n, slab_nz(n, p, r)), v(n, n + 1, slab_nz(n, p, r)),
          w(n, n, slab_nz(n, p, r)), us(n + 1, n, slab_nz(n, p, r)),
          vs(n, n + 1, slab_nz(n, p, r)), ws(n, n, slab_nz(n, p, r)),
          p(n, n, slab_nz(n, p, r)), rhs(n, n, slab_nz(n, p, r)) {
        nzl   = slab_nz(n, p, r);
        kb    = slab_kb(n, p, r);
        below = (r > 0) ? r - 1 : MPI_PROC_NULL;
        above = (r < p - 1) ? r + 1 : MPI_PROC_NULL;
        isBot = (r == 0);
        isTop = (r == p - 1);
        nu = U * L / Re;
        h  = L / N;
        dt = 0.5 * std::min(h / (3.0 * U), h * h / (6.0 * nu));
        build_mask();
    }

    static int slab_nz(int N, int P, int r) { return N / P + (r < N % P ? 1 : 0); }
    static int slab_kb(int N, int P, int r) { return r * (N / P) + std::min(r, N % P); }

    [[nodiscard]] std::size_t cid(int i, int j, int lk) const { return (std::size_t(lk) * N + j) * N + i; }
    [[nodiscard]] bool sol(int i, int j, int lk) const { return solid[cid(i, j, lk)] != 0; }

    void build_mask() {
        solid.assign(std::size_t(N) * N * (nzl + 2), 0);
        struct Cube { double cx, cy, cz, half; };
        const Cube cubes[3] = {
            {0.30, 0.30, 0.30, 0.09}, {0.62, 0.60, 0.42, 0.08}, {0.45, 0.32, 0.70, 0.07}};
        for (int lk = 0; lk <= nzl + 1; ++lk) {
            const int gk = kb + lk - 1;          // global cell index
            if (gk < 0 || gk >= N) continue;     // outside domain -> stays 0 (unused)
            const double z = (gk + 0.5) * h;
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    const double x = (i + 0.5) * h, y = (j + 0.5) * h;
                    for (const auto& cu : cubes)
                        if (std::abs(x - cu.cx) <= cu.half && std::abs(y - cu.cy) <= cu.half &&
                            std::abs(z - cu.cz) <= cu.half) { solid[cid(i, j, lk)] = 1; break; }
                }
        }
    }

    [[nodiscard]] bool fluidU(int i, int j, int lk) const { return !sol(i - 1, j, lk) && !sol(i, j, lk); }
    [[nodiscard]] bool fluidV(int i, int j, int lk) const { return !sol(i, j - 1, lk) && !sol(i, j, lk); }
    [[nodiscard]] bool fluidW(int i, int j, int lk) const { return !sol(i, j, lk - 1) && !sol(i, j, lk); }

    // Exchange velocity/pressure ghosts and apply the physical z-wall ghosts on
    // the end ranks (tangential no-slip at z=0, moving lid at z=L).
    void sync_velocity() {
        exchange(u, below, above, comm);
        exchange(v, below, above, comm);
        exchange(w, below, above, comm);
        const int n = N;
        if (isBot) {  // z=0 wall: tangential u,v -> ghost = -interior
#pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i <= n; ++i) u(i, j, 0) = -u(i, j, 1);
#pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j <= n; ++j)
                for (int i = 0; i < n; ++i) v(i, j, 0) = -v(i, j, 1);
        }
        if (isTop) {  // lid z=L: u -> 2U - interior, v -> -interior, w(top ghost)=0
#pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i <= n; ++i) u(i, j, nzl + 1) = 2.0 * U - u(i, j, nzl);
#pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j <= n; ++j)
                for (int i = 0; i < n; ++i) v(i, j, nzl + 1) = -v(i, j, nzl);
#pragma omp parallel for collapse(2) schedule(static)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) w(i, j, nzl + 1) = 0.0;
        }
    }

    void predictor() {
        const double hi = 1.0 / h, h2i = 1.0 / (h * h);
        const int    n  = N;
        // u-momentum (x-faces). y-ghosts inline (-interior); z-ghosts from array.
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 1; i < n; ++i) {
                    if (!fluidU(i, j, lk)) { us(i, j, lk) = 0.0; continue; }
                    const double uc = u(i, j, lk);
                    const double vbar = 0.25 * (v(i - 1, j, lk) + v(i, j, lk) + v(i - 1, j + 1, lk) + v(i, j + 1, lk));
                    const double wbar = 0.25 * (w(i - 1, j, lk) + w(i, j, lk) + w(i - 1, j, lk + 1) + w(i, j, lk + 1));
                    const double uxp = u(i + 1, j, lk), uxm = u(i - 1, j, lk);
                    const double uyp = (j + 1 < n) ? u(i, j + 1, lk) : -u(i, n - 1, lk);
                    const double uym = (j - 1 >= 0) ? u(i, j - 1, lk) : -u(i, 0, lk);
                    const double uzp = u(i, j, lk + 1), uzm = u(i, j, lk - 1);
                    const double adv = uc * (uxp - uxm) * 0.5 * hi + vbar * (uyp - uym) * 0.5 * hi + wbar * (uzp - uzm) * 0.5 * hi;
                    const double lap = (uxp + uxm + uyp + uym + uzp + uzm - 6.0 * uc) * h2i;
                    us(i, j, lk) = uc + dt * (-adv + nu * lap);
                }
        // v-momentum (y-faces).
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 1; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    if (!fluidV(i, j, lk)) { vs(i, j, lk) = 0.0; continue; }
                    const double vc = v(i, j, lk);
                    const double ubar = 0.25 * (u(i, j - 1, lk) + u(i + 1, j - 1, lk) + u(i, j, lk) + u(i + 1, j, lk));
                    const double wbar = 0.25 * (w(i, j - 1, lk) + w(i, j, lk) + w(i, j - 1, lk + 1) + w(i, j, lk + 1));
                    const double vyp = v(i, j + 1, lk), vym = v(i, j - 1, lk);
                    const double vxp = (i + 1 < n) ? v(i + 1, j, lk) : -v(n - 1, j, lk);
                    const double vxm = (i - 1 >= 0) ? v(i - 1, j, lk) : -v(0, j, lk);
                    const double vzp = v(i, j, lk + 1), vzm = v(i, j, lk - 1);
                    const double adv = ubar * (vxp - vxm) * 0.5 * hi + vc * (vyp - vym) * 0.5 * hi + wbar * (vzp - vzm) * 0.5 * hi;
                    const double lap = (vxp + vxm + vyp + vym + vzp + vzm - 6.0 * vc) * h2i;
                    vs(i, j, lk) = vc + dt * (-adv + nu * lap);
                }
        // w-momentum (z-faces). Face lk sits between cells lk-1 and lk; global
        // face index gk = kb+lk-1 must be interior (1..N-1) to be updated.
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const int gk = kb + lk - 1;
                    if (gk < 1 || gk > n - 1 || !fluidW(i, j, lk)) { ws(i, j, lk) = 0.0; continue; }
                    const double wc = w(i, j, lk);
                    const double ubar = 0.25 * (u(i, j, lk - 1) + u(i + 1, j, lk - 1) + u(i, j, lk) + u(i + 1, j, lk));
                    const double vbar = 0.25 * (v(i, j, lk - 1) + v(i, j + 1, lk - 1) + v(i, j, lk) + v(i, j + 1, lk));
                    const double wzp = w(i, j, lk + 1), wzm = w(i, j, lk - 1);
                    const double wxp = (i + 1 < n) ? w(i + 1, j, lk) : -w(n - 1, j, lk);
                    const double wxm = (i - 1 >= 0) ? w(i - 1, j, lk) : -w(0, j, lk);
                    const double wyp = (j + 1 < n) ? w(i, j + 1, lk) : -w(i, n - 1, lk);
                    const double wym = (j - 1 >= 0) ? w(i, j - 1, lk) : -w(i, 0, lk);
                    const double adv = ubar * (wxp - wxm) * 0.5 * hi + vbar * (wyp - wym) * 0.5 * hi + wc * (wzp - wzm) * 0.5 * hi;
                    const double lap = (wxp + wxm + wyp + wym + wzp + wzm - 6.0 * wc) * h2i;
                    ws(i, j, lk) = wc + dt * (-adv + nu * lap);
                }
    }

    void build_rhs() {
        exchange(ws, below, above, comm);  // divergence of top cell needs ws(lk+1)
        const double hi = 1.0 / h;
        const int    n  = N;
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    if (sol(i, j, lk)) { rhs(i, j, lk) = 0.0; continue; }
                    const double div = (us(i + 1, j, lk) - us(i, j, lk) + vs(i, j + 1, lk) - vs(i, j, lk) +
                                        ws(i, j, lk + 1) - ws(i, j, lk)) * hi;
                    rhs(i, j, lk) = div / dt;
                }
    }

    // Global Neumann null-space removal: subtract the mean p over all fluid cells.
    void remove_mean() {
        const int n = N;
        double lsum = 0.0; long long lcnt = 0;
#pragma omp parallel for collapse(2) schedule(static) reduction(+ : lsum, lcnt)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (!sol(i, j, lk)) { lsum += p(i, j, lk); ++lcnt; }
        double gsum; long long gcnt;
        MPI_Allreduce(&lsum, &gsum, 1, MPI_DOUBLE, MPI_SUM, comm);
        MPI_Allreduce(&lcnt, &gcnt, 1, MPI_LONG_LONG, MPI_SUM, comm);
        if (gcnt == 0) return;
        const double mean = gsum / double(gcnt);
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (!sol(i, j, lk)) p(i, j, lk) -= mean;
    }

    void sor_colour(int colour) {
        const double h2 = h * h;
        const int    n  = N;
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const int gk = kb + lk - 1;
                    if (((i + j + gk) & 1) != colour) continue;
                    if (sol(i, j, lk)) continue;
                    double sum = 0.0; int cnt = 0;
                    if (i + 1 < n && !sol(i + 1, j, lk)) { sum += p(i + 1, j, lk); ++cnt; }
                    if (i - 1 >= 0 && !sol(i - 1, j, lk)) { sum += p(i - 1, j, lk); ++cnt; }
                    if (j + 1 < n && !sol(i, j + 1, lk)) { sum += p(i, j + 1, lk); ++cnt; }
                    if (j - 1 >= 0 && !sol(i, j - 1, lk)) { sum += p(i, j - 1, lk); ++cnt; }
                    if (gk + 1 < n && !sol(i, j, lk + 1)) { sum += p(i, j, lk + 1); ++cnt; }
                    if (gk - 1 >= 0 && !sol(i, j, lk - 1)) { sum += p(i, j, lk - 1); ++cnt; }
                    if (cnt == 0) continue;
                    const double pnew = (sum - h2 * rhs(i, j, lk)) / cnt;
                    p(i, j, lk) += 1.7 * (pnew - p(i, j, lk));
                }
    }

    void pressure_poisson(int sweeps) {
        for (int s = 0; s < sweeps; ++s) {
            exchange(p, below, above, comm); sor_colour(0);
            exchange(p, below, above, comm); sor_colour(1);
        }
        exchange(p, below, above, comm);
        remove_mean();
        exchange(p, below, above, comm);  // ghosts current for the corrector
    }

    void corrector() {
        const double hi = 1.0 / h;
        const int    n  = N;
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 1; i < n; ++i)
                    u(i, j, lk) = fluidU(i, j, lk) ? us(i, j, lk) - dt * (p(i, j, lk) - p(i - 1, j, lk)) * hi : 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 1; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    v(i, j, lk) = fluidV(i, j, lk) ? vs(i, j, lk) - dt * (p(i, j, lk) - p(i, j - 1, lk)) * hi : 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const int gk = kb + lk - 1;
                    w(i, j, lk) = (gk >= 1 && gk <= n - 1 && fluidW(i, j, lk))
                                      ? ws(i, j, lk) - dt * (p(i, j, lk) - p(i, j, lk - 1)) * hi
                                      : 0.0;
                }
    }

    void step(int sweeps) {
        sync_velocity();
        predictor();
        build_rhs();
        pressure_poisson(sweeps);
        corrector();
    }

    [[nodiscard]] double max_divergence() {
        exchange(w, below, above, comm);
        const double hi = 1.0 / h;
        const int    n  = N;
        double dmax = 0.0;
#pragma omp parallel for collapse(2) schedule(static) reduction(max : dmax)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    if (sol(i, j, lk)) continue;
                    const double d = std::abs((u(i + 1, j, lk) - u(i, j, lk) + v(i, j + 1, lk) - v(i, j, lk) +
                                               w(i, j, lk + 1) - w(i, j, lk)) * hi);
                    if (d > dmax) dmax = d;
                }
        double gmax;
        MPI_Allreduce(&dmax, &gmax, 1, MPI_DOUBLE, MPI_MAX, comm);
        return gmax;
    }

    // Gather cell-centred fields to rank 0 and write one VTK (same format as serial).
    void write_vtk(const std::string& fname) {
        exchange(w, below, above, comm);  // wc of top cell needs w(lk+1)
        const int n = N;
        const std::size_t loc = std::size_t(n) * n * nzl;
        std::vector<double> pc(loc), ux(loc), uy(loc), uz(loc), sm(loc);
#pragma omp parallel for collapse(2) schedule(static)
        for (int lk = 1; lk <= nzl; ++lk)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    const std::size_t o = (std::size_t(lk - 1) * n + j) * n + i;
                    pc[o] = p(i, j, lk);
                    sm[o] = sol(i, j, lk) ? 1.0 : 0.0;
                    ux[o] = 0.5 * (u(i, j, lk) + u(i + 1, j, lk));
                    uy[o] = 0.5 * (v(i, j, lk) + v(i, j + 1, lk));
                    uz[o] = 0.5 * (w(i, j, lk) + w(i, j, lk + 1));
                }
        // Gather to rank 0 (slabs concatenate in rank order = global z order).
        std::vector<int> counts(P), displ(P);
        for (int r = 0; r < P; ++r) counts[r] = n * n * slab_nz(N, P, r);
        for (int r = 1; r < P; ++r) displ[r] = displ[r - 1] + counts[r - 1];
        const std::size_t tot = std::size_t(n) * n * n;
        std::vector<double> Pc, Ux, Uy, Uz, Sm;
        if (rank == 0) { Pc.resize(tot); Ux.resize(tot); Uy.resize(tot); Uz.resize(tot); Sm.resize(tot); }
        MPI_Gatherv(pc.data(), int(loc), MPI_DOUBLE, Pc.data(), counts.data(), displ.data(), MPI_DOUBLE, 0, comm);
        MPI_Gatherv(ux.data(), int(loc), MPI_DOUBLE, Ux.data(), counts.data(), displ.data(), MPI_DOUBLE, 0, comm);
        MPI_Gatherv(uy.data(), int(loc), MPI_DOUBLE, Uy.data(), counts.data(), displ.data(), MPI_DOUBLE, 0, comm);
        MPI_Gatherv(uz.data(), int(loc), MPI_DOUBLE, Uz.data(), counts.data(), displ.data(), MPI_DOUBLE, 0, comm);
        MPI_Gatherv(sm.data(), int(loc), MPI_DOUBLE, Sm.data(), counts.data(), displ.data(), MPI_DOUBLE, 0, comm);
        if (rank != 0) return;
        std::ofstream f(fname);
        f << "# vtk DataFile Version 3.0\n3D lid-driven cavity (MPI)\nASCII\nDATASET STRUCTURED_POINTS\n";
        f << "DIMENSIONS " << n + 1 << ' ' << n + 1 << ' ' << n + 1 << "\nORIGIN 0 0 0\n";
        f << "SPACING " << h << ' ' << h << ' ' << h << "\nCELL_DATA " << tot << '\n';
        f << "SCALARS pressure double 1\nLOOKUP_TABLE default\n";
        for (std::size_t t = 0; t < tot; ++t) f << Pc[t] << '\n';
        f << "SCALARS solid double 1\nLOOKUP_TABLE default\n";
        for (std::size_t t = 0; t < tot; ++t) f << Sm[t] << '\n';
        f << "VECTORS velocity double\n";
        for (std::size_t t = 0; t < tot; ++t) f << Ux[t] << ' ' << Uy[t] << ' ' << Uz[t] << '\n';
    }
};

int main(int argc, char** argv) {
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int P, rank;
    MPI_Comm_size(MPI_COMM_WORLD, &P);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Line-buffer stdout so progress is visible live when piped (e.g. the Qt GUI).
    std::setvbuf(stdout, nullptr, _IOLBF, 0);

    const int    N         = (argc > 1) ? std::atoi(argv[1]) : 64;
    const double Re        = (argc > 2) ? std::atof(argv[2]) : 100.0;
    const int    nsteps    = (argc > 3) ? std::atoi(argv[3]) : 4000;
    const int    out_every = (argc > 4) ? std::atoi(argv[4]) : 1000;
    const int    sweeps    = 60;

    if (N % P != 0 && rank == 0)
        std::printf("note: N=%d not divisible by P=%d -> uneven slabs (still correct)\n", N, P);

    Cavity sim(N, Re, P, rank, MPI_COMM_WORLD);

    long long lsolid = 0;
    for (int lk = 1; lk <= sim.nzl; ++lk)
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) lsolid += sim.sol(i, j, lk);
    long long gsolid;
    MPI_Reduce(&lsolid, &gsolid, 1, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

    int nth = 1;
#ifdef _OPENMP
    nth = omp_get_max_threads();
#endif
    if (rank == 0) {
        std::printf("=== 3D lid-driven cavity (MPI + OpenMP, z-slab decomposition) ===\n");
        std::printf("grid      : %d^3 = %lld cells   (%lld solid)\n", N, (long long)N * N * N, gsolid);
        std::printf("ranks     : %d   threads/rank : %d   (= %d total)\n", P, nth, P * nth);
        std::printf("Re        : %.1f   nu = %.3e   h = %.4e   dt = %.4e\n", Re, sim.nu, sim.h, sim.dt);
        std::printf("steps     : %d\n\n", nsteps);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    const double t0 = MPI_Wtime();
    const int mon_every = std::max(1, out_every / 20);  // residual monitor: finer than VTK
    for (int s = 1; s <= nsteps; ++s) {
        sim.step(sweeps);
        if (s % out_every == 0 || s == nsteps)
            sim.write_vtk("cavity_mpi_" + std::to_string(s) + ".vtk");  // write BEFORE printing
        if (s % mon_every == 0 || s == nsteps) {
            const double divmax = sim.max_divergence();
            const double el = MPI_Wtime() - t0;
            if (rank == 0)
                std::printf("step %6d   t = %8.4f s   max|div| = %.3e   %.2f s   %.1f steps/s\n",
                            s, s * sim.dt, divmax, el, s / el);
        }
    }
    const double total = MPI_Wtime() - t0;
    if (rank == 0)
        std::printf("\ndone in %.2f s  ->  %.1f steps/s on %d ranks\n", total, nsteps / total, P);

    MPI_Finalize();
    return 0;
}
