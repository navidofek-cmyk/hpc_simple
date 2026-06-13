// cavity3d_mg.cpp — 3D lid-driven cavity with a GEOMETRIC MULTIGRID Poisson solver
// ---------------------------------------------------------------------------
// Same physics & MAC projection as cavity3d.cpp, but the pressure Poisson is
// solved with a geometric multigrid V-cycle instead of plain SOR.
//
// Why multigrid: SOR removes high-frequency error fast but crawls on the smooth,
// long-wavelength error — so iteration count grows ~O(N) with the grid. Multigrid
// attacks every wavelength on its own grid level, giving ~grid-independent
// convergence: a handful of V-cycles per timestep regardless of N.
//
// V-cycle components here:
//   * smoother    : red-black Gauss-Seidel (data-parallel, good high-freq damping)
//   * restriction : full-weighting average of the residual over fluid children
//   * prolongation: piecewise-constant injection of the coarse correction
//   * coarse op   : re-discretised masked Laplacian on each level (geometric MG)
//   * obstacles   : coarse cell is solid iff ALL 8 fine children are solid
//   * Neumann     : pure-Neumann system is singular -> subtract the fluid-cell
//                   mean each cycle to stay in the range space (only grad p matters)
//
// Build:  g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mg.cpp -o cavity3d_mg
// Usage:  ./cavity3d_mg [N] [Re] [nsteps] [out_every] [vcycles]   (N power of two)
// ---------------------------------------------------------------------------
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

struct Field {
    int nx, ny, nz;
    std::vector<double> a;
    Field(int x, int y, int z) : nx(x), ny(y), nz(z), a(std::size_t(x) * y * z) {
        const std::size_t n = a.size();
        double* p = a.data();
#pragma omp parallel for schedule(static)
        for (std::size_t t = 0; t < n; ++t) p[t] = 0.0;
    }
    [[nodiscard]] std::size_t idx(int i, int j, int k) const { return (std::size_t(k) * ny + j) * nx + i; }
    double&       operator()(int i, int j, int k)       { return a[idx(i, j, k)]; }
    double        operator()(int i, int j, int k) const { return a[idx(i, j, k)]; }
};

inline double Uget(const Field& u, int i, int j, int k, int ny, int nz, double Ulid) {
    if (j < 0)    return -u(i, 0, k);
    if (j >= ny)  return -u(i, ny - 1, k);
    if (k < 0)    return -u(i, j, 0);
    if (k >= nz)  return 2.0 * Ulid - u(i, j, nz - 1);
    return u(i, j, k);
}
inline double Vget(const Field& v, int i, int j, int k, int nx, int nz) {
    if (i < 0)    return -v(0, j, k);
    if (i >= nx)  return -v(nx - 1, j, k);
    if (k < 0)    return -v(i, j, 0);
    if (k >= nz)  return -v(i, j, nz - 1);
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
// One multigrid level: cubic grid, its mask, solution/RHS/residual arrays.
// --------------------------------------------------------------------------
struct Level {
    int    n;
    double h;
    std::vector<char>   solid;
    std::vector<double> p, b, r;
    Level(int nn, double hh)
        : n(nn), h(hh),
          solid(std::size_t(nn) * nn * nn, 0),
          p(std::size_t(nn) * nn * nn, 0.0),
          b(std::size_t(nn) * nn * nn, 0.0),
          r(std::size_t(nn) * nn * nn, 0.0) {}
    [[nodiscard]] std::size_t id(int i, int j, int k) const { return (std::size_t(k) * n + j) * n + i; }
    [[nodiscard]] bool sol(int i, int j, int k) const { return solid[id(i, j, k)] != 0; }
};

// --------------------------------------------------------------------------
// Geometric multigrid for the masked cell-centred Poisson  A p = b,
//   (A p)_c = sum_{open faces}(p_n - p_c) / h^2 ,   b_c = div(u*)_c / dt.
// --------------------------------------------------------------------------
struct Multigrid {
    std::vector<Level> lv;

    Multigrid(int N, double h, const std::vector<char>& fine_mask) {
        int n = N;
        double hh = h;
        lv.emplace_back(n, hh);
        lv.back().solid = fine_mask;
        // Coarsen by 2 while even and not too small.
        while (n % 2 == 0 && n / 2 >= 4) {
            int nc = n / 2;
            lv.emplace_back(nc, hh * 2.0);
            Level& f = lv[lv.size() - 2];
            Level& c = lv[lv.size() - 1];
            // Coarse cell solid iff all 8 fine children solid (keep fluid paths).
            for (int K = 0; K < nc; ++K)
                for (int J = 0; J < nc; ++J)
                    for (int I = 0; I < nc; ++I) {
                        bool all = true;
                        for (int dk = 0; dk < 2 && all; ++dk)
                            for (int dj = 0; dj < 2 && all; ++dj)
                                for (int di = 0; di < 2 && all; ++di)
                                    if (!f.sol(2 * I + di, 2 * J + dj, 2 * K + dk)) all = false;
                        c.solid[c.id(I, J, K)] = all ? 1 : 0;
                    }
            n = nc;
            hh *= 2.0;
        }
    }

    Level&       finest()       { return lv.front(); }
    const Level& finest() const { return lv.front(); }

    static void smooth(Level& L, int sweeps) {
        const double h2 = L.h * L.h;
        const int    n  = L.n;
        for (int s = 0; s < sweeps; ++s)
            for (int colour = 0; colour < 2; ++colour) {
#pragma omp parallel for collapse(2) schedule(static)
                for (int k = 0; k < n; ++k)
                    for (int j = 0; j < n; ++j)
                        for (int i = 0; i < n; ++i) {
                            if (((i + j + k) & 1) != colour) continue;
                            if (L.sol(i, j, k)) continue;
                            double sum = 0.0; int cnt = 0;
                            if (i + 1 < n && !L.sol(i + 1, j, k)) { sum += L.p[L.id(i + 1, j, k)]; ++cnt; }
                            if (i - 1 >= 0 && !L.sol(i - 1, j, k)) { sum += L.p[L.id(i - 1, j, k)]; ++cnt; }
                            if (j + 1 < n && !L.sol(i, j + 1, k)) { sum += L.p[L.id(i, j + 1, k)]; ++cnt; }
                            if (j - 1 >= 0 && !L.sol(i, j - 1, k)) { sum += L.p[L.id(i, j - 1, k)]; ++cnt; }
                            if (k + 1 < n && !L.sol(i, j, k + 1)) { sum += L.p[L.id(i, j, k + 1)]; ++cnt; }
                            if (k - 1 >= 0 && !L.sol(i, j, k - 1)) { sum += L.p[L.id(i, j, k - 1)]; ++cnt; }
                            if (cnt == 0) continue;
                            L.p[L.id(i, j, k)] = (sum - h2 * L.b[L.id(i, j, k)]) / cnt;
                        }
            }
    }

    static void residual(Level& L) {  // r = b - A p
        const double h2i = 1.0 / (L.h * L.h);
        const int    n   = L.n;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    if (L.sol(i, j, k)) { L.r[L.id(i, j, k)] = 0.0; continue; }
                    double sum = 0.0; int cnt = 0;
                    if (i + 1 < n && !L.sol(i + 1, j, k)) { sum += L.p[L.id(i + 1, j, k)]; ++cnt; }
                    if (i - 1 >= 0 && !L.sol(i - 1, j, k)) { sum += L.p[L.id(i - 1, j, k)]; ++cnt; }
                    if (j + 1 < n && !L.sol(i, j + 1, k)) { sum += L.p[L.id(i, j + 1, k)]; ++cnt; }
                    if (j - 1 >= 0 && !L.sol(i, j - 1, k)) { sum += L.p[L.id(i, j - 1, k)]; ++cnt; }
                    if (k + 1 < n && !L.sol(i, j, k + 1)) { sum += L.p[L.id(i, j, k + 1)]; ++cnt; }
                    if (k - 1 >= 0 && !L.sol(i, j, k - 1)) { sum += L.p[L.id(i, j, k - 1)]; ++cnt; }
                    const double Ap = (sum - cnt * L.p[L.id(i, j, k)]) * h2i;
                    L.r[L.id(i, j, k)] = L.b[L.id(i, j, k)] - Ap;
                }
    }

    static void restrict_to(Level& f, Level& c) {  // full-weighting average; zero coarse guess
        const int nc = c.n;
#pragma omp parallel for collapse(2) schedule(static)
        for (int K = 0; K < nc; ++K)
            for (int J = 0; J < nc; ++J)
                for (int I = 0; I < nc; ++I) {
                    c.p[c.id(I, J, K)] = 0.0;
                    if (c.sol(I, J, K)) { c.b[c.id(I, J, K)] = 0.0; continue; }
                    double s = 0.0; int cnt = 0;
                    for (int dk = 0; dk < 2; ++dk)
                        for (int dj = 0; dj < 2; ++dj)
                            for (int di = 0; di < 2; ++di) {
                                const int fi = 2 * I + di, fj = 2 * J + dj, fk = 2 * K + dk;
                                if (!f.sol(fi, fj, fk)) { s += f.r[f.id(fi, fj, fk)]; ++cnt; }
                            }
                    c.b[c.id(I, J, K)] = cnt ? s / cnt : 0.0;
                }
    }

    static void prolong_add(Level& c, Level& f) {  // inject coarse correction onto fine
        const int nf = f.n;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < nf; ++k)
            for (int j = 0; j < nf; ++j)
                for (int i = 0; i < nf; ++i) {
                    if (f.sol(i, j, k)) continue;
                    const int I = i / 2, J = j / 2, K = k / 2;
                    if (!c.sol(I, J, K)) f.p[f.id(i, j, k)] += c.p[c.id(I, J, K)];
                }
    }

    static void subtract_mean(Level& L) {  // remove the Neumann null-space component
        const int n = L.n;
        double sum = 0.0; long long cnt = 0;
#pragma omp parallel for collapse(2) schedule(static) reduction(+ : sum, cnt)
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (!L.sol(i, j, k)) { sum += L.p[L.id(i, j, k)]; ++cnt; }
        if (cnt == 0) return;
        const double mean = sum / double(cnt);
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (!L.sol(i, j, k)) L.p[L.id(i, j, k)] -= mean;
    }

    void vcycle(int l) {
        if (l == int(lv.size()) - 1) { smooth(lv[l], 40); subtract_mean(lv[l]); return; }
        smooth(lv[l], 2);             // pre-smooth
        residual(lv[l]);
        restrict_to(lv[l], lv[l + 1]);
        vcycle(l + 1);
        prolong_add(lv[l + 1], lv[l]);
        smooth(lv[l], 2);             // post-smooth
    }

    // Residual L-inf over fluid cells of the finest level (convergence monitor).
    double resnorm() {
        residual(lv[0]);
        const int n = lv[0].n;
        double m = 0.0;
#pragma omp parallel for collapse(2) schedule(static) reduction(max : m)
        for (int k = 0; k < n; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i)
                    if (!lv[0].sol(i, j, k)) m = std::max(m, std::abs(lv[0].r[lv[0].id(i, j, k)]));
        return m;
    }

    void solve(int ncycles) {
        for (int c = 0; c < ncycles; ++c) vcycle(0);
        subtract_mean(lv[0]);
    }
};

// --------------------------------------------------------------------------
struct Cavity {
    int    N;
    double L = 1.0, U = 1.0, Re, nu, h, dt;
    Field  u, v, w, us, vs, ws;
    std::vector<char> solid;
    Multigrid mg;

    Cavity(int n, double re)
        : N(n), Re(re),
          u(n + 1, n, n), v(n, n + 1, n), w(n, n, n + 1),
          us(n + 1, n, n), vs(n, n + 1, n), ws(n, n, n + 1),
          solid(std::size_t(n) * n * n, 0),
          mg(n, 1.0 / n, build_mask(n, 1.0 / n, solid)) {
        nu = U * L / Re;
        h  = L / N;
        const double dt_cfl = h / (3.0 * U);
        const double dt_dif = h * h / (6.0 * nu);
        dt = 0.5 * std::min(dt_cfl, dt_dif);
    }

    // Build the obstacle mask (also fills `out`), return it for the MG ctor.
    static std::vector<char> build_mask(int N, double h, std::vector<char>& out) {
        struct Cube { double cx, cy, cz, half; };
        const Cube cubes[3] = {
            {0.30, 0.30, 0.30, 0.09}, {0.62, 0.60, 0.42, 0.08}, {0.45, 0.32, 0.70, 0.07}};
        std::vector<char> m(std::size_t(N) * N * N, 0);
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    const double x = (i + 0.5) * h, y = (j + 0.5) * h, z = (k + 0.5) * h;
                    for (const auto& c : cubes)
                        if (std::abs(x - c.cx) <= c.half && std::abs(y - c.cy) <= c.half &&
                            std::abs(z - c.cz) <= c.half) {
                            m[(std::size_t(k) * N + j) * N + i] = 1;
                            break;
                        }
                }
        out = m;
        return m;
    }

    [[nodiscard]] std::size_t cidx(int i, int j, int k) const { return (std::size_t(k) * N + j) * N + i; }
    [[nodiscard]] bool is_solid(int i, int j, int k) const { return solid[cidx(i, j, k)] != 0; }
    [[nodiscard]] bool fluidU(int i, int j, int k) const { return !is_solid(i - 1, j, k) && !is_solid(i, j, k); }
    [[nodiscard]] bool fluidV(int i, int j, int k) const { return !is_solid(i, j - 1, k) && !is_solid(i, j, k); }
    [[nodiscard]] bool fluidW(int i, int j, int k) const { return !is_solid(i, j, k - 1) && !is_solid(i, j, k); }

    void predictor() {
        const double hi = 1.0 / h, h2i = 1.0 / (h * h);
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 1; i < N; ++i) {
                    if (!fluidU(i, j, k)) { us(i, j, k) = 0.0; continue; }
                    const double uc = u(i, j, k);
                    const double vbar = 0.25 * (v(i - 1, j, k) + v(i, j, k) + v(i - 1, j + 1, k) + v(i, j + 1, k));
                    const double wbar = 0.25 * (w(i - 1, j, k) + w(i, j, k) + w(i - 1, j, k + 1) + w(i, j, k + 1));
                    const double uxp = u(i + 1, j, k), uxm = u(i - 1, j, k);
                    const double uyp = Uget(u, i, j + 1, k, N, N, U), uym = Uget(u, i, j - 1, k, N, N, U);
                    const double uzp = Uget(u, i, j, k + 1, N, N, U), uzm = Uget(u, i, j, k - 1, N, N, U);
                    const double adv = uc * (uxp - uxm) * 0.5 * hi + vbar * (uyp - uym) * 0.5 * hi + wbar * (uzp - uzm) * 0.5 * hi;
                    const double lap = (uxp + uxm + uyp + uym + uzp + uzm - 6.0 * uc) * h2i;
                    us(i, j, k) = uc + dt * (-adv + nu * lap);
                }
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 1; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (!fluidV(i, j, k)) { vs(i, j, k) = 0.0; continue; }
                    const double vc = v(i, j, k);
                    const double ubar = 0.25 * (u(i, j - 1, k) + u(i + 1, j - 1, k) + u(i, j, k) + u(i + 1, j, k));
                    const double wbar = 0.25 * (w(i, j - 1, k) + w(i, j, k) + w(i, j - 1, k + 1) + w(i, j, k + 1));
                    const double vyp = v(i, j + 1, k), vym = v(i, j - 1, k);
                    const double vxp = Vget(v, i + 1, j, k, N, N), vxm = Vget(v, i - 1, j, k, N, N);
                    const double vzp = Vget(v, i, j, k + 1, N, N), vzm = Vget(v, i, j, k - 1, N, N);
                    const double adv = ubar * (vxp - vxm) * 0.5 * hi + vc * (vyp - vym) * 0.5 * hi + wbar * (vzp - vzm) * 0.5 * hi;
                    const double lap = (vxp + vxm + vyp + vym + vzp + vzm - 6.0 * vc) * h2i;
                    vs(i, j, k) = vc + dt * (-adv + nu * lap);
                }
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 1; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (!fluidW(i, j, k)) { ws(i, j, k) = 0.0; continue; }
                    const double wc = w(i, j, k);
                    const double ubar = 0.25 * (u(i, j, k - 1) + u(i + 1, j, k - 1) + u(i, j, k) + u(i + 1, j, k));
                    const double vbar = 0.25 * (v(i, j, k - 1) + v(i, j + 1, k - 1) + v(i, j, k) + v(i, j + 1, k));
                    const double wzp = w(i, j, k + 1), wzm = w(i, j, k - 1);
                    const double wxp = Wget(w, i + 1, j, k, N, N), wxm = Wget(w, i - 1, j, k, N, N);
                    const double wyp = Wget(w, i, j + 1, k, N, N), wym = Wget(w, i, j - 1, k, N, N);
                    const double adv = ubar * (wxp - wxm) * 0.5 * hi + vbar * (wyp - wym) * 0.5 * hi + wc * (wzp - wzm) * 0.5 * hi;
                    const double lap = (wxp + wxm + wyp + wym + wzp + wzm - 6.0 * wc) * h2i;
                    ws(i, j, k) = wc + dt * (-adv + nu * lap);
                }
    }

    void build_rhs() {
        const double hi = 1.0 / h;
        Level& F = mg.finest();
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (is_solid(i, j, k)) { F.b[F.id(i, j, k)] = 0.0; continue; }
                    const double div = (us(i + 1, j, k) - us(i, j, k) + vs(i, j + 1, k) - vs(i, j, k) +
                                        ws(i, j, k + 1) - ws(i, j, k)) * hi;
                    F.b[F.id(i, j, k)] = div / dt;
                }
    }

    void corrector() {
        const double hi = 1.0 / h;
        const Level& F = mg.finest();
        auto P = [&](int i, int j, int k) { return F.p[F.id(i, j, k)]; };
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 1; i < N; ++i)
                    u(i, j, k) = fluidU(i, j, k) ? us(i, j, k) - dt * (P(i, j, k) - P(i - 1, j, k)) * hi : 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 0; k < N; ++k)
            for (int j = 1; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    v(i, j, k) = fluidV(i, j, k) ? vs(i, j, k) - dt * (P(i, j, k) - P(i, j - 1, k)) * hi : 0.0;
#pragma omp parallel for collapse(2) schedule(static)
        for (int k = 1; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    w(i, j, k) = fluidW(i, j, k) ? ws(i, j, k) - dt * (P(i, j, k) - P(i, j, k - 1)) * hi : 0.0;
    }

    [[nodiscard]] double max_divergence() const {
        double dmax = 0.0;
        const double hi = 1.0 / h;
#pragma omp parallel for collapse(2) schedule(static) reduction(max : dmax)
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i) {
                    if (is_solid(i, j, k)) continue;
                    const double d = std::abs((u(i + 1, j, k) - u(i, j, k) + v(i, j + 1, k) - v(i, j, k) +
                                               w(i, j, k + 1) - w(i, j, k)) * hi);
                    if (d > dmax) dmax = d;
                }
        return dmax;
    }

    void step(int vcycles) { predictor(); build_rhs(); mg.solve(vcycles); corrector(); }

    void write_vtk(const std::string& fname) const {
        const Level& F = mg.finest();
        std::ofstream f(fname);
        f << "# vtk DataFile Version 3.0\n3D lid-driven cavity (MG)\nASCII\nDATASET STRUCTURED_POINTS\n";
        f << "DIMENSIONS " << N + 1 << ' ' << N + 1 << ' ' << N + 1 << "\nORIGIN 0 0 0\n";
        f << "SPACING " << h << ' ' << h << ' ' << h << "\nCELL_DATA " << std::size_t(N) * N * N << '\n';
        f << "SCALARS pressure double 1\nLOOKUP_TABLE default\n";
        for (int k = 0; k < N; ++k) for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) f << F.p[F.id(i, j, k)] << '\n';
        f << "SCALARS solid double 1\nLOOKUP_TABLE default\n";
        for (int k = 0; k < N; ++k) for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) f << (is_solid(i, j, k) ? 1.0 : 0.0) << '\n';
        f << "VECTORS velocity double\n";
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j)
                for (int i = 0; i < N; ++i)
                    f << 0.5 * (u(i, j, k) + u(i + 1, j, k)) << ' '
                      << 0.5 * (v(i, j, k) + v(i, j + 1, k)) << ' '
                      << 0.5 * (w(i, j, k) + w(i, j, k + 1)) << '\n';
    }
};

int main(int argc, char** argv) {
    const int    N         = (argc > 1) ? std::atoi(argv[1]) : 64;
    const double Re        = (argc > 2) ? std::atof(argv[2]) : 100.0;
    const int    nsteps    = (argc > 3) ? std::atoi(argv[3]) : 4000;
    const int    out_every = (argc > 4) ? std::atoi(argv[4]) : 1000;
    const int    vcycles   = (argc > 5) ? std::atoi(argv[5]) : 4;

    // Line-buffer stdout so progress is visible live when piped (e.g. the Qt GUI).
    std::setvbuf(stdout, nullptr, _IOLBF, 0);

    Cavity sim(N, Re);

    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    std::size_t nsolid = 0;
    for (char s : sim.solid) nsolid += (s != 0);

    std::printf("=== 3D lid-driven cavity (MAC projection + geometric MULTIGRID) ===\n");
    std::printf("grid      : %d^3 = %zu cells   (%zu solid)\n", N, std::size_t(N) * N * N, nsolid);
    std::printf("mg levels : %zu   (", sim.mg.lv.size());
    for (auto& l : sim.mg.lv) std::printf("%d ", l.n);
    std::printf(")\n");
    std::printf("Re        : %.1f   nu = %.3e   h = %.4e\n", Re, sim.nu, sim.h);
    std::printf("dt        : %.4e   steps = %d   vcycles/step = %d\n", sim.dt, nsteps, vcycles);
    std::printf("threads   : %d\n\n", nthreads);

    using clock = std::chrono::steady_clock;
    const auto t0 = clock::now();
    const int mon_every = std::max(1, out_every / 20);  // residual monitor: finer than VTK
    for (int s = 1; s <= nsteps; ++s) {
        sim.step(vcycles);
        if (s % out_every == 0 || s == nsteps)
            sim.write_vtk("cavity_mg_" + std::to_string(s) + ".vtk");  // write BEFORE printing
        if (s % mon_every == 0 || s == nsteps) {
            const double divmax = sim.max_divergence();
            const double resn   = sim.mg.resnorm();
            const double el     = std::chrono::duration<double>(clock::now() - t0).count();
            std::printf("step %6d   t = %8.4f s   max|div| = %.3e   poisson_res = %.3e   %.2f s\n",
                        s, s * sim.dt, divmax, resn, el);
        }
    }
    const double total = std::chrono::duration<double>(clock::now() - t0).count();
    std::printf("\ndone in %.2f s  ->  %.1f steps/s\n", total, nsteps / total);
    return 0;
}
