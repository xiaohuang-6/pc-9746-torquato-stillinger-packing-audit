#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// Normalized Bessel function:
//   Lambda_nu(x) = Gamma(nu + 1) * (2 / x)^nu * J_nu(x)
// Satisfies Lambda_nu(0) = 1 and
//   d/dr [r^d * Lambda_{d/2}(k*r)] = d * r^{d-1} * Lambda_{d/2-1}(k*r).
static double lambda_bessel(double nu, double x) {
    if (x == 0.0) return 1.0;
    const double ax = std::fabs(x);

    // Power series for small arguments: avoids overflow/underflow for large nu.
    // Converges rapidly when x^2 / 4 <= nu + 1 (and even up to 2*(nu+1)).
    if (ax * ax <= 4.0 * (nu + 1.0) + 1.0) {
        const double z = -0.25 * ax * ax;
        double term = 1.0;
        double sum = 1.0;
        for (int n = 1; n <= 400; ++n) {
            term *= z / (static_cast<double>(n) * (nu + static_cast<double>(n)));
            sum += term;
            if (std::fabs(term) <= 1e-16 * std::fabs(sum)) break;
        }
        return sum;
    }

    // Use std::cyl_bessel_j with log-space prefactor for numerical stability.
    // Note: for very large nu and moderate x, Gamma(nu+1)*(2/x)^nu can overflow double
    // while J_nu(x) underflows double. Detect and fall back to power series in long double
    // when x <= 1.2 * nu (safe convergence with moderate cancellation).
    const double log_pref = std::lgamma(nu + 1.0) + nu * (std::log(2.0) - std::log(ax));
    if (log_pref < 690.0 && log_pref > -690.0) {
        const double jv = std::cyl_bessel_j(nu, ax);
        const double val = std::exp(log_pref) * jv;
        if (std::isfinite(val)) return val;
    }

    // Extended long-double power series fallback.
    {
        const long double lnu = static_cast<long double>(nu);
        const long double lax = static_cast<long double>(ax);
        const long double lz = -0.25L * lax * lax;
        long double term = 1.0L;
        long double sum = 1.0L;
        for (int n = 1; n <= 1200; ++n) {
            term *= lz / (static_cast<long double>(n) * (lnu + static_cast<long double>(n)));
            sum += term;
            if (std::fabsl(term) <= 1e-18L * std::fabsl(sum)) break;
        }
        return static_cast<double>(sum);
    }
}

// Simplex projection: projects v onto {y >= 0, sum(y) = 1}.
static void project_simplex(std::vector<double>& v) {
    const size_t n = v.size();
    std::vector<double> u(v);
    std::sort(u.begin(), u.end(), std::greater<double>());
    double cssv = 0.0;
    size_t rho = 0;
    for (size_t i = 0; i < n; ++i) {
        cssv += u[i];
        const double t = (cssv - 1.0) / static_cast<double>(i + 1);
        if (u[i] > t) rho = i;
    }
    double sum = 0.0;
    for (size_t i = 0; i <= rho; ++i) sum += u[i];
    const double theta = (sum - 1.0) / static_cast<double>(rho + 1);
    for (size_t i = 0; i < n; ++i) {
        v[i] = std::max(0.0, v[i] - theta);
    }
}

struct TSResult {
    int d = 0;
    double R_opt = 1.0;
    double Z_opt = 0.0;
    double x0_opt = 1.0;
    double phi_opt = 0.0;
    double alpha_eff = 1.0;
    double min_Sk_verify = 0.0;
    double k_binding = 0.0;
    double phi_unit_step_delta = 0.0;
    double alpha_unit_step_delta = 1.0;
};

struct MultiShellResult {
    int d = 0;
    int M = 0;
    int K = 0;
    double R_max = 0.0;
    int iters = 0;
    double x0_primal = 1.0;
    double phi_raw = 0.0;
    double min_Sk_verify = 0.0;
    double x0_feas = 1.0;
    double phi_feas = 0.0;
    double alpha_eff = 1.0;
    double Z_opt = 0.0;
    double max_g2 = 0.0;
    std::vector<double> r_edges;
    std::vector<double> g_vals;
};

// Build dense wavenumber grid covering [0, k_max] with higher resolution near
// the first few oscillations of Lambda_{d/2}(k).
static std::vector<double> build_k_grid(int d, double k_max, int K) {
    std::vector<double> k(K, 0.0);
    // Use quadratic concentration near small/moderate k so the critical region
    // around the first zero/minimum j_{d/2,1} ~ d/2 + 1.85*(d/2)^(1/3) is densely resolved.
    const double k_focus = std::min(k_max, 0.5 * d + 6.0 * std::cbrt(static_cast<double>(d)) + 10.0);
    const int K_fine = static_cast<int>(0.65 * K);
    const int K_tail = K - K_fine;
    k[0] = 0.0;
    for (int i = 1; i < K_fine; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(K_fine);
        k[i] = k_focus * t;
    }
    for (int i = 0; i < K_tail; ++i) {
        const double t = static_cast<double>(i + 1) / static_cast<double>(K_tail);
        k[K_fine + i] = k_focus + (k_max - k_focus) * t;
    }
    return k;
}

// Evaluate exact 2-variable TS bound for fixed (d, R):
//   g2(r) = Theta(r - R) + (Z / (rho * s_1(1))) * delta(r - 1)
//   S(k) = 1 + Z * Lambda_{d/2-1}(k) - 2^d * phi * R^d * Lambda_{d/2}(k*R) >= 0
// With x0 = 1 / (2^d * phi), xZ = Z / (2^d * phi) >= 0:
//   x0*(xZ) = max_{k >= 0} [ R^d * Lambda_{d/2}(k*R) - xZ * Lambda_{d/2-1}(k) ].
static void solve_ts_fixed_R(
    int d,
    double R,
    const std::vector<double>& k_grid,
    const std::vector<double>& L_half_m1,
    double& best_x0,
    double& best_xZ,
    double& best_k_bind
) {
    const double nu_d2 = 0.5 * d;
    const double Rd = std::pow(R, static_cast<double>(d));
    const int K = static_cast<int>(k_grid.size());
    std::vector<double> rhs(K);
    for (int i = 0; i < K; ++i) {
        rhs[i] = Rd * lambda_bessel(nu_d2, k_grid[i] * R);
    }

    auto eval_x0 = [&](double xZ, double& k_bind_out) -> double {
        double mx = -std::numeric_limits<double>::infinity();
        int idx = 0;
        for (int i = 0; i < K; ++i) {
            const double val = rhs[i] - xZ * L_half_m1[i];
            if (val > mx) {
                mx = val;
                idx = i;
            }
        }
        k_bind_out = k_grid[idx];
        return mx;
    };

    // Golden-section search on xZ in [0, xZ_hi].
    // At k=0: x0 + xZ >= Rd, so xZ <= Rd is always plenty (optimum typically near Rd or slightly above).
    double lo = 0.0;
    double hi = std::max(2.0, 2.5 * Rd);
    const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
    double dummy_k = 0.0;

    // Expand upper bound if still strictly decreasing.
    for (int expand = 0; expand < 12; ++expand) {
        double f_hi = eval_x0(hi, dummy_k);
        double f_prev = eval_x0(0.8 * hi, dummy_k);
        if (f_hi < f_prev) {
            hi *= 2.0;
        } else {
            break;
        }
    }

    double c = hi - gr * (hi - lo);
    double dpt = lo + gr * (hi - lo);
    double fc = eval_x0(c, dummy_k);
    double fd = eval_x0(dpt, dummy_k);
    for (int it = 0; it < 75; ++it) {
        if (fc < fd) {
            hi = dpt;
            dpt = c;
            fd = fc;
            c = hi - gr * (hi - lo);
            fc = eval_x0(c, dummy_k);
        } else {
            lo = c;
            c = dpt;
            fc = fd;
            dpt = lo + gr * (hi - lo);
            fd = eval_x0(dpt, dummy_k);
        }
    }

    double cand_xZ = 0.5 * (lo + hi);
    double cand_k = 0.0;
    double cand_x0 = eval_x0(cand_xZ, cand_k);
    double k0 = 0.0;
    double f0 = eval_x0(0.0, k0);
    if (f0 < cand_x0) {
        cand_x0 = f0;
        cand_xZ = 0.0;
        cand_k = k0;
    }

    best_x0 = cand_x0;
    best_xZ = cand_xZ;
    best_k_bind = cand_k;
}

static TSResult run_ts_step_delta(int d, int K_ts, int K_verify, int R_steps) {
    TSResult res;
    res.d = d;
    const double nu_m1 = 0.5 * d - 1.0;
    const double nu_d2 = 0.5 * d;
    const double k_max = std::max(80.0, 2.5 * d + 60.0);

    std::vector<double> k_grid = build_k_grid(d, k_max, K_ts);
    std::vector<double> L_half_m1(K_ts);
    for (int i = 0; i < K_ts; ++i) {
        L_half_m1[i] = lambda_bessel(nu_m1, k_grid[i]);
    }

    // First: pure unit step (R = 1.0) + contact delta at r = 1.
    {
        double x0 = 0.0, xZ = 0.0, kb = 0.0;
        solve_ts_fixed_R(d, 1.0, k_grid, L_half_m1, x0, xZ, kb);
        res.phi_unit_step_delta = std::pow(2.0, -static_cast<double>(d)) / x0;
        res.alpha_unit_step_delta = -std::log2(res.phi_unit_step_delta) / static_cast<double>(d);
    }

    // Scan R >= 1.0 up to a generous upper bound that contains the optimal TS cutoff.
    // Asymptotically in TS (2006), R_opt approaches sqrt(3/2)? No, R_opt -> 1.2?
    // In fact, in TS (2006) Eq. (27)-(33), the cutoff R_opt increases with d toward sqrt(e) or similar?
    // Scan R in [1.0, 1.7] coarsely, then refine around the optimum.
    double R_max_scan = 1.65;
    double best_x0 = std::numeric_limits<double>::infinity();
    double best_xZ = 0.0;
    double best_R = 1.0;
    double best_k = 0.0;

    for (int s = 0; s <= R_steps; ++s) {
        const double R = 1.0 + (R_max_scan - 1.0) * (static_cast<double>(s) / static_cast<double>(R_steps));
        double x0 = 0.0, xZ = 0.0, kb = 0.0;
        solve_ts_fixed_R(d, R, k_grid, L_half_m1, x0, xZ, kb);
        if (x0 < best_x0) {
            best_x0 = x0;
            best_xZ = xZ;
            best_R = R;
            best_k = kb;
        }
    }

    // Local golden-section refinement on R around best_R.
    const double dR = (R_max_scan - 1.0) / static_cast<double>(R_steps);
    double rlo = std::max(1.0, best_R - dR);
    double rhi = std::min(R_max_scan, best_R + dR);
    const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
    auto eval_R = [&](double R, double& xZ_o, double& k_o) -> double {
        double x0 = 0.0;
        solve_ts_fixed_R(d, R, k_grid, L_half_m1, x0, xZ_o, k_o);
        return x0;
    };
    double c = rhi - gr * (rhi - rlo);
    double dpt = rlo + gr * (rhi - rlo);
    double xz_tmp = 0.0, k_tmp = 0.0;
    double fc = eval_R(c, xz_tmp, k_tmp);
    double fd = eval_R(dpt, xz_tmp, k_tmp);
    for (int it = 0; it < 20; ++it) {
        if (fc < fd) {
            rhi = dpt;
            dpt = c;
            fd = fc;
            c = rhi - gr * (rhi - rlo);
            fc = eval_R(c, xz_tmp, k_tmp);
        } else {
            rlo = c;
            c = dpt;
            fc = fd;
            dpt = rlo + gr * (rhi - rlo);
            fd = eval_R(dpt, xz_tmp, k_tmp);
        }
    }
    double r_fin = 0.5 * (rlo + rhi);
    double xZ_fin = 0.0, k_fin = 0.0;
    double x0_fin = eval_R(r_fin, xZ_fin, k_fin);
    if (x0_fin < best_x0) {
        best_x0 = x0_fin;
        best_xZ = xZ_fin;
        best_R = r_fin;
        best_k = k_fin;
    }

    // Verify S(k) >= 0 on a denser grid.
    std::vector<double> k_ver = build_k_grid(d, k_max * 1.5, K_verify);
    const double Rd = std::pow(best_R, static_cast<double>(d));
    double min_Sk = std::numeric_limits<double>::infinity();
    for (int i = 0; i < K_verify; ++i) {
        const double ki = k_ver[i];
        const double val = best_x0 + best_xZ * lambda_bessel(nu_m1, ki) - Rd * lambda_bessel(nu_d2, ki * best_R);
        if (val < min_Sk) min_Sk = val;
    }
    const double x0_feas = (min_Sk < 0.0) ? (best_x0 - min_Sk) : best_x0;
    const double rho_v1 = 1.0 / x0_feas;
    res.R_opt = best_R;
    res.Z_opt = best_xZ * rho_v1;
    res.x0_opt = x0_feas;
    res.phi_opt = std::pow(2.0, -static_cast<double>(d)) * rho_v1;
    res.alpha_eff = -std::log2(res.phi_opt) / static_cast<double>(d);
    res.min_Sk_verify = (min_Sk < 0.0) ? 0.0 : (min_Sk * rho_v1);
    res.k_binding = best_k;
    return res;
}

// Multi-shell piecewise-constant g2(r) LP solver via Chambolle-Pock (PDHG)
// on the exact min-max saddle-point formulation:
//   min_{u in U} max_{y in Delta_K}  y^T (b - A u)
// where u = (x_Z, h_1, ..., h_M), x_Z >= 0, h_m = g_m - 1 >= -1.
// Variables are column-scaled by s_j > 0 so all columns of A have comparable norm.
static MultiShellResult run_multishell_lp(
    int d,
    int M,
    int K,
    int K_verify,
    double R_max,
    int max_iters,
    double warm_R_opt,
    double warm_Z_opt,
    double warm_phi_opt
) {
    MultiShellResult res;
    res.d = d;
    res.M = M;
    res.K = K;
    res.R_max = R_max;

    const double nu_m1 = 0.5 * d - 1.0;
    const double nu_d2 = 0.5 * d;
    const double k_max = std::max(80.0, 2.5 * d + 60.0);

    std::vector<double> r_edges(M + 1);
    for (int m = 0; m <= M; ++m) {
        r_edges[m] = 1.0 + (R_max - 1.0) * (static_cast<double>(m) / static_cast<double>(M));
    }
    res.r_edges = r_edges;

    std::vector<double> k_grid = build_k_grid(d, k_max, K);
    const int N = M + 1; // u[0] = x_Z, u[1..M] = h_m

    // Precompute exact matrix A (K x N) and RHS b (K) in row-major order.
    std::vector<double> A(static_cast<size_t>(K) * N, 0.0);
    std::vector<double> b(K, 0.0);

    std::vector<double> r_pow(M + 1);
    for (int m = 0; m <= M; ++m) {
        r_pow[m] = std::pow(r_edges[m], static_cast<double>(d));
    }

    for (int i = 0; i < K; ++i) {
        const double ki = k_grid[i];
        const double Lm1 = lambda_bessel(nu_m1, ki);
        const double L0 = lambda_bessel(nu_d2, ki);
        b[i] = L0;
        A[static_cast<size_t>(i) * N + 0] = Lm1;
        double prev = L0; // r_edges[0] = 1.0, r_pow[0] = 1.0
        for (int m = 1; m <= M; ++m) {
            const double cur = r_pow[m] * lambda_bessel(nu_d2, ki * r_edges[m]);
            A[static_cast<size_t>(i) * N + m] = cur - prev;
            prev = cur;
        }
    }

    // Column scaling: v_j = u_j / s_j so ||A_scaled(:, j)||_inf ~ 1.
    std::vector<double> col_scale(N, 1.0);
    for (int j = 0; j < N; ++j) {
        double mx = 0.0;
        for (int i = 0; i < K; ++i) {
            mx = std::max(mx, std::fabs(A[static_cast<size_t>(i) * N + j]));
        }
        col_scale[j] = (mx > 1e-12) ? (1.0 / mx) : 1.0;
        for (int i = 0; i < K; ++i) {
            A[static_cast<size_t>(i) * N + j] *= col_scale[j];
        }
    }

    // Estimate operator norm ||A_scaled||_2 using power iteration (12 steps).
    std::vector<double> px(N, 1.0 / std::sqrt(static_cast<double>(N)));
    std::vector<double> py(K, 0.0);
    double op_norm = 1.0;
    for (int it = 0; it < 15; ++it) {
        for (int i = 0; i < K; ++i) {
            double s = 0.0;
            const double* row = &A[static_cast<size_t>(i) * N];
            for (int j = 0; j < N; ++j) s += row[j] * px[j];
            py[i] = s;
        }
        std::fill(px.begin(), px.end(), 0.0);
        for (int i = 0; i < K; ++i) {
            const double yi = py[i];
            const double* row = &A[static_cast<size_t>(i) * N];
            for (int j = 0; j < N; ++j) px[j] += row[j] * yi;
        }
        double nrm = 0.0;
        for (int j = 0; j < N; ++j) nrm += px[j] * px[j];
        nrm = std::sqrt(nrm);
        if (nrm < 1e-14) break;
        op_norm = std::sqrt(nrm);
        for (int j = 0; j < N; ++j) px[j] /= nrm;
    }

    // Warm-start from the TS step+delta optimum.
    std::vector<double> v(N, 0.0);
    std::vector<double> lb(N, -1.0);
    lb[0] = 0.0; // x_Z >= 0
    for (int j = 0; j < N; ++j) lb[j] /= col_scale[j];

    const double warm_rho_v1 = warm_phi_opt * std::pow(2.0, static_cast<double>(d));
    v[0] = (warm_rho_v1 > 0.0) ? (warm_Z_opt / warm_rho_v1) / col_scale[0] : 0.0;
    for (int m = 1; m <= M; ++m) {
        const double mid = 0.5 * (r_edges[m - 1] + r_edges[m]);
        const double hm = (mid < warm_R_opt) ? -1.0 : 0.0;
        v[m] = hm / col_scale[m];
    }

    std::vector<double> v_bar(v);
    std::vector<double> y(K, 1.0 / static_cast<double>(K));
    std::vector<double> Av(K, 0.0);
    std::vector<double> ATy(N, 0.0);

    // Track best primal iterate found along trajectory.
    std::vector<double> best_v(v);
    double best_x0 = std::numeric_limits<double>::infinity();

    auto compute_primal = [&](const std::vector<double>& vc) -> double {
        double mx = -std::numeric_limits<double>::infinity();
        for (int i = 0; i < K; ++i) {
            double s = 0.0;
            const double* row = &A[static_cast<size_t>(i) * N];
            for (int j = 0; j < N; ++j) s += row[j] * vc[j];
            const double val = b[i] - s;
            if (val > mx) mx = val;
        }
        return mx;
    };

    best_x0 = compute_primal(v);

    // Balanced Chambolle-Pock step sizes: tau * sigma * op_norm^2 < 1.
    // Slightly larger primal step helps move h_m smoothly.
    const double tau = 0.9 / (op_norm * 1.5);
    const double sigma = 0.9 * 1.5 / op_norm;
    const double theta = 1.0;

    int iters_done = 0;
    for (int it = 1; it <= max_iters; ++it) {
        iters_done = it;
        // Dual update: y <- proj_simplex(y + sigma * (b - A * v_bar))
        for (int i = 0; i < K; ++i) {
            double s = 0.0;
            const double* row = &A[static_cast<size_t>(i) * N];
            for (int j = 0; j < N; ++j) s += row[j] * v_bar[j];
            y[i] += sigma * (b[i] - s);
        }
        project_simplex(y);

        // Gradient w.r.t. v: -A^T y
        std::fill(ATy.begin(), ATy.end(), 0.0);
        for (int i = 0; i < K; ++i) {
            const double yi = y[i];
            if (yi == 0.0) continue;
            const double* row = &A[static_cast<size_t>(i) * N];
            for (int j = 0; j < N; ++j) ATy[j] += row[j] * yi;
        }

        // Primal update: v_new = max(lb, v + tau * A^T y)
        double diff_norm = 0.0;
        for (int j = 0; j < N; ++j) {
            const double v_old = v[j];
            double v_new = v_old + tau * ATy[j];
            if (v_new < lb[j]) v_new = lb[j];
            v[j] = v_new;
            v_bar[j] = v_new + theta * (v_new - v_old);
            const double dv = v_new - v_old;
            diff_norm += dv * dv;
        }

        if (it % 250 == 0 || it == max_iters) {
            const double x0_cur = compute_primal(v);
            if (x0_cur < best_x0) {
                best_x0 = x0_cur;
                best_v = v;
            }
            if (std::sqrt(diff_norm) < 1e-10 && it >= 1000) break;
        }
    }

    res.iters = iters_done;
    res.x0_primal = best_x0;
    res.phi_raw = std::pow(2.0, -static_cast<double>(d)) / best_x0;

    // Recover unscaled physical variables.
    const double xZ_opt = best_v[0] * col_scale[0];
    std::vector<double> h_opt(M);
    res.g_vals.resize(M);
    double max_g = 1.0;
    for (int m = 0; m < M; ++m) {
        h_opt[m] = std::max(-1.0, best_v[m + 1] * col_scale[m + 1]);
        res.g_vals[m] = 1.0 + h_opt[m];
        if (res.g_vals[m] > max_g) max_g = res.g_vals[m];
    }
    res.max_g2 = max_g;

    // Strict continuous verification on a denser k-grid.
    std::vector<double> k_ver = build_k_grid(d, k_max * 1.5, K_verify);
    double min_Sk_over_rhov1 = std::numeric_limits<double>::infinity();
    for (int i = 0; i < K_verify; ++i) {
        const double ki = k_ver[i];
        const double Lm1 = lambda_bessel(nu_m1, ki);
        const double L0 = lambda_bessel(nu_d2, ki);
        double term_h = 0.0;
        double prev = L0;
        for (int m = 1; m <= M; ++m) {
            const double cur = r_pow[m] * lambda_bessel(nu_d2, ki * r_edges[m]);
            term_h += h_opt[m - 1] * (cur - prev);
            prev = cur;
        }
        const double val = best_x0 + xZ_opt * Lm1 + term_h - L0;
        if (val < min_Sk_over_rhov1) min_Sk_over_rhov1 = val;
    }

    const double x0_feas = (min_Sk_over_rhov1 < 0.0) ? (best_x0 - min_Sk_over_rhov1) : best_x0;
    const double rho_v1 = 1.0 / x0_feas;
    res.x0_feas = x0_feas;
    res.phi_feas = std::pow(2.0, -static_cast<double>(d)) * rho_v1;
    res.alpha_eff = -std::log2(res.phi_feas) / static_cast<double>(d);
    res.Z_opt = xZ_opt * rho_v1;
    res.min_Sk_verify = (min_Sk_over_rhov1 < 0.0) ? 0.0 : (min_Sk_over_rhov1 * rho_v1);
    return res;
}

static bool has_flag(int argc, char** argv, const char* flag) {
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], flag) == 0) return true;
    }
    return false;
}

static std::string get_opt(int argc, char** argv, const char* opt, const std::string& def) {
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::strcmp(argv[i], opt) == 0) return argv[i + 1];
    }
    return def;
}

int main(int argc, char** argv) {
    const auto t_start = std::chrono::steady_clock::now();
    const bool smoke = has_flag(argc, argv, "--smoke");
    const std::string out_path = get_opt(argc, argv, "--out", "results.json");

    // Production vs smoke parameters.
    const int d_min = 2;
    const int d_max_ts = smoke ? 12 : 64;
    const int d_max_lp = smoke ? 8 : 36;
    const int K_ts = smoke ? 400 : 3000;
    const int K_ts_verify = smoke ? 800 : 8000;
    const int R_steps = smoke ? 40 : 180;

    const int M_lp = smoke ? 24 : 96;
    const int K_lp = smoke ? 400 : 3200;
    const int K_lp_verify = smoke ? 800 : 8000;
    const int lp_iters = smoke ? 1500 : 30000;
    const double R_max_lp = smoke ? 2.6 : 4.0;

    int num_threads = 1;
#ifdef _OPENMP
    num_threads = omp_get_max_threads();
#endif

    std::cout << "PC-9746 Torquato-Stillinger g2-optimization solver\n"
              << "  mode=" << (smoke ? "smoke" : "production")
              << " threads=" << num_threads
              << " d_ts=[" << d_min << "," << d_max_ts << "]"
              << " d_lp=[" << d_min << "," << d_max_lp << "]\n"
              << "  M_lp=" << M_lp << " K_lp=" << K_lp << " lp_iters=" << lp_iters << "\n";

    // Study A: Exact TS step-plus-delta across d = 2..d_max_ts (parallel over d).
    const int n_ts = d_max_ts - d_min + 1;
    std::vector<TSResult> ts_results(n_ts);
#pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < n_ts; ++idx) {
        const int d = d_min + idx;
        ts_results[idx] = run_ts_step_delta(d, K_ts, K_ts_verify, R_steps);
    }

    // Study B: Multi-shell piecewise-constant g2(r) LP across d = 2..d_max_lp (parallel over d).
    const int n_lp = d_max_lp - d_min + 1;
    std::vector<MultiShellResult> lp_results(n_lp);
#pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < n_lp; ++idx) {
        const int d = d_min + idx;
        const TSResult& w = ts_results[idx];
        lp_results[idx] = run_multishell_lp(
            d, M_lp, K_lp, K_lp_verify, R_max_lp, lp_iters,
            w.R_opt, w.Z_opt, w.phi_opt
        );
    }

    const auto t_end = std::chrono::steady_clock::now();
    const double elapsed_s = std::chrono::duration<double>(t_end - t_start).count();

    const double alpha_ts_theory = 0.5 * (3.0 - std::log2(std::exp(1.0)));

    // Write structured results.json.
    std::ofstream ofs(out_path);
    if (!ofs) {
        std::cerr << "ERROR: cannot open output file: " << out_path << "\n";
        return 1;
    }
    ofs << std::setprecision(10);
    ofs << "{\n";
    ofs << "  \"problem\": \"PC-9746\",\n";
    ofs << "  \"title\": \"Torquato-Stillinger exponential lower bound for Euclidean sphere packing\",\n";
    ofs << "  \"mode\": \"" << (smoke ? "smoke" : "production") << "\",\n";
    ofs << "  \"threads\": " << num_threads << ",\n";
    ofs << "  \"elapsed_seconds\": " << elapsed_s << ",\n";
    ofs << "  \"alpha_ts_conjectured\": " << alpha_ts_theory << ",\n";
    ofs << "  \"parameters\": {\n";
    ofs << "    \"d_min\": " << d_min << ",\n";
    ofs << "    \"d_max_ts\": " << d_max_ts << ",\n";
    ofs << "    \"d_max_lp\": " << d_max_lp << ",\n";
    ofs << "    \"K_ts\": " << K_ts << ",\n";
    ofs << "    \"K_ts_verify\": " << K_ts_verify << ",\n";
    ofs << "    \"R_steps\": " << R_steps << ",\n";
    ofs << "    \"M_lp\": " << M_lp << ",\n";
    ofs << "    \"K_lp\": " << K_lp << ",\n";
    ofs << "    \"K_lp_verify\": " << K_lp_verify << ",\n";
    ofs << "    \"lp_iters\": " << lp_iters << ",\n";
    ofs << "    \"R_max_lp\": " << R_max_lp << "\n";
    ofs << "  },\n";

    ofs << "  \"ts_step_delta\": [\n";
    for (int idx = 0; idx < n_ts; ++idx) {
        const TSResult& r = ts_results[idx];
        ofs << "    {"
            << "\"d\": " << r.d
            << ", \"R_opt\": " << r.R_opt
            << ", \"Z_opt\": " << r.Z_opt
            << ", \"phi_opt\": " << r.phi_opt
            << ", \"log2_phi_over_d\": " << (-r.alpha_eff)
            << ", \"alpha_eff\": " << r.alpha_eff
            << ", \"phi_unit_step_delta\": " << r.phi_unit_step_delta
            << ", \"alpha_unit_step_delta\": " << r.alpha_unit_step_delta
            << ", \"min_Sk_verify\": " << r.min_Sk_verify
            << ", \"k_binding\": " << r.k_binding
            << "}" << (idx + 1 < n_ts ? "," : "") << "\n";
    }
    ofs << "  ],\n";

    ofs << "  \"multishell_lp\": [\n";
    for (int idx = 0; idx < n_lp; ++idx) {
        const MultiShellResult& r = lp_results[idx];
        ofs << "    {\n"
            << "      \"d\": " << r.d << ",\n"
            << "      \"M\": " << r.M << ",\n"
            << "      \"K\": " << r.K << ",\n"
            << "      \"iters\": " << r.iters << ",\n"
            << "      \"Z_opt\": " << r.Z_opt << ",\n"
            << "      \"phi_raw\": " << r.phi_raw << ",\n"
            << "      \"phi_feas\": " << r.phi_feas << ",\n"
            << "      \"log2_phi_over_d\": " << (-r.alpha_eff) << ",\n"
            << "      \"alpha_eff\": " << r.alpha_eff << ",\n"
            << "      \"max_g2\": " << r.max_g2 << ",\n"
            << "      \"min_Sk_verify\": " << r.min_Sk_verify << ",\n"
            << "      \"g2_profile_sample\": [";
        const int stride = std::max(1, r.M / 24);
        bool first = true;
        for (int m = 0; m < r.M; m += stride) {
            if (!first) ofs << ", ";
            first = false;
            const double rc = 0.5 * (r.r_edges[m] + r.r_edges[m + 1]);
            ofs << "[" << rc << ", " << r.g_vals[m] << "]";
        }
        ofs << "]\n    }" << (idx + 1 < n_lp ? "," : "") << "\n";
    }
    ofs << "  ]\n";
    ofs << "}\n";
    ofs.close();

    // Print concise summary.
    const TSResult& last_ts = ts_results.back();
    const MultiShellResult& last_lp = lp_results.back();
    std::cout << "DONE in " << std::fixed << std::setprecision(2) << elapsed_s << "s\n";
    std::cout << "  TS (d=" << last_ts.d << "): R_opt=" << std::setprecision(4) << last_ts.R_opt
              << " Z_opt=" << last_ts.Z_opt
              << " phi=" << std::scientific << last_ts.phi_opt
              << " alpha_eff=" << std::fixed << std::setprecision(6) << last_ts.alpha_eff
              << " (theory=" << alpha_ts_theory << ")\n";
    std::cout << "  MultiShell LP (d=" << last_lp.d << "): phi_feas=" << std::scientific << last_lp.phi_feas
              << " alpha_eff=" << std::fixed << std::setprecision(6) << last_lp.alpha_eff
              << " Z_opt=" << std::setprecision(3) << last_lp.Z_opt
              << " iters=" << last_lp.iters << "\n";
    return 0;
}
