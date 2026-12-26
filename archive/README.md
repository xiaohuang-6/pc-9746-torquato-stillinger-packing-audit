# PC-9746: Torquato–Stillinger Exponential Lower Bound for Euclidean Sphere Packing

## Open Question & Scope
Problem [PC-009746](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009746) asks whether the high-dimensional Euclidean sphere packing density $\Delta_d$ satisfies the Torquato–Stillinger (2006) conjectured lower bound
$$\liminf_{d\to\infty} \frac{\log_2 \Delta_d}{d} \ge -\alpha, \qquad \alpha = \frac{3 - \log_2 e}{2} \approx 0.7786524795\ldots$$
While proving or refuting realizability for actual packings in all large $d$ remains open (even the unconditional all-large-$d$ bound $c d^2 \log\log d \, 2^{-d}$ cited in issue #2959 still has limiting exponent $-1$), this solver computes high-precision numerical values and finite-$d$ scaling of the **radial pair-correlation ($g_2$) optimization** underlying the conjecture.

## Method (`solve.cpp`)
Compiled with `g++ -O3 -fopenmp -std=c++17` using normalized Bessel functions $\Lambda_\nu(x) = \Gamma(\nu+1)(2/x)^\nu J_\nu(x)$ (power-series evaluation for small arguments and log-space `std::cyl_bessel_j` with `long double` fallback for large $\nu$).

1. **Study A — Exact Torquato–Stillinger step-plus-delta optimization ($d = 2\ldots 64$):**
   For $g_2(r) = \Theta(r - R) + \frac{Z}{\rho s_1(1)}\delta(r-1)$ ($R \ge 1, Z \ge 0$), maximizes the packing fraction $\phi = 2^{-d}\rho v_1(1)$ subject to $S(k) = 1 + Z\Lambda_{d/2-1}(k) - 2^d \phi R^d \Lambda_{d/2}(kR) \ge 0$ via golden-section search in the dual variable $x_Z = Z/(2^d\phi)$ and refined scanning over $R \ge 1$. Also records the pure unit-step ($R=1$) plus contact-delta baseline.

2. **Study B — Multi-shell piecewise-constant $g_2(r)$ linear program ($d = 2\ldots 36$):**
   Generalizes to $M = 96$ uniform shells on $[1, R_{\max}]$ with $h_m = g_2|_{[r_{m-1}, r_m)} - 1 \ge -1$ and contact delta $Z \ge 0$. Uses the exact analytic shell integral $\int_{r_{m-1}}^{r_m} r^{d-1}\Lambda_{d/2-1}(kr)\,dr = \frac{1}{d}[r_m^d \Lambda_{d/2}(kr_m) - r_{m-1}^d \Lambda_{d/2}(kr_{m-1})]$. Solves the exact convex-concave saddle-point formulation
   $$\min_{x_Z\ge 0,\; h_m\ge -1} \max_{y \in \Delta_K} \; y^\top (b - A u)$$
   via column-equilibrated Chambolle–Pock (PDHG) warm-started from Study A, followed by a denser-grid feasibility verification pass (`K_verify = 8000`) that shifts $x_0$ if needed so $S(k) \ge 0$ holds strictly on the verification grid.

## Outputs
- `results.json`: structured results including `ts_step_delta` (`d`, `R_opt`, `Z_opt`, `phi_opt`, `alpha_eff = -log2(phi)/d`, `phi_unit_step_delta`, `k_binding`, `min_Sk_verify`) and `multishell_lp` (`d`, `M`, `K`, `iters`, `Z_opt`, `phi_raw`, `phi_feas`, `alpha_eff`, `max_g2`, `min_Sk_verify`, and sampled $g_2(r)$ profiles).

## Significance
Maps the finite-$d$ convergence of both the original TS test function and generalized multi-shell $g_2$ optima toward the conjectured exponential rate $\alpha = 0.7786524795\ldots$, providing verified numerical benchmarks for $g_2$-realizability studies and higher-order correlation constraints.
