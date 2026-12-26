# Proof & Audit Report — PC-9746

**Problem:** [PC-009746 · Torquato–Stillinger exponential lower bound for Euclidean sphere packing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009746)  
**Claim type:** `partial result`

## Scope and Open Boundary

PC-9746 asks to establish or refute the Torquato–Stillinger (2006) conjectured lower bound on the maximal packing density $\Delta_d$ of congruent unit-diameter spheres in $\mathbb{R}^d$:

$$\liminf_{d\to\infty} \frac{\log_2 \Delta_d}{d} \ge -\alpha_{\mathrm{TS}}, \qquad \alpha_{\mathrm{TS}} = \frac{3 - \log_2 e}{2} = 0.77865247955551829632\ldots$$

This submission does **not** prove or refute realizability of any exponentially improved pair-correlation function by actual sphere packings in all sufficiently large $d$. Every unconditional realizable lower bound currently proved in the literature—from Minkowski (1905) through Campos–Jenssen–Michelen–Sahasrabudhe (`arXiv:2312.10026`), Klartag (`doi:10.1007/s00222-026-01412-w`), Abuya–Gargava–Zhao (`arXiv:2606.05105`), and Gargava–Gröbner–Simkin (`arXiv:2610.12619`, Theorem 1.1, added via upheld challenge `#2959`)—has limiting exponent $-1$. The full problem remains open.

Instead, this package provides:
1. A complete forensic audit and portable ISO C++17 repair (`solve_fixed.cpp`) of the archived 63-row TS and 35-row multi-shell LP dataset (`archive/solve.cpp`, `archive/results*.json.gz`).
2. **Theorem 1:** Rigorous all-$d \ge 1$ proof of exact optimality, uniqueness, and global nonnegativity $S(k) \ge 0$ for the gapless unit-step family, and—under the explicit hypothesis $S(0) = 0$ (stealthy/hyperuniform at $k = 0$) or that $S(k)$ attains its global minimum at $k = 0$—for the gapless step-plus-contact-delta family (crediting `math/0508381`, Sec. 5.2, around Eqs. 76–78; counterexamples without this hypothesis certified globally below).
3. **Theorem 2:** Derivation of the exact Gauss–Radau exponential rate $\alpha_{\mathrm{GR}} = -\log_2(3\sqrt{3}/8) = 0.62255624891826572782\ldots$ (`arXiv:2608.00920`, Sec. 5, where the global sign statement $S(k) \ge 0$ is Proposition 3, `prop:radau-shell-family`), paired with high-precision finite-point numerical checks (80–120 dps `python-flint` Arb) and empirical boundary probes beyond $d \ge 4m+1$.
4. **Theorem 3:** Corrected exact refinement of the dual-obstruction monotonicity lemma (`arXiv:2608.00920`, Theorem 1 and Lemma 2, for $x^{d/2} J_{d/2-1}(x)$ with paper cutoff $j_{d/2-2,1}$), together with finite-grid HiGHS multi-shell LP numerical benchmarks for $d = 2\ldots 36$ showing up to $39.52\times$ density gain over the TS step-plus-delta baseline.
5. **Theorem 4:** Exact closed-form TS optimality identity $\Lambda_{d/2-1}(k_*) = \Lambda_{d/2-1}(k_* R_*)$, 3-line derivation of the TS transcendental equation $x e^x + e^{2x} - 5 e^x + 4 = 0$, 80-dps determination of TS asymptotic constants, 17-row primary-source verification of `math/0508381` Table `parameters` ($d = 3\ldots 200$), and 9 documented upstream typos/discrepancies across `math/0508381`, `arXiv:2608.00920`, and the `PC-009746` card metadata.

Notation: $\nu = d/2$, and the normalized Bessel function is

$$\Lambda_\alpha(x) = \Gamma(\alpha + 1)\left(\frac{2}{x}\right)^\alpha J_\alpha(x) = \sum_{n=0}^{\infty} \frac{(-x^2/4)^n}{n!\,(\alpha+1)_n}, \qquad \Lambda_\alpha(0) = 1.$$

---

## Forensic Audit of `archive/solve.cpp` and `archive/results*.json.gz`

All 5 archived files (`problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results.json` and `results_smoke.json`) match SHA-256 digests recorded in `data/archive_manifest.json` (`LEAK_HITS=0`, scheduler script and raw logs omitted to exclude cluster metadata).

Key defects identified in `archive/solve.cpp`:
- **Strict ISO C++17 portability failure:** Unprotected `#pragma omp parallel for` directives at lines 608 and 617 fail compilation under `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` (`PC9746_ARCHIVE_SOLVE_WERROR=fail`).
- **Severe `multishell_lp` PDHG non-convergence and midpoint-rounding cliffs:** On `35/35` production rows ($d = 2\ldots 36$), PDHG hits the `lp_iters = 30000` cap without meeting its stopping criterion. On **`5/35` rows (`d = 32, 33, 34, 35, 36`)**, the archived `multishell_lp` outputs $\phi_{\mathrm{feas}}$ **strictly worse** than its own TS step-plus-delta warm start, with worst ratio **`0.5127`** at $d = 32$ ($\phi_{\mathrm{LP}} = 9.208999356\times 10^{-7}$ vs. $\phi_{\mathrm{TS}} = 1.796212193\times 10^{-6}$, inflating $\alpha_{\mathrm{eff}}$ from $0.59646$ to $0.62658$). Three sharp cliffs at $d = 12, 18, 32$ align exactly with $R_{\mathrm{opt}}(d)$ crossing uniform shell midpoints $1 + (m + \frac{1}{2})\frac{3}{96}$ for $m = 3, 2, 1$ ($1.109375, 1.078125, 1.046875$).
- **Other source issues:** Only 15 power iterations for `||A_scaled||_2`, unguarded CLI `--out` option parsing, discrete-grid-only $S(k)$ verification with no derivative/tail bound, and `k_binding = 0` ties on `5/63` TS rows (`d = 2, 3, 4, 11, 57`).

**Repairs in `solve_fixed.cpp`:** Strictly portable ISO C++17 (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, zero warnings; rev-2 replaces all non-standard `std::fabsl`, `std::expl`, and `std::lgammal` calls with standard `std::fabs`, `std::exp`, and `std::lgamma` `long double` overloads and adds explicit `<cstdlib>` for `std::atoi`; verified to build cleanly under `g++` `12.3.0`, `13.2.1`, and `14.3.0` with `libstdc++`, noting that `libc++` may lack C++17 `<cmath>` special math `std::cyl_bessel_j`), guarded CLI parsing, continuous golden-section refinement of $k_{\mathrm{binding}}$, TS-aligned shell partition placing an exact node at $R_{\mathrm{opt}}(d)$ to remove midpoint cliffs, 40-iteration operator-norm estimate with $1.05\times$ margin, telescoping (Abel-summation) finite-grid verification with analytical Bessel tail-bound cutoff $|J_\alpha(x)| \le 1$, and an exact warm-start non-regression guarantee. Result: **`beats_ts = 35/35`** (vs. `30/35` archived), `d = 32` ratio raised from `0.5127` to `>= 1.0000`, and TS agreement with 40-dps exact optima to `max_rel_diff = 5.574e-05`.

---

## Theorem 1 — Exact Optima and Global Positivity of Gapless Families

**Statement.** For every integer $d \ge 1$ ($\nu = d/2$):
1. *(Pure hard-core step)* For $g_2(r) = \Theta(r - 1)$, $S(k) = 1 - 2^d \phi \Lambda_\nu(k) \ge 0$ for all $k \ge 0$ if and only if $\phi \le 2^{-d}$.
2. *(Gapless step plus contact delta, constrained at $k = 0$)* For $g_2(r) = \Theta(r - 1) + \frac{Z}{\omega_d \rho}\delta(r - 1)$ with $\phi \ge 0, Z \ge 0$, suppose $S(k) = 1 + Z \Lambda_{\nu-1}(k) - 2^d \phi \Lambda_\nu(k) \ge 0$ for all $k \ge 0$ **and either $S(0) = 0$ (stealthy/hyperuniform at $k = 0$) or $S(k)$ attains its global minimum at $k = 0$**. Then $\phi \le \frac{d+2}{2^{d+1}}$, with equality uniquely at $(\phi_*, Z_*) = \left(\frac{d+2}{2^{d+1}}, \frac{d}{2}\right)$ (where $S(0) = 0$ holds automatically), and $S_d(k) \ge 0$ holds globally for every $k \ge 0$. *(Rev-2 correction: without the $k = 0$ hypothesis, $S(k) \ge 0$ alone does **not** force $\phi \le \frac{d+2}{2^{d+1}}$; see the counterexamples below.)*

**Proof.**
1. By the Poisson integral representation for $\alpha > -\frac{1}{2}$,
   $$\Lambda_\alpha(x) = \frac{\int_{-1}^{1} (1 - t^2)^{\alpha - 1/2} \cos(xt)\,dt}{\int_{-1}^{1} (1 - t^2)^{\alpha - 1/2}\,dt},$$
   so $|\Lambda_\alpha(x)| \le 1$ for all $x \in \mathbb{R}$, with $\Lambda_\alpha(0) = 1$. Hence $1 - 2^d \phi \Lambda_\nu(k) \ge 0$ for all $k \ge 0$ iff $2^d \phi \le 1$.
2. *(Necessity & uniqueness under the $k = 0$ hypothesis)* Expanding the smooth even function $S(k)$ around $k = 0$ gives
   $$S(k) = (1 + Z - 2^d\phi) + \left(\frac{2^{d-1}\phi}{d+2} - \frac{Z}{2d}\right) k^2 + O(k^4),$$
   with $S'(0) = 0$. If $S(0) = 0$ and $S(k) \ge 0$ for all $k \ge 0$, then $S(k) \ge 0 = S(0)$, so $S(k)$ attains its global minimum at $k = 0$; hence in both cases of the hypothesis, $k = 0$ is a global minimum of $S(k)$. Therefore $S(0) \ge 0 \implies Z \ge 2^d\phi - 1$ (with equality when $S(0) = 0$), and the second-derivative test at the minimum $k = 0$ gives $S''(0) \ge 0 \implies Z \le \frac{d}{d+2} 2^d\phi$. Combining yields $2^d\phi - 1 \le Z \le \frac{d}{d+2} 2^d\phi$, hence $\frac{2}{d+2} 2^d\phi \le 1$, i.e., $\phi \le \frac{d+2}{2^{d+1}}$. At equality $\phi = \frac{d+2}{2^{d+1}}$, both bounds collapse to $Z = d/2$, establishing uniqueness of $(\phi_*, Z_*) = \left(\frac{d+2}{2^{d+1}}, \frac{d}{2}\right)$ (and forcing $S(0) = 0$ automatically even when only global minimality at $k = 0$ was assumed).
3. *(Sufficiency for all $k \ge 0$)* At $(\phi_*, Z_*) = \left(\frac{d+2}{2^{d+1}}, \frac{d}{2}\right)$, let $F_\nu(k) = 1 + \nu \Lambda_{\nu-1}(k) - (\nu+1)\Lambda_\nu(k)$. Differentiating the power series gives $\Lambda_\alpha'(k) = -\frac{k}{2(\alpha+1)}\Lambda_{\alpha+1}(k)$ and $\Lambda_{\alpha-1}(k) - \Lambda_\alpha(k) = -\frac{k^2}{4\alpha(\alpha+1)}\Lambda_{\alpha+1}(k)$, yielding the exact identity
   $$F_\nu'(k) = \frac{k}{2}\bigl[\Lambda_{\nu+1}(k) - \Lambda_\nu(k)\bigr] = \frac{k^3}{8(\nu+1)(\nu+2)}\Lambda_{\nu+2}(k)$$
   (verified symbolically through degree $k^{24}$ by `scripts/verify_all.py`). Since $F_\nu(0) = 0$ and $\Lambda_{\nu+2}(k) > 0$ on $[0, j_{\nu+2,1})$, $F_\nu(k) > 0$ strictly on $(0, j_{\nu+2,1}]$. For $k \ge j_{\nu+2,1}$, applying the standard bound $|J_\alpha(x)| \le 1$ ($\alpha \ge 0$, Watson §13.42) gives
   $$\nu |\Lambda_{\nu-1}(k)| + (\nu+1)|\Lambda_\nu(k)| \le \nu \Gamma(\nu)\left(\frac{2}{j_{\nu+2,1}}\right)^{\nu-1} + (\nu+1)\Gamma(\nu+1)\left(\frac{2}{j_{\nu+2,1}}\right)^\nu.$$
   This elementary bound is strictly $< 1$ for every integer $d \ge d_0 = 4$ (and decreases monotonically in $d$). For the remaining finite set $d \in \{1, 2, 3\}$, `scripts/verify_all.py` certifies $F_\nu(k) > 0$ on $[j_{\nu+2,1}, k_{\mathrm{tail}}]$ via dense grids plus exact analytical derivative margins ($|F_{1/2}'(k)| \le \frac{1}{2} + \frac{3(k+1)}{2k^2}$ for $d=1$; $|F_\nu'(k)| \le \frac{k}{2}(\Gamma(\nu+2)(2/k)^{\nu+1} + \Gamma(\nu+1)(2/k)^\nu)$ for $d=2,3$) and `python-flint` Arb ball checks at the minima, together with exact tail bounds ($|J_0(k)| \le \sqrt{2/(\pi k)}$ for $d=2$ and $|J_\alpha(k)| \le 1$ for $d=1,3$) on $[k_{\mathrm{tail}}, \infty)$. $\square$

*(Credit & counterexamples without the $k = 0$ hypothesis — rev-2, `issuecomment-8102867845`:)* The value $(\phi_*, Z_*) = \left(\frac{d+2}{2^{d+1}}, \frac{d}{2}\right)$ under the constraint that the minimum of $S(k)$ occurs at $k = 0$ is credited to Torquato–Stillinger (`math/0508381`, Sec. 5.2, *Step Plus Delta Function*, Eq. `\label{term2}`, around Eqs. 76–78; *"Under the constraint that the minimum of $S(k)$ occurs at $k = 0$, then we have the exact results $\phi_* = \frac{d+2}{2^{d+1}}$, $Z_* = \frac{d}{2}$"*). Whereas `math/0508381` checked only $S(0)$ and $S''(0)$, Step 3 above establishes global positivity $S_d(k) \ge 0$ for all $k \ge 0$ and all $d \ge 1$. Without requiring $S(0) = 0$ (or minimality at $k = 0$), the inequality $S''(0) \ge 0$ fails to follow from $S(k) \ge 0$ alone, as demonstrated by two reviewer counterexamples certified globally on $[0, \infty)$ in `scripts/verify_all.py` (subinterval Lipschitz derivative margins, 50-dps `flint.arb` ball checks at the minima, and exact tail bounds on $[20, \infty)$):
- $d = 1$, $\phi = 0.775 > \frac{3}{4} = 0.75$, $Z = 0.63$: $S(0) = 0.08 > 0$, $S''(0)/2 = -0.056667 < 0$ (local maximum at $k = 0$), minimum near $k = 1.580645$ with $S_{\mathrm{arb}} \approx 0.013231$, and certified global lower bound $S(k) \ge 0.011832 > 0$ for all $k \ge 0$ (tail bound $k \ge 20$: $S(k) \ge 0.2925$).
- $d = 3$, $\phi = 0.375 > \frac{5}{16} = 0.3125$, $Z = 2.6$: $S(0) = 0.60 > 0$, $S''(0)/2 = -0.133333 < 0$ (local maximum at $k = 0$), minimum near $k = 3.009002$ with $S_{\mathrm{arb}} \approx 0.085259$, and certified global lower bound $S(k) \ge 0.083058 > 0$ for all $k \ge 0$ (tail bound $k \ge 20$: $S(k) \ge 0.1452$).

---

## Theorem 2 — Exact Exponent and High-Precision Numerical Checks of the Gauss–Radau Family

Consider the explicit construction of Vanoni–Guo–Torquato (`arXiv:2608.00920`, Sec. 5, where the global sign statement $S(k) \ge 0$ for all $k \ge 0$ is **Proposition 3**, `prop:radau-shell-family`): for $d \ge 5$, $\nu = d/2$, $m = \lfloor (d-1)/4 \rfloor$, let $0 < t_1 < \cdots < t_m < 1$ be the zeros of $P_m^{(0,\nu)}(2t - 1)$ and $q_0, \ldots, q_m > 0$ the left Gauss–Radau weights for $d\mu_\nu(t) = \nu t^{\nu-1}\,dt$ on $[0, 1]$ (with $t_0 = 0$), exact for polynomials of degree $\le 2m$. Setting $\lambda = q_0^{-1}$, $\sigma = t_1^{-1/2}$, $R_j = \sqrt{t_j/t_1}$, $Z_j = \lambda q_j$, yields

$$S(k) = \lambda\left[q_0 + \sum_{j=1}^m q_j \Lambda_{\nu-1}(k\sigma\sqrt{t_j}) - \Lambda_\nu(k\sigma)\right], \qquad \phi_{*,d} = 2^{-2\nu}\binom{\nu+m}{m}^2 t_1^\nu.$$

**Derivation of the exact exponential rate.** Using $r = m/\nu \to 1/2$ as $d \to \infty$:
1. By Stirling's formula, $\binom{(1+r)\nu}{r\nu}^2 = \bigl[(1+r)^{1+r} r^{-r} + o(1)\bigr]^{2\nu}$; at $r = 1/2$ this equals $\bigl(\frac{3\sqrt{3}}{2}\bigr)^{2\nu} = (27/4)^\nu$.
2. By the Saff–Totik / Moak–Saff–Varga support endpoint formula for Jacobi polynomials $P_m^{(0, \beta_m)}$ with $\beta_m/m = b = 1/r \to 2$, the left edge of the zero distribution in $z = 2t - 1 \in [-1, 1]$ approaches
   $$z_- = \frac{b^2 - 4(b+1)}{(b+2)^2} \implies t_1 \to \frac{1 + z_-}{2} = \left(\frac{b}{b+2}\right)^2 = \left(\frac{1}{1+2r}\right)^2.$$
   At $r = 1/2$, $t_1 \to 1/4$.
3. Multiplying yields
   $$\phi_{*,d}^{1/d} = \left[2^{-2\nu}\binom{\nu+m}{m}^2 t_1^\nu\right]^{1/(2\nu)} \to \frac{(1+r)^{1+r}}{2 r^r (1+2r)}\bigg|_{r=1/2} = \frac{3\sqrt{3}}{8} = 2^{-0.62255624891826572782\ldots}.$$

Notice that the rate function $B(r) = \frac{(1+r)^{1+r}}{2 r^r (1+2r)}$ strictly exceeds the Cohn–Elkies value at $r = 1$ ($B(1) = 2/3 = 2^{-0.58496\ldots}$), proving that $S(k) \ge 0$ must eventually fail above $r = 1/2$.

**High-precision numerical checks (`scripts/verify_all.py`, 80–120 dps `flint.arb`):** Across 12 dimensions `d = 5, 6, 7, 8, 9, 13, 17, 21, 25, 33, 49, 64` (using exact 3-term Jacobi recurrence, avoiding `hyp2f1` singularities), we check: exact quadrature moments through degree $2m$ (`err < 1e-35`), exact $q_0 = \binom{\nu+m}{m}^{-2}$, vanishing Maclaurin expansion through $k^{4m}$ with strictly positive $k^{4m+2}$ leading coefficient, and **finite-point** `flint.arb` numerical evaluations of $S(k)$ at `60` points ($d \le 33$) or `40` points ($d > 33$) on $[0, \min(k_{\mathrm{tail}}, 2.5d + 30)]$ (avoiding `float64` catastrophic cancellation against $q_0 \sim 10^{-12}$ at $d=33$ and $\sim 10^{-23}$ at $d=64$). These finite-point evaluations are **numerical checks, not a proof or exhaustive certification** over all $k \ge 0$; the all-$k$ sign statement $S(k) \ge 0$ is credited to Proposition 3 (`prop:radau-shell-family`) of `arXiv:2608.00920`. At $d = 64, m = 15$, $\phi_{\mathrm{GR}} = 1.0648\times 10^{-10}$ ($\alpha_{\mathrm{eff}} = 0.517636$), beating TS ($\phi_{\mathrm{TS}} = 2.2214\times 10^{-13}$, $\alpha_{\mathrm{eff}} = 0.656775$) by $479\times$.

**Empirical boundary probe beyond $d \ge 4m+1$:** In 60-dps `flint.arb`, inadmissible pairs `(d, m) = (2, 2)` and `(24, 12)` violate $S(k) \ge 0$ catastrophically (`min_S = -0.5551` at $k = 10.50$ and `-0.5341` at $k = 33.33$, respectively), while low-$d$ pairs `(4, 1), (4, 2), (5, 2), (8, 4), (12, 5)` remain nonnegative on the tested range $k \le 120$ (suggesting $d \ge 4m+1$ is sufficient rather than sharp in small $d$; no claim is made for all $k$ outside $d \ge 4m+1$).

---

## Theorem 3 — Corrected Dual Obstruction Refinement and Multi-Shell LP Numerical Benchmarks

**Analytical refinement of `arXiv:2608.00920` Lemma 2 (`th:lemma`).** *(Rev-1 correction: our initial version shifted the Bessel index by one because `arXiv:2608.00920` sets its parameter to $d/2 - 1$ while this report uses $\nu = d/2$, producing the invalid cutoff $6.521$ at $d=8$; corrected below and guarded by tamper test `dual_old_shifted_cutoff_d8_tamper`.)* For $d \ge 3$ and $\nu = d/2$, $r^{d-1} B_d(rq)$ is a positive multiple of $x^{\nu} J_{\nu-1}(x) = x^{d/2} J_{d/2-1}(x)$ ($x = 2\pi q r$), whose exact derivative is
$$\frac{d}{dx}\bigl(x^{\nu} J_{\nu-1}(x)\bigr) = x^{\nu-1}\bigl(x J_{\nu-2}(x) + J_{\nu-1}(x)\bigr) = x^{d/2-1}\bigl(x J_{d/2-2}(x) + J_{d/2-1}(x)\bigr)$$
(verified symbolically in `SymPy`). While Lemma 2 of `arXiv:2608.00920` stops at $x_{\mathrm{paper}} = j_{d/2-2,1}$ (with $j_{-1/2,1} = \pi/2$ at $d = 3$), let $g_d(x) = x J_{d/2-2}(x) + J_{d/2-1}(x)$. By the Bessel recurrence $J_{\mu-1}(x) = \frac{\mu}{x} J_\mu(x) + J_\mu'(x)$ and the Hadamard product logarithmic derivative of $J_\mu$ ($\mu = d/2 - 1 > -1$),
$$\frac{g_d(x)}{J_{d/2-1}(x)} = \frac{d}{2} + \frac{x J_{d/2-1}'(x)}{J_{d/2-1}(x)} = (d - 1) - \sum_{n=1}^{\infty} \frac{2x^2}{j_{d/2-1,n}^2 - x^2},$$
which is strictly decreasing on $(0, j_{d/2-1,1})$ from $d - 1 > 0$ to $-\infty$. Hence $g_d(x) = 0$ has a **unique** root $x_{\mathrm{sharp}}(d) \in (j_{d/2-2,1}, j_{d/2-1,1})$ (at $d = 3$, this reduces to $x + \tan x = 0$), with $g_d(x) > 0$ strictly on $(0, x_{\mathrm{sharp}}(d))$ and $g_d(x) < 0$ immediately past $x_{\mathrm{sharp}}(d)$. Substituting $Q_{\mathrm{sharp}} = x_{\mathrm{sharp}}/(2\pi)$ into Theorem 1 of `arXiv:2608.00920`, $L_d = (\pi Q)^{d/2-1}/(2^{d+1} d \Gamma(d/2))$, strictly sharpens $L_d$ by $(x_{\mathrm{sharp}}/j_{d/2-2,1})^{d/2-1}$ (roots bracketed to $\pm 10^{-30}$ in 50-dps `flint.arb`):

| $d$ | $x_{\mathrm{paper}} = j_{d/2-2,1}$ | $x_{\mathrm{sharp}}(d)$ | $\alpha_{L,\mathrm{paper}}$ | $\alpha_{L,\mathrm{sharp}}$ | Gain $L_{\mathrm{sharp}}/L_{\mathrm{paper}}$ |
|---:|---:|---:|---:|---:|---:|
| `3` | `1.570796` | `2.028758` | `1.861654` | `1.800137` | `1.1365×` |
| `8` | `5.135622` | `5.307213` | `1.312918` | `1.295137` | `1.1036×` |
| `24` | `14.475501` | `14.540969` | `0.976021` | `0.973037` | `1.0509×` |
| `36` | `21.085146` | `21.130770` | `0.909414` | `0.907941` | `1.0374×` |
| `64` | `36.098337` | `36.125384` | `0.848025` | `0.847501` | `1.0235×` |
| `100` | `55.028330` | `55.046210` | `0.818851` | `0.818621` | `1.0160×` |

**Finite-grid HiGHS multi-shell LP numerical benchmarks (`d = 2..36`, `M = 96`):** Using the centered variable $h_m = g_m - 1 \ge -1$ (so the RHS $\Lambda_\nu(k)$ stays $O(1)$, avoiding $R_{\max}^d$ cancellation) with `scipy.optimize.linprog(..., method='highs')`, followed by **finite-grid numerical feasibility checks** on `K_ver = 4000` points over $[0, 1.5\,k_{\max}]$ (**not** certified for all $k \ge 0$):
- Beats TS step-plus-delta on **`35/35`** dimensions.
- Representative finite-grid feasible values (all strictly below known exact CE-sharp optima in $d = 2, 8, 24$):
  - $d = 2$: $\phi_{\mathrm{LP}} = 0.86758$ (95.7% of $A_2$: $\pi/(2\sqrt{3}) \approx 0.90690$; $1.16\times$ TS)
  - $d = 8$: $\phi_{\mathrm{LP}} = 0.23690$ (93.4% of $E_8$: $\pi^4/384 \approx 0.25367$; $2.37\times$ TS)
  - $d = 24$: $\phi_{\mathrm{LP}} = 1.29625\times 10^{-3}$ (67.2% of Leech $\Lambda_{24}$: $\pi^{12}/12! \approx 1.92957\times 10^{-3}$; $15.72\times$ TS)
  - $d = 32$: $\phi_{\mathrm{LP}} = 5.98177\times 10^{-5}$ ($\alpha_{\mathrm{eff}} = 0.43841$; **$33.30\times$ TS**, vs. archived `0.5127×`!)
  - $d = 36$: $\phi_{\mathrm{LP}} = 1.01430\times 10^{-5}$ ($\alpha_{\mathrm{eff}} = 0.46081$; **$39.52\times$ TS**!)
- Honest note: on $d = 33, 34$, finite-grid feasibility shifting (`min_S_over_rho ~ -4e-5`) reduced the reported feasible value to $2.42\times$ and $2.09\times$ TS respectively; both remain strictly feasible and beat TS.

---

## Theorem 4 — Exact TS Optimality Identity, 80-dps Constants, and Primary-Source Audit

**Exact optimality condition.** In the hyperuniform TS step-plus-gap-plus-delta optimization, $S(0) = 0 \implies x_Z = R^d - x_0$, giving the binding constraint $f(R, k, x_0) = x_0 + (R^d - x_0)\Lambda_{\nu-1}(k) - R^d \Lambda_\nu(kR) = 0$. Differentiating with respect to $R$ using $\partial_R [R^d \Lambda_\nu(kR)] = d R^{d-1} \Lambda_{\nu-1}(kR)$ yields the exact stationarity identity:

$$\frac{\partial f}{\partial R} = d R^{d-1}\bigl[\Lambda_{\nu-1}(k) - \Lambda_{\nu-1}(kR)\bigr] = 0 \iff \Lambda_{\nu-1}(k_*) = \Lambda_{\nu-1}(k_* R_*).$$

Thus $k_*$ and $k_* R_*$ strictly straddle the first zero $j_{\nu,1}$ of $J_\nu$ (the first local minimum of $\Lambda_{\nu-1}$). In the large-$\nu$ limit, setting $R_* = 1 + q_1/\nu + \cdots$ and $k_* = \nu + a_1 \nu^{1/3} + Q_1 + \cdots$ reduces $\Lambda_{\nu-1}(k_*) = \Lambda_{\nu-1}(k_* R_*)$ to $Q_1 = \frac{q_1}{e^{q_1}-1} - 1$. Equating with $Q_1 = \frac{2(q_1-1)}{e^{q_1}-2}$ from $S'(k_*) = 0$ immediately gives the exact identity (verified symbolically in `SymPy`):

$$\frac{2(x-1)}{e^x - 2} - \left(\frac{x}{e^x - 1} - 1\right) = \frac{x e^x + e^{2x} - 5 e^x + 4}{(e^x - 2)(e^x - 1)} = 0.$$

**80-dps asymptotic constants** (cross-checked in `flint.arb` at 60 dps, including rigorous `Ai(-z_1)` sign-change bracket):
- $\alpha_{\mathrm{TS}} = (3 - \log_2 e)/2 = 0.77865247955551829632\ldots$
- $\alpha_{\mathrm{GR}} = -\log_2(3\sqrt{3}/8) = 0.62255624891826572782\ldots$
- $\alpha_* = \frac{1}{2}\log_2(2\pi/e) = 0.60440054429167769534\ldots$ (reported in `arXiv:2608.00920`, citing OpenAI Aug 2026 announcement)
- $q_1 = 0.90763589326285369185\ldots$, $Q_1 = -0.38609215998173803391\ldots$, $a_1 = 1.8557570814892384784\ldots$
- **Exact Olver Airy turning-point coefficient:** $C_1^{\mathrm{exact}} = -2^{2/3}\mathrm{Ai}'(-2^{1/3} a_1) = -1.1131027976383120985\ldots$, yielding $D_1^{\mathrm{exact}} = 0.10744006585547284283\ldots$, prefactor $\frac{1}{2^{2/3} D_1 \sqrt{\pi}} = 3.30805052464993\ldots$ (full leading prefactor with $e^{-(2q_1 - Q_1)} = 0.110652131800961$ is $0.366042842657801$), and kissing-number prefactor $40.6410247234367\ldots$.

**17-row `math/0508381` Table `parameters` verification ($d = 3\ldots 200$):** Solving the exact 3-equation system $(S(k_*)=0, S'(k_*)=0, \Lambda_{\nu-1}(k_*)=\Lambda_{\nu-1}(k_* R_*))$ at 40 dps matches all 17 rows of `math/0508381` with `max_rel_diff = 2.422e-05` (at $d = 150$: exact $1.2756629\times 10^{-32}$ vs. table $1.275632\times 10^{-32}$; all other 16 rows agree to $\le 9.48\times 10^{-7}$).

**Primary-source typos and discrepancies (9 total, recorded in `data/primary_sources_audit.json`):**
1. **TS06-1** (`math/0508381` line 1715): writes $+c_2(d) J_{\nu-1}(k)/(k\sigma)^{\nu-1}$ instead of $k^{\nu-1}$.
2. **TS06-2** (`math/0508381` line 1872): labels the $d = 60$ lattice as $L_{56,2}(M)$ (copied from $d = 56$).
3. **TS06-3** (`math/0508381` line 2012): missing backslash in `J_{nu-1}`.
4. **TS06-4** (`math/0508381` line 2070, commented out): writes `+0.5570132411` for $(2q_1 - Q_1)\log_2 e = 3.17589684882$; `0.557013244532` is actually $(-Q_1)\log_2 e$.
5. **TS06-5** (`math/0508381` lines 2088, 2092, 2311; propagated to `arXiv:2608.00920` line 125): 3-term Debye estimate at turning point yields $C_1 = -1.123958144$, $D_1 = 0.1084878572$, prefactor $3.276100896$ — off by **`0.9752%`** from exact Olver Airy values ($-1.1131027976$, $0.1074400659$, $3.3080505246$).
6. **TS06-6** (`math/0508381` line 2088; `arXiv:2608.00920` line 125): `math/0508381` drops both $e^{a_1(d/2)^{1/3}}$ and $e^{-(2q_1-Q_1)} = 0.110652$ (off by $34\times$ at $d=64$ and $542\times$ at $d=200$); `arXiv:2608.00920` restores $e^{a_1(d/2)^{1/3}}$ while still omitting $e^{-(2q_1-Q_1)}$ (off by $10.6\times$ at $d=64$ and $10.2\times$ at $d=200$; with $e^{-(2q_1-Q_1)}$ restored, `full_asym` is $2.641\times 10^{-13}$ vs. $2.221\times 10^{-13}$ at $d=64$ and $6.432\times 10^{-44}$ vs. $5.667\times 10^{-44}$ at $d=200$).
7. **V26-1** (`arXiv:2608.00920` line 229): writes $\tilde{h}(\kappa)$ instead of $\tilde{h}(\kappa/(2\pi))$ immediately after defining $S(\kappa) = 1 + \rho \tilde{h}(\kappa/(2\pi))$.
8. **V26-2** (`arXiv:2608.00920` line 414): missing `\to` in `limit \kappa\infty` and switches between $S(\kappa)$ and $S(k)$.
9. **CARD-1** (`PC-009746` `problem.json` source #4): omits title/authors for `arXiv:0802.2180` (Parisi & Zamponi, *Mean field theory of hard sphere glasses and jamming*, Rev. Mod. Phys. **82**, 789 (2010), abstract verified directly).
