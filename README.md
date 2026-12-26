# PC-9746: Torquato–Stillinger Packing Optimization Audit & Theorems

**Honest scope (`partial result`):** This repository does **not** prove or refute realizability of exponentially improved pair correlations by actual sphere packings in high dimensions; [PC-009746](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009746) remains open (even the all-large-$d$ lattice bound $c d^2 \log\log d \, 2^{-d}$ of Gargava–Gröbner–Simkin, `arXiv:2610.12619`, added via upheld challenge `#2959`, still has limiting exponent $-1$).

Instead, this repository delivers:
- **Forensic archive audit & portable ISO C++17 repair** (`solve_fixed.cpp`, compiles cleanly under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`), eliminating PDHG midpoint-rounding cliffs that caused `5/35` archived `multishell_lp` rows (`d = 32..36`, worst ratio `0.5127` at `d = 32`) to score worse than their own TS warm start.
- **Theorem 1:** Complete all-$d \ge 1$ proof of exact optimality, uniqueness, and global nonnegativity $S(k) \ge 0$ for the gapless unit-step and step-plus-contact-delta families.
- **Theorem 2:** Exact exponential-rate derivation ($\alpha_{\mathrm{GR}} = -\log_2(3\sqrt{3}/8) = 0.62255624891826572782\ldots$) and finite-point 80–120-dps `python-flint` Arb numerical checks of the Gauss–Radau construction (`arXiv:2608.00920`, Sec. 5; global sign statement $S(k) \ge 0$ credited to Proposition 3, `prop:radau-shell-family`), plus empirical boundary probes beyond $d \ge 4m + 1$.
- **Theorem 3:** Corrected strict refinement of the `arXiv:2608.00920` Lemma 2 dual-obstruction cutoff for $x^{d/2} J_{d/2-1}(x)$ from $j_{d/2-2,1}$ to the unique first positive root $x_{\mathrm{sharp}}(d)$ of $x J_{d/2-2}(x) + J_{d/2-1}(x) = 0$ (e.g., at $d = 8$: `5.135622` → `5.307213`, gain `1.1036×`), plus finite-grid HiGHS multi-shell LP numerical benchmarks (`d = 2..36`, `35/35` beating TS, up to `39.52×` at `d = 36`; checked on `K_ver = 4000` points, not certified for all $k \ge 0$).
- **Theorem 4:** Exact stationarity identity $\Lambda_{d/2-1}(k_*) = \Lambda_{d/2-1}(k_* R_*)$, 80-dps determination of TS asymptotic constants, 17-row verification of `math/0508381` Table `parameters` ($d = 3\ldots 200$), and 9 verified upstream typos/discrepancies (including the `0.9752%` error in $C_1$ and $D_1$ propagated from `math/0508381` into `arXiv:2608.00920`).

See [proof.md](proof.md) for complete derivations and [log.md](log.md) for the investigation record.

## Reproducibility

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Requirements: `g++` (C++17), Python 3.10+ with `numpy`, `scipy` (HiGHS), `sympy`, `mpmath`, and `python-flint` (Arb). Verified byte-identical across consecutive runs against `check_output.txt`.

## Archive Integrity & Licensing

`archive/` stores original `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results.json` and `results_smoke.json`, verified by SHA-256 in `data/archive_manifest.json`. The original scheduler script and raw scheduler logs are omitted to exclude cluster account/path metadata; original execution used `g++ -O3 -fopenmp -std=c++17 solve.cpp -o solve -lm` on 64 OpenMP threads (`10.53s`).

Code is licensed under **Apache-2.0**; original text, proofs, and derived data under **CC BY 4.0** (see [LICENSE](LICENSE)).
