# PC-492 Research and Bug-Catch Log

Chronological summary of derivations, source verification, and bugs caught & fixed during execution (all compute executed on Perlmutter CPU Slurm nodes; zero GPU).

1. **Pre-work collision gate (caught `PCR-1324`).** GitHub issue search (`--state all`) returned `0` open and `0` closed issues for `PC-492` (`active=0`). Opening the live OpenRSI page `https://openrsi.foundation/openrsi-physics/commons/p/PC-000492/` revealed `acc=1`: accepted result **`PCR-1324`** (Ren Asagiri, 2026-12-16, Grade B; GitHub `#1324` and original repo return 404; gated HF mirror was not accessed). Pivoted explicitly to strictly disjoint open parts: holographic EMDA/HSV/DBI/NED, opposite-sign two-component fluids, non-perturbative memory matrices, Hartnoll–Karch scaling, and local MFL Kubo–Bastin asymptotics.
2. **Primary sources fetched and verified.** Downloaded 15+8 verified arXiv PDFs to private `_sources/` (never redistributed) and parsed native arXiv HTML/LaTeX for 18 papers (`2611.22985v1`, `2307.04433v2`, `1406.1659v3`, `1502.04704v2`, `1501.03165v2`, `1603.03029v2`, `1608.02598v2`, `1604.08915v1`, `2511.01030v2`, `2605.03013v1`, `1405.2926v3`, `1401.5436v4`, `1502.03789v2`, `2306.03130v2`, `2307.02526v3`, `2211.05492v2`, `1909.07991v3`), plus PDF/metadata verification of `1411.1062v3`, `1502.02631v2`, `1507.07137v1`, `1311.2451v2`, `2203.04990v7`, `2406.07608v4`. Verified HTTP `200` on all 28 URLs and Crossref DOIs for 10 journal papers.
3. **Caught Crossref mis-match.** Title query for Gubser–Rocha 2010 initially returned `10.1007/jhep10(2012)003` (a different 2012 paper); rejected and replaced by directly verified `10.1103/physrevd.81.046001`.
4. **Bugs caught & fixed by SymPy/Arb/C++17 during development:**
   - **T1 (`prove_theorem_1.py`):**
     - Ricci tensor index typo `Gamma[mu][lam][sig]` instead of `Gamma[sig][mu][lam]`, and Maxwell stress component `F_sq_tt` sign (`+Atp^2/B` instead of `-Atp^2/B`).
     - Linearized system using `(lin_tt, lin_xx, lin_phi)` introduced spurious non-constraint root $n=6$; using `(lin_rr, lin_xx, lin_phi)` gave spurious $n=2$. Replacing with the true 1st-order Einstein constraint $G_{rr} - \frac{1}{2}T_{rr}=0$ produced the exact 4th-order polynomial $n(n-3)(n^2-3n-6)/48$.
     - Factor-of-2 canonical normalization $\phi_{16}=\phi/2$ missed inside $Z_h = e^{2\gamma\phi_{16}}$ and $Y_h = e^{2\lambda\phi_{16}}$; once corrected, Eqs. (9)–(10) of `2611.22985v1` matched identically.
     - `1603.03029` Eq. (73) exponent check expected `+3, +1` instead of `-3, -1` (relevance means negative $T$-exponent).
     - Complex/non-finite evaluations of `c1..c4` at $\widetilde{\zeta} \ge 1/2$ guarded with `math.isfinite` and `allow_nan=False` in `_guard.py` (removed bare `NaN` from JSON!).
     - Gubser–Rocha `QH_over_Tmu` omitted dividing `QH` by `mu^2` (gave `-3` instead of `+1`).
   - **T2 (`prove_theorem_2.py`):**
     - Offset Taylor ratio substituted `q*rho_0/Q_0 -> u0` after `sp.series` rather than before.
     - Ingoing Eddington–Finkelstein boost sign `g_{vi} = -C v_i` (was `+C v_i`), flux sign `q = -C P^{10}`, Hall sign `sigma_{xy} = -J_y/E_x` with $F_{xy}=+B$, and missing factor `L1` in `Y = C L1 Er^2 / (r k^2)` substitution.
     - Also avoided false positive on `1603.03029` Eqs. (29)–(30) factors `4, 8, 16`: traced them to `Z = 4f` normalization matching action Eq. (5) `-f F^2`.
   - **T3 (`prove_theorem_3.py`):**
     - Removed stale comment/assert using `(q1-q2)^2` instead of `(q1+q2)^2` (since `M_{12}=-g_{12} => adj(M)_{12}=+g_{12}`).
     - Case C leading $Q_H$ sign is $-T^2/2$, not $+T^2/2$.
   - **T4 (`prove_theorem_4.py`):**
     - SymPy `col_vert` $\to$ `col_join`.
     - Discovered genuine sign erratum in `arXiv:1502.04704v2` Eq. (78b) ($\kappa_{xy}$ printed with opposite sign relative to Eq. (71); audited as `AUD-13`).
     - Added `positive=True` to `(r_sym, sQp, gmp)` and fixed `dsxy0` sign in the $2\times 2$ complex cross-dissipation matrix to match `chi_Jx^T m4^{-1} chi_Jy`.
     - Discovered exact perfect-square bound $1 - R_{\mathrm{cross}} = (1 - \eta\sqrt{r})^2/(1-2\eta\sqrt{r}+r)^2 \ge 0$.
   - **T5 (`prove_theorem_5.py`):**
     - Fixed missing $\pi$ in $\int A^3\,d\epsilon = 3/(8\pi^2\Gamma^2)$ (was $8\pi$) and `I_xy_quad` numerator `G_w^2 + 3 w_s^2` (was `G_w^2 + w_s^2`).
     - Passed `dict=True` to `sp.solve` for isotropic band-edge locus.
   - **C++17 (`cpp/crosscheck.cpp`):**
     - Fixed `adj(M)*q` sign bug in Case B, IEEE-754 cancellation in `lmin` and `det` at $T = 10^{-8}$, restricted naive finite-$B$ Cramer check to $T \ge 10^{-2}$, and used `dot(chiJx, uJy)` (matching `+eq6b, +eq76b, +eq76d`) in `check_t4()`.
   - **Tamper test (`check_all.py`):**
     - Test 05 initially mutated `kappa` inside `R_diag[0] - rhs_tt`, where $\kappa$ cancels identically! Updated to mutate `R_diag[1] - rhs_rr`, which immediately fails `res_rr == 0`.
5. **Double-run determinism gate (`64120989`, `pc492-gate1`).** Completed `0:0` in `00:06:40` with empty stderr: both runs of `./verify.sh` passed T1–T5, `audit_literature.py` (`13` calculated / `5` flagged / `24` manual), zero-warning ISO C++17 cross-check (`T1=2.44e-15`, `T2=3.61e-16`, `T3=3.15e-11`, `T4=7.78e-16`, `T5=0.00e+00`), `30/30` adversarial tamper checks, byte-identical SHA-256 across all `data/*.json` and `manifest.json`, `PYC_COUNT=0`, and strict RFC-8259 JSON validation (`GATE1_PASS`).

