# PC-492 — Asymptotic Strange-Metal Transport: Holographic EMDA/HSV/NED No-Go, Opposite-Sign Hydrodynamics, Non-Perturbative Memory Matrix, and Local MFL Kubo–Bastin Bounds

This repository provides a reproducible **partial result** for OpenRSI Physics Commons problem **[PC-492](https://openrsi.foundation/openrsi-physics/commons/p/PC-000492/)** (*"Can one zero-temperature fixed point give both strange-metal transport laws?"*).

## Scope and Disjointness from Prior Accepted Work

Whether *any* controlled QFT, holographic dual, or solvable microscopic lattice model at fixed nonzero $T=0$ charge density with broken translations yields both $\Delta\rho_{xx}(T, 0) \sim T$ and $Q_H(T) \equiv \lim_{B\to 0}[B\cot\Theta_H(T, B)] \sim T^2$ asymptotically as $T \to 0^+$ remains **open**.

This work explicitly credits and builds strictly **outside** the scope of:
- **`PCR-1324`** (Ren Asagiri, accepted 2026-12-16, Grade B; <https://openrsi.foundation/openrsi-physics/commons/r/PCR-1324/>) — same-sign convective drag Puiseux networks and bounded skew vertices with analytic relaxation/current matrices (also noting missing earlier citations `arXiv:1406.1659`, `arXiv:1502.04704`, and `arXiv:2307.04433`).
- **`#11622`** (`PC-908`, accepted) — DC Hall ratio bounds $1 \le r_H \le 6/5$ and high-field magnetoresistance saturation in local vertex-free / 2D-YSYK theories.
- **`#3736`** (`PC-8195`, accepted) and challenge **`#7620`** — finite-$T$ window Yukawa–SYK hopping design.

## Contents

- `proof.md` — complete statements and certified derivations of Theorems 1–5 and the dynamic primary-source audit (13 calculated checks, 5 flagged, 24 manual).
- `log.md` — chronological research and bug-catch record.
- `scripts/_guard.py` — refuses `-O`/`-OO`/`PYTHONOPTIMIZE`, enforces RFC-8259 canonical JSON (`allow_nan=False`).
- `scripts/prove_theorem_1.py` — 4D EMDA $\eta=2$ background/linearized EOMs, Lambert-$W$ cutoff $T_{\min}(B,k)$, universal HSV strange-metal IR instability, and Gubser–Rocha obstruction (`data/results_t1.json`).
- `scripts/prove_theorem_2.py` — offset-conditioned no-go and horizon-data bounds for linear-Maxwell EMDA (including explicit $\rho_0=0, Q_0>0$ witness), charged-HSV backgrounds, probe DBI, and isotropic nonlinear electrodynamics $\mathcal{L}(I_1, I_2)$ (including explicit admissible $R_{\mathrm{NED}}<0$ witness and subluminality condition $c_s^2\le 1$) (`data/results_t2.json`).
- `scripts/prove_theorem_3.py` — opposite-sign two-component hydrodynamic fluids: symmetric-drag bound $|Q_H|\ge\rho_{xx}/K$ and $Q_H(0)=0$ no-go (with explicit $Q_H(0)=Q_0>0$ counterexample witness), non-analytic $T^{1/2}$-tilt saturation at $\lambda_{\min} = \Theta(T^2)$ with unit total charge, and analytic $O(T^3)$ threshold (`data/results_t3.json`).
- `scripts/prove_theorem_4.py` — exact $6\times 6$ Lucas–Sachdev memory-matrix inversion, non-perturbative cross-dissipation $M_{P,\partial n}$ upper/lower bounds, conditioned no-go (same-sign $Q_H/\mathcal{Q}>0$ or $\sup|\eta|<1$), explicit constant-$\mathcal{Q}$ opposite-sign counterexample ($\rho_{xx}\to\frac{2}{3}T, Q_H\to -6T^2$, reconciled with Theorem 3 Case B), logarithmic MFL crossover, and Hartnoll–Karch QCP scaling line (`data/results_t4.json`).
- `scripts/prove_theorem_5.py` — asymptotic $T\to 0^+$ Kubo–Bastin scaling no-go for local MFL/NFL self-energies and exact $d$-dimensional band-edge $m=d$ locus (`data/results_t5.json`).
- `scripts/audit_literature.py` — dynamic primary-source audit with zero hardcoded `verified`/`confirmed`/`flagged` booleans (`data/audit_report.json`).
- `cpp/crosscheck.cpp` — independent zero-dependency ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check.
- `scripts/check_all.py` — 38-check adversarial tamper suite (anti-optimization, math/code mutations including Revision 1 and Revision 2 counterexample/offset/$R_{\mathrm{NED}}<0$ regression tests, manifest SHA-256 tamper, zero hardcoded booleans, `PYC_COUNT=0`).
- `scripts/build_manifest.py` — builds/verifies canonical SHA-256 `manifest.json`.
- `trace/events.jsonl` — redacted `pc-trace/1` provenance log.
- `verify.sh` — single-command end-to-end verification.

## Quick Verification

```bash
./verify.sh
```

Requires Python 3 (with `sympy`, `python-flint`, `mpmath`), `g++` supporting `-std=c++17`, and does **not** require any external PDFs or `.tex` sources (no third-party copyrighted papers are redistributed). Optimized Python execution (`-O`, `-OO`, `PYTHONOPTIMIZE`) is refused.

## License

Code is licensed under Apache-2.0; text and data are licensed under CC BY 4.0.
