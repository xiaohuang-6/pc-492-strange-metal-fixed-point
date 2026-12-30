"""Adversarial tamper test suite (38 tests) + hygiene/anti-optimization checks for PC-492."""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import _guard as G

ROOT = G.REPO_ROOT


def run_py(script: Path, env_extra: dict | None = None, flags: list[str] | None = None, cwd: Path | None = None) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if env_extra:
        env.update(env_extra)
    cmd = [sys.executable] + (flags or []) + [str(script)]
    return subprocess.run(cmd, cwd=str(cwd or ROOT), env=env, capture_output=True, text=True)


def expect_fail(name: str, proc: subprocess.CompletedProcess) -> None:
    G.require(proc.returncode != 0, f"Tamper test '{name}' unexpectedly passed (rc=0)!")


def main() -> None:
    passed = 0

    def ok(label: str) -> None:
        nonlocal passed
        passed += 1
        print(f"  [PASS {passed:02d}] {label}")

    # 1. -O refused
    expect_fail("python -O refused", run_py(ROOT / "scripts" / "prove_theorem_1.py", flags=["-O"]))
    ok("python3 -O refused")

    # 2. -OO refused
    expect_fail("python -OO refused", run_py(ROOT / "scripts" / "prove_theorem_1.py", flags=["-OO"]))
    ok("python3 -OO refused")

    # 3. PYTHONOPTIMIZE=1 refused
    expect_fail("PYTHONOPTIMIZE=1 refused", run_py(ROOT / "scripts" / "prove_theorem_2.py", env_extra={"PYTHONOPTIMIZE": "1"}))
    ok("PYTHONOPTIMIZE=1 refused")

    # 4. PYTHONOPTIMIZE=2 refused
    expect_fail("PYTHONOPTIMIZE=2 refused", run_py(ROOT / "scripts" / "audit_literature.py", env_extra={"PYTHONOPTIMIZE": "2"}))
    ok("PYTHONOPTIMIZE=2 refused")

    # 5-28: Run isolated temp-copy tamper tests (math, code, JSON, manifest, C++17)
    def copy_repo(td: str) -> Path:
        dst = Path(td) / "repo"
        shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "crosscheck"))
        return dst

    def mutate_and_run(label: str, rel_file: str, old: str, new: str, script_rel: str) -> None:
        with tempfile.TemporaryDirectory() as td:
            dst = copy_repo(td)
            fp = dst / rel_file
            txt = fp.read_text(encoding="utf-8")
            G.require(old in txt, f"Tamper anchor missing in {rel_file}: {old!r}")
            fp.write_text(txt.replace(old, new, 1), encoding="utf-8")
            proc = run_py(dst / script_rel, cwd=dst)
            expect_fail(label, proc)
            ok(label)

    # T1 tampers (5-10)
    mutate_and_run("T1 eta-geometry kappa^2 tamper (R_rr)", "scripts/prove_theorem_1.py", "(R_diag[1] - rhs_rr).subs(subs_eta).doit().subs({delta: eta / kappa, kappa: sp.sqrt(eta * (eta + 2))})", "(R_diag[1] - rhs_rr).subs(subs_eta).doit().subs({delta: eta / kappa, kappa: sp.sqrt(eta * (eta + 3))})", "scripts/prove_theorem_1.py")
    mutate_and_run("T1 UV dilaton potential sign tamper", "scripts/prove_theorem_1.py", "6 * sp.cosh(p_sym / sp.sqrt(2)) - p_sym**2 / 2", "6 * sp.cosh(p_sym / sp.sqrt(2)) + p_sym**2 / 2", "scripts/prove_theorem_1.py")
    mutate_and_run("T1 Eq. (S15) coefficient tamper", "scripts/prove_theorem_1.py", "- sp.Rational(27, 16) * Xq", "- sp.Rational(25, 16) * Xq", "scripts/prove_theorem_1.py")
    mutate_and_run("T1 Eq. (S15) log resonance sign tamper", "scripts/prove_theorem_1.py", "(1 - 2 * sp.log(r))", "(1 + 2 * sp.log(r))", "scripts/prove_theorem_1.py")
    mutate_and_run("T1 HSV universal X_B exponent tamper", "scripts/prove_theorem_1.py", "G.require(XB_T_exp == -3", "G.require(XB_T_exp == -2", "scripts/prove_theorem_1.py")
    mutate_and_run("T1 Gubser-Rocha ratio tamper", "scripts/prove_theorem_1.py", "1 / K_ratio**2", "2 / K_ratio**2", "scripts/prove_theorem_1.py")

    # T2 tampers (11-15)
    mutate_and_run("T2 EMDA ratio identity tamper", "scripts/prove_theorem_2.py", "1 - 1 / (1 + r) ** 2", "1 - 1 / (1 + r)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 charged-HSV m1 formula tamper", "scripts/prove_theorem_2.py", "4 * a * (a + d)", "2 * a * (a + d)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 probe DBI ratio identity tamper", "scripts/prove_theorem_2.py", "r**2 / (1 + r**2)", "r / (1 + r)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 general NED 1-R_NED identity tamper", "scripts/prove_theorem_2.py", "(1 - alpha2) / (1 + r) ** 2", "(1 + alpha2) / (1 + r) ** 2", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 transverse sound speed sign tamper", "scripts/prove_theorem_2.py", "cs2 - (1 - alpha2)", "cs2 - (1 + alpha2)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 EMDA rho0=0 Q0>0 witness QH tamper", "scripts/prove_theorem_2.py", "QH_fwd - (1 + T**2)", "QH_fwd - (1 + 2 * T**2)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 NED negative R_NED witness tamper", "scripts/prove_theorem_2.py", "R_w == sp.Rational(-1, 4)", "R_w == sp.Rational(1, 4)", "scripts/prove_theorem_2.py")
    mutate_and_run("T2 NED R_NED zero threshold tamper", "scripts/prove_theorem_2.py", "expected_ned_ratio.subs(alpha2, -r * (r + 2))", "expected_ned_ratio.subs(alpha2, -r * (r + 1))", "scripts/prove_theorem_2.py")

    # T3 tampers (16-19)
    mutate_and_run("T3 compensated drag ratio tamper", "scripts/prove_theorem_3.py", "(g2 - g1) / (g1 + g2)", "(g2 + g1) / (g1 + g2)", "scripts/prove_theorem_3.py")
    mutate_and_run("T3 Case B rho leading coeff tamper", "scripts/prove_theorem_3.py", "rhoB_ser.coeff(s, 2) - 4", "rhoB_ser.coeff(s, 2) - 2", "scripts/prove_theorem_3.py")
    mutate_and_run("T3 Case B Q_H leading coeff tamper", "scripts/prove_theorem_3.py", "QHB_ser.coeff(s, 4) - (-2)", "QHB_ser.coeff(s, 4) - (2)", "scripts/prove_theorem_3.py")
    mutate_and_run("T3 Case C analytic Q_H coeff tamper", "scripts/prove_theorem_3.py", "QHC_ser.coeff(T, 2) - (-sp.Rational(1, 2))", "QHC_ser.coeff(T, 2) - sp.Rational(1, 2)", "scripts/prove_theorem_3.py")
    mutate_and_run("T3 Case A offset witness rho tamper", "scripts/prove_theorem_3.py", "rho_w - a_r * Tv", "rho_w - 2 * a_r * Tv", "scripts/prove_theorem_3.py")
    mutate_and_run("T3 Case A offset witness QH tamper", "scripts/prove_theorem_3.py", "QH_w - (Q_0 + b_r * Tv**2)", "QH_w - (Q_0 + 2 * b_r * Tv**2)", "scripts/prove_theorem_3.py")

    # T4 tampers (20-23)
    mutate_and_run("T4 Lucas-Sachdev Eq. 6b coeff tamper", "scripts/prove_theorem_4.py", "2 * gm * sQ + Q**2", "gm * sQ + Q**2", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 Lucas-Sachdev Eq. 78b sign tamper", "scripts/prove_theorem_4.py", "(aQ * Q - sQ * S) ** 2", "(aQ * Q + sQ * S) ** 2", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 cross-diss Eq. 83 sign tamper", "scripts/prove_theorem_4.py", "-2 * sp.sqrt(r_sym)", "+2 * sp.sqrt(r_sym)", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 Hartnoll-Karch z=4/3 tamper", "scripts/prove_theorem_4.py", "sp.Rational(4, 3)", "sp.Rational(3, 2)", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 reviewer counterexample QH -6T^2 tamper", "scripts/prove_theorem_4.py", "QH_rev_ser.coeff(s_t, 4) - (-6)", "QH_rev_ser.coeff(s_t, 4) - 6", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 R_cross sharp lower bound tamper", "scripts/prove_theorem_4.py", "(2 - 3 * eta_p**2 - 2 * root_1mp)", "(2 - 5 * eta_p**2 - 2 * root_1mp)", "scripts/prove_theorem_4.py")
    mutate_and_run("T4 rho0>0 Q0=0 negative QH witness tamper", "scripts/prove_theorem_4.py", "QH_r0_ser.coeff(Tv, 2) == -9", "QH_r0_ser.coeff(Tv, 2) == 9", "scripts/prove_theorem_4.py")

    # T5 tampers (24-26)
    mutate_and_run("T5 Lorentzian I_xx coeff tamper", "scripts/prove_theorem_5.py", "1 / (2 * sp.pi * G_w)", "1 / (4 * sp.pi * G_w)", "scripts/prove_theorem_5.py")
    mutate_and_run("T5 Lorentzian I_xy coeff tamper", "scripts/prove_theorem_5.py", "3 / (8 * sp.pi**2 * G_w**2)", "1 / (4 * sp.pi**2 * G_w**2)", "scripts/prove_theorem_5.py")
    mutate_and_run("T5 isotropic band-edge m=d tamper", "scripts/prove_theorem_5.py", "sol_iso_p[0][m_s] - d_s", "sol_iso_p[0][m_s] - 2 * d_s", "scripts/prove_theorem_5.py")

    # Manifest SHA-256 tamper (27)
    with tempfile.TemporaryDirectory() as td:
        dst = copy_repo(td)
        p = dst / "data" / "results_t1.json"
        p.write_text(p.read_text(encoding="utf-8") + " ", encoding="utf-8")
        proc = subprocess.run([sys.executable, str(dst / "scripts" / "build_manifest.py"), "verify"], cwd=str(dst), capture_output=True, text=True)
        expect_fail("manifest SHA-256 data byte tamper", proc)
        ok("manifest SHA-256 data byte tamper")

    # Manifest extra unmanifested file tamper (28)
    with tempfile.TemporaryDirectory() as td:
        dst = copy_repo(td)
        (dst / "data" / "rogue.json").write_text("{}\n", encoding="utf-8")
        proc = subprocess.run([sys.executable, str(dst / "scripts" / "build_manifest.py"), "verify"], cwd=str(dst), capture_output=True, text=True)
        expect_fail("manifest extra rogue file tamper", proc)
        ok("manifest extra rogue file tamper")

    # Dynamic audit hygiene: zero hardcoded verified/confirmed booleans in audit_literature.py
    aud_src = (ROOT / "scripts" / "audit_literature.py").read_text(encoding="utf-8")
    G.require(not re.search(r'"(verified|confirmed)"\s*:\s*True', aud_src), "Hardcoded verified/confirmed True found!")
    G.require(not re.search(r"'flagged'\s*:\s*(True|False)", aud_src), "Hardcoded flagged bool found!")
    ok("zero hardcoded verified/confirmed/flagged booleans in audit_literature.py")

    # Zero .pyc files check
    pycs = list(ROOT.rglob("*.pyc"))
    G.require(len(pycs) == 0, f"Found .pyc files: {pycs}")
    ok("PYC_COUNT=0")

    print(f"ALL_TAMPER_TESTS_PASS: {passed}/38")


if __name__ == "__main__":
    main()
