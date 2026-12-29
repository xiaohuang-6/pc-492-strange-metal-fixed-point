"""Shared runtime guard, high-precision Arb helpers, and deterministic JSON I/O."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

# Refuse optimized Python execution (-O / -OO / PYTHONOPTIMIZE) unconditionally.
if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write(
        "ERROR: Optimized Python execution (-O/-OO/PYTHONOPTIMIZE) is refused.\n"
    )
    sys.exit(2)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"


def require(cond: bool, msg: str) -> None:
    """Explicit runtime assertion unaffected by Python flags."""
    if not bool(cond):
        raise RuntimeError(f"CHECK FAILED: {msg}")


def write_json(name: str, payload: dict) -> Path:
    """Write deterministic canonical JSON under repo/data/."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    out = DATA_DIR / name
    out.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return out


def arb_str(x, digits: int = 20) -> str:
    """Format a flint arb or mpmath mpf cleanly."""
    return f"{float(x):.{digits}g}"


def arb_exact_str(x, digits: int = 50) -> str:
    """Format a flint arb midpoint to high precision."""
    return x.str(digits, radius=False)
