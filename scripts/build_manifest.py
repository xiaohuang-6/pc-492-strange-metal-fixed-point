"""Build canonical SHA-256 manifest.json covering all tracked repo artifacts."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import _guard as G


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        parts = rel.parts
        if ".git" in parts or "__pycache__" in parts:
            continue
        if rel.name == "manifest.json" or rel.suffix == ".pyc":
            continue
        if rel.name == "crosscheck":
            continue
        # Exclude compiled binaries anywhere under cpp/
        if parts[0] == "cpp" and rel.suffix not in (".cpp", ".hpp", ".h"):
            continue
        files.append(rel)
    return files


def main() -> None:
    root = G.REPO_ROOT
    mode = sys.argv[1] if len(sys.argv) > 1 else "build"
    manifest_path = root / "manifest.json"
    if mode == "verify":
        G.require(manifest_path.exists(), "manifest.json missing")
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
        entries = data["files"]
        for rel_str, expected in sorted(entries.items()):
            fp = root / rel_str
            G.require(fp.exists(), f"Missing manifest file: {rel_str}")
            actual = sha256_file(fp)
            G.require(actual == expected, f"SHA-256 mismatch on {rel_str}: {actual} != {expected}")
        # Also verify no unexpected unmanifested files under scripts/, cpp/, data/, trace/
        current = {str(r.as_posix()) for r in collect_files(root)}
        listed = set(entries.keys())
        extra = sorted(current - listed)
        missing = sorted(listed - current)
        G.require(not extra and not missing, f"Manifest drift: extra={extra}, missing={missing}")
        print(f"MANIFEST_OK: {len(entries)} files verified")
        return

    files = collect_files(root)
    entries = {str(r.as_posix()): sha256_file(root / r) for r in files}
    payload = {
        "schema": "pc-manifest/1",
        "problem": "PC-492",
        "file_count": len(entries),
        "files": entries,
    }
    manifest_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
        encoding="utf-8",
    )
    print(f"MANIFEST_BUILT: {len(entries)} files")


if __name__ == "__main__":
    main()
