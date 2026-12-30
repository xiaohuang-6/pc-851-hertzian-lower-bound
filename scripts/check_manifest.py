#!/usr/bin/env python3
"""Generate or verify manifest.json + hygiene checks (PYC_COUNT=0, LEAK_HITS=0, math balance)."""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_NAMES = {"manifest.json", "verify_cpp_bin"}

LEAK_PATTERNS = [
    re.compile("/" + "psc" + "ratch" + "/"),
    re.compile("/" + "glo" + "bal/" + "ho" + "mes/"),
    re.compile("/" + "glo" + "bal/" + "u" + "1/"),
    re.compile("gh" + "o_" + r"[A-Za-z0-9]{10,}"),
    re.compile("gh" + "p_" + r"[A-Za-z0-9]{10,}"),
    re.compile("answer_" + "keys" + "/"),
    re.compile("xhua" + "ng6"),
]


def _sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _iter_files() -> list[Path]:
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for fn in sorted(filenames):
            if fn in EXCLUDE_NAMES or fn.endswith((".pyc", ".pyo", ".pdf", ".tex")):
                continue
            out.append(Path(dirpath) / fn)
    return sorted(out)


def check_hygiene() -> tuple[int, int]:
    pyc_count = 0
    leak_hits = 0
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [d for d in dirnames if d != ".git"]
        for fn in filenames:
            p = Path(dirpath) / fn
            if fn.endswith((".pyc", ".pyo")) or "__pycache__" in p.parts:
                pyc_count += 1
                continue
            if fn in ("verify_cpp_bin",) or fn.endswith(".png"):
                continue
            try:
                txt = p.read_text(encoding="utf-8", errors="ignore")
            except Exception:
                continue
            for pat in LEAK_PATTERNS:
                if pat.search(txt):
                    leak_hits += 1
                    print(f"LEAK_HIT {p.relative_to(ROOT)}: {pat.pattern}", file=sys.stderr)
    return pyc_count, leak_hits


def check_md_math(path: Path) -> bool:
    txt = path.read_text(encoding="utf-8")
    # Strip fenced code blocks and inline code before counting $ delimiters
    stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    dd = stripped.count("$$")
    no_dd = stripped.replace("$$", "")
    # Ignore escaped \$
    no_esc = re.sub(r"\\\$", "", no_dd)
    ds = no_esc.count("$")
    nested = bool(re.search(r"^[ \t]+### ", stripped, flags=re.M))
    h4 = bool(re.search(r"^#### ", stripped, flags=re.M))
    if dd % 2 != 0 or ds % 2 != 0 or nested or h4:
        print(f"MD_FAIL {path.name}: $$={dd} $={ds} nested_h3={nested} h4={h4}", file=sys.stderr)
        return False
    return True


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "--verify"
    if mode == "--write":
        files = {}
        for p in _iter_files():
            rel = str(p.relative_to(ROOT)).replace("\\", "/")
            files[rel] = _sha256(p)
        data = {"problem": "PC-851", "instance": "P1-19", "file_count": len(files), "files": files}
        MANIFEST.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST WRITTEN: {len(files)} files")
        return 0
    if mode == "--verify":
        pyc_count, leak_hits = check_hygiene()
        if pyc_count != 0 or leak_hits != 0:
            print(f"HYGIENE FAIL: PYC_COUNT={pyc_count} LEAK_HITS={leak_hits}", file=sys.stderr)
            return 1
        for md in sorted(ROOT.glob("*.md")):
            if not check_md_math(md):
                return 1
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        expected = data["files"]
        actual = {str(p.relative_to(ROOT)).replace("\\", "/"): _sha256(p) for p in _iter_files()}
        if set(expected.keys()) != set(actual.keys()):
            missing = sorted(set(expected.keys()) - set(actual.keys()))
            extra = sorted(set(actual.keys()) - set(expected.keys()))
            print(f"MANIFEST KEY MISMATCH: missing={missing} extra={extra}", file=sys.stderr)
            return 1
        bad = [k for k in sorted(expected) if expected[k] != actual[k]]
        if bad:
            print(f"MANIFEST SHA256 MISMATCH: {bad}", file=sys.stderr)
            return 1
        print(f"MANIFEST OK: {len(expected)} files verified, PYC_COUNT=0, LEAK_HITS=0")
        return 0
    print("Usage: check_manifest.py [--write|--verify]", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
