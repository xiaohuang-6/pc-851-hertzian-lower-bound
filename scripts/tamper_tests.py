#!/usr/bin/env python3
"""Adversarial tamper test suite (40 tests) for PC-851 (P1-19).

Verifies that scripts/certificate.py, scripts/audit_literature.py, and
manifest/hygiene verification reject forged/perturbed constants, invalid
rounding directions, weakened inequalities, missing cases, and tampered files.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import certificate as cert  # noqa: E402
import audit_literature as aud  # noqa: E402


def _must_fail(fn, label: str, exc_types=(AssertionError, ValueError, RuntimeError)) -> tuple[bool, str]:
    try:
        fn()
    except exc_types:
        return True, f"PASS  {label}"
    except Exception as e:
        return False, f"FAIL  {label} (unexpected {type(e).__name__}: {e})"
    return False, f"FAIL  {label} (did NOT raise!)"


def _run_tampered_source(orig: str, target: str, repl: str, label: str) -> tuple[bool, str]:
    if target not in orig:
        return False, f"FAIL  {label} (target string missing)"
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False, dir="/tmp") as fh:
        fh.write(orig.replace(target, repl, 1))
        tmp_path = fh.name
    try:
        env = os.environ.copy()
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        res = subprocess.run([sys.executable, "-IB", tmp_path, "--quiet"], env=env,
                             capture_output=True, text=True, timeout=60)
        if res.returncode != 0:
            return True, f"PASS  {label} (exit {res.returncode})"
        return False, f"FAIL  {label} (unexpectedly exited 0)"
    finally:
        os.unlink(tmp_path)


def main() -> int:
    results = []
    k23 = Q(cert.ceil_root(cert.K ** 2 * (cert.SCALE ** 3), 3), cert.SCALE)

    # 1-14: Global constant & inequality tamper rejections (fast in-process!)
    const_tampers = [
        ("T01 C00 too small violates (0,0) corner", "C00 = Q(24561, 10000)", "C00 = Q(24560, 10000)"),
        ("T02 D_LIN too large violates (1,0) corner", "D_LIN = Q(4227, 10000)", "D_LIN = Q(4228, 10000)"),
        ("T03 E_MIX too large violates (1,1) corner", "E_MIX = Q(3507, 10000)", "E_MIX = Q(3510, 10000)"),
        ("T04 C_WALL_HI too small violates wall corner", "C_WALL_HI = Q(12281, 10000)", "C_WALL_HI = Q(12280, 10000)"),
        ("T05 C_MIN_LO too large violates 2^(1/3) lower bound", "C_MIN_LO = Q(12599, 10000)", "C_MIN_LO = Q(12600, 10000)"),
        ("T06 GAM_HI too small violates variance bound", "GAM_HI = Q(155801, 1000000)", "GAM_HI = Q(155799, 1000000)"),
        ("T07 FPRIME_LO too large violates 1-GAM_HI", "FPRIME_LO = Q(844, 1000)", "FPRIME_LO = Q(845, 1000)"),
        ("T08 SLOPE_LO too large violates C_MIN_LO*FPRIME_LO", "SLOPE_LO = Q(106, 100)", "SLOPE_LO = Q(107, 100)"),
        ("T09 K_CW too small violates (4/5)^(2/5)", "K_CW = 915", "K_CW = 914"),
        ("T10 K_CZ too small violates (5/4)^(3/5)", "K_CZ = 1144", "K_CZ = 1143"),
        ("T11 K_WALL_W too small violates 4^(1/5)*(4/5)^(2/5)", "K_WALL_W = 1207", "K_WALL_W = 1206"),
        ("T12 K_WALL_F too small violates 4^(1/5)*(5/4)^(3/5)", "K_WALL_F = 1509", "K_WALL_F = 1508"),
        ("T13 T_END_CAP=80 violates compact support bound", "T_END_CAP = Q(150)", "T_END_CAP = Q(80)"),
        ("T14 T0_CAP=100 violates compact support bound", "T0_CAP = Q(10)", "T0_CAP = Q(100)"),
    ]
    src = (ROOT / "scripts" / "certificate.py").read_text(encoding="utf-8")
    for label, tgt, rep in const_tampers:
        # Execute just check_global_constants() in an isolated namespace for speed!
        if tgt not in src:
            results.append((False, f"FAIL  {label} (target not found)"))
            continue
        ns: dict = {}
        try:
            exec(src.replace(tgt, rep, 1), ns)
            results.append(_must_fail(ns["check_global_constants"], label))
        except SystemExit:
            results.append((True, f"PASS  {label} (exit)"))

    # 15-24: Direct unit-level mathematical rejections
    results.append(_must_fail(lambda: cert.up_div(5, 0), "T15 up_div rejects zero divisor"))
    results.append(_must_fail(lambda: cert.ceil_root(-1, 2), "T16 ceil_root rejects negative"))
    results.append(_must_fail(lambda: cert.floor_root_int(-5, 3), "T17 floor_root_int rejects negative"))
    results.append(_must_fail(
        lambda: cert.max_total_mass([Q(135, 1000)] * 18, [Q(1)] * 18),
        "T18 max_total_mass rejects wrong length",
    ))
    results.append(_must_fail(
        lambda: cert.max_total_mass([Q(100, 1000)] + [Q(135, 1000)] * 18, [Q(1)] * 19),
        "T19 max_total_mass rejects radius below 0.135",
    ))
    results.append(_must_fail(
        lambda: cert.max_total_mass([Q(135, 1000)] * 19, [Q(11, 10)] + [Q(1)] * 18),
        "T20 max_total_mass rejects radius above 1.0",
    ))
    results.append(_must_fail(
        lambda: cert.max_total_mass([Q(2, 10), Q(3, 10)] + [Q(135, 1000)] * 17, [Q(1)] * 19),
        "T21 max_total_mass rejects unsorted overlapping boxes",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(0), Q(0), Q(250), k23, "neg-margin-t0"),
        "T22 verify_leaf_margin rejects negative margin (G=250, t0=0)",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(0), Q(0), Q(300), k23, "neg-margin"),
        "T23 verify_leaf_margin rejects negative margin (G=300, t0=0)",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(5), Q(1), Q(100), k23, "imp-eq-1"),
        "T24 verify_leaf_margin rejects impulse == 1",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(5), Q(-1, 100), Q(100), k23, "imp-neg"),
        "T25 verify_leaf_margin rejects negative impulse",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(11), Q(0), Q(100), k23, "t0-over-cap"),
        "T26 verify_leaf_margin rejects t0 > T0_CAP=10",
    ))
    results.append(_must_fail(
        lambda: cert.verify_leaf_margin(Q(5), Q(0), Q(0), k23, "g-zero"),
        "T27 verify_leaf_margin rejects G <= 0",
    ))

    # 28-30: Exact root/division rounding correctness checks (reject off-by-one!)
    ok28 = (cert.ceil_root(Q(10, 3), 2) == 2 and cert.ceil_root(Q(9, 1), 2) == 3
            and cert.ceil_root(Q(28, 1), 3) == 4 and cert.ceil_root(Q(27, 1), 3) == 3
            and cert.floor_root_int(26, 3) == 2 and cert.floor_root_int(27, 3) == 3)
    results.append((ok28, "PASS  T28 exact ceil_root / floor_root_int boundary checks" if ok28 else "FAIL  T28"))

    ok29 = (cert.max_mass_with_caps(19, Q(1)) == Q(1) + 6 + Q(26, 100) ** 3 + 12 * cert.B_MASS)
    results.append((ok29, "PASS  T29 exact greedy maximum mass = 6x1 + 0.26 + 12x0.135" if ok29 else "FAIL  T29"))

    ok30 = (cert._inv_floor(0) == 0 and cert._inv_floor(4) == 1 and cert._inv_floor(5) == 5
            and cert._inv_floor(9) == 5 and cert._inv_floor(10) == 10 and cert._inv_floor(99) == 10
            and cert.tighten_sorted_box(Q(652, 100), [cert.B_RAD] * 19, [Q(1)] * 5 + [Q(2, 10)] * 14) is None)
    results.append((ok30, "PASS  T30 _inv_floor boundaries & infeasible box pruned" if ok30 else "FAIL  T30"))

    # 31-32: Refusal of -O and PYTHONOPTIMIZE=1 (literal exit code 2!)
    for idx, (label, args, env_extra) in enumerate([
        ("T31 certificate.py refuses python3 -O with exit 2", [sys.executable, "-O", str(ROOT / "scripts" / "certificate.py"), "--quiet"], {}),
        ("T32 certificate.py refuses PYTHONOPTIMIZE=1 with exit 2", [sys.executable, str(ROOT / "scripts" / "certificate.py"), "--quiet"], {"PYTHONOPTIMIZE": "1"}),
        ("T33 audit_literature.py refuses python3 -O with exit 2", [sys.executable, "-O", str(ROOT / "scripts" / "audit_literature.py")], {}),
        ("T34 analyze_physics.py refuses PYTHONOPTIMIZE=1 with exit 2", [sys.executable, str(ROOT / "scripts" / "analyze_physics.py")], {"PYTHONOPTIMIZE": "1"}),
    ]):
        env = os.environ.copy()
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        env.update(env_extra)
        res = subprocess.run(args, env=env, capture_output=True, text=True, timeout=15)
        ok = (res.returncode == 2)
        results.append((ok, f"{'PASS' if ok else 'FAIL'}  {label} (rc={res.returncode})"))

    # 35: Dynamic audit detects real FPD2010 & arXiv discrepancies (zero hardcoded booleans)
    rep = aud.run_audit()
    ok35 = ("AUD-01" in rep["flagged_ids"] and "AUD-05" in rep["flagged_ids"]
            and rep["counts"]["checked_by_calculation"] == 13
            and rep["counts"]["manual_reading_only"] == 14)
    results.append((ok35, f"{'PASS' if ok35 else 'FAIL'}  T35 dynamic audit flags AUD-01 & AUD-05 ({rep['flagged_ids']})"))

    # 36: Inflated K = 0.0350 fails on [7.01, 7.048] leaf (cannot overclaim!)
    def _t36():
        ns: dict = {}
        exec(src.replace("K = Q(302, 10000)", "K = Q(350, 10000)", 1), ns)
        k23_bad = Q(ns["ceil_root"](ns["K"] ** 2 * (ns["SCALE"] ** 3), 3), ns["SCALE"])
        top_cell = json.loads((ROOT / "data" / "leaf_tree.json").read_text(encoding="utf-8"))["cells"][-1]
        ns["verify_tree_node"](Q(top_cell["L"]), Q(top_cell["U"]), [ns["B_RAD"]] * 19, [Q(1)] * 19, top_cell["root"], k23_bad, [], True)
    results.append(_must_fail(_t36, "T36 overclaimed K=0.0350 rejected on [7.01, 7.048]"))

    # 37-40: Tampered leaf_tree.json rejections (gap, forged infeasible, truncated, invalid split)
    tree_path = ROOT / "data" / "leaf_tree.json"
    if tree_path.exists():
        base_tree = json.loads(tree_path.read_text(encoding="utf-8"))
        # T37: Non-contiguous cell gap
        t37_tree = copy.deepcopy(base_tree)
        t37_tree["cells"][1]["L"] = "401/100"
        results.append(_must_fail(lambda: cert.verify_from_tree(t37_tree, quiet=True), "T37 non-contiguous cell gap rejected"))
        # T38: Forged infeasible root node on [1, 4]
        t38_tree = copy.deepcopy(base_tree)
        t38_tree["cells"][0]["root"] = {"kind": "infeasible", "los": ["27/200"] * 19, "his": ["1"] * 19}
        results.append(_must_fail(lambda: cert.verify_from_tree(t38_tree, quiet=True), "T38 forged infeasible node rejected"))
        # T39: Truncated upper mass edge (< 7.048)
        t39_tree = copy.deepcopy(base_tree)
        t39_tree["cells"] = t39_tree["cells"][:-1]
        results.append(_must_fail(lambda: cert.verify_from_tree(t39_tree, quiet=True), "T39 truncated mass partition (< 7.048) rejected"))
        # T40: Bad split threshold outside box
        t40_tree = copy.deepcopy(base_tree)
        t40_tree["cells"][0]["root"] = {"kind": "split", "j": 0, "t": "2", "left": t38_tree["cells"][0]["root"], "right": t38_tree["cells"][0]["root"]}
        results.append(_must_fail(lambda: cert.verify_from_tree(t40_tree, quiet=True), "T40 out-of-box split threshold rejected"))
    else:
        for tid in ("T37", "T38", "T39", "T40"):
            results.append((False, f"FAIL  {tid} (data/leaf_tree.json missing)"))

    passed = sum(1 for ok, _ in results if ok)
    for _, msg in results:
        print(msg)
    print(f"TAMPER SUITE: {passed}/{len(results)} passed")
    return 0 if passed == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
