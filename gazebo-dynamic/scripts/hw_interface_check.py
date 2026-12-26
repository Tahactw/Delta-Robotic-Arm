#!/usr/bin/env python3
"""Validate the Delta hardware-interface contract (Issue #77).

Checks hardware_interface.json next to gazebo-dynamic/: required signals
present, numeric limits finite and matching the validated plugin values
(torque cap 1.40, Kp/Kd/Ki 8/0.55/1.2, integral clamp 0.03, suction 8 N /
28 mm), and every undocumented-hardware item kept as an explicit
placeholder instead of an invented value. Exit 0 pass / 1 fail / 2 no data.
Stdlib only. Agent 16.
"""
import json, math, sys
from pathlib import Path

EXPECTED = {"torque_cap_nm": 1.40}
PID = {"kp": 8.0, "kd": 0.55, "ki": 1.2, "integral_clamp": 0.03}
REQUIRED_SIGNALS = {"/delta/joint_cmd", "/delta/suction", "/delta/phase",
                    "joint_position_feedback", "joint_torque_cmd",
                    "suction_enable", "suction_holding"}  # typed interface #155

def check(contract):
    errors = []
    names = {s.get("name") for s in contract.get("signals", [])}
    missing = REQUIRED_SIGNALS - names
    if missing:
        errors.append(f"missing signals: {sorted(missing)}")
    limits = contract.get("limits", {})
    for key, want in EXPECTED.items():
        if limits.get(key) != want:
            errors.append(f"{key}={limits.get(key)} != validated {want}")
    for key, want in PID.items():
        if limits.get("pid", {}).get(key) != want:
            errors.append(f"pid.{key}={limits.get('pid', {}).get(key)} != validated {want}")
    freeze = limits.get("pid", {}).get("integral_freeze_condition", "")
    if "tau != u" not in freeze or "err*u > 0" not in freeze:
        errors.append("pid.integral_freeze_condition missing exact freeze condition")
    suction = limits.get("suction", {})
    if suction.get("force_cap_n") != 8.0 or suction.get("engage_serr_m") != 0.028:
        errors.append("suction cap/engage mismatch vs plugin")
    if "DEFECT" not in suction.get("law_status", ""):
        errors.append("suction.law_status defect flag missing (#120/#124)")
    cols = contract.get("log_columns", [])
    if len(cols) != 32 or cols[-10:] != ["rod_twist_max_deg", "cube_lat_mm",
            "engaged", "suction_force_n"] + [f"spin{i}" for i in range(6)]:
        errors.append("log_columns must be 32 ending engaged,suction_force_n,spin0..spin5")
    def walk(v, path=""):
        if isinstance(v, float) and not math.isfinite(v):
            errors.append(f"non-finite at {path}")
        elif isinstance(v, dict):
            for k, x in v.items(): walk(x, f"{path}.{k}")
        elif isinstance(v, list):
            for i, x in enumerate(v): walk(x, f"{path}[{i}]")
    walk(contract)
    text = json.dumps(contract, ensure_ascii=False)
    if text.count("[يُستكمل") < 5:
        errors.append("undocumented-hardware placeholders missing (<5)")
    return errors

def self_test():
    good = json.loads((Path(__file__).resolve().parent.parent / "hardware_interface.json").read_text()) \
        if (Path(__file__).resolve().parent.parent / "hardware_interface.json").exists() else None
    bad = {"signals": [], "limits": {}}
    assert check(bad), "empty contract must fail"
    if good is not None:
        assert not check(good), check(good)
    print("self-test PASS")
    return 0

def main(argv=None):
    args = argv if argv is not None else sys.argv[1:]
    if "--self-test" in args:
        return self_test()
    path = Path(args[0]) if args else Path(__file__).resolve().parent.parent / "hardware_interface.json"
    if not path.exists():
        print(f"missing {path}", file=sys.stderr); return 2
    errors = check(json.loads(path.read_text()))
    for e in errors:
        print("FAIL:", e)
    print("RESULT:", "PASS interface contract matches validated code values, placeholders explicit"
          if not errors else "FAIL")
    return 0 if not errors else 1

if __name__ == "__main__":
    sys.exit(main())
