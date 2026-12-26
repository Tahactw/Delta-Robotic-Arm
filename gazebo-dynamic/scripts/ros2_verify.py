#!/usr/bin/env python3
"""Independent static ROS2-readiness verification for Delta-Robotic-Arm.

Text/file inspection only: no simulation, no Gazebo, no ROS2 runtime is
started. The checker verifies the evidence behind ROS2_VERIFY.md:

- the gz-transport topics the plugin subscribes to and main.py publishes;
- that hardware_interface.json documents exactly those command topics;
- the SDF system plugins present in the committed world;
- the absence (gap) of ROS2 package/launch/interface artifacts and of any
  rclpy/rclcpp usage, and that run.sh launches no ROS2 node.

Exit codes: 0 = evidence consistent with the report (gaps reported as WARN),
1 = evidence mismatch, 2 = required file missing/unreadable.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

EXPECTED_SUBSCRIBE = {"/delta/joint_cmd", "/delta/suction", "/delta/phase"}
EXPECTED_PUBLISH = EXPECTED_SUBSCRIBE | {"/model/conveyor/link/belt/track_cmd_vel"}
ROS2_ARTIFACT_NAMES = {"package.xml", "CMakeLists.txt"}
ROS2_ARTIFACT_SUFFIXES = {".msg", ".srv", ".action", ".launch.py", ".xacro"}
REQUIRED = [
    "gazebo-dynamic/plugin/DeltaControl.cc",
    "gazebo-dynamic/scripts/main.py",
    "gazebo-dynamic/hardware_interface.json",
    "gazebo-dynamic/run.sh",
    "gazebo-dynamic/worlds/pickplace.sdf",
]


def read(root: Path, rel: str) -> str:
    return (root / rel).read_text(encoding="utf-8", errors="replace")


def check(root: Path) -> tuple[list[str], list[str]]:
    """Return (errors, warnings). Warnings are documented ROS2 gaps."""
    errors: list[str] = []
    warnings: list[str] = []
    for rel in REQUIRED:
        if not (root / rel).is_file():
            errors.append(f"missing required file: {rel}")
    if errors:
        return errors, warnings

    plugin = read(root, REQUIRED[0])
    subscribed = set(re.findall(r'node_\.Subscribe\("([^"]+)"', plugin))
    if subscribed != EXPECTED_SUBSCRIBE:
        errors.append(f"plugin subscriptions {sorted(subscribed)} != {sorted(EXPECTED_SUBSCRIBE)}")

    main = read(root, REQUIRED[1])
    published = set(re.findall(r"node\.advertise\('([^']+)'", main))
    if published != EXPECTED_PUBLISH:
        errors.append(f"main.py publishes {sorted(published)} != {sorted(EXPECTED_PUBLISH)}")
    if "from gz.transport13 import Node" not in main:
        errors.append("main.py no longer uses gz.transport13 Node (transport changed?)")

    contract = json.loads(read(root, REQUIRED[2]))
    documented = {s["name"] for s in contract.get("signals", []) if s["name"].startswith("/")}
    if documented != EXPECTED_PUBLISH:
        errors.append(f"hardware_interface.json topics {sorted(documented)} != {sorted(EXPECTED_PUBLISH)}")

    sdf = read(root, REQUIRED[4])
    systems = sorted(set(re.findall(r'<plugin filename="(gz-sim-[^"]+)"', sdf)))
    if not systems:
        errors.append("no gz-sim system plugins found in committed world SDF")
    if "ros2" in sdf.lower() or "rcl" in sdf.lower():
        warnings.append("world SDF mentions ROS2/rcl: re-verify bridge plugins manually")

    run_sh = read(root, REQUIRED[3])
    if re.search(r"\bros2\s+(launch|run)\b", run_sh):
        warnings.append("run.sh launches ROS2: report launch section needs updating")

    artifacts: list[str] = []
    rcl_hits: list[str] = []
    for path in root.rglob("*"):
        if not path.is_file() or ".git" in path.parts or "results" in path.parts:
            continue
        rel = str(path.relative_to(root))
        if path.name in ROS2_ARTIFACT_NAMES or any(rel.endswith(s) for s in ROS2_ARTIFACT_SUFFIXES):
            artifacts.append(rel)
        if path.suffix in {".py", ".cc", ".cpp", ".hpp", ".h", ".md", ".json", ".sh"}:
            text = path.read_text(encoding="utf-8", errors="replace")
            if re.search(r"\b(rclpy|rclcpp)\b", text) and "ros2_verify" not in rel and "ROS2_VERIFY" not in rel:
                rcl_hits.append(rel)
    if artifacts:
        warnings.append(f"ROS2 artifacts now present (update report): {sorted(artifacts)}")
    else:
        warnings.append("GAP: no ROS2 package/launch/interface artifacts (package.xml, CMakeLists.txt, .msg/.srv/.action, .launch.py, .xacro)")
    if rcl_hits:
        warnings.append(f"rclpy/rclcpp usage now present (update report): {sorted(rcl_hits)}")
    else:
        warnings.append("GAP: no rclpy/rclcpp node code; control path is gz-transport only, no ros_gz_bridge config")
    warnings.append("GAP: no ROS2 services/actions; suction is a StringMsg cube name (sim addressing), phase is diagnostics only")
    warnings.append("GAP: no joint-state feedback topic published for ROS2 (JointPosition/Velocity stay inside the plugin)")
    return errors, warnings


def self_test(root: Path) -> int:
    """Mutation tests on a temp copy of the required files."""
    cases: list[tuple[str, str, str, bool]] = [
        # name, file to mutate, replacement, expect_error
        ("topic drift in plugin", REQUIRED[0], '"/delta/joint_cmd"', True),
        ("publish drift in main.py", REQUIRED[1], "'/delta/suction'", True),
    ]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "base"
        for rel in REQUIRED:
            dst = base / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / rel, dst)
        errors, _ = check(base)
        ok = not errors
        print(f"self-test clean copy: {'PASS' if ok else 'FAIL ' + str(errors)}")
        failures += 0 if ok else 1
        for name, rel, needle, expect_error in cases:
            work = Path(tmp) / name.replace(" ", "_")
            shutil.copytree(base, work)
            target = work / rel
            target.write_text(target.read_text().replace(needle, needle.replace("delta", "deltaX"), 1))
            errors, _ = check(work)
            ok = bool(errors) == expect_error
            print(f"self-test {name}: {'PASS' if ok else 'FAIL'} (errors={errors})")
            failures += 0 if ok else 1
        missing = Path(tmp) / "missing"
        shutil.copytree(base, missing)
        (missing / REQUIRED[2]).unlink()
        errors, _ = check(missing)
        ok = bool(errors)
        print(f"self-test missing contract: {'PASS' if ok else 'FAIL'}")
        failures += 0 if ok else 1
    return 1 if failures else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="repo root (default: two levels above this script)")
    parser.add_argument("--self-test", action="store_true", help="run mutation tests on a temp copy")
    args = parser.parse_args()
    if args.self_test:
        return self_test(args.root)
    try:
        errors, warnings = check(args.root)
    except (OSError, json.JSONDecodeError) as exc:
        print(f"ERROR: {exc}")
        return 2
    for warning in warnings:
        print(f"WARN: {warning}")
    if errors:
        for error in errors:
            print(f"FAIL: {error}")
        return 1
    print("PASS: gz-transport interface evidence consistent; ROS2 gaps listed as WARN above.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
