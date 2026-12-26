#!/usr/bin/env python3
"""Forearm axial-rotation (spin) audit for the Delta Gazebo model.

Question (Issue #71): is each forearm rod's rotation about its own long
axis constrained, sound, or defective -- and can it explain cubes
sliding laterally?

What this tool proves from the model itself, without running a sim:

* Topology: every ``rod<i>_<j>`` link, its elbow joint type, and whether
  any axis/limit/damping/friction is declared on that joint. A ball
  joint constrains the joint point (3 translational DOF) and leaves all
  3 rotational DOF free; with no damping/friction declared there is no
  dissipative torque either.
* Platform end: there is no SDF joint at the platform end. The plugin
  enforces loop closure as a point spring-damper wrench
  (``F = k*err + c*derr``) applied at the rod end, with rod torque
  ``(rodEnd - com) x F``. ``rodEnd - com`` is parallel to the rod axis,
  so that torque is always perpendicular to the axis: the closure
  spring can never exert a torque about the rod's own long axis. The
  same holds for the elbow constraint force (applied at the rod origin,
  offset from the COM along the axis) and gravity (acts at the COM).
  Conclusion (pre-fix, #71 audit): axial spin was an unconstrained,
  undamped DOF in that model -- exactly as in a real ball-and-socket delta forearm, where it
  is harmless because the rod is axisymmetric and the rod *pair*
  constrains the platform. It cannot push the platform or a held cube
  sideways; lateral cube motion must come from elsewhere (suction
  spring compliance, belt friction, drop dynamics).
* Inertia alignment: the rod inertia tensor's principal axes are the
  link-frame axes. If the inertial pose rotation does not align the
  small principal moment with the rod axis, the effective axial inertia
  ``u^T I u`` is much larger than intended and spin couples into
  transverse motion. This tool measures that ratio per rod.
* Seed evidence: closure/pick/saturation from the existing seed 7/42
  result files, showing the platform-level behaviour is sound while
  spin is free. Rod angular velocity was not logged then, so spin
  rate could not be measured from those logs -- stated, not guessed.
  Post-#88 the tool detects damping/logging dynamically
  (verdict_text); see FOREARM_SPIN_AUDIT.md.

Exit codes: 0 = audit ran and model matches the audited topology
(free-but-harmless spin, findings reported); 1 = topology differs from
expectation (missing rod/joint, unexpected joint type, declared
damping -- re-audit needed); 2 = usage/data error.

Examples:
    python3 gazebo-dynamic/scripts/forearm_spin_audit.py
    python3 gazebo-dynamic/scripts/forearm_spin_audit.py --json
    python3 gazebo-dynamic/scripts/forearm_spin_audit.py --self-test
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence

EXPECTED_RODS = [f"rod{i}_{j}" for i in range(3) for j in range(2)]
TORQUE_CAP = 1.40


class DataError(Exception):
    pass


@dataclass
class RodAudit:
    name: str
    elbow_joint: str = ""
    elbow_joint_type: str = ""
    joint_damping: Optional[float] = None
    joint_friction: Optional[float] = None
    rod_length_m: float = 0.0
    axis: list[float] = field(default_factory=list)
    inertia_diag: list[float] = field(default_factory=list)
    effective_axial_inertia: float = 0.0
    min_principal_inertia: float = 0.0
    axial_inertia_ratio: float = 0.0
    inertial_pose_rpy: list[float] = field(default_factory=list)
    findings: list[str] = field(default_factory=list)


@dataclass
class SeedEvidence:
    seed: int
    verified: int
    cubes: int
    closure_mean_mm: float
    closure_max_mm: float
    saturation_pct: float


def _floats(text: Optional[str], count: int, what: str) -> list[float]:
    if text is None:
        raise DataError(f"missing {what}")
    parts = text.split()
    if len(parts) < count:
        raise DataError(f"{what}: expected {count} numbers, got {text!r}")
    try:
        values = [float(p) for p in parts[:count]]
    except ValueError as exc:
        raise DataError(f"{what}: non-numeric {text!r}") from exc
    if not all(math.isfinite(v) for v in values):
        raise DataError(f"{what}: non-finite {text!r}")
    return values


def audit_world(sdf_path: Path) -> tuple[list[RodAudit], list[str]]:
    """Audit rod topology/inertia in an SDF world. Returns (rods, problems)."""
    if not sdf_path.is_file():
        raise DataError(f"SDF not found: {sdf_path}")
    try:
        root = ET.parse(sdf_path).getroot()
    except (OSError, ET.ParseError) as exc:
        raise DataError(f"{sdf_path}: unreadable XML ({exc})") from exc
    model = None
    for candidate in root.iter("model"):
        if candidate.get("name") == "delta_robot":
            model = candidate
            break
    if model is None:
        raise DataError(f"{sdf_path}: no model named delta_robot")
    links = {link.get("name"): link for link in model.findall("link")}
    joints_by_child: dict[str, ET.Element] = {}
    for joint in model.findall("joint"):
        child = joint.findtext("child")
        if child:
            joints_by_child.setdefault(child.strip(), joint)

    problems: list[str] = []
    rods: list[RodAudit] = []
    for name in EXPECTED_RODS:
        link = links.get(name)
        if link is None:
            problems.append(f"missing rod link {name}")
            continue
        rod = RodAudit(name=name)
        ipose = _floats(link.findtext("inertial/pose"), 6, f"{name} inertial pose")
        rod.inertial_pose_rpy = ipose[3:6]
        # COM sits at the rod midpoint in this model, so the rod vector
        # (elbow origin -> platform end) is twice the inertial offset.
        d = [2.0 * v for v in ipose[:3]]
        length = math.sqrt(sum(v * v for v in d))
        if length <= 0:
            raise DataError(f"{name}: zero-length rod vector from inertial pose")
        rod.rod_length_m = length
        rod.axis = [v / length for v in d]
        inertia = link.find("inertial/inertia")
        if inertia is None:
            raise DataError(f"{name}: missing inertial/inertia")
        rod.inertia_diag = [
            _floats(inertia.findtext(tag), 1, f"{name} inertia {tag}")[0]
            for tag in ("ixx", "iyy", "izz")
        ]
        # Inertia principal axes are the inertial-pose frame axes, not
        # the link axes: I_link = R diag R^T with R from inertial rpy
        # (SDF rpy = Rz(yaw) Ry(pitch) Rx(roll)), so u^T I u uses the
        # axis expressed in the inertial frame, R^T u. Identity rpy
        # (pre-#82 model) reduces to the link-axis formula.
        roll, pitch, yaw = rod.inertial_pose_rpy
        cr, sr = math.cos(roll), math.sin(roll)
        cp, sp = math.cos(pitch), math.sin(pitch)
        cy, sy = math.cos(yaw), math.sin(yaw)
        R = [
            [cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
            [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
            [-sp, cp * sr, cp * cr],
        ]
        u_inertial = [sum(R[k][i] * rod.axis[k] for k in range(3))
                      for i in range(3)]
        rod.effective_axial_inertia = sum(
            u_inertial[k] ** 2 * rod.inertia_diag[k] for k in range(3)
        )
        rod.min_principal_inertia = min(rod.inertia_diag)
        if rod.min_principal_inertia > 0:
            rod.axial_inertia_ratio = (
                rod.effective_axial_inertia / rod.min_principal_inertia
            )
        joint = joints_by_child.get(name)
        if joint is None:
            problems.append(f"{name}: no elbow joint found")
        else:
            rod.elbow_joint = joint.get("name", "")
            rod.elbow_joint_type = joint.get("type", "")
            damping = joint.findtext("axis/dynamics/damping")
            friction = joint.findtext("axis/dynamics/friction")
            rod.joint_damping = float(damping) if damping is not None else None
            rod.joint_friction = float(friction) if friction is not None else None
            if rod.elbow_joint_type != "ball":
                problems.append(
                    f"{name}: elbow joint type {rod.elbow_joint_type!r}, expected 'ball'"
                )
            if rod.joint_damping or rod.joint_friction:
                problems.append(
                    f"{name}: joint damping/friction declared "
                    f"({rod.joint_damping}/{rod.joint_friction}); spin is damped, re-audit"
                )
        if rod.axial_inertia_ratio > 2.0:
            rod.findings.append(
                f"inertia principal axes not rod-aligned: effective axial inertia "
                f"{rod.effective_axial_inertia:.3e} is {rod.axial_inertia_ratio:.1f}x "
                f"the smallest principal moment {rod.min_principal_inertia:.3e}"
            )
        rods.append(rod)
    # Platform end: no SDF joint should reference a rod as parent either.
    for joint in model.findall("joint"):
        parent = (joint.findtext("parent") or "").strip()
        if parent in EXPECTED_RODS:
            problems.append(
                f"unexpected SDF joint {joint.get('name')} with rod parent {parent}; "
                "platform closure is plugin-enforced in the audited model"
            )
    return rods, problems


def audit_plugin(plugin_path: Optional[Path]) -> list[str]:
    """Check the closure-wrench structure in the plugin source, if given."""
    if plugin_path is None:
        return ["plugin source not checked (not provided/found)"]
    if not plugin_path.is_file():
        raise DataError(f"plugin source not found: {plugin_path}")
    text = plugin_path.read_text(encoding="utf-8", errors="replace")
    notes: list[str] = []
    if "Cross(F)" in text:
        notes.append(
            "closure rod torque is (rodEnd - com) x F: perpendicular to the rod "
            "axis by construction, so zero axial torque from loop closure"
        )
    else:
        notes.append("WARNING: closure torque cross-product not found; re-audit plugin")
    for token, label in (("5000.0*err", "closure stiffness 5000 N/m"),
                         ("4.0*(vAtt - vRod)", "closure damping 4 N*s/m")):
        notes.append(f"{label}: {'present' if token in text else 'NOT FOUND (changed?)'}")
    if "-1e-5 * spin * axis" in text or "-socketC_ * spin * axis" in text:
        notes.append(
            "axial socket-friction damping present: -socket_c*(w.u)*u per rod "
            "(#82 fix), transverse dynamics untouched"
        )
    else:
        notes.append("no axial spin damping term found: spin undamped")
    if "spin0" in text and "spin5" in text:
        notes.append("rod axial spin logged: spin0..spin5 columns present (#82 fix)")
    elif "AngularVelocity" in text or "angular" in text.lower():
        notes.append("plugin references angular velocity (check rod spin logging)")
    else:
        notes.append("rod angular velocity is not logged: spin rate unmeasurable from logs")
    return notes


def verdict_text(rods: list[RodAudit], plugin_notes: list[str]) -> str:
    notes = " ".join(plugin_notes)
    aligned = bool(rods) and all(r.axial_inertia_ratio < 1.1 for r in rods)
    damped = "axial socket-friction damping present" in notes
    logged = "spin0..spin5 columns present" in notes
    if aligned and damped and logged:
        return (
            "axial spin fix applied (#82): inertia axes rod-aligned "
            "(I_eff = min principal), axial socket damping present, "
            "spin0..spin5 logged; physical measurement pending "
            "(Dash seed 7/42 gate)"
        )
    gaps = []
    if not damped:
        gaps.append("no socket friction/damping")
    if not aligned:
        gaps.append("inertia axes not rod-aligned")
    if not logged:
        gaps.append("spin rate not logged")
    return (
        "axial spin is unconstrained and undamped (ball joint + "
        "point-spring closure exert no axial torque), as in a real "
        "ball-and-socket delta forearm; the rod pair constrains the "
        "platform, so spin alone cannot slide cubes laterally. "
        f"Fidelity gaps: {', '.join(gaps)}."
    )


def seed_evidence(results_dir: Path, seeds: Sequence[int] = (7, 42)) -> list[SeedEvidence]:
    evidence: list[SeedEvidence] = []
    for seed in seeds:
        result_path = results_dir / f"run_result_seed{seed}.json"
        log_path = results_dir / f"control_log_seed{seed}.csv"
        if not result_path.is_file() or not log_path.is_file():
            raise DataError(f"missing seed {seed} result/log in {results_dir}")
        result = json.loads(result_path.read_text(encoding="utf-8"))
        closure: list[float] = []
        saturated = 0
        rows = 0
        with log_path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                rows += 1
                closure.append(float(row["closure_mm"]))
                if any(abs(float(row[f"tau{j}"])) >= TORQUE_CAP * (1 - 1e-9)
                       for j in range(3)):
                    saturated += 1
        if rows == 0:
            raise DataError(f"{log_path}: no rows")
        evidence.append(SeedEvidence(
            seed=seed,
            verified=int(result["verified"]),
            cubes=int(result["cubes"]),
            closure_mean_mm=sum(closure) / rows,
            closure_max_mm=max(closure),
            saturation_pct=100.0 * saturated / rows,
        ))
    return evidence


def render_text(rods: list[RodAudit], problems: list[str],
                plugin_notes: list[str], seeds: list[SeedEvidence]) -> str:
    lines = ["Forearm axial-rotation audit (Issue #71)"]
    for rod in rods:
        lines.append(
            f"{rod.name}: elbow {rod.elbow_joint} type={rod.elbow_joint_type} "
            f"damping={rod.joint_damping} friction={rod.joint_friction} "
            f"L={rod.rod_length_m:.4f} m axis={[round(a, 4) for a in rod.axis]} "
            f"I={[f'{v:.1e}' for v in rod.inertia_diag]} "
            f"axial I_eff={rod.effective_axial_inertia:.3e} "
            f"({rod.axial_inertia_ratio:.1f}x min principal)"
        )
        for finding in rod.findings:
            lines.append(f"  finding: {finding}")
    lines.append("Plugin closure:")
    lines.extend(f"  {note}" for note in plugin_notes)
    lines.append("Seed evidence (existing logs, no rerun):")
    for s in seeds:
        lines.append(
            f"  seed {s.seed}: verified {s.verified}/{s.cubes}, "
            f"closure mean {s.closure_mean_mm:.4f} mm max {s.closure_max_mm:.3f} mm, "
            f"saturation {s.saturation_pct:.3f}%"
        )
    if problems:
        lines.append("Topology problems (re-audit needed):")
        lines.extend(f"  {p}" for p in problems)
    lines.append(f"Verdict: {verdict_text(rods, plugin_notes)}")
    return "\n".join(lines)


def _synthetic_sdf(joint_type: str = "ball", damping: Optional[float] = None,
                   rods: int = 6) -> str:
    links, joints = [], []
    for idx in range(rods):
        i, j = divmod(idx, 2)
        name = f"rod{i}_{j}"
        links.append(
            f'<link name="{name}"><pose>0 0 0 0 0 0</pose><inertial>'
            f'<pose>0 -0.084925 -0.133058 0 0 0</pose><mass>0.019</mass>'
            f'<inertia><ixx>0.00016</ixx><iyy>0.00016</iyy><izz>1e-06</izz>'
            f'</inertia></inertial></link>'
        )
        dyn = (f'<axis><dynamics><damping>{damping}</damping></dynamics></axis>'
               if damping is not None else "")
        joints.append(
            f'<joint name="ball_e{i}_{j}" type="{joint_type}">'
            f'<parent>upper{i}</parent><child>{name}</child>{dyn}</joint>'
        )
    return ('<?xml version="1.0"?><sdf version="1.9"><world name="w">'
            '<model name="delta_robot">' + "".join(links + joints) +
            '</model></world></sdf>')


def run_self_test() -> int:
    failures: list[str] = []

    def check(name: str, condition: bool) -> None:
        print(f"{'ok' if condition else 'FAIL'}: {name}")
        if not condition:
            failures.append(name)

    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        good = directory / "good.sdf"
        good.write_text(_synthetic_sdf(), encoding="utf-8")
        rods, problems = audit_world(good)
        check("synthetic 6 rods audited", len(rods) == 6 and not problems)
        check("rod length from inertial offset",
              all(abs(r.rod_length_m - 0.3157) < 1e-3 for r in rods))
        check("axial inertia ratio flagged >2x",
              all(r.axial_inertia_ratio > 2 for r in rods))
        damped = directory / "damped.sdf"
        damped.write_text(_synthetic_sdf(damping=0.01), encoding="utf-8")
        _, problems = audit_world(damped)
        check("declared damping flagged for re-audit", len(problems) == 6)
        fixed = directory / "fixed.sdf"
        fixed.write_text(_synthetic_sdf(joint_type="fixed"), encoding="utf-8")
        _, problems = audit_world(fixed)
        check("non-ball joint flagged", len(problems) == 6)
        short = directory / "short.sdf"
        short.write_text(_synthetic_sdf(rods=5), encoding="utf-8")
        rods, problems = audit_world(short)
        check("missing rod flagged", len(rods) == 5 and len(problems) == 1)
        check("CLI missing SDF exit 2",
              main([str(directory / "nope.sdf")]) == 2)
    print(f"self-test: {'FAILED ' + ', '.join(failures) if failures else 'all checks passed'}")
    return 1 if failures else 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("sdf", nargs="?",
                        help="world SDF (default: ../worlds/pickplace.sdf)")
    parser.add_argument("--plugin", help="DeltaControl.cc path "
                        "(default: ../plugin/DeltaControl.cc if present)")
    parser.add_argument("--results", help="results dir with seed logs "
                        "(default: ../results)")
    parser.add_argument("--json", action="store_true", help="Emit JSON.")
    parser.add_argument("--self-test", action="store_true",
                        help="Run synthetic self-tests and exit.")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    if args.self_test:
        return run_self_test()
    here = Path(__file__).resolve().parent
    sdf_path = Path(args.sdf) if args.sdf else here.parent / "worlds" / "pickplace.sdf"
    plugin_path = (Path(args.plugin) if args.plugin
                   else here.parent / "plugin" / "DeltaControl.cc")
    results_dir = Path(args.results) if args.results else here.parent / "results"
    try:
        rods, problems = audit_world(sdf_path)
        plugin_notes = audit_plugin(plugin_path if plugin_path.is_file() else None)
        seeds = seed_evidence(results_dir)
    except (DataError, OSError, ValueError, KeyError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps({
            "rods": [asdict(r) for r in rods],
            "problems": problems,
            "plugin_notes": plugin_notes,
            "seed_evidence": [asdict(s) for s in seeds],
            "verdict": verdict_text(rods, plugin_notes),
        }, indent=2))
    else:
        print(render_text(rods, problems, plugin_notes, seeds))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
