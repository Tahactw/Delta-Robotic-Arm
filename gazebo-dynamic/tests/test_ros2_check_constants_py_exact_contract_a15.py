"""Static exact-pin contract ros2/check_constants.py (#1736)."""
import hashlib, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "ros2" / "check_constants.py"
EXPECTED_SIZE = 4499
EXPECTED_SHA256 = "aa899aaf219e094ead532f2fc0ec8e215aab002a698cd434f429c89e4b0e8c57"
HEADINGS = ['#!/usr/bin/env python3', '"""Delta constants consistency checker (Issue #160, Agent 4).', '', 'Compares geometry Rb/Rp/L1/L2 and the 1.40 N*m torque cap across:', '  SPEC.md (mm), gazebo-dynamic/scripts/kinematics.py (m, AST-parsed,', '  never imported -- no numpy needed), ros2 URDF xacro properties +', '  effort limit, and controllers.yaml joint list (cap is not stated', '  there; absence is reported, a conflicting value would fail).', '', 'Usage: python3 ros2/check_constants.py [repo_root]  (exit 1 on drift)', 'Stdlib only.', '"""', 'import ast', 'import re', 'import sys', 'import xml.etree.ElementTree as ET', 'from pathlib import Path', '', 'EXPECTED_MM = {"Rb": 74.65, "Rp": 34.7, "L1": 129.9, "L2": 315.7}', 'EXPECTED_CAP = 1.40', 'JOINTS = ["motor0", "motor1", "motor2"]', 'TOL = 1e-9', '', '', 'def from_spec(root):', '    text = (root / "SPEC.md").read_text()', '    out = {}', '    for name in EXPECTED_MM:', '        m = re.search(rf"{name}\\s+([\\d.]+)\\s*mm", text)', '        if not m:', '            raise ValueError(f"SPEC.md: {name} geometry not found")', '        out[name] = float(m.group(1))', '    m = re.search(r"torque cap:\\s*\\*\\*([\\d.]+)\\s*N", text)', '    if not m:', '        raise ValueError("SPEC.md: torque cap not found")', '    out["cap"] = float(m.group(1))', '    return out', '', '', 'def from_kinematics(root):', '    path = root / "gazebo-dynamic/scripts/kinematics.py"', '    tree = ast.parse(path.read_text())', '    out = {}', '    for node in tree.body:', '        if isinstance(node, ast.Assign) and len(node.targets) == 1:', '            names = node.targets[0]', '            if isinstance(names, ast.Tuple) and isinstance(node.value, ast.Tuple):', '                for name_node, val_node in zip(names.elts, node.value.elts):', '                    if isinstance(name_node, ast.Name) and \\', '                            isinstance(val_node, ast.Constant):', '                        out[name_node.id] = float(val_node.value) * 1000.0', '    missing = [n for n in EXPECTED_MM if n not in out]', '    if missing:', '        raise ValueError(f"kinematics.py: missing {missing}")', '    return {n: out[n] for n in EXPECTED_MM}', '', '', 'def from_urdf(root):', '    path = root / "ros2/delta_description/urdf/delta.urdf.xacro"', '    tree = ET.fromstring(path.read_text())', '    props = {e.get("name"): float(e.get("value")) * 1000.0', '             for e in tree.iter() if e.tag.endswith("}property")}', '    out = {n: props[n] for n in EXPECTED_MM}', '    limits = [e for e in tree.iter("limit")]', '    if not limits:', '        raise ValueError("URDF: no joint limit/effort found")', '    out["cap"] = float(limits[0].get("effort"))', '    return out', '', '', 'def from_controllers(root):', '    path = root / "ros2/delta_description/config/controllers.yaml"', '    text = path.read_text()', '    m = re.search(r"joints:\\s*\\[([^\\]]+)\\]", text)', '    if not m:', '        raise ValueError("controllers.yaml: joints list not found")', '    joints = [j.strip() for j in m.group(1).split(",")]', '    cap = re.search(r"(?:effort|torque)[^\\d]*([\\d.]+)", text)', '    return {"joints": joints,', '            "cap": float(cap.group(1)) if cap else None}', '', '', 'def check(root):', '    root = Path(root)', '    problems = []', '    sources = {"SPEC.md": from_spec(root),', '               "kinematics.py": from_kinematics(root),', '               "delta.urdf.xacro": from_urdf(root)}', '    for src, vals in sources.items():', '        for name, expected in EXPECTED_MM.items():', '            if abs(vals[name] - expected) > 1e-6:', '                problems.append(', '                    f"{src}: {name}={vals[name]} mm != SPEC {expected} mm")', '        if "cap" in vals and abs(vals["cap"] - EXPECTED_CAP) > TOL:', '            problems.append(', '                f"{src}: torque cap {vals[\'cap\']} != {EXPECTED_CAP} N*m")', '    ctrl = from_controllers(root)', '    if ctrl["joints"] != JOINTS:', '        problems.append(', '            f"controllers.yaml: joints {ctrl[\'joints\']} != {JOINTS}")', '    if ctrl["cap"] is not None and abs(ctrl["cap"] - EXPECTED_CAP) > TOL:', '        problems.append(', '            f"controllers.yaml: torque cap {ctrl[\'cap\']} != {EXPECTED_CAP}")', '    return problems', '', '', 'if __name__ == "__main__":', '    root = Path(sys.argv[1]) if len(sys.argv) > 1 else \\', '        Path(__file__).resolve().parent.parent', '    try:', '        problems = check(root)', '    except (OSError, ValueError, KeyError) as e:', '        print(f"FAIL: {e}")', '        sys.exit(1)', '    if problems:', '        print("FAIL constants drift:")', '        for p in problems:', '            print(f"  {p}")', '        sys.exit(1)', '    print("PASS constants consistent: Rb74.65 Rp34.7 L1 129.9 L2 315.7 mm, "', '          "cap 1.40 N*m (SPEC/kinematics/URDF; controllers joints ok)")']
def errors(text):
    errs=[]
    raw=text.encode()
    if len(raw)!=EXPECTED_SIZE: errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest()!=EXPECTED_SHA256: errs.append("exact whole-source pin differs")
    if HEADINGS:
        heads=text.splitlines()
        if heads!=HEADINGS: errs.append(f"headings: {heads}")
    return errs
class Exact(unittest.TestCase):
    def setUp(self): self.text=SRC.read_text()
    def test_contract(self): self.assertEqual(errors(self.text),[])
    def test_mutations_fail(self):
        for app in ["Verified canonical.\n","تم التحقق.\n","extra line\n"]:
            self.assertTrue(errors(self.text+app),app)
        lines=self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:])))
        self.assertTrue(errors("".join(lines[1:]+lines[:1])))
        self.assertTrue(errors(self.text+lines[0]))
        # same-length rewording of first alphabetic char
        t=list(self.text)
        for i,c in enumerate(t):
            if c.isalpha(): t[i]="X" if c!="X" else "Y"; break
        self.assertTrue(errors("".join(t)))
if __name__=="__main__": unittest.main()
