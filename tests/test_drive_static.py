"""AST/text contract for scripts/drive.py (#363). Never imported/run.

No simulation, hardware, or network: drive.py is read as text and parsed
with ast only. Covers entry points, defaults, and error/fallback paths.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "scripts" / "drive.py"

FUNCTIONS = {"_smoothstep", "target", "joint_commands"}
CLASSES = {"Publisher"}
METHODS = {"__init__", "publish"}
IMPORTS = {
    "delta_kinematics": {"inverse_kinematics", "EFF_HOME_Z"},
    "gz.transport13": {"Node"},
    "gz.msgs10.double_pb2": {"Double"},
}
PLAIN_IMPORTS = {"math", "os", "subprocess", "sys", "time"}
# Defaults / contract literals that must not drift silently.
LITERALS = [
    "DURATION = 12.0",
    "RATE = 30.0",
    "HOME = (0.0, 0.0, EFF_HOME_Z)",
    "THETA0 = inverse_kinematics(HOME)[0]",
    "if t < 1.0:",
    "if t < 9.0:",
    "amp * 0.040 * math.cos(ang)",
    "amp * 0.040 * math.sin(ang)",
    "amp * 0.015 * math.sin(2 * ang)",
    'f"/delta/motor_{i}/cmd_pos" for i in (1, 2, 3)',
    "except Exception as e:",
    "gz-transport bindings unavailable",
    "using gz topic CLI",
    '"gz", "topic", "-t", topic, "-m", "gz.msgs.Double"',
    'f"data: {c:.6f}"',
    "stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL",
    'if __name__ == "__main__":',
    "if t > DURATION:",
    "pub.publish(joint_commands(t))",
    '"drive done"',
]


def errors(text):
    errs = []
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        return [f"drive.py does not parse: {e}"]
    funcs, classes, methods = set(), set(), set()
    found, plain = {}, set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            funcs.add(node.name)
            methods.add(node.name)
        if isinstance(node, ast.ClassDef):
            classes.add(node.name)
        if isinstance(node, ast.ImportFrom) and node.module:
            found.setdefault(node.module, set()).update(a.name for a in node.names)
        if isinstance(node, ast.Import):
            plain.update(a.name for a in node.names)
        if isinstance(node, ast.Call):
            f = node.func
            if isinstance(f, ast.Name) and f.id in ("eval", "exec"):
                errs.append(f"{f.id} call present")
            if isinstance(f, ast.Attribute) and f.attr == "system" \
                    and isinstance(f.value, ast.Name) and f.value.id == "os":
                errs.append("os.system call present")
    for name in FUNCTIONS - funcs:
        errs.append(f"function missing: {name}")
    for name in CLASSES - classes:
        errs.append(f"class missing: {name}")
    for name in METHODS - methods:
        errs.append(f"method missing: {name}")
    for mod, names in IMPORTS.items():
        missing = names - found.get(mod, set())
        if missing:
            errs.append(f"imports from {mod} missing: {sorted(missing)}")
    for name in PLAIN_IMPORTS - plain:
        errs.append(f"plain import missing: {name}")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"literal missing: {lit}")
    # Fallback path must stay guarded: gz bindings import inside try/except.
    if "try:" not in text or text.index("try:") > text.index("gz.transport13"):
        errs.append("gz bindings import not guarded by try")
    return errs


class DriveStatic(unittest.TestCase):
    def setUp(self):
        self.text = TARGET.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        # Deliberate mutations of covered defaults/branches must fail.
        self.assertTrue(errors(self.text.replace("DURATION = 12.0", "DURATION = 5.0")))
        self.assertTrue(errors(self.text.replace("RATE = 30.0", "RATE = 10.0")))
        self.assertTrue(errors(self.text.replace("if t < 9.0:", "if t < 7.0:")))
        self.assertTrue(errors(self.text.replace(
            "/delta/motor_{i}/cmd_pos", "/delta/motor_{i}/cmd")))
        self.assertTrue(errors(self.text + "\nos.system('x')\n"))


if __name__ == "__main__":
    unittest.main()
