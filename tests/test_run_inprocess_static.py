"""AST/text contract for scripts/run_inprocess.py (#336). Never imported/run."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "scripts" / "run_inprocess.py"
IMPORTS = {
    "drive": {"Publisher", "joint_commands", "DURATION"},
    "gz.sim8": {"Server", "ServerConfig"},
    "gz.transport13": {"Node"},
    "gz.msgs10.image_pb2": {"Image"},
    "gz.msgs10.model_pb2": {"Model"},
    "gz.msgs10.clock_pb2": {"Clock"},
    "PIL": {"Image"},
}
LITERALS = [
    '"DELTA_FRAMES", "/tmp/delta_frames"',
    '"DELTA_WORLD"',
    '"worlds/delta_world.sdf"',
    '"DELTA_WAIT_SEC", "30"',
    '"GZ_SIM_RESOURCE_PATH"',
    '"SDF_PATH"',
    '"models"',
    '"/delta/camera"',
    '"/world/delta_world/model/DeltaFixed/joint_state"',
    '"/world/delta_world/clock"',
    'f"motor_{i}"',
    'frame_{frame_count[0]:05d}.png',
    '"sim_t,m1,m2,m3,v1,v2,v3\\n"',
]


def errors(text):
    errs = []
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        return [f"run_inprocess.py does not parse: {e}"]
    found = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            found.setdefault(node.module, set()).update(a.name for a in node.names)
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "subprocess":
                    errs.append("subprocess import present")
        if isinstance(node, ast.Call):
            f = node.func
            if isinstance(f, ast.Name) and f.id in ("eval", "exec"):
                errs.append(f"{f.id} call present")
            if isinstance(f, ast.Attribute) and f.attr == "system" \
                    and isinstance(f.value, ast.Name) and f.value.id == "os":
                errs.append("os.system call present")
    for mod, names in IMPORTS.items():
        missing = names - found.get(mod, set())
        if missing:
            errs.append(f"imports from {mod} missing: {sorted(missing)}")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"literal missing: {lit}")
    return errs


class RunInprocessStatic(unittest.TestCase):
    def setUp(self):
        self.text = TARGET.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace("/delta/camera", "/delta/cam2")))
        self.assertTrue(errors(self.text.replace(
            '"DELTA_WAIT_SEC", "30"', '"DELTA_WAIT_SEC", "5"')))
        self.assertTrue(errors(self.text + "\nos.system('x')\n"))


if __name__ == "__main__":
    unittest.main()
