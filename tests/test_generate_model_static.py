"""AST-only contract for scripts/generate_model.py (#306). Never imported/run."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN = ROOT / "scripts" / "generate_model.py"
KIN = ROOT / "scripts" / "delta_kinematics.py"
OUTPUTS = ["models/DeltaFixed/model.sdf", "worlds/delta_world.sdf"]
FORBIDDEN = {"urllib", "requests", "subprocess"}


def top_level_names(tree):
    names = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names.add(node.name)
        elif isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name):
                    names.add(t.id)
                elif isinstance(t, ast.Tuple):
                    names.update(e.id for e in t.elts if isinstance(e, ast.Name))
    return names


def errors(gen_text, kin_text):
    errs = []
    try:
        gen = ast.parse(gen_text)
    except SyntaxError as e:
        return [f"generate_model.py does not parse: {e}"]
    kin_names = top_level_names(ast.parse(kin_text))
    for node in ast.walk(gen):
        if isinstance(node, ast.ImportFrom) and node.module == "delta_kinematics":
            for a in node.names:
                if a.name not in kin_names:
                    errs.append(f"imported name not defined in delta_kinematics: {a.name}")
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in FORBIDDEN:
                    errs.append(f"forbidden import: {a.name}")
        if isinstance(node, ast.ImportFrom) and node.module \
                and node.module.split(".")[0] in FORBIDDEN:
            errs.append(f"forbidden import: {node.module}")
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) \
                and node.func.attr == "system" \
                and isinstance(node.func.value, ast.Name) and node.func.value.id == "os":
            errs.append("os.system call present")
    for out in OUTPUTS:
        if out not in gen_text:
            errs.append(f"documented output literal missing: {out}")
    return errs


class GenerateModelStatic(unittest.TestCase):
    def setUp(self):
        self.gen = GEN.read_text()
        self.kin = KIN.read_text()

    def test_generate_model_contract(self):
        self.assertEqual(errors(self.gen, self.kin), [])
        for out in OUTPUTS:
            self.assertTrue((ROOT / out).exists(), out)

    def test_mutations_fail(self):
        self.assertTrue(errors(self.gen.replace("R_BASE", "R_BASE_RENAMED", 1), self.kin))
        self.assertTrue(errors(self.gen + "\nimport subprocess\n", self.kin))


if __name__ == "__main__":
    unittest.main()
