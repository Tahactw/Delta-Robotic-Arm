import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def annotations(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            args = list(node.args.posonlyargs) + list(node.args.args)
            if node.args.vararg: args.append(node.args.vararg)
            args += list(node.args.kwonlyargs)
            if node.args.kwarg: args.append(node.args.kwarg)
            out[node.name] = [(a.arg, ast.unparse(a.annotation) if a.annotation else None) for a in args]
    return out

def defaults(path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            args = list(node.args.posonlyargs) + list(node.args.args)
            vals = [None] * (len(args) - len(node.args.defaults)) + list(node.args.defaults)
            pairs = [(a.arg, ast.unparse(d) if d else None) for a, d in zip(args, vals)]
            pairs += [(a.arg, ast.unparse(d) if d else None) for a, d in zip(node.args.kwonlyargs, node.args.kw_defaults)]
            out[node.name] = pairs
    return out

class PidCompareParameterAnnotationParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src_path = ROOT / "scripts" / "pid_compare.py"
        cls.src = cls.src_path.read_text(encoding="utf-8")
        cls.doc = (ROOT / "PID.md").read_text(encoding="utf-8")
        cls.ann = annotations(cls.src_path)

    def test_exact_function_parameter_map_all_unannotated(self):
        self.assertEqual(self.ann, {
            "plant_coeffs": [("payload_kg", None)],
            "run_step": [("ki", None), ("payload_kg", None)],
            "parse_gazebo_log": [("path", None)],
            "main": [],
        })

    def test_annotation_name_set_is_empty(self):
        names = {ann for params in self.ann.values() for _, ann in params if ann}
        self.assertEqual(names, set())
        self.assertEqual(sum(len(p) for p in self.ann.values()), 4)

    def test_no_parameter_defaults(self):
        self.assertEqual(defaults(self.src_path), {
            "plant_coeffs": [("payload_kg", None)],
            "run_step": [("ki", None), ("payload_kg", None)],
            "parse_gazebo_log": [("path", None)],
            "main": [],
        })

    def test_doc_has_no_parameter_type_anchors(self):
        for token in ("annotation", "parameter", "float", "int", "str", "bool", "Path", "Sequence", "Optional", "payload_kg"):
            self.assertIsNone(re.search(rf"\b{token}\b", self.doc), token)
        self.assertNotIn("->", self.doc)

    def test_pid_value_anchors_and_layers_kept(self):
        for anchor in ("kp=8, kd=0.55, ki=1.2", "integral clamp ±0.03", "hard cap 1.40 N·m", "0.036 N·m", "PD seed 42 | interrupted by VM restart, not claimed", "deterministic step bench"):
            self.assertIn(anchor, self.doc)
        self.assertIn("KP, KD, KI_PID = 8.0, 0.55, 1.2", self.src)
        self.assertIn("INTEGRAL_CLAMP = 0.03", self.src)

if __name__ == "__main__":
    unittest.main()
