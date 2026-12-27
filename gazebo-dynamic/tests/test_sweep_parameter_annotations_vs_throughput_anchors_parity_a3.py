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

class SweepParameterAnnotationParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src_path = ROOT / "scripts" / "sweep.py"
        cls.src = cls.src_path.read_text(encoding="utf-8")
        cls.doc = (ROOT / "THROUGHPUT.md").read_text(encoding="utf-8")
        cls.ann = annotations(cls.src_path)

    def test_exact_function_parameter_map_all_unannotated(self):
        self.assertEqual(self.ann, {
            "write_csv": [("path", None), ("rows", None)],
            "analytic": [("out", None)],
            "preflight_point": [("belt", None), ("mass_g", None), ("gap", None), ("cubes", None), ("n_colors", None)],
            "run_point": [("belt", None), ("mass_g", None), ("gap", None), ("seed", None), ("cubes", None), ("timeout_s", None), ("n_colors", None), ("force", None)],
            "gazebo": [("args", None)],
            "main": [("argv", None)],
        })

    def test_annotation_name_set_is_empty(self):
        names = {ann for params in self.ann.values() for _, ann in params if ann}
        self.assertEqual(names, set())
        self.assertEqual(sum(len(p) for p in self.ann.values()), 18)

    def test_defaults_do_not_supply_annotations(self):
        d = defaults(self.src_path)
        self.assertEqual(d["run_point"][-2:], [("n_colors", "4"), ("force", "False")])
        self.assertEqual(d["main"], [("argv", "None")])

    def test_doc_has_no_parameter_type_anchors(self):
        for token in ("annotation", "float", "int", "str", "bool", "Path", "Sequence", "Optional"):
            self.assertIsNone(re.search(rf"\b{token}\b", self.doc), token)
        self.assertNotIn("->", self.doc)
        # Incidental prose words are not type anchors.
        self.assertIn("already parameterised", self.doc)
        self.assertIn("`scenario.ik_angles` is None", self.doc)
        self.assertIn("belt/mass/colour set", self.doc)

    def test_measured_anchors_kept_separate_from_annotation_divergence(self):
        for anchor in ("MEASURED-VERIFIED 12/12", "cycle 10.36 s/cube", "saturation 0.79%", "13.0 cubes/min claim are withdrawn"):
            self.assertIn(anchor, self.doc)

if __name__ == "__main__":
    unittest.main()
