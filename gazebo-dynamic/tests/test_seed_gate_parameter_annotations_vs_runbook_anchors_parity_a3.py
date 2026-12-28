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

class SeedGateParameterAnnotationParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.src_path = ROOT / "scripts" / "seed_gate.py"
        cls.src = cls.src_path.read_text(encoding="utf-8")
        cls.doc = (ROOT / "RUNBOOK.md").read_text(encoding="utf-8")
        cls.ann = annotations(cls.src_path)

    def test_exact_function_parameter_annotation_map(self):
        self.assertEqual(self.ann, {
            "_require_int": [("data", "dict"), ("key", "str"), ("path", "Path")],
            "load_run_result": [("results_dir", "Path"), ("seed", "int")],
            "_parse_finite": [("raw", "object"), ("path", "Path"), ("column", "str"), ("row_number", "int")],
            "load_control_log": [("results_dir", "Path"), ("seed", "int"), ("cap", "float")],
            "evaluate_seed": [("results_dir", "Path"), ("seed", "int"), ("thresholds", "Thresholds")],
            "evaluate": [("results_dir", "Path"), ("seeds", "Sequence[int]"), ("thresholds", "Thresholds")],
            "render_text": [("results", "list[SeedResult]"), ("thresholds", "Thresholds")],
            "_write_fixture": [("directory", "Path"), ("seed", "int"), ("cubes", "int"), ("sorted_cubes", "int"), ("verified", "int"), ("closure", "Sequence[float]"), ("taus", "Sequence[float]"), ("result_text", "Optional[str]"), ("write_result", "bool"), ("write_log", "bool")],
            "run_self_test": [],
            "parse_seeds": [("raw", "str")],
            "build_parser": [],
            "main": [("argv", "Optional[Iterable[str]]")],
        })

    def test_annotation_name_set_and_counts(self):
        names = [ann for params in self.ann.values() for _, ann in params]
        self.assertTrue(all(names))
        self.assertEqual(len(names), 32)
        self.assertEqual(set(names), {"dict", "str", "Path", "int", "object", "float", "Thresholds", "Sequence[int]", "list[SeedResult]", "Sequence[float]", "Optional[str]", "bool", "Optional[Iterable[str]]"})

    def test_fixture_defaults_match_annotation_types(self):
        d = defaults(self.src_path)["_write_fixture"]
        self.assertEqual(d, [("directory", None), ("seed", "7"), ("cubes", "6"), ("sorted_cubes", "6"), ("verified", "6"), ("closure", "(0.2, 0.3, 0.4)"), ("taus", "(0.1, 0.2, 0.3)"), ("result_text", "None"), ("write_result", "True"), ("write_log", "True")])
        self.assertIn("DEFAULT_SEEDS = (7, 42)", self.src)
        self.assertIn("DEFAULT_CAP = 1.40", self.src)

    def test_doc_has_no_parameter_type_anchors(self):
        self.assertNotIn("seed_gate", self.doc)
        for token in ("annotation", "->", "Path", "Sequence", "Optional", "Thresholds", "SeedResult", "Iterable"):
            self.assertNotIn(token, self.doc)
        self.assertIn("`set -e`", self.doc)  # shell prose, not a set annotation

    def test_runbook_value_anchors_kept(self):
        for anchor in ("1.40 N·m", "6/6 verified", "run_result_seed7.json", "run_result_seed42.json"):
            self.assertIn(anchor, self.doc)

if __name__ == "__main__":
    unittest.main()
