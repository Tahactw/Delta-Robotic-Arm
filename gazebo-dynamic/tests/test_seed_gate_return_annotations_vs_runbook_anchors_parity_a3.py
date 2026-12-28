"""Static parity: seed_gate.py return annotations vs RUNBOOK.md (#1446).
AST/text only; target code is never imported or executed.
"""
import ast, pathlib, re, unittest
ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC = (ROOT / "scripts/seed_gate.py").read_text()
DOC = (ROOT / "RUNBOOK.md").read_text()
TREE = ast.parse(SRC)
FUNCS = {n.name: n for n in TREE.body if isinstance(n, ast.FunctionDef)}
def ann(n): return ast.unparse(n.returns) if n.returns else None

class TestSeedGateReturnAnnotations(unittest.TestCase):
    def test_exact_annotation_map(self):
        self.assertEqual({k: ann(v) for k, v in FUNCS.items()}, {
            "_require_int": "int", "load_run_result": "tuple[int, int, int]",
            "_parse_finite": "float",
            "load_control_log": "tuple[int, float, float, int, float]",
            "evaluate_seed": "SeedResult", "evaluate": "list[SeedResult]",
            "render_text": "str", "_write_fixture": "None",
            "run_self_test": "int", "parse_seeds": "list[int]",
            "build_parser": "argparse.ArgumentParser", "main": "int"})
    def test_annotation_name_set_and_seedresult_property(self):
        names = set()
        for v in FUNCS.values():
            if v.returns: names |= {x.id for x in ast.walk(v.returns) if isinstance(x, ast.Name)}
            if v.returns: names |= {x.attr for x in ast.walk(v.returns) if isinstance(x, ast.Attribute)}
        self.assertEqual(names, {"int","tuple","float","SeedResult","list","str","argparse","ArgumentParser"})
        cls = next(n for n in TREE.body if isinstance(n, ast.ClassDef) and n.name == "SeedResult")
        passed = next(m for m in cls.body if isinstance(m, ast.FunctionDef) and m.name == "passed")
        self.assertEqual(ann(passed), "bool")
    def test_runbook_has_no_return_anchors(self):
        self.assertNotIn("seed_gate", DOC)
        self.assertNotIn("->", DOC)
        self.assertIsNone(re.search(r"\breturn\b", DOC, re.I))
        for token in ["SeedResult", "ArgumentParser", "tuple[", "list["]:
            self.assertNotIn(token, DOC)
    def test_only_unannotated_is_fixture_writer(self):
        self.assertEqual([k for k, v in FUNCS.items() if ann(v) == "None"], ["_write_fixture"])
        self.assertEqual([x for x in ast.walk(FUNCS["_write_fixture"]) if isinstance(x, ast.Return)], [])
    def test_doc_value_anchors(self):
        self.assertIn("1.40 N·m", DOC); self.assertIn("6/6", DOC)
        self.assertIn("DEFAULT_CAP = 1.40", SRC)
if __name__ == "__main__": unittest.main()
