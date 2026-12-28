"""config_check.py if statements vs CONTROL.md anchors parity (#2505)."""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IF_TESTS = ["__name__ == '__main__'", 'match is None', "close(belt_default, float(doc['belt_mps'])) and close(belt_default, float(book['belt_mps']))", 'bounds is None', 'not efforts', 'not caps', "doc_seeds == book_seeds and seed_default in doc_seeds and (book['seed'] == seed_default)", 'not sdf_seeds', 'args.json', "'TrackController' in (plugin.get('name') or '')", 'bounds[0] - TOL <= belt_default <= bounds[1] + TOL', 'all((close(e, torque) for e in efforts))', 'all((close(c, suction) for c in caps))', 'all((int(s) == seed_default for s in sdf_seeds))', 'elem.text is None', 'not math.isfinite(value)', 'low is not None and high is not None', 'args.json']


def if_tests(script):
    return [ast.unparse(n.test)
            for n in ast.walk(ast.parse(script))
            if isinstance(n, ast.If)]


def errors(script, doc):
    errs = []
    if if_tests(script) != IF_TESTS:
        errs.append(f"if tests drifted: {if_tests(script)}")
    if "config_check" in doc:
        errs.append("CONTROL.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/config_check.py").read_text()
        self.d = (GD / "CONTROL.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nif q:\n    pass\n", self.d))


if __name__ == "__main__":
    unittest.main()
