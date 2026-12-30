"""gen_world.py identifier dispersion vs README.md anchors parity (#5268)."""
import ast
import statistics
import unittest
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
IDENT_COUNT = 900
DISTINCT_COUNT = 168
IDENT_DISP = [0.153495887921, 0.159919716331, 0.424033622909]
CHAR_DISP = [0.266592726571, 0.282217670275, 0.423526572028]


def identifiers(script):
    out = []
    for node in ast.walk(ast.parse(script)):
        for field in ("id", "name", "arg", "attr"):
            value = getattr(node, field, None)
            if isinstance(value, str) and value:
                out.append(value)
    return out


def dispersion(vals):
    pos = defaultdict(list)
    for i, v in enumerate(vals):
        pos[v].append(i / (len(vals) - 1))
    ds = [statistics.pstdev(ps) if len(ps) > 1 else 0 for ps in pos.values()]
    return [round(sum(ds) / len(ds), 12), round(statistics.median(ds), 12), round(max(ds), 12)]


def errors(script, doc):
    errs = []
    vals = identifiers(script)
    if len(vals) != IDENT_COUNT or len(set(vals)) != DISTINCT_COUNT:
        errs.append("identifier counts drifted; update pin")
    if dispersion(vals) != IDENT_DISP:
        errs.append("identifier dispersion profile drifted; update pin deliberately")
    if dispersion(list("".join(vals))) != CHAR_DISP:
        errs.append("identifier character dispersion profile drifted; update pin")
    if "gen_world" in doc:
        errs.append("README.md anchor presence drifted; update pin deliberately")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.s = (GD / "scripts/gen_world.py").read_text()
        self.d = (GD / "README.md").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.s, self.d), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.s + "\nzzdisp = 1\n", self.d))


if __name__ == "__main__":
    unittest.main()
