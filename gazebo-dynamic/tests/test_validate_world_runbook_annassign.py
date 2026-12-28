"""validate_world.py annotated-assignment targets vs RUNBOOK.md (#2420). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def root(e):
    for node in ast.walk(e):
        if isinstance(node, ast.Name):
            return node.id
    return ast.unparse(e)
def annassigns():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    return Counter(root(n.target) for n in ast.walk(tree)
                   if isinstance(n, ast.AnnAssign))
class AnnAssigns(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.targets = annassigns()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_targets_exact(self):
        self.assertEqual(self.targets, Counter({'NUMERIC_ARITY': 1, 'kind': 1, 'value': 1, 'status': 1, 'resolved_path': 1, 'context': 1, 'path': 1, 'valid_xml': 1, 'sdf_version': 1, 'elements': 1, 'models': 1, 'links': 1, 'joints': 1, 'sensors': 1, 'plugins': 1, 'named_elements': 1, 'numeric_tokens_checked': 1, 'references': 1, 'errors': 1, 'warnings': 1, 'found': 1, 'parts': 1, 'current': 1, 'paths': 1, 'parents': 1, 'sibling_groups': 1, 'lines': 1, 'roots': 1, 'candidates': 2, 'values': 1}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.targets.values()), 31)
if __name__ == "__main__":
    unittest.main()
