"""validate_world.py name reference counts/contexts vs RUNBOOK.md (#2660). Static AST/text only."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/validate_world.py"
DOC = GD / "RUNBOOK.md"
def names():
    tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
    refs, ctx = Counter(), Counter()
    for n in ast.walk(tree):
        if isinstance(n, ast.Name):
            refs[n.id] += 1
            ctx[type(n.ctx).__name__] += 1
    return refs, ctx
class Names(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.refs, cls.ctx = names()
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_refs_exact(self):
        self.assertEqual(self.refs, Counter({'SCOPED_NAME_TAGS': 2, 'REQUIRED_NAME_TAGS': 2, 'BOOLEAN_TAGS': 2, 'NUMERIC_ARITY': 3, 'POSITIVE_TAGS': 2, 'NON_NEGATIVE_TAGS': 2, 'COLOR_TAGS': 2, 'NONFINITE_RE': 3, 'SYSTEM_PLUGIN_RE': 2, 'dataclass': 2, 'str': 29, 'FileReport': 3, 'int': 13, 'dict': 4, 'kind': 10, 'value': 41, 'status': 3, 'resolved_path': 1, 'context': 21, 'path': 23, 'valid_xml': 1, 'bool': 4, 'sdf_version': 1, 'elements': 15, 'models': 1, 'links': 1, 'joints': 1, 'sensors': 1, 'plugins': 1, 'named_elements': 1, 'numeric_tokens_checked': 1, 'references': 1, 'errors': 1, 'warnings': 1, 'property': 1, 'found': 11, 'inputs': 2, 'script_dir': 2, 'candidates': 13, 'candidate': 10, 'list': 23, 'Path': 39, 'parts': 7, 'current': 6, 'element': 57, 'paths': 6, 'name': 17, 'names': 4, 'report': 51, 'error': 27, 'warn': 4, 'parents': 8, 'parent': 11, 'sibling_groups': 3, 'joint': 5, 'limit': 4, 'resolver': 4, 'lines': 13, 'reports': 11, 'valid': 2, 'parser': 8, 'argparse': 2, 'args': 7, 'deficient': 3, '__name__': 1, 're': 4, 'Optional': 9, 'Reference': 8, 'field': 3, 'item': 8, 'label': 3, 'roots': 4, 'root': 24, 'rest': 2, 'raw': 8, 'OSError': 4, 'len': 10, 'sum': 9, 'child': 6, 'parent_tag': 11, 'defaultdict': 1, 'group': 4, 'sorted': 5, 'e': 25, 'parent_model': 5, 'link_names': 2, 'nested_link_names': 2, 'known': 3, 'role': 4, 'text': 14, 'is_link_gravity': 2, 'tokens': 4, 'allowed': 4, 'values': 6, 'token': 4, 'ReferenceResolver': 1, 'model_paths': 2, 'plugin_paths': 2, 'ctx': 8, 'attr': 7, 'message': 7, 'discover_inputs': 1, 'payload': 2, 'any': 6, 'SystemExit': 1, 'Sequence': 6, 'resolved': 15, 'ET': 10, 'reversed': 1, 'self': 19, 'world_path': 1, 'model_name': 8, 'tail': 7, 'unquote': 3, 'parsed': 2, 'where': 2, 'element_path': 1, '_parent_id': 1, 'tag': 2, 'scopes': 2, 'node': 4, 'ref': 16, 'leaf': 2, 'float': 4, 'lower_node': 3, 'upper_node': 3, 'lower': 5, 'upper': 5, 'ValueError': 3, 'counts': 2, 'summary': 2, 'print': 3, 'validate_file': 1, 'main': 1, 'set': 2, 'match': 5, 'add': 5, 'id': 7, 'os': 2, 'Iterable': 2, 'p': 9, 'urlparse': 1, 'line': 3, 'column': 2, 'getattr': 1, 'exc': 3, 'tuple': 1, 'is_entity_definition': 7, 'model': 2, 'link': 4, 'strict_references': 1, 'add_reference': 4, 'Counter': 1, 'r': 6, 'build_parser': 1, 'argv': 2, 'render_text': 1, 'matches': 4, '__file__': 3, 'env_paths': 2, 'math': 3, 'sys': 1, 'json': 1, 'v': 11, 'asdict': 1, 'k': 2, 'n': 2, 'glob_module': 1}))
        self.assertEqual(self.ctx, Counter({'Store': 180, 'Load': 855}))
    def test_absent_from_doc(self):
        for name in ('validate_world',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(sum(self.refs.values()), 1035)
if __name__ == "__main__":
    unittest.main()
