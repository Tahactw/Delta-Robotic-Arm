"""Function-inventory parity pin (#1009, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/kinematics.py and
scripts/delta_kinematics.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD_KINEMATICS = ROOT / "gazebo-dynamic" / "scripts" / "kinematics.py"
ROOT_KINEMATICS = ROOT / "scripts" / "delta_kinematics.py"


def _tree(path):
    return ast.parse(path.read_text(encoding="utf-8"))


def _functions(tree):
    return [n for n in tree.body if isinstance(n, ast.FunctionDef)]


def _signature(fn):
    return ([a.arg for a in fn.args.args], len(fn.args.defaults),
            len(fn.args.kwonlyargs), fn.args.vararg, fn.args.kwarg)


class KinematicsFunctionInventoryParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gd_tree = _tree(GD_KINEMATICS)
        cls.root_tree = _tree(ROOT_KINEMATICS)
        cls.gd = _functions(cls.gd_tree)
        cls.root = _functions(cls.root_tree)

    def test_function_inventories_and_divergence(self):
        # Divergence, pinned as-is: the two modules expose no common
        # function name. The gazebo-dynamic side has the single entry
        # point ik(); the root side splits elbow() out of
        # inverse_kinematics().
        self.assertEqual([f.name for f in self.gd], ["ik"])
        self.assertEqual([f.name for f in self.root],
                         ["elbow", "inverse_kinematics"])
        self.assertEqual({f.name for f in self.gd}
                         & {f.name for f in self.root}, set())
        # Neither module defines a class.
        for tree in (self.gd_tree, self.root_tree):
            self.assertEqual([n.name for n in tree.body
                              if isinstance(n, ast.ClassDef)], [])

    def test_signatures(self):
        # Both IK entry points take exactly one positional argument
        # named p, with no defaults/*args/**kwargs anywhere.
        self.assertEqual(_signature(self.gd[0]),
                         (["p"], 0, 0, None, None))
        self.assertEqual(_signature(self.root[0]),
                         (["theta", "phi"], 0, 0, None, None))
        self.assertEqual(_signature(self.root[1]),
                         (["p"], 0, 0, None, None))

    def test_return_shapes(self):
        # ik() returns the (qs, elbows) pair; inverse_kinematics()
        # returns the thetas list alone; elbow() returns a 3-tuple.
        def returns(fn):
            return [n.value for n in ast.walk(fn)
                    if isinstance(n, ast.Return)]
        (ik_ret,) = returns(self.gd[0])
        self.assertIsInstance(ik_ret, ast.Tuple)
        self.assertEqual([e.id for e in ik_ret.elts], ["qs", "elbows"])
        (elbow_ret,) = returns(self.root[0])
        self.assertIsInstance(elbow_ret, ast.Tuple)
        self.assertEqual(len(elbow_ret.elts), 3)
        (inv_ret,) = returns(self.root[1])
        self.assertIsInstance(inv_ret, ast.Name)
        self.assertEqual(inv_ret.id, "thetas")

    def test_import_and_helper_divergence(self):
        # numpy on the gazebo-dynamic side, stdlib math on the root
        # side; only ik() uses a nested lambda (elbow-out selection).
        def imports(tree):
            return [a.name for n in tree.body
                    if isinstance(n, ast.Import) for a in n.names]
        self.assertEqual(imports(self.gd_tree), ["numpy"])
        self.assertEqual(imports(self.root_tree), ["math"])
        self.assertEqual(sum(isinstance(n, ast.Lambda)
                             for n in ast.walk(self.gd[0])), 1)
        for fn in self.root:
            self.assertEqual(sum(isinstance(n, ast.Lambda)
                                 for n in ast.walk(fn)), 0)


if __name__ == "__main__":
    unittest.main()
