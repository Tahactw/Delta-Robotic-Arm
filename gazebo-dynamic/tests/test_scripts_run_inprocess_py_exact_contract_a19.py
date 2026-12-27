"""Exact static contract for scripts/run_inprocess.py (#703).

Exact whole-source pin is acceptance: any append/removal/reordering/
duplicate/alteration fails. AST parse only, never import/execute.
"""
import ast
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / "scripts" / "run_inprocess.py"


class TestRunInprocessExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")
        cls.tree = ast.parse(cls.txt)

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 4017)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "f1219afaebea6a34777d6a7673c08d4aa72a12aa9dc749adf12cc4dc94901a18")

    def test_structured_pins(self):
        lines = self.txt.splitlines()
        self.assertEqual(len(lines), 99)
        self.assertTrue(ast.get_docstring(self.tree).startswith(
            "Run the delta world in-process (gz-sim Python bindings)."))
        imports = []
        for node in self.tree.body:
            if isinstance(node, ast.Import):
                imports += [(a.name, a.asname) for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                imports += [(f"{node.module}.{a.name}", a.asname)
                            for a in node.names]
        self.assertEqual(imports, [
            ("os", None), ("sys", None), ("time", None),
            ("drive.Publisher", None), ("drive.joint_commands", None),
            ("drive.DURATION", None),
            ("gz.sim8.Server", None), ("gz.sim8.ServerConfig", None),
            ("gz.transport13.Node", None),
            ("gz.msgs10.image_pb2.Image", None),
            ("gz.msgs10.model_pb2.Model", "ModelMsg"),
            ("gz.msgs10.clock_pb2.Clock", None),
            ("PIL.Image", "PILImage")])
        funcs = [n.name for n in self.tree.body
                 if isinstance(n, ast.FunctionDef)]
        self.assertEqual(funcs, ["on_image", "on_joint_state", "on_clock"])
        for token in ('"DELTA_FRAMES"', '"GZ_SIM_RESOURCE_PATH"',
                      '"SDF_PATH"', "os._exit(0)"):
            self.assertIn(token, self.txt)
        self.assertEqual(lines[-1], "os._exit(0)")


if __name__ == "__main__":
    unittest.main()
