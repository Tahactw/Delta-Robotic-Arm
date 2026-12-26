import importlib.util, os, tempfile, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..")
spec=importlib.util.spec_from_file_location("gen_urdf",os.path.join(ROOT,"ros2","gen_urdf.py"))
gen=importlib.util.module_from_spec(spec); spec.loader.exec_module(gen)
class TestGenUrdf(unittest.TestCase):
    def test_check_passes_on_main(self):
        self.assertTrue(gen.check())
        self.assertEqual(gen.main(["--check"]),0)
    def test_check_fails_on_mutated(self):
        with tempfile.NamedTemporaryFile("w",suffix=".urdf",delete=False) as f:
            f.write(gen.render().replace('effort="1.40"','effort="9.99"',1)); path=f.name
        try: self.assertFalse(gen.check(path))
        finally: os.unlink(path)
    def test_cap_unchanged(self):
        self.assertIn('effort="1.40"',gen.render())
if __name__=="__main__": unittest.main(verbosity=2)
