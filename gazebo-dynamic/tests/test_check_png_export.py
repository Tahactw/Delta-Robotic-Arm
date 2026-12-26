"""check_png_export synthetic boundaries (#293)."""
import importlib.util, os, sys, tempfile, unittest
from pathlib import Path
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
spec=importlib.util.spec_from_file_location("check_png_export",os.path.join(ROOT,"octave-pid-a","graphs-A4","check_png_export.py"))
mod=importlib.util.module_from_spec(spec); sys.modules["check_png_export"]=mod; spec.loader.exec_module(mod)
class TestPng(unittest.TestCase):
    def run_check(self,data):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"x.png"; p.write_bytes(data); return mod.check(p)
    def test_good(self): self.assertEqual(self.run_check(mod._synthetic_png(3000,1875,300)),[])
    def test_defects(self):
        self.assertTrue(any("dimensions" in p for p in self.run_check(mod._synthetic_png(800,500,300))))
        self.assertTrue(any("DPI" in p for p in self.run_check(mod._synthetic_png(3000,1875,100))))
        self.assertTrue(any("size" in p for p in self.run_check(b"\x89PNG\r\n\x1a\n")))
        with self.assertRaises(ValueError): self.run_check(b"not a png at all"*1000)
    def test_boundaries(self):
        self.assertEqual((mod.MIN_W,mod.MIN_H,mod.MIN_DPI,mod.MIN_BYTES),(1600,1000,200,10*1024))
if __name__=="__main__": unittest.main(verbosity=2)
