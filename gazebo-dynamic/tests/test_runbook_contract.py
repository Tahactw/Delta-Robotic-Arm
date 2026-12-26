"""RUNBOOK.md vs run.sh static contract (#295). Never executes run.sh."""
import os, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..")
def check(doc,script):
    for s in ("SEED=${SEED:-7}","CUBES=${CUBES:-6}","BELT=${BELT:-0.10}",
              "LIBGL_ALWAYS_SOFTWARE=${LIBGL_ALWAYS_SOFTWARE:-1}","Xvfb :99",
              "libx264","yuv420p","faststart",'echo "Video: results/delta_gazebo.mp4"'):
        assert s in script, s
    for s in ("SEED=7","CUBES=6","BELT=0.10","LIBGL_ALWAYS_SOFTWARE=1","Xvfb",
              "H.264","yuv420p","faststart","Video: results/delta_gazebo.mp4"):
        assert s in doc, s
    order=[script.index(x) for x in ("gen_world.py","gz sdf -k","scripts/main.py","ffmpeg")]
    assert order==sorted(order)
class TestRunbook(unittest.TestCase):
    def load(self): return open(os.path.join(ROOT,"RUNBOOK.md")).read(),open(os.path.join(ROOT,"run.sh")).read()
    def test_contract(self): check(*self.load())
    def test_mutation_fails(self):
        doc,script=self.load()
        with self.assertRaises(AssertionError): check(doc,script.replace("SEED:-7","SEED:-8"))
if __name__=="__main__": unittest.main(verbosity=2)
