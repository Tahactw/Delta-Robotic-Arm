import os, sys, unittest
sys.path.insert(0, os.path.join(os.path.dirname(__file__),"..","delta_bridge"))
from delta_bridge.conversions import BELT_GZ_TOPIC, validate_belt_cmd
class TestBelt(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(validate_belt_cmd(0.10),0.10)
        self.assertEqual(validate_belt_cmd(-1),-1.0)
        self.assertEqual(BELT_GZ_TOPIC,"/model/conveyor/link/belt/track_cmd_vel")
    def test_invalid(self):
        for v in (1.01,-2,float("nan"),float("inf"),True,"0.1"):
            with self.assertRaises(ValueError): validate_belt_cmd(v)
    def test_bridge_wiring(self):
        src=open(os.path.join(os.path.dirname(__file__),"..","delta_bridge","delta_bridge","bridge_node.py")).read()
        for n in ('Float64, "/delta/belt_cmd_vel"','validate_belt_cmd','pub_belt'): self.assertIn(n,src)
if __name__=="__main__": unittest.main(verbosity=2)
