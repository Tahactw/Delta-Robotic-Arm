import os, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
class TestEstop(unittest.TestCase):
    def test_plugin_estop(self):
        src=open(os.path.join(ROOT,"gazebo-dynamic","plugin","DeltaControl.cc")).read()
        for n in ('"/delta/estop"','msgs::Boolean','estop ? 0.0','integ_ = {0,0,0}','if (!estop_)'):
            self.assertIn(n,src)
    def test_bridge_estop(self):
        src=open(os.path.join(ROOT,"ros2","delta_bridge","delta_bridge","bridge_node.py")).read()
        for n in ('Bool, "/delta/estop"','Boolean','pub_estop'):
            self.assertIn(n,src)
if __name__=="__main__": unittest.main(verbosity=2)
