"""ESTOP.md runbook contract vs plugin/bridge (#285). Static only."""
import os, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
def check(doc,plugin,bridge):
    for s in ("/delta/estop","std_msgs/Bool","gz.msgs.Boolean","Latched","explicit `false`",
              "dropped, not queued","[DeltaControl] estop=1","Dash gate"):
        assert s in doc, s
    assert 'Subscribe("/delta/estop"' in plugin
    assert "estop ? 0.0" in plugin and "integ_ = {0,0,0}" in plugin
    assert "if (!estop_)" in plugin
    assert 'create_subscription(Bool, "/delta/estop"' in bridge
    assert 'advertise("/delta/estop", Boolean)' in bridge
class TestEstopRunbook(unittest.TestCase):
    def load(self):
        return (open(os.path.join(ROOT,"gazebo-dynamic","ESTOP.md")).read(),
                open(os.path.join(ROOT,"gazebo-dynamic","plugin","DeltaControl.cc")).read(),
                open(os.path.join(ROOT,"ros2","delta_bridge","delta_bridge","bridge_node.py")).read())
    def test_contract(self): check(*self.load())
    def test_mutation_fails(self):
        doc,plugin,bridge=self.load()
        with self.assertRaises(AssertionError): check(doc.replace("/delta/estop","/delta/stop"),plugin,bridge)
if __name__=="__main__": unittest.main(verbosity=2)
