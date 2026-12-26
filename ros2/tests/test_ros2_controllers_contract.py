"""ros2_controllers.yaml contract (#282). Static, no ROS2 runtime."""
import os, re, unittest
PATH=os.path.join(os.path.dirname(__file__),"..","..","gazebo-dynamic","ros2","config","ros2_controllers.yaml")
def check(text):
    assert "joints: [motor0, motor1, motor2]" in text
    assert "command_interfaces: [effort]" in text
    assert "state_interfaces: [position, velocity, effort]" in text
    assert re.search(r"update_rate:\s*1000\b",text)
    for j in ("motor0","motor1","motor2"):
        m=re.search(rf"{j}:\s*\{{p:\s*([\d.]+),\s*i:\s*([\d.]+),\s*d:\s*([\d.]+),\s*i_clamp:\s*([\d.]+)\}}",text)
        assert m and tuple(map(float,m.groups()))==(8.0,1.2,0.55,0.03), j
class TestControllers(unittest.TestCase):
    def test_contract(self): check(open(PATH).read())
    def test_mutation_fails(self):
        text=open(PATH).read()
        with self.assertRaises(AssertionError): check(text.replace("p: 8.0","p: 9.0",1))
        with self.assertRaises(AssertionError): check(text.replace("motor2]","motor_2]"))
if __name__=="__main__": unittest.main(verbosity=2)
