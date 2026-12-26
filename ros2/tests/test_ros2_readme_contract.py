"""ros2 README paths/topics contract (#296). Static, no ROS2 runtime."""
import os, unittest
ROOT=os.path.join(os.path.dirname(__file__),"..","..")
PATHS=["ros2/delta_description/urdf/delta.urdf.xacro","ros2/delta_description/config/controllers.yaml",
"ros2/delta_bridge/delta_bridge/conversions.py","gazebo-dynamic/scripts/kinematics.py",
"gazebo-dynamic/ros2/gen_urdf.py","gazebo-dynamic/ros2/urdf/delta_robot.urdf",
"gazebo-dynamic/ros2/config/ros2_controllers.yaml","gazebo-dynamic/ros2/config/ros_gz_bridge.yaml",
"gazebo-dynamic/ros2/launch/delta_control.launch.py"]
def check(readmes,exists=os.path.exists):
    text="\n".join(readmes)
    for s in ("/delta/joint_cmd","/delta/suction","/delta/phase","1.40","no ROS2 runtime"):
        assert s in text, s
    for p in PATHS: assert exists(os.path.join(ROOT,p)), p
class TestReadme(unittest.TestCase):
    def load(self): return [open(os.path.join(ROOT,"ros2","README.md")).read(),
                            open(os.path.join(ROOT,"gazebo-dynamic","ros2","README.md")).read()]
    def test_contract(self): check(self.load())
    def test_mutation_fails(self):
        docs=self.load()
        with self.assertRaises(AssertionError): check([d.replace("/delta/suction","/delta/grip") for d in docs])
if __name__=="__main__": unittest.main(verbosity=2)
