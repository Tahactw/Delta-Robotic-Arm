import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"gazebo-dynamic/ros2/README.md")
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros_gz_bridge.yaml")
def problems(md,yaml_text):
 p=[]
 if "(`" + "/delta/joint_cmd`, `/clock`, camera)" not in md: p.append("readme seams")
 entries=re.findall(r'ros_topic_name: "([^"]+)"\s+gz_topic_name: "([^"]+)".*?direction: (\w+)',yaml_text,re.S)
 if entries!=[("/delta/joint_cmd","/delta/joint_cmd","ROS_TO_GZ"),
              ("/clock","/clock","GZ_TO_ROS"),
              ("/delta/camera/image","/camera","GZ_TO_ROS")]: p.append("yaml channels")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),open(YAML).read()),[])
 def test_mutations(self):
  md,y=open(MD).read(),open(YAML).read()
  self.assertTrue(problems(md.replace("`/clock`","`/time`"),y))
  self.assertTrue(problems(md,y.replace("direction: ROS_TO_GZ","direction: GZ_TO_ROS")))
if __name__=="__main__": unittest.main()
