import json,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
JSON_PATH=os.path.join(ROOT,"gazebo-dynamic/hardware_interface.json")
YAML=os.path.join(ROOT,"gazebo-dynamic/ros2/config/ros_gz_bridge.yaml")
def problems(data,yaml_text):
 p=[]
 signals={s["name"]:s for s in data.get("signals",[])}
 entries=re.findall(r'ros_topic_name: "([^"]+)"\s+gz_topic_name: "([^"]+)"\s+ros_type_name: "([^"]+)"\s+gz_type_name: "([^"]+)"\s+direction: (\w+)',yaml_text)
 bridge={e[0]:e for e in entries}
 if set(signals)&set(bridge)!={"/delta/joint_cmd"}: p.append("overlap")
 joint=signals.get("/delta/joint_cmd",{})
 if joint.get("direction")!="control_to_hardware" or not joint.get("type","").startswith("Vector3d"): p.append("json joint_cmd")
 if bridge.get("/delta/joint_cmd")!=("/delta/joint_cmd","/delta/joint_cmd","geometry_msgs/msg/Vector3","gz.msgs.Vector3d","ROS_TO_GZ"): p.append("yaml joint_cmd")
 if set(signals)-set(bridge)!={"/delta/suction","/delta/phase","/model/conveyor/link/belt/track_cmd_vel","joint_position_feedback","joint_velocity_feedback","joint_torque_cmd"}: p.append("json-only divergence")
 if set(bridge)-set(signals)!={"/clock","/delta/camera/image"}: p.append("yaml-only divergence")
 if bridge.get("/delta/camera/image",("",))[1]!="/camera": p.append("camera gz name")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(json.load(open(JSON_PATH)),open(YAML).read()),[])
 def test_mutations(self):
  data=json.load(open(JSON_PATH)); y=open(YAML).read()
  self.assertTrue(problems(data,y.replace('ros_topic_name: "/clock"','ros_topic_name: "/delta/phase"')))
  bad=json.loads(json.dumps(data)); bad["signals"][0]["direction"]="hardware_to_control"
  self.assertTrue(problems(bad,y))
if __name__=="__main__": unittest.main()
