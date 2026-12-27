import json,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"gazebo-dynamic/HARDWARE_INTERFACE.md")
JSON_PATH=os.path.join(ROOT,"gazebo-dynamic/hardware_interface.json")
TOPICS=["/delta/joint_cmd","/delta/suction","/delta/phase","/model/conveyor/link/belt/track_cmd_vel"]
def problems(md,data):
 p=[]
 names=[s["name"] for s in data.get("signals",[])]
 for t in TOPICS:
  if f"`{t}`" not in md: p.append("md "+t)
  if t not in names: p.append("json "+t)
 joint=[s for s in data["signals"] if s["name"]=="/delta/joint_cmd"][0]
 if joint.get("rate_hz")!=20 or "20 Hz" not in md: p.append("rate")
 lim=data.get("limits",{})
 if lim.get("torque_cap_nm")!=1.40 or "1.40 N·m" not in md: p.append("cap")
 pid=lim.get("pid",{})
 if (pid.get("kp"),pid.get("kd"),pid.get("ki"))!=(8.0,0.55,1.2): p.append("pid json")
 for s in ("Kp=8","Kd=0.55","Ki=1.2"): 
  if s not in md: p.append("pid md "+s)
 if pid.get("integral_clamp")!=0.03 or "±0.03" not in md: p.append("clamp")
 if lim.get("backlash_deadband_rad")!=0.004 or "0.004" not in md: p.append("backlash")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),json.load(open(JSON_PATH))),[])
 def test_mutations(self):
  md=open(MD).read(); data=json.load(open(JSON_PATH))
  self.assertTrue(problems(md.replace("/delta/phase","/delta/stage"),data))
  bad=json.loads(json.dumps(data)); bad["limits"]["pid"]["kp"]=9.0
  self.assertTrue(problems(md,bad))
if __name__=="__main__": unittest.main()
