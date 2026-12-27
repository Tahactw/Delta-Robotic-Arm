import json,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"gazebo-dynamic/CONTROL.md")
JSON_PATH=os.path.join(ROOT,"gazebo-dynamic/results/pid_compare.json")
def problems(md,data):
 p=[]; g=data.get("gains",{})
 if g!={"kp":8.0,"kd":0.55,"ki_pid":1.2,"ki_pd":0.0,"cap_nm":1.4}: p.append("json gains")
 for s in ("(kp=8.0, kd=0.55, ki=1.2, cap 1.40 N*m, integral clamp +/-0.03)","PD (ki=0)"):
  if s not in md: p.append(s)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),json.load(open(JSON_PATH))),[])
 def test_mutations(self):
  md=open(MD).read(); data=json.load(open(JSON_PATH))
  self.assertTrue(problems(md.replace("kp=8.0","kp=9.0"),data))
  bad=json.loads(json.dumps(data)); bad["gains"]["ki_pd"]=0.5
  self.assertTrue(problems(md,bad))
if __name__=="__main__": unittest.main()
