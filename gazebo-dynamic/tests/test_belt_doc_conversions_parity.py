import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"gazebo-dynamic/BELT.md")
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
def problems(md,conv_text):
 p=[]; vals={}
 for n in ast.parse(conv_text).body:
  if isinstance(n,ast.Assign):
   if isinstance(n.targets[0],ast.Tuple):
    try:
     for e,v in zip(n.targets[0].elts,ast.literal_eval(n.value)): vals[e.id]=v
    except Exception: pass
   elif isinstance(n.targets[0],ast.Name):
    try: vals[n.targets[0].id]=ast.literal_eval(n.value)
    except Exception: pass
 if (vals.get("BELT_MIN"),vals.get("BELT_MAX"))!=(-1.0,1.0): p.append("limits")
 if "validated [-1, 1]" not in md: p.append("md range")
 if vals.get("BELT_GZ_TOPIC")!="/model/conveyor/link/belt/track_cmd_vel": p.append("gz topic")
 if "`/model/conveyor/link/belt/track_cmd_vel`" not in md: p.append("md gz topic")
 for s in ("`/delta/belt_cmd_vel`","`std_msgs/Float64`"):
  if s not in md: p.append(s)
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),open(CONV).read()),[])
 def test_mutations(self):
  md,conv=open(MD).read(),open(CONV).read()
  self.assertTrue(problems(md.replace("[-1, 1]","[-2, 2]"),conv))
  self.assertTrue(problems(md,conv.replace("BELT_MIN, BELT_MAX = -1.0, 1.0","BELT_MIN, BELT_MAX = -1.0, 2.0")))
if __name__=="__main__": unittest.main()
