import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CONV=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
EXPECTED=["JOINT_NAMES","Q_MIN","Q_MAX","TORQUE_CAP_NM","MAX_NAME_LEN","BELT_MIN","BELT_MAX","BELT_GZ_TOPIC"]
def consts(text):
 out=[]
 for n in ast.parse(text).body:
  if isinstance(n,ast.Assign):
   for t in n.targets:
    if isinstance(t,ast.Name): out.append(t.id)
    elif isinstance(t,ast.Tuple): out+=[e.id for e in t.elts if isinstance(e,ast.Name)]
  elif isinstance(n,ast.AnnAssign) and isinstance(n.target,ast.Name): out.append(n.target.id)
 return out
def problems(conv_text,md):
 p=[]
 if consts(conv_text)!=EXPECTED: p.append("constant inventory")
 anchored=[c for c in EXPECTED if re.search(r"\b"+c+r"\b",md)]
 if anchored: p.append("md constant anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(CONV).read(),open(MD).read()),[])
 def test_mutations(self):
  conv,md=open(CONV).read(),open(MD).read()
  self.assertTrue(problems(conv.replace("MAX_NAME_LEN = 64","MAX_NAME_LEN = 64\nEXTRA = 1"),md))
  self.assertTrue(problems(conv,md+"\nJOINT_NAMES\n"))
if __name__=="__main__": unittest.main()
