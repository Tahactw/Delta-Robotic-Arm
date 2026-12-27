import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MD=os.path.join(ROOT,"gazebo-dynamic/KINEMATICS_NOTES.md")
KIN=os.path.join(ROOT,"gazebo-dynamic/scripts/kinematics.py")
def problems(md,kin_text):
 p=[]; vals={}
 for n in ast.parse(kin_text).body:
  if isinstance(n,ast.Assign):
   if isinstance(n.targets[0],ast.Tuple):
    try:
     for e,v in zip(n.targets[0].elts,ast.literal_eval(n.value)): vals[e.id]=v
    except Exception: pass
   elif isinstance(n.targets[0],ast.Name) and n.targets[0].id=="ZB":
    vals["ZB"]=ast.literal_eval(n.value)
   elif isinstance(n.targets[0],ast.Name) and n.targets[0].id=="PHIS":
    vals["PHIS"]=[a.value for a in n.value.args[0].elts]
 expected={"Rb":0.07465,"Rp":0.0347,"L1":0.1299,"L2":0.3157,"ZB":0.62}
 for k,v in expected.items():
  if vals.get(k)!=v: p.append("kin "+k)
  if not re.search(rf"\| `{k}` \| {re.escape(str(v))} \|",md): p.append("md "+k)
 if vals.get("PHIS")!=[90.,210.,330.]: p.append("kin PHIS")
 if "PHIS = 90°, 210°, 330°" not in md: p.append("md PHIS")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(MD).read(),open(KIN).read()),[])
 def test_mutations(self):
  md,kin=open(MD).read(),open(KIN).read()
  self.assertTrue(problems(md.replace("| `L1` | 0.1299 |","| `L1` | 0.1300 |"),kin))
  self.assertTrue(problems(md,kin.replace("330.","320.")))
if __name__=="__main__": unittest.main()
