import ast,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC=os.path.join(ROOT,"scripts/extract_step_meshes.py")
EXPECTED={"static","effector"}|{f"arm_{i}" for i in range(1,4)}|{f"rod_{i}_{j}" for i in range(1,4) for j in (1,2)}
def problems(text):
 p=[]; tree=ast.parse(text); vals={}
 for n in tree.body:
  if isinstance(n,ast.Assign):
   for t in n.targets:
    if isinstance(t,ast.Name):
     try: vals[t.id]=ast.literal_eval(n.value)
     except Exception: pass
    elif isinstance(t,ast.Tuple):
     try:
      for e,v in zip(t.elts,ast.literal_eval(n.value)): vals[e.id]=v
     except Exception: pass
 for k,v in {"AXIS_X":154.0,"AXIS_Z":138.5,"ZOFF":300.0,"ARMS":[-60.0,60.0,180.0],"PIVOT_R":75.0,"TIP_R":203.4}.items():
  if vals.get(k)!=v: p.append(k)
 if "EFF_Z = -229.7 + ZOFF" not in text: p.append("EFF_Z")
 if '"models/DeltaFixed/meshes"' not in text: p.append("OUT")
 for s in ("Outer Arm","GT2_60T_8","ArmSpring","OuterArm1","MovingBase","astype(np.float32)","struct.pack('<I'"):
  if s not in text: p.append(s)
 for name in EXPECTED:
  if name not in text and not name.startswith(("arm_","rod_")): p.append(name)
 if "f'arm_{i+1}'" not in text or "f'rod_{i+1}_{j+1}'" not in text: p.append("derived")
 return p
class T(unittest.TestCase):
 def test_static(self):
  self.assertEqual(problems(open(SRC).read()),[])
  present={os.path.splitext(f)[0] for f in os.listdir(os.path.join(ROOT,"models/DeltaFixed/meshes")) if f.endswith(".stl")}
  self.assertEqual(present,EXPECTED)
 def test_mutations(self):
  t=open(SRC).read()
  for a,b in [("154.0","155.0"),("models/DeltaFixed/meshes","models/X/meshes"),("OuterArm1","OuterArm2"),("f'rod_{i+1}_{j+1}'","f'rod_{i+1}'")]:
   self.assertTrue(problems(t.replace(a,b)))
if __name__=="__main__": unittest.main()
