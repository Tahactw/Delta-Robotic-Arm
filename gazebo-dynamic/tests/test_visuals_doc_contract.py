import os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DOC=os.path.join(ROOT,"gazebo-dynamic","VISUALS.md")
GENERATED={"results/delta_gazebo.mp4","results/assets/","contact_sheet_1fps.png"}
def problems(text):
 p=[]
 for rel in ("scripts/gen_world.py","scripts/main.py","scripts/make_assets.py"):
  if rel not in text or not os.path.isfile(os.path.join(ROOT,"gazebo-dynamic",rel)): p.append(rel)
 if "models/DeltaFixed" not in text or not os.path.isdir(os.path.join(ROOT,"models/DeltaFixed")): p.append("models")
 for s in ("/closeup_cam","640x480","1280x720 H.264","1.40 N·m","clean primitives","not the STEP","No real project photo is in the repo","Baseline","Seed 7: sorted 6/6","33.55 s","0.90%","0.275 mm / max 2.704 mm","results/assets/"):
  if s not in text: p.append(s)
 if "`verified` is **not** shown live" not in text or "final cube poses" not in text: p.append("verified")
 return p
class T(unittest.TestCase):
 def test_doc(self): self.assertEqual(problems(open(DOC).read()),[])
 def test_mutations(self):
  t=open(DOC).read()
  for a,b in [("scripts/gen_world.py","scripts/gen.py"),("640x480","320x240"),("1.40 N·m","2.00 N·m"),("**not** shown live","shown live")]:
   self.assertTrue(problems(t.replace(a,b)))
if __name__=="__main__": unittest.main()
