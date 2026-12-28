import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(py_text,md):
 p=[]; mods=[]
 for n in ast.parse(py_text).body:
  if isinstance(n,ast.Import): mods+=[a.name.split(".")[0] for a in n.names]
  elif isinstance(n,ast.ImportFrom): mods.append(("." if n.level else "")+(n.module or "").split(".")[0])
 if mods!=["__future__","argparse","json","re","shutil","sys","tempfile","pathlib"]: p.append("top import inventory")
 anchored=[m for m in mods if re.search(r"\b"+m+r"\b",md)]
 if anchored!=["json"]: p.append("md import anchors")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(PY).read(),open(MD).read()),[])
 def test_mutations(self):
  py,md=open(PY).read(),open(MD).read()
  self.assertTrue(problems(py.replace("import argparse","import argparse, os"),md))
  self.assertTrue(problems(py,md+"\nargparse\n"))
if __name__=="__main__": unittest.main()
