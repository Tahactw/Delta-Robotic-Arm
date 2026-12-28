import ast,os,re,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; imps=[n for n in ast.walk(ast.parse(src_text)) if isinstance(n,(ast.Import,ast.ImportFrom))]
 mods=[]
 for n in imps:
  if isinstance(n,ast.Import): mods += [a.name.split(".")[0] for a in n.names]
  else: mods.append((n.module or "").split(".")[0] or "."*n.level)
 if (len(imps),sorted(set(mods)))!=(8, ['__future__', 'argparse', 'json', 'pathlib', 're', 'shutil', 'sys', 'tempfile']): p.append("import-statement inventory")
 if re.search(r"\bimport-statement\b",md): p.append("md import-statement anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nimport zz\n",md))
  self.assertTrue(problems(src,md+"\nimport-statement\n"))
if __name__=="__main__": unittest.main()
