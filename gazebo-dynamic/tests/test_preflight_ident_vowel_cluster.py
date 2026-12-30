import ast,collections,os,re,unittest
# Vowels are exactly aeiouAEIOU; y is not a vowel.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 def runs(i): return re.findall(r"[aeiouAEIOU]+",i)
 cl=[i for i in ids if any(len(r)>=2 for r in runs(i))]
 clusters=[r for i in ids for r in runs(i) if len(r)>=2]
 return (len(ids),len(set(ids)),len(cl),len(set(cl)),sorted(set(cl)),len(clusters),
  max((len(r) for i in ids for r in runs(i)),default=0),len(ids)-len(cl),
  sorted(collections.Counter(max((len(r) for r in runs(i)),default=0) for i in ids).items()),
  sorted(collections.Counter(clusters).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 178, 49, ['COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'EXPECTED_COLOUR', 'FAIL', 'ModuleNotFoundError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'TOOLS', 'TimeoutExpired', 'ValueError', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'bool', 'build_parser', 'capture_output', 'check_colours', 'check_tools', 'check_world_validation', 'classify_colour', 'colour', 'counts', 'description', 'detail', 'entries', 'failed', 'find_root', 'float', 'found', 'getroot', 'group', 'join', 'main', 'read_text', 'readme', 'required', 'robot_visual_colours', 'root', 'setdefault', 'stdout', 'tail', 'timeout', 'tool', 'tree', 'visual', 'visuals'], 184, 3, 540, [(0, 77), (1, 463), (2, 172), (3, 6)], [('AI', 19), ('OO', 2), ('OU', 10), ('UI', 4), ('ai', 20), ('au', 1), ('eE', 1), ('ea', 4), ('ee', 2), ('eou', 4), ('ie', 2), ('io', 10), ('oa', 2), ('oi', 3), ('oo', 36), ('ou', 43), ('ua', 8), ('ue', 2), ('ueE', 2), ('ui', 9)]): p.append("identifier-vowel-cluster inventory")
 if any("identifier-vowel-cluster" in t for t in md_texts): p.append("md identifier-vowel-cluster anchor divergence")
 return p
def repo_md_texts():
 out=[]
 for dirpath,dirnames,filenames in os.walk(ROOT):
  dirnames[:]=[d for d in dirnames if d!=".git"]
  for f in filenames:
   if f.endswith(".md"):
    with open(os.path.join(dirpath,f),errors="ignore") as fh: out.append(fh.read())
 return out
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),repo_md_texts()),[])
 def test_mutations(self):
  src=open(SRC).read()
  self.assertTrue(problems(src+"\naei=1\n",[]))
  self.assertTrue(problems(src,["identifier-vowel-cluster"]))
if __name__=="__main__": unittest.main()
