import ast,collections,os,re,unittest
# Consonants are ASCII letters except aeiouAEIOU; y/Y is a consonant; digits and _ break runs.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
PAT=r"[bcdfghjklmnpqrstvwxyzBCDFGHJKLMNPQRSTVWXYZ]+"
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 def runs(i): return re.findall(PAT,i)
 cl=[i for i in ids if any(len(r)>=2 for r in runs(i))]
 clusters=[r for i in ids for r in runs(i) if len(r)>=2]
 return (len(ids),len(set(ids)),len(cl),len(set(cl)),sorted(set(cl)),len(clusters),
  max((len(r) for i in ids for r in runs(i)),default=0),len(ids)-len(cl),
  sorted(collections.Counter(max((len(r) for r in runs(i)),default=0) for i in ids).items()),
  sorted(collections.Counter(clusters).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 249, 77, ['ArgumentParser', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'JSONDecodeError', 'OSError', 'Path', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', 'action', 'add_argument', 'any', 'append', 'argparse', 'args', 'artifacts', 'check', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'errors', 'exc', 'exist_ok', 'expect_error', 'findall', 'help', 'int', 'json', 'list', 'loads', 'missing', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parser', 'parts', 'path', 'plugin', 'print', 'published', 'rcl_hits', 'read_text', 'replace', 'resolve', 'rglob', 'run_sh', 'sdf', 'search', 'self_test', 'shutil', 'sorted', 'startswith', 'str', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tmp', 'tuple', 'type', 'unlink', 'warning', 'warnings', 'work', 'write_text'], 394, 4, 107, [(0, 3), (1, 104), (2, 168), (3, 68), (4, 13)], [('BL', 5), ('BSCR', 4), ('CT', 13), ('FF', 2), ('JS', 1), ('ND', 1), ('RT', 4), ('SH', 5), ('XP', 9), ('bl', 3), ('bscr', 3), ('ch', 5), ('ck', 5), ('ct', 6), ('cts', 4), ('dd', 2), ('dl', 3), ('ds', 1), ('dst', 3), ('ff', 1), ('js', 2), ('lf', 3), ('ll', 3), ('lp', 2), ('lt', 1), ('lv', 1), ('mkd', 1), ('mp', 1), ('mpf', 1), ('ms', 2), ('nc', 2), ('nd', 19), ('ndsw', 1), ('ng', 8), ('ngs', 13), ('nk', 1), ('nl', 1), ('nt', 15), ('ntP', 1), ('ntr', 2), ('nts', 2), ('ny', 1), ('pl', 7), ('pp', 16), ('pr', 7), ('pt', 1), ('pyf', 1), ('pytr', 2), ('rch', 2), ('rcl', 4), ('rg', 6), ('rgl', 1), ('rgp', 1), ('rgs', 5), ('rk', 4), ('rn', 15), ('rr', 29), ('rs', 30), ('rt', 13), ('rts', 2), ('rtsw', 1), ('ry', 1), ('ryD', 1), ('scr', 1), ('sdf', 4), ('sh', 8), ('ss', 4), ('st', 12), ('str', 13), ('sys', 1), ('syst', 2), ('th', 18), ('tmp', 4), ('ts', 4), ('typ', 1), ('wr', 1), ('xc', 1), ('xp', 2), ('xt', 6)]): p.append("identifier-consonant-cluster inventory")
 if any("identifier-consonant-cluster" in t for t in md_texts): p.append("md identifier-consonant-cluster anchor divergence")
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
  self.assertTrue(problems(src+"\nbcdf=1\n",[]))
  self.assertTrue(problems(src,["identifier-consonant-cluster"]))
if __name__=="__main__": unittest.main()
