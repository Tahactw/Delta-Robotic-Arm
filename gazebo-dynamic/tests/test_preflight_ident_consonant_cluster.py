import ast,collections,os,re,unittest
# Consonants are ASCII letters except aeiouAEIOU; y/Y is a consonant; digits and _ break runs.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 490, 121, ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'Check', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'PASS', 'ParseError', 'Path', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'WARN', '__class__', 'access', 'action', 'add_argument', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'append', 'arg', 'argparse', 'args', 'argv', 'asdict', 'attrib', 'build_parser', 'cand', 'candidates', 'capture_output', 'check', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'checks', 'classify_colour', 'counts', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'expected', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'getroot', 'group', 'help', 'hint', 'importlib', 'indent', 'int', 'items', 'json', 'link', 'list', 'matched', 'missing', 'no_validate_world', 'parent', 'parse', 'parse_args', 'parser', 'path', 'patterns', 'plugin', 'print', 'proc', 'read_text', 'readme', 'render_text', 'resolve', 'results', 'returncode', 'rgb', 'robot_visual_colours', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'status', 'stderr', 'stdout', 'str', 'strict', 'strip', 'subprocess', 'sys', 'text', 'tree', 'tuple', 'validate_world', 'visuals', 'which', 'world', 'wrong'], 707, 4, 228, [(1, 228), (2, 336), (3, 151), (4, 3)], [('CT', 2), ('Ch', 33), ('GR', 2), ('LS', 2), ('NT', 2), ('PS', 2), ('RN', 14), ('SS', 13), ('Syst', 1), ('XP', 2), ('bl', 2), ('bpr', 4), ('cc', 1), ('ch', 66), ('ck', 53), ('cks', 43), ('cl', 4), ('ct', 16), ('cwd', 2), ('dd', 5), ('dm', 3), ('ff', 4), ('fl', 2), ('fy', 2), ('gr', 13), ('js', 2), ('ld', 2), ('ll', 6), ('lp', 5), ('ls', 5), ('lt', 6), ('lts', 2), ('lv', 2), ('mp', 2), ('mps', 1), ('ms', 2), ('nb', 5), ('nc', 2), ('nd', 43), ('ndsw', 1), ('ng', 7), ('nk', 7), ('nt', 17), ('ntP', 2), ('ntr', 2), ('nts', 10), ('nv', 1), ('ny', 1), ('pl', 8), ('pp', 22), ('pr', 11), ('pt', 6), ('rg', 10), ('rgb', 8), ('rgp', 2), ('rgs', 8), ('rgv', 3), ('rld', 13), ('rnc', 4), ('rns', 2), ('rr', 10), ('rs', 21), ('rt', 1), ('rtl', 1), ('rtsw', 1), ('scr', 1), ('sd', 1), ('sh', 3), ('sp', 5), ('spl', 2), ('ss', 13), ('st', 24), ('std', 3), ('str', 27), ('sys', 2), ('tF', 1), ('tch', 6), ('td', 1), ('th', 24), ('tl', 1), ('tp', 2), ('tr', 3), ('tt', 2), ('ttr', 3), ('wh', 3), ('wr', 3), ('xc', 4), ('xp', 8), ('xt', 8)]): p.append("identifier-consonant-cluster inventory")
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
