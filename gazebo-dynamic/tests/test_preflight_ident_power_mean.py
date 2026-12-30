import ast,collections,math,os,unittest
# Distinct case-sensitively; power (generalized) means M(p).
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
PS=(-3,-2,-1,-0.5,0,0.5,1,2,3)
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 def M(p):
  if n==0: return 0.0
  if p==0: return math.exp(sum(math.log(f) for f in freq.values())/n)
  return (sum(f**p for f in freq.values())/n)**(1/p)
 ms=[M(p) for p in PS]
 bands=[sorted(i for i,c in freq.items() if c<ms[2]),
  sorted(i for i,c in freq.items() if ms[2]<=c<ms[4]),
  sorted(i for i,c in freq.items() if ms[4]<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<ms[7]),
  sorted(i for i,c in freq.items() if c>=ms[7])] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(s),tuple(r12(m) for m in ms),
  tuple(r12(m/mu) if mu else 0.0 for m in ms),
  tuple(r12(ms[i+1]-ms[i]) for i in range(len(ms)-1)),r12(ms[-1]-ms[0]),
  tuple(len(b) for b in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 4.150289017341, 2.0, 5.341565922655, (1.528421779037, 1.728683266308, 2.076134426282, 2.351040959758, 2.742554542223, 3.314918868361, 4.150289017341, 6.764408727563, 10.139921317855), (0.368268757345, 0.416521176979, 0.500238517753, 0.56647644295, 0.66081049555, 0.798720005886, 1.0, 1.629864498424, 2.443184384386), (0.20026148727, 0.347451159975, 0.274906533476, 0.391513582465, 0.572364326137, 0.83537014898, 2.614119710222, 3.375512590293), 8.611499538818, (90, 0, 43, 13, 27), (['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'allow_unbuilt_plugin', 'any', 'argparse', 'asdict', 'build_parser', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'json', 'lower', 'main', 'max', 'metavar', 'min', 'no_validate_world', 'parent', 'parse', 'parse_args', 'patterns', 'read_text', 'render_text', 'required', 'resolve', 'results', 'robot_visual_colours', 'setdefault', 'split', 'splitlines', 'startswith', 'stderr', 'stdout', 'strip', 'sum', 'sys', 't', 'timeout', 'tree', 'util', 'validate_world'], [], ['Optional', 'action', 'allow_unbuilt', 'arg', 'argv', 'attrib', 'base', 'bool', 'cand', 'candidates', 'diffuse', 'exc', 'found', 'get', 'join', 'len', 'line', 'm', 'minimum', 'missing', 'model', 'os', 'p', 'plugin', 'print', 'readme', 'returncode', 'run', 'shutil', 'spec', 'st_size', 'stat', 'strict', 'subprocess', 'tail', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong'], ['add_argument', 'c', 'expected', 'failed', 'g', 'help', 'hint', 'lines', 'matched', 'ok', 's', 'status', 'text'], ['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'append', 'args', 'b', 'check', 'checks', 'colour', 'counts', 'detail', 'group', 'is_file', 'link', 'list', 'name', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 'str', 'world']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-power-mean inventory")
 if any("identifier-power-mean" in t for t in md_texts): p.append("md identifier-power-mean anchor divergence")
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
  self.assertTrue(problems(src+"\nzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-power-mean"]))
if __name__=="__main__": unittest.main()
