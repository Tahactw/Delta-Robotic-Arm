import ast,collections,math,os,unittest
# Distinct case-sensitively; midrange/range/half-range.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 fmin=min(freq.values()) if n else 0; fmax=max(freq.values()) if n else 0
 M=(fmin+fmax)/2; R=fmax-fmin; H=R/2
 ratio=lambda a,d: r12(a/d) if d else 0.0
 bands=[sorted(i for i,c in freq.items() if c<M),
  sorted(i for i,c in freq.items() if c==M),
  sorted(i for i,c in freq.items() if c>M),
  sorted(i for i,c in freq.items() if abs(c-M)<=H/2),
  sorted(i for i,c in freq.items() if abs(c-M)>H/2)] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 return (N,n,fmax,sorted(i for i,c in freq.items() if c==fmax),fmin,sorted(i for i,c in freq.items() if c==fmin),
  r12(mu),r12(med),r12(s),fmin,fmax,r12(M),r12(R),r12(H),r12(M-mu),r12(M-med),
  ratio(R,mu),ratio(M,mu),ratio(H,mu),ratio(R,fmax+fmin),ratio(M,mu+med),
  r12(mu-H),r12(mu+H),r12(M-H),r12(M+H),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 4.150289017341, 2.0, 5.341565922655, 1, 43, 22.0, 42, 21.0, 17.849710982659, 20.0, 10.119777158774, 5.300835654596, 5.059888579387, 0.954545454545, 3.577067669173, -16.849710982659, 25.150289017341, 1.0, 43.0, (169, 1, 3, 10, 163), (['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'FAIL', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'PASS', 'ParseError', 'Path', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'WARN', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'add_argument', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'args', 'argv', 'asdict', 'attrib', 'b', 'base', 'bool', 'build_parser', 'c', 'cand', 'candidates', 'capture_output', 'check', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'colour', 'counts', 'cwd', 'dataclass', 'description', 'detail', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'expected', 'failed', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'g', 'get', 'getroot', 'group', 'help', 'here', 'hint', 'importlib', 'indent', 'int', 'is_dir', 'is_file', 'items', 'iter', 'join', 'json', 'len', 'line', 'lines', 'link', 'list', 'lower', 'm', 'main', 'matched', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'name', 'no_validate_world', 'ok', 'os', 'p', 'parent', 'parse', 'parse_args', 'parser', 'path', 'patterns', 'plugin', 'print', 'proc', 'r', 'read_text', 'readme', 'rel', 'render_text', 'required', 'resolve', 'results', 'returncode', 'rgb', 'robot_visual_colours', 'run', 's', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'status', 'stderr', 'stdout', 'str', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'text', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['append'], ['Check', 'checks', 'root'], ['FAIL', 'PASS', 'Path', 'WARN', 'append', 'group', 'list', 'name', 'root', 'str'], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'Check', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'add_argument', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'args', 'argv', 'asdict', 'attrib', 'b', 'base', 'bool', 'build_parser', 'c', 'cand', 'candidates', 'capture_output', 'check', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'checks', 'classify_colour', 'colour', 'counts', 'cwd', 'dataclass', 'description', 'detail', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'expected', 'failed', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'g', 'get', 'getroot', 'help', 'here', 'hint', 'importlib', 'indent', 'int', 'is_dir', 'is_file', 'items', 'iter', 'join', 'json', 'len', 'line', 'lines', 'link', 'lower', 'm', 'main', 'matched', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'ok', 'os', 'p', 'parent', 'parse', 'parse_args', 'parser', 'path', 'patterns', 'plugin', 'print', 'proc', 'r', 'read_text', 'readme', 'rel', 'render_text', 'required', 'resolve', 'results', 'returncode', 'rgb', 'robot_visual_colours', 'run', 's', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'status', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'text', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-midrange inventory")
 if any("identifier-midrange" in t for t in md_texts): p.append("md identifier-midrange anchor divergence")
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
  self.assertTrue(problems(src,["identifier-midrange"]))
if __name__=="__main__": unittest.main()
