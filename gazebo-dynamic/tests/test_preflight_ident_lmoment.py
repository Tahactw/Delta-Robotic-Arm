import ast,collections,math,os,unittest
# Distinct case-sensitively; unbiased PWMs and L-moments.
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
 def b(r):
  if n<=r: return 0.0
  return sum((math.comb(i-1,r)/math.comb(n-1,r))*x for i,x in enumerate(xs,1))/n
 b0,b1,b2,b3=b(0),b(1),b(2),b(3)
 L1=b0; L2=2*b1-b0; L3=6*b2-6*b1+b0; L4=20*b3-30*b2+12*b1-b0
 ratio=lambda a,d: r12(a/d) if d else 0.0
 lo=mu-L2; hi=mu+L2
 bands=[sorted(i for i,c in freq.items() if c<lo),
  sorted(i for i,c in freq.items() if lo<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<hi),
  sorted(i for i,c in freq.items() if c>=hi)] if n else [[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(s),r12(b0),r12(b1),r12(b2),r12(b3),r12(L1),r12(L2),r12(L3),r12(L4),
  ratio(L2,L1),ratio(L3,L2),ratio(L4,L2),ratio(L2,mu),ratio(L3,mu),ratio(L4,mu),r12(lo),r12(hi),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 4.150289017341, 2.0, 5.341565922655, 4.150289017341, 3.108179862885, 2.603273485951, 2.284977139836, 4.150289017341, 2.066070708429, 1.120850755737, 0.749207555473, 0.497813694371, 0.542503579943, 0.362624353763, 0.497813694371, 0.270065711341, 0.180519369216, 2.084218308912, 6.21635972577, (90, 43, 13, 27), (['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'allow_unbuilt_plugin', 'any', 'argparse', 'asdict', 'build_parser', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'json', 'lower', 'main', 'max', 'metavar', 'min', 'no_validate_world', 'parent', 'parse', 'parse_args', 'patterns', 'read_text', 'render_text', 'required', 'resolve', 'results', 'robot_visual_colours', 'setdefault', 'split', 'splitlines', 'startswith', 'stderr', 'stdout', 'strip', 'sum', 'sys', 't', 'timeout', 'tree', 'util', 'validate_world'], ['Optional', 'action', 'allow_unbuilt', 'arg', 'argv', 'attrib', 'base', 'bool', 'cand', 'candidates', 'diffuse', 'exc', 'found', 'get', 'join', 'len', 'line', 'm', 'minimum', 'missing', 'model', 'os', 'p', 'plugin', 'print', 'readme', 'returncode', 'run', 'shutil', 'spec', 'st_size', 'stat', 'strict', 'subprocess', 'tail', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong'], ['add_argument', 'c', 'expected', 'failed', 'g', 'help', 'hint', 'lines', 'matched', 'ok', 's', 'status', 'text'], ['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'append', 'args', 'b', 'check', 'checks', 'colour', 'counts', 'detail', 'group', 'is_file', 'link', 'list', 'name', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 'str', 'world']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-lmoment inventory")
 if any("identifier-lmoment" in t for t in md_texts): p.append("md identifier-lmoment anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lmoment"]))
if __name__=="__main__": unittest.main()
