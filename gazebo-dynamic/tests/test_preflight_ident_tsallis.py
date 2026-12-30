import ast,collections,math,os,unittest
# Distinct case-sensitively; Tsallis entropy.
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
 ps=[f/N for f in freq.values()] if N else []
 prof=[]; prev=None
 for q in (0,0.5,1,1.5,2,3,4):
  if q==1:
   Sq=-sum(p*math.log(p) for p in ps) if n else 0.0
   Smax=math.log(n) if n>1 else 0.0
   D=math.exp(Sq) if n else 0.0
  else:
   sp=sum(p**q for p in ps)
   Sq=(1-sp)/(q-1) if n else 0.0
   Smax=(1-n**(1-q))/(q-1) if n>1 else 0.0
   D=float(n) if q==0 else (sp**(1/(1-q)) if ps else 0.0)
  prof.append((q,r12(Sq),r12(Smax),r12(Sq/Smax) if Smax else 0.0,r12(D),r12(D/n) if n else 0.0,
   0.0 if prev is None else r12(Sq-prev)))
  prev=Sq
 bands=[sorted(i for i,k in freq.items() if k>mu),
  sorted(i for i,k in freq.items() if k*n==N),
  sorted(i for i,k in freq.items() if k<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  tuple(prof),r12(mu),r12(med),r12(s),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], ((0, 172.0, 172.0, 1.0, 173.0, 1.0, 0.0), (0.5, 21.509875458482, 24.305892875932, 0.884965451312, 138.178561018336, 0.798720005886, -150.490124541518), (1, 4.675335820348, 5.153291594498, 0.90725233273, 107.268584017277, 0.620049618597, -16.834539638135), (1.5, 1.780087990075, 1.847942815746, 0.963280884509, 82.710776026303, 0.47809697125, -2.895247830273), (2, 0.984644749808, 0.994219653179, 0.990369428586, 65.124305204649, 0.376441070547, -0.795443240267), (3, 0.499756361156, 0.499983293795, 0.999546119557, 45.301411842052, 0.261857871919, -0.484888388652), (4, 0.333326179695, 0.333333268955, 0.999978732216, 35.984647613366, 0.20800374343, -0.166430181461)), 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-tsallis inventory")
 if any("identifier-tsallis" in t for t in md_texts): p.append("md identifier-tsallis anchor divergence")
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
  self.assertTrue(problems(src,["identifier-tsallis"]))
if __name__=="__main__": unittest.main()
