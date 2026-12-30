import ast,collections,math,os,unittest
# Distinct case-sensitively; MAD about type-7 median.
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
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values())
 if n==0:
  mu=med=mad=scaled=madmed=madmean=s=r1=r2=r3=0.0; counts=(0,0,0); below=[]; above=[]; dcounts=(0,0,0,0)
 else:
  mu=N/n; med=med7(xs); ds=sorted(abs(f-med) for f in freq.values()); mad=med7(ds); scaled=1.4826*mad
  madmed=sum(ds)/n; madmean=sum(abs(f-mu) for f in freq.values())/n
  s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n)
  r1=mad/med if med else 0.0; r2=scaled/med if med else 0.0; r3=scaled/s if s else 0.0
  below=sorted(i for i,c in freq.items() if c<med); above=sorted(i for i,c in freq.items() if c>med)
  counts=(len(below),sum(1 for c in freq.values() if c==med),len(above))
  dcounts=(sum(1 for d in ds if d<=mad),sum(1 for d in ds if d>mad),sum(1 for d in ds if d<=scaled),sum(1 for d in ds if d>scaled))
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values()); r12=lambda x: round(x,12)
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(mad),r12(scaled),r12(madmed),r12(madmean),r12(s),r12(r1),r12(r2),r12(r3),counts,below,above,dcounts,
  shares,ranked[:10],sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 4.150289017341, 2.0, 1.0, 1.4826, 2.624277456647, 3.075010859033, 5.341565922655, 0.5, 0.7413, 0.277559056926, (41, 49, 83), ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], (115, 58, 115, 58), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-mad inventory")
 if any("identifier-mad" in t for t in md_texts): p.append("md identifier-mad anchor divergence")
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
  self.assertTrue(problems(src,["identifier-mad"]))
if __name__=="__main__": unittest.main()
