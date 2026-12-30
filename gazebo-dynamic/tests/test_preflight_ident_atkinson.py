import ast,collections,math,os,statistics,unittest
# Distinct case-sensitively; Atkinson EDE/A/W for epsilon 0.5, 1, 2.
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
 freq=collections.Counter(ids); n=len(freq); N=len(ids)
 if N==0 or n==0:
  mu=0.0; geo=0.0; edes=(0.0,0.0,0.0); atks=(0.0,0.0,0.0); welf=(0.0,0.0,0.0)
 else:
  mu=N/n; fs=list(freq.values())
  geo=math.exp(sum(math.log(f) for f in fs)/n)
  ede05=((1/n)*sum(f**0.5 for f in fs))**(1/0.5)
  ede1=geo
  ede2=((1/n)*sum(f**(-1) for f in fs))**(-1)
  edes=tuple(round(x,12) for x in (ede05,ede1,ede2))
  atks=tuple(round(1-x/mu,12) for x in (ede05,ede1,ede2))
  welf=tuple(round(x/mu,12) for x in (ede05,ede1,ede2))
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  round(mu,12),statistics.median(freq.values()),round(geo,12),edes,atks,welf,
  shares,ranked[:10],sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 4.150289017341, 2, 2.742554542223, (3.314918868361, 2.742554542223, 2.076134426282), (0.201279994114, 0.33918950445, 0.499761482247), (0.798720005886, 0.66081049555, 0.500238517753), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-atkinson inventory")
 if any("identifier-atkinson" in t for t in md_texts): p.append("md identifier-atkinson anchor divergence")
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
  self.assertTrue(problems(src,["identifier-atkinson"]))
if __name__=="__main__": unittest.main()
