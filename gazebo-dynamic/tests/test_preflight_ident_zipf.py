import ast,collections,math,os,unittest
# Distinct case-sensitively; Zipf log-log OLS over rank-frequency.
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
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 xs=[math.log(r) for r in range(1,n+1)]; ys=[math.log(c) for _,c in ranked]
 mx=sum(xs)/n; my=sum(ys)/n
 sxx=sum((x-mx)**2 for x in xs); syy=sum((y-my)**2 for y in ys); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
 if n<=1 or sxx==0: b=0.0; a=math.log(max(freq.values())) if N>0 else 0.0
 else: b=sxy/sxx; a=my-b*mx
 rxy=sxy/math.sqrt(sxx*syy) if sxx and syy else 0.0
 ss_res=sum((y-(a+b*x))**2 for x,y in zip(xs,ys)); ss_tot=syy
 r2=1-ss_res/ss_tot if ss_tot else (1.0 if ss_res==0 else 0.0)
 mxf=max(freq.values()); mnf=min(freq.values())
 return (N,n,mxf,sorted(i for i,c in freq.items() if c==mxf),mnf,sorted(i for i,c in freq.items() if c==mnf),
  round(b,12),round(a,12),round(-b,12),round(rxy,12),round(r2,12),ranked[:10],ranked[-10:],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], -0.844417607267, 4.533066742629, 0.844417607267, -0.966811571057, 0.93472461393, [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('no_validate_world', 1), ('parse', 1), ('parse_args', 1), ('read_text', 1), ('setdefault', 1), ('split', 1), ('splitlines', 1), ('startswith', 1), ('stdout', 1), ('util', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-zipf inventory")
 if any("identifier-zipf" in t for t in md_texts): p.append("md identifier-zipf anchor divergence")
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
  self.assertTrue(problems(src,["identifier-zipf"]))
if __name__=="__main__": unittest.main()
