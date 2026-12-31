import ast,collections,math,os,unittest
# Distinct case-sensitively; rarefaction expected distinct + Heck variance.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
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
 def logC(a,b):
  return math.lgamma(a+1)-math.lgamma(b+1)-math.lgamma(a-b+1)
 def q(f,m):
  if N-f<m: return 0.0
  return math.exp(logC(N-f,m)-logC(N,m))
 ms=sorted({m for m in (1,2,3,5,10,25,50,N//4,N//2,(3*N)//4,N) if 1<=m<=N}) if N else []
 prof=[]; prev=None
 for m in ms:
  qs=[q(f,m) for f in xs]
  E=sum(1-x for x in qs)
  var=sum(x*(1-x) for x in qs)
  pair=0.0
  for i in range(n):
   for j in range(i+1,n):
    pair+=q(xs[i]+xs[j],m)-qs[i]*qs[j]
  var+=2*pair
  prof.append((m,r12(E),r12(var),r12(math.sqrt(max(var,0))),r12(E/n) if n else 0.0,r12(E/m),
   0.0 if prev is None else r12(E-prev)))
  prev=E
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ((1, 1.000000000016, 2.03e-09, 4.5053723e-05, 0.01, 1.000000000016, 0.0), (2, 1.981183731618, 0.018462218454, 0.135875746379, 0.019811837316, 0.990591865809, 0.981183731602), (3, 2.944165028261, 0.053945095447, 0.23226083494, 0.029441650283, 0.981388342754, 0.962981296643), (5, 4.817854050699, 0.170585822411, 0.413020365612, 0.048178540507, 0.96357081014, 1.873689022437), (10, 9.222032628366, 0.673379149193, 0.820596824996, 0.092220326284, 0.922203262837, 4.404178577667), (25, 20.505296675227, 3.072105359875, 1.752742239999, 0.205052966752, 0.820211867009, 11.283264046861), (50, 34.991671751016, 7.095932995654, 2.663819249809, 0.34991671751, 0.69983343502, 14.486375075789), (89, 51.501033418408, 10.718855944873, 3.273966393363, 0.515010334184, 0.578663296836, 16.509361667391), (178, 75.662849959383, 10.929417116769, 3.305966895897, 0.756628499594, 0.425072190783, 24.161816540975), (267, 90.31769985374, 6.457550555806, 2.541171099278, 0.903176998537, 0.338268538778, 14.654849894357), (356, 100.0, 0.0, 0.0, 1.0, 0.280898876404, 9.68230014626)), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-rarefaction inventory")
 if any("identifier-rarefaction" in t for t in md_texts): p.append("md identifier-rarefaction anchor divergence")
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
  self.assertTrue(problems(src,["identifier-rarefaction"]))
if __name__=="__main__": unittest.main()
