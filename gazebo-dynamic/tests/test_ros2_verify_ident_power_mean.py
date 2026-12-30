import ast,collections,math,os,unittest
# Distinct case-sensitively; power (generalized) means M(p).
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, 3.829673615336, (1.410630883029, 1.573889329483, 1.87016667065, 2.11031319013, 2.449916495413, 2.924869137033, 3.56, 5.228766584961, 7.044075635923), (0.396244630064, 0.442103744237, 0.525327716475, 0.592784603969, 0.688178790846, 0.821592454223, 1.0, 1.468754658697, 1.978672931439), (0.163258446454, 0.296277341166, 0.24014651948, 0.339603305283, 0.47495264162, 0.635130862967, 1.668766584961, 1.815309050962), 5.633444752893, (32, 23, 14, 17, 14), (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], ['_', 'bool', 'documented', 'dst', 'findall', 'needle', 'published', 'read_text', 'replace', 'self_test', 'set', 'shutil', 'subscribed', 'target'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'args', 'artifacts', 'base', 'check', 'failures', 'main', 'missing', 'name', 'parser', 'rcl_hits', 're', 's', 'sdf', 'tmp', 'work'], ['Path', 'REQUIRED', 'append', 'errors', 'list', 'ok', 'path', 'print', 'read', 'rel', 'root', 'sorted', 'str', 'warnings']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-power-mean inventory")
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
