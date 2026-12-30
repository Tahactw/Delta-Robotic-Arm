import ast,collections,math,os,unittest
# Distinct case-sensitively; unbiased PWMs and L-moments.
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, 3.829673615336, 3.56, 2.626666666667, 2.173335394764, 1.886052700368, 3.56, 1.693333333333, 0.840012368584, 0.480992164438, 0.475655430712, 0.496070296408, 0.28405049081, 0.475655430712, 0.235958530501, 0.13511015855, 1.866666666667, 5.253333333333, (32, 37, 17, 14), (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', '_', 'add_argument', 'bool', 'cases', 'contract', 'copytree', 'documented', 'dst', 'encoding', 'error', 'expect_error', 'findall', 'help', 'int', 'is_file', 'json', 'lower', 'needle', 'parents', 'parts', 'plugin', 'published', 'read_text', 'replace', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'subscribed', 'systems', 'target', 'text', 'tuple', 'warning'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'args', 'artifacts', 'base', 'check', 'failures', 'main', 'missing', 'name', 'parser', 'rcl_hits', 're', 's', 'sdf', 'tmp', 'work'], ['Path', 'REQUIRED', 'append', 'errors', 'list', 'ok', 'path', 'print', 'read', 'rel', 'root', 'sorted', 'str', 'warnings']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-lmoment inventory")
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
