import ast,collections,math,os,unittest
# Distinct case-sensitively; harmonic/geometric/quadratic/contraharmonic means.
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
 mu=N/n if n else 0.0
 H=n/sum(1/f for f in freq.values()) if n else 0.0
 G=math.exp(sum(math.log(f) for f in freq.values())/n) if n else 0.0
 Q=math.sqrt(sum(f*f for f in freq.values())/n) if n else 0.0
 C=sum(f*f for f in freq.values())/N if N else 0.0
 med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 ratio=lambda a,b: r12(a/b) if b else 0.0
 bands=[sorted(i for i,c in freq.items() if c<H),
  sorted(i for i,c in freq.items() if H<=c<G),
  sorted(i for i,c in freq.items() if G<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<Q),
  sorted(i for i,c in freq.items() if c>=Q)] if n else [[],[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(H),r12(G),r12(mu),r12(med),r12(Q),r12(C),r12(s),
  (ratio(H,mu),ratio(G,mu),ratio(med,mu),ratio(Q,mu),ratio(C,mu),ratio(H,G),ratio(G,med)),
  tuple(len(b) for b in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 1.87016667065, 2.449916495413, 3.56, 2.0, 5.228766584961, 7.679775280899, 3.829673615336, (0.525327716475, 0.688178790846, 0.561797752809, 1.468754658697, 2.157240247444, 0.763359352921, 1.224958247706), (32, 23, 14, 17, 14), (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], ['_', 'bool', 'documented', 'dst', 'findall', 'needle', 'published', 'read_text', 'replace', 'self_test', 'set', 'shutil', 'subscribed', 'target'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'args', 'artifacts', 'base', 'check', 'failures', 'main', 'missing', 'name', 'parser', 'rcl_hits', 're', 's', 'sdf', 'tmp', 'work'], ['Path', 'REQUIRED', 'append', 'errors', 'list', 'ok', 'path', 'print', 'read', 'rel', 'root', 'sorted', 'str', 'warnings']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-harmonic inventory")
 if any("identifier-harmonic" in t for t in md_texts): p.append("md identifier-harmonic anchor divergence")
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
  self.assertTrue(problems(src,["identifier-harmonic"]))
if __name__=="__main__": unittest.main()
