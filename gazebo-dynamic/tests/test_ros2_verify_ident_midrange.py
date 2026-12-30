import ast,collections,math,os,unittest
# Distinct case-sensitively; midrange/range/half-range.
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, 3.829673615336, 1, 23, 12.0, 22, 11.0, 8.44, 10.0, 6.179775280899, 3.370786516854, 3.089887640449, 0.916666666667, 2.158273381295, -7.44, 14.56, 1.0, 23.0, (94, 0, 6, 12, 88), (['ArgumentParser', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'JSONDecodeError', 'OSError', 'Path', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'args', 'artifacts', 'base', 'bool', 'cases', 'check', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'failures', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'list', 'loads', 'lower', 'main', 'missing', 'mkdir', 'name', 'needle', 'ok', 'parent', 'parents', 'parse_args', 'parser', 'parts', 'path', 'plugin', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 's', 'sdf', 'search', 'self_test', 'set', 'shutil', 'sorted', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tmp', 'tuple', 'type', 'unlink', 'warning', 'work', 'write_text'], [], ['append', 'errors', 'rel', 'root', 'str', 'warnings'], ['Path', 'REQUIRED', 'append', 'list', 'ok', 'path', 'print', 'rel', 'root', 'sorted', 'str', 'warnings'], ['ArgumentParser', 'EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'args', 'artifacts', 'base', 'bool', 'cases', 'check', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'errors', 'exc', 'exist_ok', 'exit', 'expect_error', 'failures', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'main', 'missing', 'mkdir', 'name', 'needle', 'parent', 'parents', 'parse_args', 'parser', 'parts', 'plugin', 'published', 'rcl_hits', 're', 'read', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 's', 'sdf', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tmp', 'tuple', 'type', 'unlink', 'warning', 'work', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-midrange inventory")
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
