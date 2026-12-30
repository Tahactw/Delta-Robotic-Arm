import ast,collections,math,os,unittest
# Distinct case-sensitively; modal/antimodal frequency values.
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
 c=collections.Counter(freq.values())
 if n:
  cmax=max(c.values()); cmin=min(c.values())
  modal=sorted(v for v,k in c.items() if k==cmax); anti=sorted(v for v,k in c.items() if k==cmin)
  m=modal[0]; a=anti[0]; cm=c[m]; ca=c[a]
 else:
  modal=[]; anti=[]; m=0; a=0; cm=0; ca=0
 ratio=lambda x,d: r12(x/d) if d else 0.0
 bands=[sorted(i for i,k in freq.items() if k<m),
  sorted(i for i,k in freq.items() if k==m),
  sorted(i for i,k in freq.items() if k>m),
  sorted(i for i,k in freq.items() if k==a)] if n else [[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  r12(mu),r12(med),r12(s),modal,anti,m,a,cm,ca,len(modal),len(anti),
  ratio(cm,n),ratio(ca,n),r12(m-mu),r12(m-med),r12(a-mu),
  ratio(m,a),ratio(m,mu),ratio(a,mu),ratio(cm,ca),ratio(m-a,mu),ratio(m,mu+med),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, 3.829673615336, [1], [6, 11, 15, 23], 1, 6, 32, 1, 1, 4, 0.32, 0.01, -2.56, -1.0, 2.44, 0.166666666667, 0.280898876404, 1.685393258427, 32.0, -1.404494382022, 0.179856115108, (0, 32, 68, 1), ([], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', '_', 'add_argument', 'append', 'args', 'artifacts', 'base', 'bool', 'cases', 'check', 'contract', 'copytree', 'documented', 'dst', 'encoding', 'error', 'errors', 'expect_error', 'failures', 'findall', 'help', 'int', 'is_file', 'json', 'list', 'lower', 'main', 'missing', 'name', 'needle', 'ok', 'parents', 'parser', 'parts', 'path', 'plugin', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 'run_sh', 's', 'sdf', 'search', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'systems', 'target', 'text', 'tmp', 'tuple', 'warning', 'warnings', 'work'], ['read']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-mode inventory")
 if any("identifier-mode" in t for t in md_texts): p.append("md identifier-mode anchor divergence")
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
  self.assertTrue(problems(src,["identifier-mode"]))
if __name__=="__main__": unittest.main()
