import ast,collections,math,os,unittest
# Distinct case-sensitively; richness estimators.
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
 F=collections.Counter(freq.values()); F1=F.get(1,0); F2=F.get(2,0); F3=F.get(3,0)
 chao_bc=n+F1*(F1-1)/(2*(F2+1)) if n else 0.0
 chao=(n+F1*F1/(2*F2)) if F2 else chao_bc
 jack1=n+F1*(N-1)/N if N else 0.0
 jack2=n+F1*(2*N-3)/N-F2*(N-2)**2/(N*(N-1)) if N>1 else 0.0
 C=1-F1/N if N else 0.0
 rare=[f for f in freq.values() if f<=10]; S_rare=len(rare); S_abund=n-S_rare; N_rare=sum(rare)
 C_ace=1-F1/N_rare if N_rare else 0.0
 if C_ace and N_rare>1:
  gamma2=max(S_rare/C_ace*sum(k*(k-1)*F.get(k,0) for k in range(1,11))/(N_rare*(N_rare-1))-1,0)
  ace=S_abund+S_rare/C_ace+F1/C_ace*gamma2
 else:
  gamma2=0.0; ace=0.0
 ratio=lambda x,den: r12(x/den) if den else 0.0
 bands=[sorted(i for i,k in freq.items() if k>mu),
  sorted(i for i,k in freq.items() if k*n==N),
  sorted(i for i,k in freq.items() if k<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  r12(chao),r12(chao_bc),r12(jack1),r12(jack2),r12(C),r12(ace),
  S_rare,S_abund,N_rare,r12(C_ace),r12(gamma2),F1,F2,F3,
  r12(mu),r12(med),r12(s),ratio(chao,n),ratio(chao_bc,n),ratio(jack1,n),ratio(jack2,n),
  ratio(ace,n),ratio(F1,n),ratio(F2,n),ratio(chao-n,n),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(F.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 122.260869565217, 120.666666666667, 131.910112359551, 140.923975312549, 0.910112359551, 125.220667247128, 93, 7, 249, 0.871485943775, 0.3133640553, 32, 23, 14, 3.56, 2.0, 3.829673615336, 1.222608695652, 1.206666666667, 1.319101123596, 1.409239753125, 1.252206672471, 0.32, 0.23, 0.222608695652, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-richness inventory")
 if any("identifier-richness" in t for t in md_texts): p.append("md identifier-richness anchor divergence")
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
  self.assertTrue(problems(src,["identifier-richness"]))
if __name__=="__main__": unittest.main()
