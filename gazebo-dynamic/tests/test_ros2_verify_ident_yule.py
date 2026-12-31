import ast,collections,math,os,unittest
# Distinct case-sensitively; Yule lexical diversity.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def inventory(src_text):
 occ=[]
 for node in ast.walk(ast.parse(src_text)):
  name=None
  if isinstance(node,ast.Name): name=node.id
  elif isinstance(node,ast.arg): name=node.arg
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): name=node.name
  elif isinstance(node,ast.Attribute): name=node.attr
  elif isinstance(node,ast.keyword) and node.arg: name=node.arg
  if name is not None: occ.append((node.lineno,node.col_offset,len(occ),name))
 x=[o[3] for o in sorted(occ)]
 freq=collections.Counter(x); n=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 Vk=collections.Counter(freq.values())
 lnN=math.log(N) if N>0 else 0.0; lnn=math.log(n) if n>0 else 0.0
 sq=sum(k*k*v for k,v in Vk.items())
 TTR=n/N if N else 0.0
 C=lnn/lnN if lnN else 0.0
 R=n/math.sqrt(N) if N else 0.0
 Rc=n/math.sqrt(2*N) if N else 0.0
 U=lnN**2/(lnN-lnn) if lnN-lnn else 0.0
 a2=(lnN-lnn)/lnN**2 if lnN else 0.0
 S=math.log(lnn)/math.log(lnN) if lnn>0 and lnN>1 else 0.0
 K=10**4*(sq-N)/N**2 if N else 0.0
 idx=tuple(r12(v) for v in (TTR,C,R,Rc,U,a2,S,K,1/K if K else 0.0,
  (N-n)/N if N else 0.0,Vk.get(1,0)/n if n else 0.0,Vk.get(1,0)/N if N else 0.0,
  Vk.get(2,0)/n if n else 0.0))
 pairs=tuple(r12(v) for v in (C-TTR,R-TTR,U-R,S-C,C/S if S else 0.0,
  TTR/C if C else 0.0,a2*U,K/10**4))
 spectrum=[(k,Vk[k],r12(Vk[k]/n) if n else 0.0,r12(k*Vk[k]/N) if N else 0.0,
  r12(k*k*Vk[k]/sq) if sq else 0.0) for k in sorted(Vk)]
 c={name:(f*f/sq if sq else 0.0) for name,f in freq.items()}
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,c[v]) for v in elig]
 agg=(len(E),summ([v for _,v in E]))
 cbands=[sorted(v for v,p in E if 0<=p<0.001),sorted(v for v,p in E if 0.001<=p<0.01),
  sorted(v for v,p in E if 0.01<=p<0.05),sorted(v for v,p in E if 0.05<=p<=1.0)]
 agg2=(tuple(len(v) for v in cbands),tuple(cbands),
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(-vp[1],vp[0]))[:10]],
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(vp[1],vp[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  idx,pairs,spectrum,agg,agg2,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (0.280898876404, 0.783867997252, 5.299989400032, 3.747658444979, 27.182141728942, 0.036788859758, 0.862475048427, 187.634137103901, 0.005329520606, 0.719101123596, 0.32, 0.089887640449, 0.23), (0.502969120848, 5.019090523627, 21.88215232891, 0.078607051175, 0.908858753285, 0.358349718816, 1.0, 0.01876341371), [(1, 32, 0.32, 0.089887640449, 0.011704462326), (2, 23, 0.23, 0.129213483146, 0.033650329188), (3, 14, 0.14, 0.11797752809, 0.04608632041), (4, 10, 0.1, 0.112359550562, 0.058522311631), (5, 7, 0.07, 0.098314606742, 0.064008778347), (6, 1, 0.01, 0.016853932584, 0.013167520117), (7, 2, 0.02, 0.039325842697, 0.035844915874), (8, 2, 0.02, 0.044943820225, 0.046817849305), (9, 2, 0.02, 0.050561797753, 0.059253840527), (11, 1, 0.01, 0.030898876404, 0.044257498171), (13, 2, 0.02, 0.073033707865, 0.123628383321), (15, 1, 0.01, 0.042134831461, 0.082297000732), (16, 2, 0.02, 0.089887640449, 0.18727139722), (23, 1, 0.01, 0.064606741573, 0.193489392831)], (45, (0.021214337966, 0.005852231163, 0.003291880029, 0.193489392831)), ((0, 31, 8, 6), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'main', 'missing', 'name', 'needle', 'parser', 'published', 'rcl_hits', 're', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['Path', 'REQUIRED', 'list', 'ok', 'path', 'print', 'read', 'sorted'], ['append', 'errors', 'rel', 'root', 'str', 'warnings']), [('errors', 23, 0.193489392831), ('append', 16, 0.09363569861), ('rel', 16, 0.09363569861), ('root', 15, 0.082297000732), ('str', 13, 0.061814191661), ('warnings', 13, 0.061814191661), ('REQUIRED', 11, 0.044257498171), ('ok', 9, 0.029626920263), ('sorted', 9, 0.029626920263), ('Path', 8, 0.023408924653)], [('_', 3, 0.003291880029), ('bool', 3, 0.003291880029), ('documented', 3, 0.003291880029), ('dst', 3, 0.003291880029), ('findall', 3, 0.003291880029), ('needle', 3, 0.003291880029), ('published', 3, 0.003291880029), ('read_text', 3, 0.003291880029), ('replace', 3, 0.003291880029), ('self_test', 3, 0.003291880029)]), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-yule inventory")
 if any("identifier-yule" in t for t in md_texts): p.append("md identifier-yule anchor divergence")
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
  self.assertTrue(problems(src,["identifier-yule"]))
if __name__=="__main__": unittest.main()
