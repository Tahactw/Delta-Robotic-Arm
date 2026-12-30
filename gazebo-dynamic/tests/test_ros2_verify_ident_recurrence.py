import ast,collections,math,os,unittest
# Distinct case-sensitively; recurrence quantification.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def runs(flags):
 out=[]; cur=0
 for f in flags:
  if f: cur+=1
  else:
   if cur>=2: out.append(cur)
   cur=0
 if cur>=2: out.append(cur)
 return out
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
 RP=sum(f*f for f in freq.values()); off=RP-N
 exp=sum((f/N)**2 for f in freq.values()) if N else 0.0
 rr=RP/N**2 if N else 0.0
 base=(RP,r12(rr),off,r12(off/(N*(N-1))) if N>=2 else 0.0,r12(exp),r12(rr/exp) if exp else 0.0)
 diag=[]
 for d in range(-(N-1),N):
  if d==0: continue
  flags=[x[i]==x[i+d] for i in range(N) if 0<=i+d<N]
  diag+=runs(flags)
 ddist=sorted(collections.Counter(diag).items())
 dpts=sum(diag); Lmax=max(diag) if diag else 0
 entr=-sum((c/len(diag))*math.log(c/len(diag)) for _,c in ddist) if diag else 0.0
 diaginfo=(ddist,len(diag),dpts,r12(dpts/off) if off else 0.0,
  r12(dpts/len(diag)) if diag else 0.0,Lmax,r12(1/Lmax) if Lmax else 0.0,r12(entr))
 vert=[]
 for j in range(N):
  vert+=runs([x[i]==x[j] and i!=j for i in range(N)])
 vdist=sorted(collections.Counter(vert).items()); vpts=sum(vert)
 vertinfo=(vdist,len(vert),vpts,r12(vpts/off) if off else 0.0,
  r12(vpts/len(vert)) if vert else 0.0,max(vert) if vert else 0)
 lags=[]
 for d in range(1,21):
  if d<N:
   c=sum(1 for i in range(N-d) if x[i]==x[i+d]); lags.append((d,c,r12(c/(N-d))))
 if lags:
  rates=[c/(N-d) for d,c,_ in lags]
  laginfo=(lags,lags[rates.index(max(rates))][0],lags[rates.index(min(rates))][0])
 else: laginfo=([],None,None)
 share={name:(f*f/RP if RP else 0.0) for name,f in freq.items()}
 detail=sorted((name,freq[name],freq[name]**2,r12(share[name])) for name in freq)
 single=sorted(v for v,f in freq.items() if f==1)
 two=sorted(v for v,f in freq.items() if f==2)
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,share[v]) for v in elig]
 esum=sum(freq[v]**2 for v in elig)
 agg=(len(E),esum,r12(esum/RP) if RP else 0.0,summ([sh for _,sh in E]))
 sbands=[sorted(v for v,sh in E if sh<0.01),sorted(v for v,sh in E if 0.01<=sh<0.05),
  sorted(v for v,sh in E if 0.05<=sh<0.10),sorted(v for v,sh in E if sh>=0.10)]
 agg2=(tuple(len(v) for v in sbands),tuple(sbands),
  [(v,freq[v],r12(sh)) for v,sh in sorted(E,key=lambda vs:(-vs[1],vs[0]))[:10]],
  [(v,freq[v],r12(sh)) for v,sh in sorted(E,key=lambda vs:(vs[1],vs[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  base,diaginfo,vertinfo,laginfo,detail,(single,len(single),two,len(two),elig,len(elig)),agg,agg2,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (2734, 0.021572402474, 2378, 0.018816268397, 0.021572402474, 1.0), ([(2, 178), (3, 52), (4, 4)], 234, 528, 0.222035323802, 2.25641025641, 4, 0.25, 0.611871018081), ([(2, 63), (3, 10)], 73, 156, 0.065601345669, 2.13698630137, 3), ([(1, 8, 0.022535211268), (2, 26, 0.073446327684), (3, 20, 0.056657223796), (4, 26, 0.073863636364), (5, 19, 0.054131054131), (6, 22, 0.062857142857), (7, 19, 0.054441260745), (8, 12, 0.034482758621), (9, 16, 0.046109510086), (10, 11, 0.031791907514), (11, 15, 0.04347826087), (12, 8, 0.023255813953), (13, 11, 0.032069970845), (14, 6, 0.017543859649), (15, 20, 0.058651026393), (16, 8, 0.023529411765), (17, 23, 0.06784660767), (18, 5, 0.014792899408), (19, 13, 0.038575667656), (20, 2, 0.005952380952)], 4, 20), [('ArgumentParser', 1, 1, 0.000365764448), ('EXPECTED_PUBLISH', 5, 25, 0.009144111192), ('EXPECTED_SUBSCRIBE', 4, 16, 0.005852231163), ('JSONDecodeError', 1, 1, 0.000365764448), ('OSError', 1, 1, 0.000365764448), ('Path', 8, 64, 0.023408924653), ('REQUIRED', 11, 121, 0.044257498171), ('ROS2_ARTIFACT_NAMES', 2, 4, 0.001463057791), ('ROS2_ARTIFACT_SUFFIXES', 2, 4, 0.001463057791), ('TemporaryDirectory', 1, 1, 0.000365764448), ('_', 3, 9, 0.003291880029), ('__doc__', 1, 1, 0.000365764448), ('__file__', 1, 1, 0.000365764448), ('__name__', 1, 1, 0.000365764448), ('action', 1, 1, 0.000365764448), ('add_argument', 2, 4, 0.001463057791), ('any', 1, 1, 0.000365764448), ('append', 16, 256, 0.09363569861), ('argparse', 1, 1, 0.000365764448), ('args', 4, 16, 0.005852231163), ('artifacts', 4, 16, 0.005852231163), ('base', 5, 25, 0.009144111192), ('bool', 3, 9, 0.003291880029), ('cases', 2, 4, 0.001463057791), ('check', 5, 25, 0.009144111192), ('contract', 2, 4, 0.001463057791), ('copyfile', 1, 1, 0.000365764448), ('copytree', 2, 4, 0.001463057791), ('default', 1, 1, 0.000365764448), ('description', 1, 1, 0.000365764448), ('documented', 3, 9, 0.003291880029), ('dst', 3, 9, 0.003291880029), ('encoding', 2, 4, 0.001463057791), ('endswith', 1, 1, 0.000365764448), ('error', 2, 4, 0.001463057791), ('errors', 23, 529, 0.193489392831), ('exc', 1, 1, 0.000365764448), ('exist_ok', 1, 1, 0.000365764448), ('exit', 1, 1, 0.000365764448), ('expect_error', 2, 4, 0.001463057791), ('failures', 5, 25, 0.009144111192), ('findall', 3, 9, 0.003291880029), ('get', 1, 1, 0.000365764448), ('help', 2, 4, 0.001463057791), ('int', 2, 4, 0.001463057791), ('is_file', 2, 4, 0.001463057791), ('json', 2, 4, 0.001463057791), ('list', 7, 49, 0.017922457937), ('loads', 1, 1, 0.000365764448), ('lower', 2, 4, 0.001463057791), ('main', 5, 25, 0.009144111192), ('missing', 4, 16, 0.005852231163), ('mkdir', 1, 1, 0.000365764448), ('name', 4, 16, 0.005852231163), ('needle', 3, 9, 0.003291880029), ('ok', 9, 81, 0.029626920263), ('parent', 1, 1, 0.000365764448), ('parents', 2, 4, 0.001463057791), ('parse_args', 1, 1, 0.000365764448), ('parser', 4, 16, 0.005852231163), ('parts', 2, 4, 0.001463057791), ('path', 8, 64, 0.023408924653), ('plugin', 2, 4, 0.001463057791), ('print', 7, 49, 0.017922457937), ('published', 3, 9, 0.003291880029), ('rcl_hits', 4, 16, 0.005852231163), ('re', 5, 25, 0.009144111192), ('read', 6, 36, 0.013167520117), ('read_text', 3, 9, 0.003291880029), ('rel', 16, 256, 0.09363569861), ('relative_to', 1, 1, 0.000365764448), ('replace', 3, 9, 0.003291880029), ('resolve', 1, 1, 0.000365764448), ('rglob', 1, 1, 0.000365764448), ('root', 15, 225, 0.082297000732), ('run_sh', 2, 4, 0.001463057791), ('s', 5, 25, 0.009144111192), ('sdf', 4, 16, 0.005852231163), ('search', 2, 4, 0.001463057791), ('self_test', 3, 9, 0.003291880029), ('set', 3, 9, 0.003291880029), ('shutil', 3, 9, 0.003291880029), ('sorted', 9, 81, 0.029626920263), ('startswith', 1, 1, 0.000365764448), ('str', 13, 169, 0.061814191661), ('subscribed', 3, 9, 0.003291880029), ('suffix', 1, 1, 0.000365764448), ('sys', 1, 1, 0.000365764448), ('systems', 2, 4, 0.001463057791), ('target', 3, 9, 0.003291880029), ('tempfile', 1, 1, 0.000365764448), ('text', 2, 4, 0.001463057791), ('tmp', 4, 16, 0.005852231163), ('tuple', 2, 4, 0.001463057791), ('type', 1, 1, 0.000365764448), ('unlink', 1, 1, 0.000365764448), ('warning', 2, 4, 0.001463057791), ('warnings', 13, 169, 0.061814191661), ('work', 4, 16, 0.005852231163), ('write_text', 1, 1, 0.000365764448)], (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 32, ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], 23, ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], 45), (45, 2610, 0.954645208486, (0.021214337966, 0.005852231163, 0.003291880029, 0.193489392831)), ((31, 8, 5, 1), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'main', 'missing', 'name', 'needle', 'parser', 'published', 'rcl_hits', 're', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['Path', 'REQUIRED', 'list', 'ok', 'path', 'print', 'read', 'sorted'], ['append', 'rel', 'root', 'str', 'warnings'], ['errors']), [('errors', 23, 0.193489392831), ('append', 16, 0.09363569861), ('rel', 16, 0.09363569861), ('root', 15, 0.082297000732), ('str', 13, 0.061814191661), ('warnings', 13, 0.061814191661), ('REQUIRED', 11, 0.044257498171), ('ok', 9, 0.029626920263), ('sorted', 9, 0.029626920263), ('Path', 8, 0.023408924653)], [('_', 3, 0.003291880029), ('bool', 3, 0.003291880029), ('documented', 3, 0.003291880029), ('dst', 3, 0.003291880029), ('findall', 3, 0.003291880029), ('needle', 3, 0.003291880029), ('published', 3, 0.003291880029), ('read_text', 3, 0.003291880029), ('replace', 3, 0.003291880029), ('self_test', 3, 0.003291880029)]), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-recurrence inventory")
 if any("identifier-recurrence" in t for t in md_texts): p.append("md identifier-recurrence anchor divergence")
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
  self.assertTrue(problems(src,["identifier-recurrence"]))
if __name__=="__main__": unittest.main()
