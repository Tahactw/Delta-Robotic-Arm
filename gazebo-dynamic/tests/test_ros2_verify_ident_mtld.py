import ast,collections,math,os,unittest
# Distinct case-sensitively; MTLD/MATTR/HD-D.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def mtld(seq,N):
 r12=lambda v: round(v,12); full=[]; types=set(); t=0
 for tok in seq:
  types.add(tok); t+=1
  if t>0 and len(types)/t<=0.72:
   full.append(t); t=0; types=set()
 partial=(1-len(types)/t)/(1-0.72) if t>0 else 0.0
 total=len(full)+partial
 val=N/total if N and total else 0.0
 return (len(full),full,
  r12(sum(full)/len(full)) if full else 0.0,
  r12(min(full)) if full else 0.0,r12(max(full)) if full else 0.0,
  t,len(types),r12(len(types)/t) if t else 0.0,r12(partial),r12(total),r12(val)),val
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
 fwd,fv=mtld(x,N); bwd,bv=mtld(x[::-1],N)
 mt=(fwd,bwd,r12((fv+bv)/2),r12(abs(fv-bv)),r12(bv/fv) if fv else 0.0)
 mattr=[]
 for w in (10,25,50,100):
  if w<=N:
   vals=[len(set(x[i:i+w]))/w for i in range(N-w+1)]
   mattr.append((w,len(vals),r12(sum(vals)/len(vals)),r12(min(vals)),r12(max(vals)),r12(med7(sorted(vals)))))
  else: mattr.append((w,0,0.0,0.0,0.0,0.0))
 m10=mattr[0][2]; m100=mattr[3][2]
 # exact means for diff/ratio
 def meanw(w):
  if w>N: return 0.0
  vals=[len(set(x[i:i+w]))/w for i in range(N-w+1)]; return sum(vals)/len(vals)
 mat=(mattr,r12(meanw(10)-meanw(100)),r12(meanw(100)/meanw(10)) if meanw(10) else 0.0)
 sz=min(42,N); denom=math.comb(N,sz) if sz else 0
 p={}
 for name,f in freq.items():
  if sz==0: p[name]=0.0
  elif N-f<sz: p[name]=1.0
  else: p[name]=1-math.comb(N-f,sz)/denom
 psum=sum(p.values()); hdd=psum/sz if sz else 0.0
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,p[v]) for v in elig]
 agg=(len(E),summ([v for _,v in E]))
 pbands=[sorted(v for v,q in E if 0<=q<0.25),sorted(v for v,q in E if 0.25<=q<0.5),
  sorted(v for v,q in E if 0.5<=q<0.75),sorted(v for v,q in E if 0.75<=q<=1.0)]
 agg2=(tuple(len(v) for v in pbands),tuple(pbands),
  [(v,freq[v],r12(q)) for v,q in sorted(E,key=lambda vq:(-vq[1],vq[0]))[:10]],
  [(v,freq[v],r12(q)) for v,q in sorted(E,key=lambda vq:(vq[1],vq[0]))[:10]])
 hd=(sz,r12(psum),r12(hdd),agg,agg2)
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  mt,mat,hd,r12(n/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ((25, [3, 17, 5, 6, 9, 19, 17, 20, 3, 19, 21, 3, 14, 17, 9, 6, 3, 28, 25, 21, 28, 10, 27, 7, 13], 14.0, 3, 28, 6, 6, 1.0, 0.0, 25.0, 14.24), (25, [10, 6, 13, 17, 31, 19, 27, 27, 3, 16, 6, 6, 5, 28, 3, 10, 16, 19, 9, 17, 20, 14, 10, 3, 13], 13.92, 3, 31, 8, 7, 0.875, 0.446428571429, 25.446428571429, 13.990175438596), 14.115087719298, 0.249824561404, 0.982456140351), ([(10, 347, 0.800576368876, 0.4, 1.0, 0.8), (25, 332, 0.646024096386, 0.28, 0.84, 0.64), (50, 307, 0.524820846906, 0.4, 0.68, 0.52), (100, 257, 0.415680933852, 0.31, 0.53, 0.42)], 0.384895435024, 0.519227084401), (42, 30.799456918067, 0.733320402811, (45, (0.486902176031, 0.396145022865, 0.314595476113, 0.949557855898)), ((0, 31, 7, 7), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'main', 'missing', 'name', 'needle', 'parser', 'published', 'rcl_hits', 're', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['Path', 'list', 'ok', 'path', 'print', 'read', 'sorted'], ['REQUIRED', 'append', 'errors', 'rel', 'root', 'str', 'warnings']), [('errors', 23, 0.949557855898), ('append', 16, 0.871924793884), ('rel', 16, 0.871924793884), ('root', 15, 0.853934296704), ('str', 13, 0.810250460788), ('warnings', 13, 0.810250460788), ('REQUIRED', 11, 0.753901653294), ('ok', 9, 0.681330244799), ('sorted', 9, 0.681330244799), ('Path', 8, 0.637591258791)], [('_', 3, 0.314595476113), ('bool', 3, 0.314595476113), ('documented', 3, 0.314595476113), ('dst', 3, 0.314595476113), ('findall', 3, 0.314595476113), ('needle', 3, 0.314595476113), ('published', 3, 0.314595476113), ('read_text', 3, 0.314595476113), ('replace', 3, 0.314595476113), ('self_test', 3, 0.314595476113)])), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-mtld inventory")
 if any("identifier-mtld" in t for t in md_texts): p.append("md identifier-mtld anchor divergence")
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
  self.assertTrue(problems(src,["identifier-mtld"]))
if __name__=="__main__": unittest.main()
