import ast,collections,math,os,unittest
# Distinct case-sensitively; Brunet/Honore richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def brunet(N,V,a):
 return N**(V**(-a)) if N and V else 0.0
def honore(N,V,V1):
 return 100*math.log(N)/(1-V1/V) if N>1 and V and V1<V else 0.0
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
 freq=collections.Counter(x); V=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/V if V else 0.0; med=med7(xs) if V else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/V) if V else 0.0
 Vk=collections.Counter(freq.values()); V1=Vk.get(1,0); V2=Vk.get(2,0)
 Ws=[brunet(N,V,a) for a in (0.165,0.17,0.20)]
 brun=[(a,r12(w),r12(math.log(w)) if w>0 else 0.0,r12(math.log10(w)) if w>0 else 0.0,
  r12(1/w) if w else 0.0) for a,w in zip((0.165,0.17,0.20),Ws)]
 pairs=tuple(r12(v) for v in (Ws[0]-Ws[1],Ws[1]-Ws[2],Ws[0]-Ws[2],
  Ws[1]/Ws[0] if Ws[0] else 0.0,Ws[2]/Ws[1] if Ws[1] else 0.0,Ws[2]/Ws[0] if Ws[0] else 0.0))
 Rln=honore(N,V,V1)
 R10=100*math.log10(N)/(1-V1/V) if N>1 and V and V1<V else 0.0
 Rminus=honore(N,V,max(V1-1,0)); Rplus=honore(N,V,min(V1+1,V))
 hon=(V1,V2,r12(V1/V) if V else 0.0,r12(V2/V) if V else 0.0,r12((V-V1)/V) if V else 0.0,
  r12(Rln),r12(R10),r12(Rln/R10) if R10 else 0.0,
  r12(Rminus),r12(Rplus),r12(Rminus-Rln),r12(Rplus-Rln))
 spectrum=[(k,Vk.get(k,0),r12(Vk.get(k,0)/V) if V else 0.0,r12(k*Vk.get(k,0)/N) if N else 0.0)
  for k in range(1,11)]
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0))
 shares4=tuple(r12(v) for v in (V1/N if N else 0.0,2*V2/N if N else 0.0,
  (V-V1)/V if V else 0.0,(N-V1)/N if N else 0.0))
 dW=brunet(N-1,V,0.165)-Ws[0]; dR=honore(N-1,V,V1)-Rln
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[(v,freq[v],r12(dW),r12(dR)) for v in elig]
 agg=(len(elig),summ([dW]*len(elig)),summ([dR]*len(elig)))
 wb=[sorted(v for v in elig if dW<-0.01),sorted(v for v in elig if -0.01<=dW<-0.001),
  sorted(v for v in elig if -0.001<=dW<0),sorted(v for v in elig if dW>=0)]
 agg2=(tuple(len(v) for v in wb),tuple(wb),
  [(v,freq[v],r12(dW),r12(dR)) for v in sorted(elig)[:10]],
  [(v,freq[v],r12(dW),r12(dR)) for v in sorted(elig)[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  brun,pairs,hon,spectrum,shares4,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [(0.165, 15.609997204565, 2.747911555448, 1.193402825289, 0.064061510511), (0.17, 14.663500572323, 2.685361451878, 1.166237660466, 0.068196539774), (0.2, 10.369326264486, 2.338852050457, 1.015750539502, 0.096438280993)], (0.946496632242, 4.294174307837, 5.24067094008, 0.939365996045, 0.707152171021, 0.664274703486), (32, 23, 0.32, 0.23, 0.68, 863.960401595887, 375.213234996011, 2.302585092994, 851.439236355367, 876.85533296299, -12.52116524052, 12.894931367103), [(1, 32, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146), (3, 14, 0.14, 0.11797752809), (4, 10, 0.1, 0.112359550562), (5, 7, 0.07, 0.098314606742), (6, 1, 0.01, 0.016853932584), (7, 2, 0.02, 0.039325842697), (8, 2, 0.02, 0.044943820225), (9, 2, 0.02, 0.050561797753), (10, 0, 0.0, 0.0), ('>10', 7, 0.07, 0.300561797753)], (0.089887640449, 0.129213483146, 0.68, 0.910112359551), [('EXPECTED_PUBLISH', 5, -0.020524748055, -0.413667849502), ('EXPECTED_SUBSCRIBE', 4, -0.020524748055, -0.413667849502), ('Path', 8, -0.020524748055, -0.413667849502), ('REQUIRED', 11, -0.020524748055, -0.413667849502), ('_', 3, -0.020524748055, -0.413667849502), ('append', 16, -0.020524748055, -0.413667849502), ('args', 4, -0.020524748055, -0.413667849502), ('artifacts', 4, -0.020524748055, -0.413667849502), ('base', 5, -0.020524748055, -0.413667849502), ('bool', 3, -0.020524748055, -0.413667849502), ('check', 5, -0.020524748055, -0.413667849502), ('documented', 3, -0.020524748055, -0.413667849502), ('dst', 3, -0.020524748055, -0.413667849502), ('errors', 23, -0.020524748055, -0.413667849502), ('failures', 5, -0.020524748055, -0.413667849502), ('findall', 3, -0.020524748055, -0.413667849502), ('list', 7, -0.020524748055, -0.413667849502), ('main', 5, -0.020524748055, -0.413667849502), ('missing', 4, -0.020524748055, -0.413667849502), ('name', 4, -0.020524748055, -0.413667849502), ('needle', 3, -0.020524748055, -0.413667849502), ('ok', 9, -0.020524748055, -0.413667849502), ('parser', 4, -0.020524748055, -0.413667849502), ('path', 8, -0.020524748055, -0.413667849502), ('print', 7, -0.020524748055, -0.413667849502), ('published', 3, -0.020524748055, -0.413667849502), ('rcl_hits', 4, -0.020524748055, -0.413667849502), ('re', 5, -0.020524748055, -0.413667849502), ('read', 6, -0.020524748055, -0.413667849502), ('read_text', 3, -0.020524748055, -0.413667849502), ('rel', 16, -0.020524748055, -0.413667849502), ('replace', 3, -0.020524748055, -0.413667849502), ('root', 15, -0.020524748055, -0.413667849502), ('s', 5, -0.020524748055, -0.413667849502), ('sdf', 4, -0.020524748055, -0.413667849502), ('self_test', 3, -0.020524748055, -0.413667849502), ('set', 3, -0.020524748055, -0.413667849502), ('shutil', 3, -0.020524748055, -0.413667849502), ('sorted', 9, -0.020524748055, -0.413667849502), ('str', 13, -0.020524748055, -0.413667849502), ('subscribed', 3, -0.020524748055, -0.413667849502), ('target', 3, -0.020524748055, -0.413667849502), ('tmp', 4, -0.020524748055, -0.413667849502), ('warnings', 13, -0.020524748055, -0.413667849502), ('work', 4, -0.020524748055, -0.413667849502)], (45, (-0.020524748055, -0.020524748055, -0.020524748055, -0.020524748055), (-0.413667849502, -0.413667849502, -0.413667849502, -0.413667849502)), ((45, 0, 0, 0), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], [], [], []), [('EXPECTED_PUBLISH', 5, -0.020524748055, -0.413667849502), ('EXPECTED_SUBSCRIBE', 4, -0.020524748055, -0.413667849502), ('Path', 8, -0.020524748055, -0.413667849502), ('REQUIRED', 11, -0.020524748055, -0.413667849502), ('_', 3, -0.020524748055, -0.413667849502), ('append', 16, -0.020524748055, -0.413667849502), ('args', 4, -0.020524748055, -0.413667849502), ('artifacts', 4, -0.020524748055, -0.413667849502), ('base', 5, -0.020524748055, -0.413667849502), ('bool', 3, -0.020524748055, -0.413667849502)], [('EXPECTED_PUBLISH', 5, -0.020524748055, -0.413667849502), ('EXPECTED_SUBSCRIBE', 4, -0.020524748055, -0.413667849502), ('Path', 8, -0.020524748055, -0.413667849502), ('REQUIRED', 11, -0.020524748055, -0.413667849502), ('_', 3, -0.020524748055, -0.413667849502), ('append', 16, -0.020524748055, -0.413667849502), ('args', 4, -0.020524748055, -0.413667849502), ('artifacts', 4, -0.020524748055, -0.413667849502), ('base', 5, -0.020524748055, -0.413667849502), ('bool', 3, -0.020524748055, -0.413667849502)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-brunet inventory")
 if any("identifier-brunet" in t for t in md_texts): p.append("md identifier-brunet anchor divergence")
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
  self.assertTrue(problems(src,["identifier-brunet"]))
if __name__=="__main__": unittest.main()
