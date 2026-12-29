import ast,collections,math,os,unittest
# Distinct case-sensitively; Fisher log-series.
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
 freq=collections.Counter(x); V=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/V if V else 0.0; med=med7(xs) if V else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/V) if V else 0.0
 Vk=collections.Counter(freq.values()); V1=Vk.get(1,0); V2=Vk.get(2,0)
 if 0<V<N:
  lo,hi=1e-12,1e12
  for _ in range(200):
   mid=(lo+hi)/2
   if mid*math.log(1+N/mid)<V: lo=mid
   else: hi=mid
  alpha=(lo+hi)/2
 else: alpha=0.0
 Vhat=alpha*math.log(1+N/alpha) if alpha else 0.0
 xv=N/(N+alpha) if N+alpha else 0.0
 fisher=tuple(r12(v) for v in (alpha,alpha/N if N else 0.0,alpha/V if V else 0.0,
  Vhat,V-Vhat,xv,1-xv,-math.log(1-xv) if xv<1 else 0.0,V/alpha if alpha else 0.0))
 spectrum=[]; chi=0.0; esum=0.0
 for k in range(1,11):
  E=alpha*xv**k/k if alpha else 0.0; esum+=E; obs=Vk.get(k,0)
  c=(obs-E)**2/E if E else 0.0; chi+=c
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(E),r12(obs-E),r12(obs/E) if E else 0.0,r12(c)))
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 Egt=Vhat-esum; cgt=(gt-Egt)**2/Egt if Egt else 0.0; chi+=cgt
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12(Egt),r12(gt-Egt),r12(gt/Egt) if Egt else 0.0,r12(cgt)))
 chao=V+V1**2/(2*V2) if V2 else 0.0
 chaobc=V+V1*(V1-1)/(2*(V2+1))
 cover=tuple(r12(v) for v in (1-V1/N if N else 0.0,V1/N if N else 0.0,chao,chaobc,
  chao-V if chao else 0.0,chaobc-V,chao/V if V and chao else 0.0,chaobc/V if V else 0.0))
 def tail(f):
  total=0.0
  for k in range(f,10001):
   term=alpha*xv**k/k if alpha else 0.0
   if term<1e-15: break
   total+=term
  return total
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; Ef=alpha*xv**f/f if alpha else 0.0; T=tail(f)
  ts=T/V if V else 0.0; nl=-math.log10(ts) if ts>0 else 0.0
  detail.append((v,f,r12(Ef),Vk.get(f,0),r12(Vk.get(f,0)/Ef) if Ef else 0.0,
   r12(T),r12(ts),r12(nl)))
  E.append((v,ts,nl))
 agg=(len(E),summ([ts for _,ts,_ in E]),summ([nl for _,_,nl in E]))
 tb=[sorted(v for v,ts,_ in E if 0<=ts<0.001),sorted(v for v,ts,_ in E if 0.001<=ts<0.01),
  sorted(v for v,ts,_ in E if 0.01<=ts<0.05),sorted(v for v,ts,_ in E if ts>=0.05)]
 agg2=(tuple(len(v) for v in tb),tuple(tb),
  [(v,freq[v],r12(ts),r12(nl)) for v,ts,nl in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,freq[v],r12(ts),r12(nl)) for v,ts,nl in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  fisher,spectrum,r12(chi),cover,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (46.219239308205, 0.129829323899, 0.462192393082, 100.0, 0.0, 0.885089436826, 0.114910563174, 2.163601164726, 2.163601164726), [(1, 32, 0.32, 0.089887640449, 40.908160489839, -8.908160489839, 0.782240013162, 1.939840911019), (2, 23, 0.23, 0.129213483146, 18.103690364776, 4.896309635224, 1.270459201222, 1.324251992877), (3, 14, 0.14, 0.11797752809, 10.682256739625, 3.317743260375, 1.310584489892, 1.030439598117), (4, 10, 0.1, 0.112359550562, 7.091064451281, 2.908935548719, 1.410225512503, 1.193319576311), (5, 7, 0.07, 0.098314606742, 5.020980993347, 1.979019006653, 1.39414987017, 0.780030084536), (6, 1, 0.01, 0.016853932584, 3.703347699764, -2.703347699764, 0.270025955182, 1.973373654946), (7, 2, 0.02, 0.039325842697, 2.809537654248, -0.809537654248, 0.711860898883, 0.233259452015), (8, 2, 0.02, 0.044943820225, 2.175855587623, -0.175855587623, 0.919178649253, 0.014212886128), (9, 2, 0.02, 0.050561797753, 1.71184604148, 0.28815395852, 1.168329365806, 0.048504773092), (10, 0, 0.0, 0.0, 1.363623163908, -1.363623163908, 0.0, 1.363623163908), ('>10', 7, 0.07, 0.300561797753, 6.42963681411, 0.57036318589, 1.088708460894, 0.050596040371)], 9.951452133322, (0.910112359551, 0.089887640449, 122.260869565217, 120.666666666667, 22.260869565217, 20.666666666667, 1.222608695652, 1.206666666667), [('EXPECTED_PUBLISH', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('EXPECTED_SUBSCRIBE', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('Path', 8, 2.175855587623, 2, 0.919178649253, 11.680961607121, 0.116809616071, 0.932521403501), ('REQUIRED', 11, 1.097207689261, 1, 0.911404476826, 6.42963681411, 0.064296368141, 1.191813558037), ('_', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('append', 16, 0.409729593914, 2, 4.881268108791, 2.623401485215, 0.026234014852, 1.58113523992), ('args', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('artifacts', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('base', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('bool', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('check', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('documented', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('dst', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('errors', 23, 0.121282902975, 1, 8.245185227826, 0.833831089442, 0.008338310894, 2.078921916212), ('failures', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('findall', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('list', 7, 2.809537654248, 2, 0.711860898883, 14.490499261369, 0.144904992614, 0.838916650918), ('main', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('missing', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('name', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('needle', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('ok', 9, 1.71184604148, 2, 1.168329365806, 9.505106019498, 0.095051060195, 1.022043034672), ('parser', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('path', 8, 2.175855587623, 2, 0.919178649253, 11.680961607121, 0.116809616071, 0.932521403501), ('print', 7, 2.809537654248, 2, 0.711860898883, 14.490499261369, 0.144904992614, 0.838916650918), ('published', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('rcl_hits', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('re', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('read', 6, 3.703347699764, 1, 0.270025955182, 18.193846961133, 0.181938469611, 0.74007546271), ('read_text', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('rel', 16, 0.409729593914, 2, 4.881268108791, 2.623401485215, 0.026234014852, 1.58113523992), ('replace', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('root', 15, 0.493786144078, 1, 2.02516820691, 3.117187629294, 0.031171876293, 1.506237055948), ('s', 5, 5.020980993347, 7, 1.39414987017, 23.21482795448, 0.232148279545, 0.63423453055), ('sdf', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('self_test', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('set', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('shutil', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('sorted', 9, 1.71184604148, 2, 1.168329365806, 9.505106019498, 0.095051060195, 1.022043034672), ('str', 13, 0.727298163026, 2, 2.749903824423, 4.442229433728, 0.044422294337, 1.352399014624), ('subscribed', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('target', 3, 10.682256739625, 14, 1.310584489892, 40.988149145386, 0.409881491454, 0.387341692176), ('tmp', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966), ('warnings', 13, 0.727298163026, 2, 2.749903824423, 4.442229433728, 0.044422294337, 1.352399014624), ('work', 4, 7.091064451281, 10, 1.410225512503, 30.305892405761, 0.303058924058, 0.518472922966)], (45, (0.256323490196, 0.303058924058, 0.008338310894, 0.409881491454), (0.71151629587, 0.518472922966, 0.387341692176, 2.078921916212)), ((0, 1, 5, 39), ([], ['errors'], ['append', 'rel', 'root', 'str', 'warnings'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'subscribed', 'target', 'tmp', 'work']), [('_', 3, 0.409881491454, 0.387341692176), ('bool', 3, 0.409881491454, 0.387341692176), ('documented', 3, 0.409881491454, 0.387341692176), ('dst', 3, 0.409881491454, 0.387341692176), ('findall', 3, 0.409881491454, 0.387341692176), ('needle', 3, 0.409881491454, 0.387341692176), ('published', 3, 0.409881491454, 0.387341692176), ('read_text', 3, 0.409881491454, 0.387341692176), ('replace', 3, 0.409881491454, 0.387341692176), ('self_test', 3, 0.409881491454, 0.387341692176)], [('errors', 23, 0.008338310894, 2.078921916212), ('append', 16, 0.026234014852, 1.58113523992), ('rel', 16, 0.026234014852, 1.58113523992), ('root', 15, 0.031171876293, 1.506237055948), ('str', 13, 0.044422294337, 1.352399014624), ('warnings', 13, 0.044422294337, 1.352399014624), ('REQUIRED', 11, 0.064296368141, 1.191813558037), ('ok', 9, 0.095051060195, 1.022043034672), ('sorted', 9, 0.095051060195, 1.022043034672), ('Path', 8, 0.116809616071, 0.932521403501)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-fisher inventory")
 if any("identifier-fisher" in t for t in md_texts): p.append("md identifier-fisher anchor divergence")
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
  self.assertTrue(problems(src,["identifier-fisher"]))
if __name__=="__main__": unittest.main()
