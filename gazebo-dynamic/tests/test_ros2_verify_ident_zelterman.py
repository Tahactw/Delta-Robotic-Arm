import ast,collections,math,os,unittest
# Distinct case-sensitively; Zelterman truncated-Poisson richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def zelt(V,V1,V2):
 lam=2*V2/V1 if V1 else 0.0; q=1-math.exp(-lam)
 return V/q if q>0 else float(V)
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
 lam=2*V2/V1 if V1 else 0.0; q=1-math.exp(-lam); Sz=zelt(V,V1,V2)
 unseen=Sz-V; e=math.exp(-lam)
 E1=Sz*lam*e; E2=Sz*(lam*lam/2)*e
 deriv=-V*e/(q*q) if q>0 else 0.0
 fam=tuple(r12(v) for v in (lam,q,Sz,unseen,
  V/Sz if Sz else 0.0,unseen/Sz if Sz else 0.0,unseen/V if V else 0.0,
  math.log(Sz) if Sz>0 else 0.0,math.log(unseen) if unseen>0 else 0.0,
  V2/V1 if V1 else 0.0,V1/V if V else 0.0,V2/V if V else 0.0,
  2*V2/N if N else 0.0,V1/N if N else 0.0,E1,E2,V1-E1,
  V1/E1 if E1 else 0.0,V2-E2,V2/E2 if E2 else 0.0,Sz*e,deriv,
  lam/Sz*deriv if Sz else 0.0))
 fam=(V1,V2)+fam
 perts=[]
 for a,b in ((V1+1,V2),(max(V1-1,0),V2),(V1,V2+1),(V1,max(V2-1,0))):
  sp=zelt(V,a,b); perts.append((r12(sp),r12(sp-Sz),r12(sp/Sz) if Sz else 0.0))
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 Sj1=V+V1*(N-1)/N if N else 0.0
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>=2 else 0.0
 Sboot=V+sum((1-f/N)**N for f in freq.values()) if N else 0.0
 gt=1-V1/N if N else 0.0
 comps=[Sc,Sbc,Sj1,Sj2,Sboot,gt,V/gt if gt>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(Sz-c),r12(Sz/c) if c else 0.0) for c in comps]
 comp=tuple(r12(v) for v in comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0
  fo=[(freq[u]-1 if u==v else freq[u]) for u in freq]
  Vo=collections.Counter(fo)
  S_occ=zelt(V,Vo.get(1,0),Vo.get(2,0))
  ft=[freq[u] for u in freq if u!=v]; Vt=collections.Counter(ft)
  S_type=zelt(V-1,Vt.get(1,0),Vt.get(2,0))
  delta=S_type-Sz; ratio=S_type/Sz if Sz else 0.0; odelta=S_occ-Sz
  detail.append((v,f,r12(p),r12(S_occ),r12(odelta),
   r12(S_occ/Sz) if Sz else 0.0,r12(S_type),r12(delta),r12(ratio)))
  E.append((v,f,delta,ratio,odelta))
 agg=(len(E),summ([d for _,_,d,_,_ in E]),summ([r for _,_,_,r,_ in E]),
  summ([o for _,_,_,_,o in E]))
 db=[sorted(v for v,_,d,_,_ in E if d<-1),
  sorted(v for v,_,d,_,_ in E if -1<=d<-0.1),
  sorted(v for v,_,d,_,_ in E if -0.1<=d<0),
  sorted(v for v,_,d,_,_ in E if 0<=d<0.1),
  sorted(v for v,_,d,_,_ in E if d>=0.1)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(v,f,r12(d),r12(r),r12(o)) for v,f,d,r,o in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,f,r12(d),r12(r),r12(o)) for v,f,d,r,o in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  fam,perts,comp,comp_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (32, 23, 1.4375, 0.762479180905, 131.151121898657, 31.151121898657, 0.762479180905, 0.237520819095, 0.311511218987, 4.876350260593, 3.438850260593, 0.71875, 0.32, 0.23, 0.129213483146, 0.089887640449, 44.77973772932, 32.185436492949, -12.77973772932, 0.714608919629, -9.185436492949, 0.714608919629, 31.151121898657, -40.855045854107, -0.447797377293), [(132.995706713492, 1.844584814835, 1.014064575187), (129.325654344387, -1.825467554271, 0.986081189945), (128.721691678887, -2.429430219771, 0.98147610036), (133.840068930991, 2.688947032334, 1.020502661307)], (122.260869565217, 120.666666666667, 131.910112359551, 140.923975312549, 115.768496894357, 0.910112359551, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(8.89025233344, 1.07271543516), (10.484455231991, 1.086887750541), (-0.758990460893, 0.994246154087), (-9.772853413892, 0.930651591454), (15.3826250043, 1.132874015099), (130.241009539107, 144.104319123216), (21.274578688781, 1.193622570089), (114.299859384173, 7.782866226547), (125.851132498626, 24.7455441888), (130.870223022253, 466.89799395922)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('Path', 8, 0.022471910112, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('REQUIRED', 11, 0.030898876404, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('_', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('append', 16, 0.044943820225, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('args', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('artifacts', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('base', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('bool', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('check', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('documented', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('dst', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('errors', 23, 0.064606741573, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('failures', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('findall', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('list', 7, 0.019662921348, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('main', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('missing', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('name', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('needle', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('ok', 9, 0.025280898876, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('parser', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('path', 8, 0.022471910112, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('print', 7, 0.019662921348, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('published', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('rcl_hits', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('re', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('read', 6, 0.016853932584, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('read_text', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('rel', 16, 0.044943820225, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('replace', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('root', 15, 0.042134831461, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('s', 5, 0.01404494382, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('sdf', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('self_test', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('set', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('shutil', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('sorted', 9, 0.025280898876, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('str', 13, 0.036516853933, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('subscribed', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('target', 3, 0.008426966292, 128.721691678887, -2.429430219771, 0.98147610036, 129.839610679671, -1.311511218987, 0.99), ('tmp', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('warnings', 13, 0.036516853933, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99), ('work', 4, 0.011235955056, 131.151121898657, 0.0, 1.0, 129.839610679671, -1.311511218987, 0.99)], (45, (-1.311511218987, -1.311511218987, -1.311511218987, -1.311511218987), (0.99, 0.99, 0.99, 0.99), (-0.75582273504, 0.0, -2.429430219771, 0.0)), ((45, 0, 0, 0, 0), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], [], [], [], []), [('errors', 23, -1.311511218987, 0.99, 0.0), ('append', 16, -1.311511218987, 0.99, 0.0), ('rel', 16, -1.311511218987, 0.99, 0.0), ('root', 15, -1.311511218987, 0.99, 0.0), ('str', 13, -1.311511218987, 0.99, 0.0), ('warnings', 13, -1.311511218987, 0.99, 0.0), ('REQUIRED', 11, -1.311511218987, 0.99, 0.0), ('ok', 9, -1.311511218987, 0.99, 0.0), ('sorted', 9, -1.311511218987, 0.99, 0.0), ('Path', 8, -1.311511218987, 0.99, 0.0)], [('_', 3, -1.311511218987, 0.99, -2.429430219771), ('bool', 3, -1.311511218987, 0.99, -2.429430219771), ('documented', 3, -1.311511218987, 0.99, -2.429430219771), ('dst', 3, -1.311511218987, 0.99, -2.429430219771), ('findall', 3, -1.311511218987, 0.99, -2.429430219771), ('needle', 3, -1.311511218987, 0.99, -2.429430219771), ('published', 3, -1.311511218987, 0.99, -2.429430219771), ('read_text', 3, -1.311511218987, 0.99, -2.429430219771), ('replace', 3, -1.311511218987, 0.99, -2.429430219771), ('self_test', 3, -1.311511218987, 0.99, -2.429430219771)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-zelterman inventory")
 if any("identifier-zelterman" in t for t in md_texts): p.append("md identifier-zelterman anchor divergence")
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
  self.assertTrue(problems(src,["identifier-zelterman"]))
if __name__=="__main__": unittest.main()
