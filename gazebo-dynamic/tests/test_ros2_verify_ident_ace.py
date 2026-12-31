import ast,collections,math,os,unittest
# Distinct case-sensitively; ACE abundance-coverage richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def ace(fs,t):
 fs=[f for f in fs if f>0]; V=len(fs)
 Vk=collections.Counter(fs); V1=Vk.get(1,0)
 Srare=sum(1 for f in fs if f<=t); Sabund=V-Srare
 nrare=sum(f for f in fs if f<=t)
 C=1-V1/nrare if nrare else 0.0
 if C<=0 or nrare<2: gamma2=0.0
 else:
  gamma2=max(Srare/C*(sum(k*(k-1)*Vk.get(k,0) for k in range(1,t+1)))/(nrare*(nrare-1))-1,0.0)
 Sace=Sabund+Srare/C+(V1/C)*gamma2 if C>0 else float(V)
 return (Srare,Sabund,nrare,C,gamma2,Sace)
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
 rows=[]; aces={}
 for t in (5,10,15):
  Srare,Sabund,nrare,C,gamma2,Sace=ace(list(freq.values()),t)
  aces[t]=Sace; nabund=N-nrare
  rows.append((t,Srare,Sabund,nrare,r12(C),r12(gamma2),r12(Sace),
   r12(Sace-V),r12(V/Sace) if Sace else 0.0,
   r12((Sace-V)/Sace) if Sace else 0.0,r12(Srare/V) if V else 0.0,
   r12(nrare/N) if N else 0.0,r12(Sabund/V) if V else 0.0,
   r12(nabund/N) if N else 0.0))
 vals=[aces[5],aces[10],aces[15],float(V)]; pairs=[]
 for i in range(4):
  for j in range(i+1,4):
   pairs.append((r12(vals[i]-vals[j]),r12(vals[i]/vals[j]) if vals[j] else 0.0))
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 Sj1=V+V1*(N-1)/N if N else 0.0
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>=2 else 0.0
 Sboot=V+sum((1-f/N)**N for f in freq.values()) if N else 0.0
 comps=[Sc,Sbc,1-V1/N if N else 0.0,V1/N if N else 0.0,Sj1,Sj2,Sboot,
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(aces[10]-c),r12(aces[10]/c) if c else 0.0) for c in comps]
 fam=tuple(r12(v) for v in comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0))
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0))
 base=aces[10]
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0
  S_occ=ace([(freq[u]-1 if u==v else freq[u]) for u in freq],10)[5]
  S_type=ace([freq[u] for u in freq if u!=v],10)[5]
  delta=S_type-base; ratio=S_type/base if base else 0.0; odelta=S_occ-base
  detail.append((v,f,r12(p),r12(S_occ),r12(odelta),
   r12(S_occ/base) if base else 0.0,r12(S_type),r12(delta),r12(ratio)))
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
  rows,pairs,fam,comp_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [(5, 86, 14, 195, 0.835897435897, 0.060653975081, 119.205403708609, 19.205403708609, 0.838888145075, 0.161111854925, 0.86, 0.547752808989, 0.14, 0.452247191011), (10, 93, 7, 249, 0.871485943775, 0.3133640553, 125.220667247128, 25.220667247128, 0.798590218359, 0.201409781641, 0.93, 0.699438202247, 0.07, 0.300561797753), (15, 97, 3, 301, 0.893687707641, 0.673159851301, 135.642660549191, 35.642660549191, 0.737231189621, 0.262768810379, 0.97, 0.845505617978, 0.03, 0.154494382022)], [(-6.015263538519, 0.951962693773), (-16.437256840582, 0.878819415853), (19.205403708609, 1.192054037086), (-10.421993302063, 0.923165814797), (25.220667247128, 1.252206672471), (35.642660549191, 1.356426605492)], (122.260869565217, 120.666666666667, 0.910112359551, 0.089887640449, 131.910112359551, 140.923975312549, 115.768496894357, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(2.95979768191, 1.024208871509), (4.554000580461, 1.037740336302), (124.310554887577, 137.588140555486), (125.130779606678, 1393.079923124297), (-6.689445112423, 0.949287852214), (-15.703308065422, 0.88856893917), (9.452170352771, 1.081647171781), (108.369404732643, 7.430936829777), (119.920677847096, 23.626588243059), (124.939768370723, 445.785575399775)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('Path', 8, 0.022471910112, 124.814048416388, -0.40661883074, 0.996752781792, 123.832300847813, -1.388366399314, 0.98891264174), ('REQUIRED', 11, 0.030898876404, 126.551069834838, 1.33040258771, 1.01062446493, 124.220667247128, -1.0, 0.992014097816), ('_', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('append', 16, 0.044943820225, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('args', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('artifacts', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('base', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('bool', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('check', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('documented', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('dst', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('errors', 23, 0.064606741573, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('failures', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('findall', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('list', 7, 0.019662921348, 124.942136918745, -0.278530328383, 0.997775684042, 124.273535627252, -0.947131619876, 0.992436299529), ('main', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('missing', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('name', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('needle', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('ok', 9, 0.025280898876, 124.68595991403, -0.534707333098, 0.995729879541, 123.243222500062, -1.977444747066, 0.984208319676), ('parser', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('path', 8, 0.022471910112, 124.814048416388, -0.40661883074, 0.996752781792, 123.832300847813, -1.388366399314, 0.98891264174), ('print', 7, 0.019662921348, 124.942136918745, -0.278530328383, 0.997775684042, 124.273535627252, -0.947131619876, 0.992436299529), ('published', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('rcl_hits', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('re', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('read', 6, 0.016853932584, 125.070225421103, -0.150441826025, 0.998798586293, 124.571048744571, -0.649618502557, 0.994812210182), ('read_text', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('rel', 16, 0.044943820225, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('replace', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('root', 15, 0.042134831461, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('s', 5, 0.01404494382, 125.19831392346, -0.022353323668, 0.999821488544, 124.728846286261, -0.491820960867, 0.996072365915), ('sdf', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('self_test', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('set', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('shutil', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('sorted', 9, 0.025280898876, 124.68595991403, -0.534707333098, 0.995729879541, 123.243222500062, -1.977444747066, 0.984208319676), ('str', 13, 0.036516853933, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('subscribed', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('target', 3, 0.008426966292, 125.454490928175, 0.233823681047, 1.001867293045, 124.640761424668, -0.57990582246, 0.995368928826), ('tmp', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847), ('warnings', 13, 0.036516853933, 125.220667247128, 0.0, 1.0, 124.220667247128, -1.0, 0.992014097816), ('work', 4, 0.011235955056, 125.326402425818, 0.10573517869, 1.000844390794, 124.750822129214, -0.469845117913, 0.996247862847)], (45, (-0.723008521216, -0.57990582246, -1.977444747066, -0.469845117913), (0.994226124672, 0.995368928826, 0.984208319676, 0.996247862847), (0.06477017407, 0.10573517869, -0.534707333098, 1.33040258771)), ((4, 41, 0, 0, 0), (['Path', 'ok', 'path', 'sorted'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'parser', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], [], [], []), [('errors', 23, -1.0, 0.992014097816, 0.0), ('append', 16, -1.0, 0.992014097816, 0.0), ('rel', 16, -1.0, 0.992014097816, 0.0), ('root', 15, -1.0, 0.992014097816, 0.0), ('str', 13, -1.0, 0.992014097816, 0.0), ('warnings', 13, -1.0, 0.992014097816, 0.0), ('REQUIRED', 11, -1.0, 0.992014097816, 1.33040258771), ('ok', 9, -1.977444747066, 0.984208319676, -0.534707333098), ('sorted', 9, -1.977444747066, 0.984208319676, -0.534707333098), ('Path', 8, -1.388366399314, 0.98891264174, -0.40661883074)], [('_', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('bool', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('documented', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('dst', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('findall', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('needle', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('published', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('read_text', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('replace', 3, -0.57990582246, 0.995368928826, 0.233823681047), ('self_test', 3, -0.57990582246, 0.995368928826, 0.233823681047)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-ace inventory")
 if any("identifier-ace" in t for t in md_texts): p.append("md identifier-ace anchor divergence")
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
  self.assertTrue(problems(src,["identifier-ace"]))
if __name__=="__main__": unittest.main()
