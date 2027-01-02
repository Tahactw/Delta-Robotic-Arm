import ast,collections,math,os,unittest
# Distinct case-sensitively; Chao-Bunge gamma-Poisson richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def cb(fs,r):
 fs=[f for f in fs if f>0]; V=len(fs); Vk=collections.Counter(fs)
 ks=[k for k in Vk if r is None or k<=r]
 D=sum(Vk[k] for k in ks); A=sum(k*Vk[k] for k in ks)
 B=sum(k*(k-1)*Vk[k] for k in ks)
 unseen=A*A/B if B>0 else 0.0
 return (D,A,B,unseen,V+unseen)
def cb_from_Vk(V,Vk,r):
 ks=[k for k in Vk if r is None or k<=r]
 D=sum(Vk.get(k,0) for k in ks); A=sum(k*Vk.get(k,0) for k in ks)
 B=sum(k*(k-1)*Vk.get(k,0) for k in ks)
 unseen=A*A/B if B>0 else 0.0
 return V+unseen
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
 rows=[]; est={}
 for r in (3,5,10,15,None):
  D,A,B,unseen,Scb=cb(list(freq.values()),r); est[r]=Scb
  rows.append((("inf" if r is None else r),D,A,B,r12(unseen),r12(Scb),
   r12(V/Scb) if Scb else 0.0,r12(unseen/Scb) if Scb else 0.0,
   r12(unseen/V) if V else 0.0,r12(math.log(Scb)) if Scb>0 else 0.0,
   r12(math.log(unseen)) if unseen>0 else 0.0,r12(D/V) if V else 0.0,
   r12(A/N) if N else 0.0,r12(B/N) if N else 0.0))
 base=est[10]
 vs=[(r12(est[r]-base),r12(est[r]/base) if base else 0.0) for r in (3,5,15,None)]
 order=[est[3],est[5],est[10],est[15],est[None]]
 succ=[(r12(order[i+1]-order[i]),r12(order[i+1]/order[i]) if order[i] else 0.0) for i in range(4)]
 D10,A10,B10,_,_=cb(list(freq.values()),10)
 m=A10/D10 if D10 else 0.0
 sm2=sum(k*k*Vk.get(k,0) for k in range(1,11))/D10 if D10 else 0.0
 var=sm2-m*m
 diag=tuple(r12(v) for v in (m,sm2,var,var/m if m else 0.0,
  m*m/var if var>0 else 0.0,var/m if var>0 and m else 0.0,
  math.sqrt(var)/m if var>0 and m else 0.0))
 perts=[]
 for dk,dv in ((1,1),(1,-1),(2,1),(2,-1)):
  Vkp=dict(Vk); Vkp[dk]=max(Vkp.get(dk,0)+dv,0)
  sp=cb_from_Vk(V,Vkp,10)
  perts.append((r12(sp),r12(sp-base),r12(sp/base) if base else 0.0))
 lam=2*V2/V1 if V1 else 0.0; q=1-math.exp(-lam)
 Sz=V/q if q>0 else float(V)
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 Sj1=V+V1*(N-1)/N if N else 0.0
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>=2 else 0.0
 Sboot=V+sum((1-f/N)**N for f in freq.values()) if N else 0.0
 gt=1-V1/N if N else 0.0
 comps=[Sz,Sc,Sbc,Sj1,Sj2,Sboot,gt,V/gt if gt>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(base-c),r12(base/c) if c else 0.0) for c in comps]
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
  S_occ=cb([(freq[u]-1 if u==v else freq[u]) for u in freq],10)[4]
  S_type=cb([freq[u] for u in freq if u!=v],10)[4]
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
  rows,vs,succ,diag,perts,comp,comp_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [(3, 69, 120, 130, 110.769230769231, 210.769230769231, 0.474452554745, 0.525547445255, 1.107692307692, 5.350763841921, 4.707449035109, 0.69, 0.337078651685, 0.365168539326), (5, 86, 195, 390, 97.5, 197.5, 0.506329113924, 0.493670886076, 0.975, 5.285738584341, 4.579852378004, 0.86, 0.547752808989, 1.095505617978), (10, 93, 249, 760, 81.580263157895, 181.580263157895, 0.550720646952, 0.449279353048, 0.815802631579, 5.20169777721, 4.401587359649, 0.93, 0.699438202247, 2.134831460674), (15, 97, 301, 1392, 65.086925287356, 165.086925287356, 0.605741489376, 0.394258510624, 0.650869252874, 5.106472155103, 4.175723688603, 0.97, 0.845505617978, 3.910112359551), ('inf', 100, 356, 2378, 53.295206055509, 153.295206055509, 0.652336120438, 0.347663879562, 0.532952060555, 5.032365513735, 3.975846384453, 1.0, 1.0, 6.679775280899)], [(29.188967611336, 1.160749671268), (15.919736842105, 1.08767327773), (-16.493337870538, 0.909167782975), (-28.285057102386, 0.844228350535)], [(-13.269230769231, 0.93704379562), (-15.919736842105, 0.919393737508), (-16.493337870538, 0.909167782975), (-11.791719231848, 0.928572664302)], (2.677419354839, 10.849462365591, 3.680887963926, 1.374789480503, 1.947512250283, 1.374789480503, 0.716572110191), [(182.236842105263, 0.656578947368, 1.003615915827), (180.926315789474, -0.653947368421, 0.996398576822), (182.678477690289, 1.098214532394, 1.006048094178), (180.486807387863, -1.093455770032, 0.993978113309)], (131.151121898657, 122.260869565217, 120.666666666667, 131.910112359551, 140.923975312549, 115.768496894357, 0.910112359551, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(50.429141259237, 1.384511703211), (59.319393592677, 1.485187074193), (60.913596491228, 1.504808810701), (49.670150798344, 1.376545436206), (40.656287845345, 1.28849801998), (65.811766263538, 1.568477332167), (180.670150798344, 199.514116309292), (71.703719948018, 1.652584417504), (164.72900064341, 10.775469375177), (176.280273757863, 34.260495531709), (181.29936428149, 646.425736842105)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('Path', 8, 0.022471910112, 182.445040214477, 0.864777056582, 1.004762505801, 181.501420454545, -0.078842703349, 0.999565796954), ('REQUIRED', 11, 0.030898876404, 178.918823529412, -2.661439628483, 0.98534290246, 180.580263157895, -1.0, 0.99449279353), ('_', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('append', 16, 0.044943820225, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('args', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('artifacts', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('base', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('bool', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('check', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('documented', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('dst', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('errors', 23, 0.064606741573, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('failures', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('findall', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('list', 7, 0.019662921348, 182.224598930481, 0.644335772587, 1.003548490135, 180.565459610028, -1.014803547867, 0.994411267336), ('main', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('missing', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('name', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('needle', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('ok', 9, 0.025280898876, 182.666666666667, 1.086403508772, 1.005983048432, 182.720930232558, 1.140667074663, 1.006281889093), ('parser', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('path', 8, 0.022471910112, 182.445040214477, 0.864777056582, 1.004762505801, 181.501420454545, -0.078842703349, 0.999565796954), ('print', 7, 0.019662921348, 182.224598930481, 0.644335772587, 1.003548490135, 180.565459610028, -1.014803547867, 0.994411267336), ('published', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('rcl_hits', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('re', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('read', 6, 0.016853932584, 182.005333333333, 0.425070175439, 1.00234094922, 179.88904109589, -1.691222062004, 0.990686090919), ('read_text', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('rel', 16, 0.044943820225, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('replace', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('root', 15, 0.042134831461, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('s', 5, 0.01404494382, 181.787234042553, 0.206970884658, 1.001139831395, 179.454054054054, -2.126209103841, 0.988290527468), ('sdf', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('self_test', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('set', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('shutil', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('sorted', 9, 0.025280898876, 182.666666666667, 1.086403508772, 1.005983048432, 182.720930232558, 1.140667074663, 1.006281889093), ('str', 13, 0.036516853933, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('subscribed', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('target', 3, 0.008426966292, 181.354497354497, -0.225765803397, 0.998756661107, 179.259946949602, -2.320316208293, 0.987221539566), ('tmp', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451), ('warnings', 13, 0.036516853933, 181.580263157895, 0.0, 1.0, 180.580263157895, -1.0, 0.99449279353), ('work', 4, 0.011235955056, 181.570291777188, -0.009971380706, 0.999945085548, 179.247326203209, -2.332936954686, 0.98715203451)], (45, (-1.76209868011, -2.320316208293, -2.332936954686, 1.140667074663), (0.990295758749, 0.987221539566, 0.98715203451, 1.006281889093), (0.025400541352, -0.009971380706, -2.661439628483, 1.086403508772)), ((34, 7, 2, 0, 2), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'parser', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['REQUIRED', 'append', 'errors', 'rel', 'root', 'str', 'warnings'], ['Path', 'path'], [], ['ok', 'sorted']), [('errors', 23, -1.0, 0.99449279353, 0.0), ('append', 16, -1.0, 0.99449279353, 0.0), ('rel', 16, -1.0, 0.99449279353, 0.0), ('root', 15, -1.0, 0.99449279353, 0.0), ('str', 13, -1.0, 0.99449279353, 0.0), ('warnings', 13, -1.0, 0.99449279353, 0.0), ('REQUIRED', 11, -1.0, 0.99449279353, -2.661439628483), ('ok', 9, 1.140667074663, 1.006281889093, 1.086403508772), ('sorted', 9, 1.140667074663, 1.006281889093, 1.086403508772), ('Path', 8, -0.078842703349, 0.999565796954, 0.864777056582)], [('_', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('bool', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('documented', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('dst', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('findall', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('needle', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('published', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('read_text', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('replace', 3, -2.320316208293, 0.987221539566, -0.225765803397), ('self_test', 3, -2.320316208293, 0.987221539566, -0.225765803397)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-chao-bunge inventory")
 if any("identifier-chao-bunge" in t for t in md_texts): p.append("md identifier-chao-bunge anchor divergence")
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
  self.assertTrue(problems(src,["identifier-chao-bunge"]))
if __name__=="__main__": unittest.main()
