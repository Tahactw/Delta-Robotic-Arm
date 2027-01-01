import ast,collections,math,os,unittest
# Distinct case-sensitively; Chao2 incidence-based richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def incidence(seq,m):
 N=len(seq); y={}
 for j in range(m):
  for v in set(seq[j*N//m:(j+1)*N//m]): y[v]=y.get(v,0)+1
 return y
def chao2_of(seq,m):
 y=incidence(seq,m); V=len(y); Q=collections.Counter(y.values())
 Q1=Q.get(1,0); Q2=Q.get(2,0); A=(m-1)/m if m else 0.0
 return V+A*Q1*Q1/(2*Q2) if Q2>0 else V+A*Q1*(Q1-1)/2
def chao2_q(V,Q1,Q2,m=10):
 A=(m-1)/m
 return V+A*Q1*Q1/(2*Q2) if Q2>0 else V+A*Q1*(Q1-1)/2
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
 rows=[]; est={}; y10=None; Q10=None; Y10=0
 for m in (5,10,15,20,25):
  y=incidence(x,m); Q=collections.Counter(y.values())
  Q1=Q.get(1,0); Q2=Q.get(2,0); Y=sum(y.values()); A=(m-1)/m
  Sc2=chao2_q(V,Q1,Q2,m); Sbc=V+A*Q1*(Q1-1)/(2*(Q2+1))
  unseen=Sc2-V; est[m]=Sc2
  if m==10: y10=y; Q10=Q; Y10=Y
  rows.append((m,Q1,Q2,Y,r12(Y/V) if V else 0.0,
   r12(Y/(m*V)) if V else 0.0,r12(Q1/V) if V else 0.0,
   r12(Q2/V) if V else 0.0,r12(A),r12(Sc2),r12(Sbc),r12(unseen),
   r12(V/Sc2) if Sc2 else 0.0,r12(unseen/Sc2) if Sc2 else 0.0,
   r12(unseen/V) if V else 0.0,r12(math.log(Sc2)) if Sc2>0 else 0.0,
   r12(math.log(unseen)) if unseen>0 else 0.0))
 base=est[10]
 vs=[(r12(est[m]-base),r12(est[m]/base) if base else 0.0) for m in (5,15,20,25)]
 order=[est[m] for m in (5,10,15,20,25)]
 succ=[(r12(order[i+1]-order[i]),r12(order[i+1]/order[i]) if order[i] else 0.0) for i in range(4)]
 Q1=Q10.get(1,0); Q2=Q10.get(2,0); A=0.9; unseen=base-V
 r=Q1/Q2 if Q2 else 0.0
 var=Q2*(0.5*(A*r)**2+A*A*r**3+0.25*A*A*r**4) if Q2 else 0.0
 sd=math.sqrt(var)
 C=math.exp(1.96*math.sqrt(math.log(1+var/(unseen*unseen)))) if unseen>0 and var>0 else 1.0
 lower=V+unseen/C; upper=V+unseen*C; width=upper-lower
 unc=tuple(r12(v) for v in (r,var,sd,sd/base if base else 0.0,C,lower,upper,width,
  width/base if base else 0.0))
 perts=[]
 for a,b in ((Q1+1,Q2),(max(Q1-1,0),Q2),(Q1,Q2+1),(Q1,max(Q2-1,0))):
  sp=chao2_q(V,a,b)
  perts.append((r12(sp),r12(sp-base),r12(sp/base) if base else 0.0))
 lam=2*V2/V1 if V1 else 0.0; q=1-math.exp(-lam)
 Sz=V/q if q>0 else float(V)
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc1=V+V1*(V1-1)/(2*(V2+1))
 A10=sum(k*Vk.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*Vk.get(k,0) for k in range(1,11))
 Scb=V+A10*A10/B10 if B10>0 else float(V)
 gt=1-V1/N if N else 0.0
 comps=[V+Q1*9/10,V+Q1*17/10-Q2*64/90,
  V+sum((1-y10[v]/10)**10 for v in y10),Sc,Sbc1,Sz,Scb,gt,
  V/gt if gt>0 else float(V),(V-1)/math.log(N) if N>1 else 0.0,
  V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(base-c),r12(base/c) if c else 0.0) for c in comps]
 comp=tuple(r12(v) for v in comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0,Q1/V if V else 0.0,Q2/V if V else 0.0))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0))
 ispec=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Q10.get(k,0); ct+=obs; ck+=k*obs
  ispec.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/Y10) if Y10 else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/Y10) if Y10 else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0
  last=max(i for i,u in enumerate(x) if u==v)
  S_occ=chao2_of(x[:last]+x[last+1:],10)
  S_type=chao2_of([u for u in x if u!=v],10)
  delta=S_type-base; ratio=S_type/base if base else 0.0; odelta=S_occ-base
  detail.append((v,f,r12(p),y10[v],r12(S_occ),r12(odelta),
   r12(S_occ/base) if base else 0.0,r12(S_type),r12(delta),r12(ratio)))
  E.append((v,f,y10[v],delta,ratio,odelta))
 agg=(len(E),summ([d for _,_,_,d,_,_ in E]),summ([r for _,_,_,_,r,_ in E]),
  summ([o for _,_,_,_,_,o in E]))
 db=[sorted(v for v,_,_,d,_,_ in E if d<-1),
  sorted(v for v,_,_,d,_,_ in E if -1<=d<-0.1),
  sorted(v for v,_,_,d,_,_ in E if -0.1<=d<0),
  sorted(v for v,_,_,d,_,_ in E if 0<=d<0.1),
  sorted(v for v,_,_,d,_,_ in E if d>=0.1)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(v,f,yv,r12(d),r12(r),r12(o)) for v,f,yv,d,r,o in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,f,yv,r12(d),r12(r),r12(o)) for v,f,yv,d,r,o in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  rows,vs,succ,unc,perts,comp,comp_pairs,spectrum,ispec,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [(5, 55, 28, 171, 1.71, 0.342, 0.55, 0.28, 0.8, 143.214285714286, 140.965517241379, 43.214285714286, 0.69825436409, 0.30174563591, 0.432142857143, 4.964342010125, 3.766171128416), (10, 46, 27, 215, 2.15, 0.215, 0.46, 0.27, 0.9, 135.266666666667, 133.267857142857, 35.266666666667, 0.739280433711, 0.260719566289, 0.352666666667, 4.907248138724, 3.562938230756), (15, 43, 31, 237, 2.37, 0.158, 0.43, 0.31, 0.933333333333, 127.834408602151, 126.3375, 27.834408602151, 0.78226199889, 0.21773800111, 0.278344086022, 4.850735743594, 3.326272974855), (20, 42, 25, 260, 2.6, 0.13, 0.42, 0.25, 0.95, 133.516, 131.459615384615, 33.516, 0.748973905749, 0.251026094251, 0.33516, 4.894221320846, 3.512022936751), (25, 43, 25, 264, 2.64, 0.1056, 0.43, 0.25, 0.96, 135.5008, 133.341538461538, 35.5008, 0.73800302286, 0.26199697714, 0.355008, 4.908977544361, 3.569555231439)], [(7.947619047619, 1.058755192565), (-7.432258064516, 0.945054770346), (-1.750666666667, 0.987057663874), (0.234133333333, 1.001730901922)], [(-7.947619047619, 0.944505403159), (-7.432258064516, 0.945054770346), (5.681591397849, 1.044444930438), (1.9848, 1.014865634081)], (1.703703703704, 185.955473251029, 13.636549169457, 0.100812339843, 2.078467457801, 116.967629940174, 173.300619011792, 56.332989071618, 0.416458765931), [(136.816666666667, 1.55, 1.011458846723), (133.75, -1.516666666667, 0.988787580089), (134.007142857143, -1.259523809524, 0.990688586918), (136.623076923077, 1.35641025641, 1.010027675626)], (141.4, 159.0, 119.3407557585, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 0.910112359551, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146, 0.46, 0.27), [(-6.133333333333, 0.956624233852), (-23.733333333333, 0.850733752621), (15.925910908167, 1.133449053569), (13.005797101449, 1.106377430062), (14.6, 1.120994475138), (4.115544768009, 1.031380172037), (-46.313596491228, 0.744941461777), (134.356554307116, 148.62633744856), (25.39012345679, 1.231078651685), (118.415404152182, 8.027093907676), (129.966677266635, 25.52206362259), (134.985767790262, 481.549333333333)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [(1, 46, 0.46, 0.213953488372, 0.46, 0.213953488372), (2, 27, 0.27, 0.251162790698, 0.73, 0.46511627907), (3, 13, 0.13, 0.181395348837, 0.86, 0.646511627907), (4, 5, 0.05, 0.093023255814, 0.91, 0.739534883721), (5, 5, 0.05, 0.116279069767, 0.96, 0.855813953488), (6, 1, 0.01, 0.027906976744, 0.97, 0.883720930233), (7, 1, 0.01, 0.032558139535, 0.98, 0.916279069767), (8, 1, 0.01, 0.037209302326, 0.99, 0.953488372093), (9, 0, 0.0, 0.0, 0.99, 0.953488372093), (10, 1, 0.01, 0.046511627907, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 3, 138.232692307692, 2.966025641026, 1.021927247223, 135.816666666667, 0.55, 1.004066042385), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 2, 138.232692307692, 2.966025641026, 1.021927247223, 140.472, 5.205333333333, 1.038482010843), ('Path', 8, 0.022471910112, 5, 135.266666666667, 0.0, 1.0, 135.816666666667, 0.55, 1.004066042385), ('REQUIRED', 11, 0.030898876404, 7, 135.266666666667, 0.0, 1.0, 135.816666666667, 0.55, 1.004066042385), ('_', 3, 0.008426966292, 3, 134.007142857143, -1.259523809524, 0.990688586918, 130.422413793103, -4.844252873563, 0.964187386346), ('append', 16, 0.044943820225, 5, 138.232692307692, 2.966025641026, 1.021927247223, 129.375, -5.891666666667, 0.956444061114), ('args', 4, 0.011235955056, 1, 138.232692307692, 2.966025641026, 1.021927247223, 138.762, 3.495333333333, 1.025840315426), ('artifacts', 4, 0.011235955056, 3, 136.816666666667, 1.55, 1.011458846723, 134.266666666667, -1.0, 0.992607195663), ('base', 5, 0.01404494382, 4, 135.266666666667, 0.0, 1.0, 130.422413793103, -4.844252873563, 0.964187386346), ('bool', 3, 0.008426966292, 3, 134.007142857143, -1.259523809524, 0.990688586918, 131.544642857143, -3.722023809524, 0.972483806238), ('check', 5, 0.01404494382, 5, 138.232692307692, 2.966025641026, 1.021927247223, 137.232692307692, 1.966025641026, 1.014534442886), ('documented', 3, 0.008426966292, 1, 138.232692307692, 2.966025641026, 1.021927247223, 135.623076923077, 0.35641025641, 1.002634871289), ('dst', 3, 0.008426966292, 1, 138.232692307692, 2.966025641026, 1.021927247223, 131.544642857143, -3.722023809524, 0.972483806238), ('errors', 23, 0.064606741573, 10, 138.232692307692, 2.966025641026, 1.021927247223, 135.816666666667, 0.55, 1.004066042385), ('failures', 5, 0.01404494382, 4, 135.266666666667, 0.0, 1.0, 134.266666666667, -1.0, 0.992607195663), ('findall', 3, 0.008426966292, 2, 141.472, 6.205333333333, 1.04587481518, 138.762, 3.495333333333, 1.025840315426), ('list', 7, 0.019662921348, 3, 136.816666666667, 1.55, 1.011458846723, 134.501785714286, -0.764880952381, 0.994345384778), ('main', 5, 0.01404494382, 4, 138.232692307692, 2.966025641026, 1.021927247223, 137.232692307692, 1.966025641026, 1.014534442886), ('missing', 4, 0.011235955056, 2, 135.266666666667, 0.0, 1.0, 135.623076923077, 0.35641025641, 1.002634871289), ('name', 4, 0.011235955056, 3, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('needle', 3, 0.008426966292, 2, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('ok', 9, 0.025280898876, 3, 135.266666666667, 0.0, 1.0, 144.0, 8.733333333333, 1.064563824544), ('parser', 4, 0.011235955056, 2, 138.232692307692, 2.966025641026, 1.021927247223, 142.2, 6.933333333333, 1.051256776737), ('path', 8, 0.022471910112, 2, 138.232692307692, 2.966025641026, 1.021927247223, 137.4, 2.133333333333, 1.015771315919), ('print', 7, 0.019662921348, 4, 138.232692307692, 2.966025641026, 1.021927247223, 149.889130434783, 14.622463768116, 1.108101013564), ('published', 3, 0.008426966292, 2, 141.472, 6.205333333333, 1.04587481518, 138.762, 3.495333333333, 1.025840315426), ('rcl_hits', 4, 0.011235955056, 3, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('re', 5, 0.01404494382, 3, 136.816666666667, 1.55, 1.011458846723, 135.816666666667, 0.55, 1.004066042385), ('read', 6, 0.016853932584, 4, 138.232692307692, 2.966025641026, 1.021927247223, 134.501785714286, -0.764880952381, 0.994345384778), ('read_text', 3, 0.008426966292, 3, 136.816666666667, 1.55, 1.011458846723, 137.232692307692, 1.966025641026, 1.014534442886), ('rel', 16, 0.044943820225, 5, 138.232692307692, 2.966025641026, 1.021927247223, 129.375, -5.891666666667, 0.956444061114), ('replace', 3, 0.008426966292, 1, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('root', 15, 0.042134831461, 8, 138.232692307692, 2.966025641026, 1.021927247223, 138.876923076923, 3.610256410256, 1.026689919248), ('s', 5, 0.01404494382, 2, 138.232692307692, 2.966025641026, 1.021927247223, 137.232692307692, 1.966025641026, 1.014534442886), ('sdf', 4, 0.011235955056, 2, 138.232692307692, 2.966025641026, 1.021927247223, 137.232692307692, 1.966025641026, 1.014534442886), ('self_test', 3, 0.008426966292, 2, 138.232692307692, 2.966025641026, 1.021927247223, 135.623076923077, 0.35641025641, 1.002634871289), ('set', 3, 0.008426966292, 2, 141.472, 6.205333333333, 1.04587481518, 138.762, 3.495333333333, 1.025840315426), ('shutil', 3, 0.008426966292, 3, 134.007142857143, -1.259523809524, 0.990688586918, 130.422413793103, -4.844252873563, 0.964187386346), ('sorted', 9, 0.025280898876, 3, 138.232692307692, 2.966025641026, 1.021927247223, 137.4, 2.133333333333, 1.015771315919), ('str', 13, 0.036516853933, 5, 138.232692307692, 2.966025641026, 1.021927247223, 134.501785714286, -0.764880952381, 0.994345384778), ('subscribed', 3, 0.008426966292, 1, 138.232692307692, 2.966025641026, 1.021927247223, 135.623076923077, 0.35641025641, 1.002634871289), ('target', 3, 0.008426966292, 1, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('tmp', 4, 0.011235955056, 3, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663), ('warnings', 13, 0.036516853933, 6, 138.232692307692, 2.966025641026, 1.021927247223, 137.232692307692, 1.966025641026, 1.014534442886), ('work', 4, 0.011235955056, 2, 138.232692307692, 2.966025641026, 1.021927247223, 134.266666666667, -1.0, 0.992607195663)], (45, (0.628216280443, 0.35641025641, -5.891666666667, 14.622463768116), (1.004644280043, 1.002634871289, 0.956444061114, 1.108101013564), (2.378937159137, 2.966025641026, -1.259523809524, 6.205333333333)), ((7, 12, 0, 0, 26), (['_', 'append', 'base', 'bool', 'dst', 'rel', 'shutil'], ['artifacts', 'failures', 'list', 'name', 'needle', 'rcl_hits', 'read', 'replace', 'str', 'target', 'tmp', 'work'], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'args', 'check', 'documented', 'errors', 'findall', 'main', 'missing', 'ok', 'parser', 'path', 'print', 'published', 're', 'read_text', 'root', 's', 'sdf', 'self_test', 'set', 'sorted', 'subscribed', 'warnings']), [('errors', 23, 10, 0.55, 1.004066042385, 2.966025641026), ('append', 16, 5, -5.891666666667, 0.956444061114, 2.966025641026), ('rel', 16, 5, -5.891666666667, 0.956444061114, 2.966025641026), ('root', 15, 8, 3.610256410256, 1.026689919248, 2.966025641026), ('str', 13, 5, -0.764880952381, 0.994345384778, 2.966025641026), ('warnings', 13, 6, 1.966025641026, 1.014534442886, 2.966025641026), ('REQUIRED', 11, 7, 0.55, 1.004066042385, 0.0), ('ok', 9, 3, 8.733333333333, 1.064563824544, 0.0), ('sorted', 9, 3, 2.133333333333, 1.015771315919, 2.966025641026), ('Path', 8, 5, 0.55, 1.004066042385, 0.0)], [('_', 3, 3, -4.844252873563, 0.964187386346, -1.259523809524), ('bool', 3, 3, -3.722023809524, 0.972483806238, -1.259523809524), ('documented', 3, 1, 0.35641025641, 1.002634871289, 2.966025641026), ('dst', 3, 1, -3.722023809524, 0.972483806238, 2.966025641026), ('findall', 3, 2, 3.495333333333, 1.025840315426, 6.205333333333), ('needle', 3, 2, -1.0, 0.992607195663, 2.966025641026), ('published', 3, 2, 3.495333333333, 1.025840315426, 6.205333333333), ('read_text', 3, 3, 1.966025641026, 1.014534442886, 1.55), ('replace', 3, 1, -1.0, 0.992607195663, 2.966025641026), ('self_test', 3, 2, 0.35641025641, 1.002634871289, 2.966025641026)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-chao2 inventory")
 if any("identifier-chao2" in t for t in md_texts): p.append("md identifier-chao2 anchor divergence")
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
  self.assertTrue(problems(src,["identifier-chao2"]))
if __name__=="__main__": unittest.main()
