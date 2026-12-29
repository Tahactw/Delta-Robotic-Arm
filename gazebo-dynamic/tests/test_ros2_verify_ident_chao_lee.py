import ast,collections,math,os,unittest
# Distinct case-sensitively; Chao-Lee coverage/CV richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def cl_parts(N,V,V1,P):
 C=1-V1/N if N else 0.0
 g2raw=(V/C)*P/(N*(N-1))-1 if N>1 and C>0 else 0.0
 g2=max(g2raw,0.0)
 H=N*(1-C)/C*g2 if C>0 else 0.0
 S=V/C+H if C>0 else float(V)
 return (C,g2raw,g2,H,S)
def cl(fs):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
 Vk=collections.Counter(fs); P=sum(f*(f-1) for f in fs)
 return cl_parts(N,V,Vk.get(1,0),P)[4]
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
 P=sum(f*(f-1) for f in freq.values())
 C,g2raw,g2,H,base=cl_parts(N,V,V1,P); unseen=base-V
 cov=V/C if C>0 else float(V)
 fam=(P,)+tuple(r12(v) for v in (C,1-C,cov,g2raw,g2,math.sqrt(g2),H,base,unseen,
  unseen/base if base else 0.0,V/base if base else 0.0,
  math.log(base) if base>0 else 0.0,H/base if base else 0.0,
  H/unseen if unseen else 0.0,cov/base if base else 0.0))
 variants=[]
 for Sv in (cov+N*(1-C)/C*g2raw if C>0 else float(V),
            cov+N*(1-C)/C*(g2/2) if C>0 else float(V),
            cov+N*(1-C)/C*(g2*2) if C>0 else float(V)):
  variants.append((r12(Sv),r12(Sv-V),r12(V/Sv) if Sv else 0.0,
   r12(Sv-base),r12(Sv/base) if base else 0.0))
 order=[cov,variants[1][0] if False else cov+N*(1-C)/C*(g2/2) if C>0 else float(V),
  base,cov+N*(1-C)/C*(g2*2) if C>0 else float(V)]
 succ=[(r12(order[i+1]-order[i]),r12(order[i+1]/order[i]) if order[i] else 0.0) for i in range(3)]
 perts=[]
 for k,dv in ((1,1),(1,-1),(2,1),(2,-1),(3,1),(3,-1)):
  delta=dv if dv>0 or Vk.get(k,0)>0 else 0
  V1p=V1+delta if k==1 else V1; Pp=P+delta*k*(k-1)
  Cp,g2rawp,g2p,Hp,Sp=cl_parts(N,V,V1p,Pp)
  perts.append((r12(Sp),r12(Sp-base),r12(Sp/base) if base else 0.0,r12(Cp),r12(g2p)))
 lam=2*V2/V1 if V1 else 0.0; q=1-math.exp(-lam)
 Sz=V/q if q>0 else float(V)
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 A10=sum(k*Vk.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*Vk.get(k,0) for k in range(1,11))
 Scb=V+A10*A10/B10 if B10>0 else float(V)
 Set=V+sum(((-1)**(k+1))*Vk.get(k,0) for k in range(1,11))
 Sj1=V+V1*(N-1)/N if N else float(V)
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>1 else float(V)
 Sboot=V+sum((1-f/N)**N for f in freq.values()) if N else 0.0
 comps=[Sc,Sbc,Sz,Scb,Set,Sj1,Sj2,Sboot,cov,
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(base-c),r12(base/c) if c else 0.0) for c in comps]
 comp=tuple(r12(v) for v in comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs; pc=k*(k-1)*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,pc,r12(pc/P) if P else 0.0))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 gpc=sum(k*(k-1)*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,gpc,r12(gpc/P) if P else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0; pc=f*(f-1)
  S_occ=cl([(freq[u]-1 if u==v else freq[u]) for u in freq])
  S_type=cl([freq[u] for u in freq if u!=v])
  delta=S_type-base; ratio=S_type/base if base else 0.0; odelta=S_occ-base
  detail.append((v,f,r12(p),pc,r12(pc/P) if P else 0.0,r12(S_occ),r12(odelta),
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
  fam,variants,succ,perts,comp,comp_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (2378, 0.910112359551, 0.089887640449, 109.876543209877, 1.06746652756, 1.06746652756, 1.033182717413, 37.532650252989, 147.409193462865, 47.409193462865, 0.321616259808, 0.678383740192, 4.993212348657, 0.254615396579, 0.791674515247, 0.745384603421), [(147.409193462865, 47.409193462865, 0.678383740192, 0.0, 1.0), (128.642868336371, 28.642868336371, 0.777345851295, -18.766325126494, 0.87269230171), (184.941843715854, 84.941843715854, 0.540710517376, 37.532650252989, 1.254615396579)], [(18.766325126494, 1.17079464441), (18.766325126494, 1.145879249811), (37.532650252989, 1.254615396579)], [(149.274902971491, 1.865709508626, 1.012656669946, 0.907303370787, 1.073867352723), (145.570325527127, -1.838867935738, 0.98752541892, 0.912921348315, 1.061105092091), (147.470331515077, 0.061138052212, 1.000414750605, 0.910112359551, 1.06920535559), (147.348055410653, -0.061138052212, 0.999585249395, 0.910112359551, 1.065727699531), (147.592607619501, 0.183414156636, 1.001244251816, 0.910112359551, 1.07268301165), (147.225779306229, -0.183414156636, 0.998755748184, 0.910112359551, 1.062250043471)], (122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(25.148323897648, 1.205693972136), (26.742526796199, 1.221623150245), (16.258071564208, 1.123964410894), (-34.171069695029, 0.811812863905), (26.409193462865, 1.218257797214), (15.499081103315, 1.117497292862), (6.485218150316, 1.046019267736), (31.640696568508, 1.273310074997), (37.532650252989, 1.341589288819), (130.557930948381, 8.747664653385), (142.109204062833, 27.813110996407), (147.128294586461, 524.7767287278)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0, 0.0), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 46, 0.019343986543), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 84, 0.035323801514), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 120, 0.050462573591), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 140, 0.058873002523), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 30, 0.012615643398), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 84, 0.035323801514), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 112, 0.047098402019), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 144, 0.06055508831), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0, 0.0), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 1618, 0.680403700589)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('Path', 8, 0.022471910112, 56, 0.023549201009, 147.450751866935, 0.041558404069, 1.000281925456, 147.664147611754, 0.254954148889, 1.001729567491), ('REQUIRED', 11, 0.030898876404, 110, 0.046257359125, 147.266198796474, -0.142994666392, 0.999029947434, 147.402808007374, -0.006385455491, 0.999956682108), ('_', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('append', 16, 0.044943820225, 240, 0.100925147183, 146.958610345705, -0.45058311716, 0.996943317397, 145.570541973829, -1.838651489036, 0.98752688726), ('args', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('artifacts', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('base', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('bool', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('check', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('documented', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('dst', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('errors', 23, 0.064606741573, 506, 0.212783851976, 146.527986514629, -0.881206948236, 0.994022035346, 139.777374860753, -7.631818602113, 0.948226983522), ('failures', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('findall', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('list', 7, 0.019662921348, 42, 0.017661900757, 147.512269557088, 0.103076094223, 1.000699251463, 147.619387745648, 0.210194282783, 1.001425923837), ('main', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('missing', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('name', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('needle', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('ok', 9, 0.025280898876, 72, 0.030277544155, 147.389234176781, -0.019959286084, 0.999864599449, 147.643808475221, 0.234615012355, 1.001591590096), ('parser', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('path', 8, 0.022471910112, 56, 0.023549201009, 147.450751866935, 0.041558404069, 1.000281925456, 147.664147611754, 0.254954148889, 1.001729567491), ('print', 7, 0.019662921348, 42, 0.017661900757, 147.512269557088, 0.103076094223, 1.000699251463, 147.619387745648, 0.210194282783, 1.001425923837), ('published', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('rcl_hits', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('re', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('read', 6, 0.016853932584, 30, 0.012615643398, 147.573787247242, 0.164593784377, 1.001116577471, 147.510755611228, 0.101562148362, 1.000688981101), ('read_text', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('rel', 16, 0.044943820225, 240, 0.100925147183, 146.958610345705, -0.45058311716, 0.996943317397, 145.570541973829, -1.838651489036, 0.98752688726), ('replace', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('root', 15, 0.042134831461, 210, 0.088309503785, 147.020128035859, -0.389065427007, 0.997360643404, 146.08296581334, -1.326227649525, 0.991003087268), ('s', 5, 0.01404494382, 20, 0.008410428932, 147.635304937396, 0.22611147453, 1.001533903478, 147.339454885186, -0.069738577679, 0.999526904828), ('sdf', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('self_test', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('set', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('shutil', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('sorted', 9, 0.025280898876, 72, 0.030277544155, 147.389234176781, -0.019959286084, 0.999864599449, 147.643808475221, 0.234615012355, 1.001591590096), ('str', 13, 0.036516853933, 156, 0.065601345669, 147.143163416166, -0.266030046699, 0.998195295419, 146.886092336123, -0.523101126743, 0.996451367011), ('subscribed', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('target', 3, 0.008426966292, 6, 0.00252312868, 147.758340317703, 0.349146854838, 1.002368555493, 146.813549946138, -0.595643516727, 0.995959251233), ('tmp', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405), ('warnings', 13, 0.036516853933, 156, 0.065601345669, 147.143163416166, -0.266030046699, 0.998195295419, 146.886092336123, -0.523101126743, 0.996451367011), ('work', 4, 0.011235955056, 12, 0.005046257359, 147.696822627549, 0.287629164684, 1.001951229485, 147.106666666667, -0.302526796199, 0.997947707405)], (45, (-0.534206558715, -0.302526796199, -7.631818602113, 0.254954148889), (0.996376029567, 0.997947707405, 0.948226983522, 1.001729567491), (0.153657306127, 0.287629164684, -0.881206948236, 0.349146854838)), ((4, 26, 8, 0, 7), (['append', 'errors', 'rel', 'root'], ['EXPECTED_SUBSCRIBE', '_', 'args', 'artifacts', 'bool', 'documented', 'dst', 'findall', 'missing', 'name', 'needle', 'parser', 'published', 'rcl_hits', 'read_text', 'replace', 'sdf', 'self_test', 'set', 'shutil', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], ['EXPECTED_PUBLISH', 'REQUIRED', 'base', 'check', 'failures', 'main', 're', 's'], [], ['Path', 'list', 'ok', 'path', 'print', 'read', 'sorted']), [('errors', 23, -7.631818602113, 0.948226983522, -0.881206948236), ('append', 16, -1.838651489036, 0.98752688726, -0.45058311716), ('rel', 16, -1.838651489036, 0.98752688726, -0.45058311716), ('root', 15, -1.326227649525, 0.991003087268, -0.389065427007), ('str', 13, -0.523101126743, 0.996451367011, -0.266030046699), ('warnings', 13, -0.523101126743, 0.996451367011, -0.266030046699), ('REQUIRED', 11, -0.006385455491, 0.999956682108, -0.142994666392), ('ok', 9, 0.234615012355, 1.001591590096, -0.019959286084), ('sorted', 9, 0.234615012355, 1.001591590096, -0.019959286084), ('Path', 8, 0.254954148889, 1.001729567491, 0.041558404069)], [('_', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('bool', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('documented', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('dst', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('findall', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('needle', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('published', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('read_text', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('replace', 3, -0.595643516727, 0.995959251233, 0.349146854838), ('self_test', 3, -0.595643516727, 0.995959251233, 0.349146854838)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-chao-lee inventory")
 if any("identifier-chao-lee" in t for t in md_texts): p.append("md identifier-chao-lee anchor divergence")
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
  self.assertTrue(problems(src,["identifier-chao-lee"]))
if __name__=="__main__": unittest.main()
