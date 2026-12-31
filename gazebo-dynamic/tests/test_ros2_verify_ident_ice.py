import ast,collections,math,os,unittest
# Distinct case-sensitively; ICE incidence-coverage richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def blocks(seq):
 N=len(seq)
 if N==0: return (0,[],{})
 m=min(10,N); base=N//m; rem=N%m
 sizes=[base+1 if i<rem else base for i in range(m)]
 g={}; pos=0
 for bi,size in enumerate(sizes):
  for v in set(seq[pos:pos+size]): g[v]=g.get(v,0)+1
  pos+=size
 return (m,sizes,g)
def ice_of(seq,t):
 m,sizes,g=blocks(seq); V=len(g)
 Q=collections.Counter(g.values()); Q1=Q.get(1,0)
 Sinfreq=sum(1 for v in g.values() if v<=t); Sfreq=V-Sinfreq
 ninfreq=sum(v for v in g.values() if v<=t)
 C=1-Q1/ninfreq if ninfreq else 0.0
 if C<=0 or ninfreq<2: gamma2=0.0
 else:
  gamma2=max(Sinfreq/C*(sum(k*(k-1)*Q.get(k,0) for k in range(1,t+1)))/(ninfreq*(ninfreq-1))-1,0.0)
 Sice=Sfreq+Sinfreq/C+(Q1/C)*gamma2 if C>0 else float(V)
 return (Sinfreq,Sfreq,ninfreq,C,gamma2,Sice)
def ace10(fs):
 fs=[f for f in fs if f>0]; V=len(fs); Vk=collections.Counter(fs); V1=Vk.get(1,0)
 Srare=sum(1 for f in fs if f<=10); Sabund=V-Srare
 nrare=sum(f for f in fs if f<=10); C=1-V1/nrare if nrare else 0.0
 if C<=0 or nrare<2: gamma2=0.0
 else: gamma2=max(Srare/C*(sum(k*(k-1)*Vk.get(k,0) for k in range(1,11)))/(nrare*(nrare-1))-1,0.0)
 return Sabund+Srare/C+(V1/C)*gamma2 if C>0 else float(V)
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
 m,sizes,g=blocks(x); Q=collections.Counter(g.values())
 Q1=Q.get(1,0); Q2=Q.get(2,0); gsum=sum(g.values())
 gs=sorted(g.values()); gmu=gsum/V if V else 0.0
 gstd=math.sqrt(sum((v-gmu)**2 for v in g.values())/V) if V else 0.0
 qrows=[]; cum=0
 for k in range(1,11):
  obs=Q.get(k,0); cum+=obs
  qrows.append((k,obs,r12(obs/V) if V else 0.0,r12(cum/V) if V else 0.0))
 design=(m,sizes,qrows,r12(gmu),r12(med7(gs)) if V else 0.0,r12(gstd),
  r12(Q1/V) if V else 0.0,r12(Q.get(m,0)/V) if V else 0.0)
 rows=[]; ices={}
 for t in (3,5,10):
  Sinfreq,Sfreq,ninfreq,C,gamma2,Sice=ice_of(x,t); ices[t]=Sice
  rows.append((t,Sinfreq,Sfreq,ninfreq,r12(C),r12(gamma2),r12(Sice),
   r12(Sice-V),r12(V/Sice) if Sice else 0.0,
   r12((Sice-V)/Sice) if Sice else 0.0,r12(Sinfreq/V) if V else 0.0,
   r12(ninfreq/gsum) if gsum else 0.0,r12(Sfreq/V) if V else 0.0,
   r12((gsum-ninfreq)/gsum) if gsum else 0.0))
 vals=[ices[3],ices[5],ices[10],float(V)]; pairs=[]
 for i in range(4):
  for j in range(i+1,4):
   pairs.append((r12(vals[i]-vals[j]),r12(vals[i]/vals[j]) if vals[j] else 0.0))
 fac=(m-1)/m if m else 0.0
 chao2=V+fac*Q1*Q1/(2*Q2) if Q2>0 else V+fac*Q1*(Q1-1)/2
 chao2bc=V+fac*Q1*(Q1-1)/(2*(Q2+1))
 ij1=V+Q1*(m-1)/m if m else 0.0
 ij2=V+Q1*(2*m-3)/m-Q2*(m-2)**2/(m*(m-1)) if m>=2 else 0.0
 iboot=V+sum((1-v/m)**m for v in g.values()) if m else 0.0
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 comps=[chao2,chao2bc,ij1,ij2,iboot,ace10(list(freq.values())),Sc,Sbc,
  1-V1/N if N else 0.0,(V-1)/math.log(N) if N>1 else 0.0,
  V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 comp_pairs=[(r12(ices[5]-c),r12(ices[5]/c) if c else 0.0) for c in comps]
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
 base=ices[5]
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0
  last=max(i for i,u in enumerate(x) if u==v)
  S_occ=ice_of(x[:last]+x[last+1:],5)[5]
  S_type=ice_of([u for u in x if u!=v],5)[5]
  delta=S_type-base; ratio=S_type/base if base else 0.0; odelta=S_occ-base
  detail.append((v,f,r12(p),g[v],r12(S_occ),r12(odelta),
   r12(S_occ/base) if base else 0.0,r12(S_type),r12(delta),r12(ratio)))
  E.append((v,f,g[v],delta,ratio,odelta))
 agg=(len(E),summ([d for _,_,_,d,_,_ in E]),summ([r for _,_,_,_,r,_ in E]),
  summ([o for _,_,_,_,_,o in E]))
 db=[sorted(v for v,_,_,d,_,_ in E if d<-1),
  sorted(v for v,_,_,d,_,_ in E if -1<=d<-0.1),
  sorted(v for v,_,_,d,_,_ in E if -0.1<=d<0),
  sorted(v for v,_,_,d,_,_ in E if 0<=d<0.1),
  sorted(v for v,_,_,d,_,_ in E if d>=0.1)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(v,f,gv,r12(d),r12(r),r12(o)) for v,f,gv,d,r,o in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,f,gv,r12(d),r12(r),r12(o)) for v,f,gv,d,r,o in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  design,rows,pairs,fam,comp_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (10, [36, 36, 36, 36, 36, 36, 35, 35, 35, 35], [(1, 47, 0.47, 0.47), (2, 28, 0.28, 0.75), (3, 10, 0.1, 0.85), (4, 6, 0.06, 0.91), (5, 4, 0.04, 0.95), (6, 1, 0.01, 0.96), (7, 2, 0.02, 0.98), (8, 1, 0.01, 0.99), (9, 0, 0.0, 0.99), (10, 1, 0.01, 1.0)], 2.15, 2.0, 1.675559608012, 0.47, 0.01), [(3, 85, 15, 133, 0.646616541353, 0.0, 146.453488372093, 46.453488372093, 0.682810639143, 0.317189360857, 0.85, 0.618604651163, 0.15, 0.381395348837), (5, 95, 5, 177, 0.734463276836, 0.112762237762, 141.562069661108, 41.562069661108, 0.706403913417, 0.293596086583, 0.95, 0.823255813953, 0.05, 0.176744186047), (10, 100, 0, 215, 0.781395348837, 0.468624833111, 156.1634163011, 56.1634163011, 0.640354843462, 0.359645156538, 1.0, 1.0, 0.0, 0.0)], [(4.891418710985, 1.034553173196), (-9.709927929007, 0.93782200621), (46.453488372093, 1.464534883721), (-14.601346639992, 0.90649956958), (41.562069661108, 1.415620696611), (56.1634163011, 1.561634163011)], (135.501785714286, 133.548275862069, 142.3, 159.988888888889, 119.7171417663, 125.220667247128, 122.260869565217, 120.666666666667, 0.910112359551, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(6.060283946822, 1.044724753367), (8.013793799039, 1.060006718524), (-0.737930338892, 0.994814263254), (-18.426819227781, 0.88482438152), (21.844927894808, 1.182471178083), (16.34140241398, 1.130500841221), (19.301200095891, 1.157868990827), (20.895402994441, 1.173166323158), (140.651957301558, 155.543508639983), (124.710807146624, 8.400680337122), (136.262080261076, 26.709877883956), (141.281170784704, 503.960967993545)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 3, 141.030665008069, -0.531404653039, 0.996246136735, 143.221796407186, 1.659726746077, 1.011724374686), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 2, 141.030665008069, -0.531404653039, 0.996246136735, 145.811947040176, 4.249877379068, 1.030021300121), ('Path', 8, 0.022471910112, 5, 143.894685087762, 2.332615426654, 1.016477686659, 142.521428571429, 0.95935891032, 1.006776948886), ('REQUIRED', 11, 0.030898876404, 7, 143.894685087762, 2.332615426654, 1.016477686659, 139.179577033727, -2.382492627381, 0.983169978843), ('_', 3, 0.008426966292, 3, 144.08125, 2.519180338892, 1.0177955885, 143.575040479163, 2.012970818055, 1.014219704635), ('append', 16, 0.044943820225, 5, 141.562069661108, 0.0, 1.0, 135.107780988826, -6.454288672282, 0.954406652236), ('args', 4, 0.011235955056, 1, 141.390971908779, -0.171097752329, 0.998791358782, 140.848741367788, -0.71332829332, 0.99496102102), ('artifacts', 4, 0.011235955056, 2, 141.562069661108, 0.0, 1.0, 141.397824342223, -0.164245318885, 0.99883976464), ('base', 5, 0.01404494382, 4, 143.521428571429, 1.95935891032, 1.01384098802, 141.047611125898, -0.51445853521, 0.996365844774), ('bool', 3, 0.008426966292, 3, 144.08125, 2.519180338892, 1.0177955885, 143.575040479163, 2.012970818055, 1.014219704635), ('check', 5, 0.01404494382, 5, 140.49926035503, -1.062809306079, 0.99249227347, 137.166399485352, -4.395670175756, 0.968948813858), ('documented', 3, 0.008426966292, 1, 141.030665008069, -0.531404653039, 0.996246136735, 140.855418238147, -0.706651422962, 0.995008186694), ('dst', 3, 0.008426966292, 1, 141.562069661108, 0.0, 1.0, 138.654509983234, -2.907559677874, 0.979460884651), ('errors', 23, 0.064606741573, 10, 141.390971908779, -0.171097752329, 0.998791358782, 144.757274974476, 3.195205313368, 1.022571055375), ('failures', 5, 0.01404494382, 4, 143.894685087762, 2.332615426654, 1.016477686659, 138.213114754098, -3.34895490701, 0.976342851478), ('findall', 3, 0.008426966292, 2, 143.521428571429, 1.95935891032, 1.01384098802, 146.120093531447, 4.558023870339, 1.032198058995), ('list', 7, 0.019662921348, 3, 141.727827139509, 0.165757478401, 1.001170917314, 142.725643907457, 1.163574246349, 1.008219534012), ('main', 5, 0.01404494382, 4, 141.030665008069, -0.531404653039, 0.996246136735, 138.779298727029, -2.782770934079, 0.98034239722), ('missing', 4, 0.011235955056, 2, 143.894685087762, 2.332615426654, 1.016477686659, 143.352245955982, 1.790176294874, 1.012645875404), ('name', 4, 0.011235955056, 3, 144.08125, 2.519180338892, 1.0177955885, 143.788286029485, 2.226216368377, 1.015726079547), ('needle', 3, 0.008426966292, 2, 144.08125, 2.519180338892, 1.0177955885, 143.575040479163, 2.012970818055, 1.014219704635), ('ok', 9, 0.025280898876, 3, 143.894685087762, 2.332615426654, 1.016477686659, 141.32323092927, -0.238838731838, 0.998312833852), ('parser', 4, 0.011235955056, 2, 141.390971908779, -0.171097752329, 0.998791358782, 143.352245955982, 1.790176294874, 1.012645875404), ('path', 8, 0.022471910112, 2, 141.562069661108, 0.0, 1.0, 137.112791134485, -4.449278526623, 0.968570122369), ('print', 7, 0.019662921348, 4, 141.390971908779, -0.171097752329, 0.998791358782, 140.839810849596, -0.722258811512, 0.99489793549), ('published', 3, 0.008426966292, 2, 143.521428571429, 1.95935891032, 1.01384098802, 143.415293670455, 1.853224009347, 1.013091246926), ('rcl_hits', 4, 0.011235955056, 3, 141.562069661108, 0.0, 1.0, 141.397824342223, -0.164245318885, 0.99883976464), ('re', 5, 0.01404494382, 3, 141.727827139509, 0.165757478401, 1.001170917314, 140.626244382335, -0.935825278773, 0.993389293608), ('read', 6, 0.016853932584, 4, 140.243400486036, -1.318669175072, 0.990684869342, 140.626244382335, -0.935825278773, 0.993389293608), ('read_text', 3, 0.008426966292, 3, 144.262273352133, 2.700203691025, 1.019074344544, 144.30240908603, 2.740339424922, 1.019357864939), ('rel', 16, 0.044943820225, 7, 144.24046582622, 2.678396165112, 1.018920295327, 135.107780988826, -6.454288672282, 0.954406652236), ('replace', 3, 0.008426966292, 2, 144.08125, 2.519180338892, 1.0177955885, 141.049247220205, -0.512822440903, 0.996377402209), ('root', 15, 0.042134831461, 8, 141.390971908779, -0.171097752329, 0.998791358782, 142.148658011688, 0.58658835058, 1.004143683064), ('s', 5, 0.01404494382, 2, 141.562069661108, 0.0, 1.0, 141.749644509688, 0.18757484858, 1.001325036071), ('sdf', 4, 0.011235955056, 2, 140.648441456987, -0.913628204122, 0.993546094612, 140.47266995112, -1.089399709988, 0.992304437816), ('self_test', 3, 0.008426966292, 2, 141.390971908779, -0.171097752329, 0.998791358782, 140.848741367788, -0.71332829332, 0.99496102102), ('set', 3, 0.008426966292, 2, 143.521428571429, 1.95935891032, 1.01384098802, 146.120093531447, 4.558023870339, 1.032198058995), ('shutil', 3, 0.008426966292, 2, 144.08125, 2.519180338892, 1.0177955885, 143.575040479163, 2.012970818055, 1.014219704635), ('sorted', 9, 0.025280898876, 4, 141.188134298248, -0.37393536286, 0.997358505963, 137.797624385946, -3.764445275162, 0.973407811258), ('str', 13, 0.036516853933, 5, 140.648441456987, -0.913628204122, 0.993546094612, 139.641079317269, -1.920990343839, 0.986430049035), ('subscribed', 3, 0.008426966292, 1, 141.030665008069, -0.531404653039, 0.996246136735, 143.415293670455, 1.853224009347, 1.013091246926), ('target', 3, 0.008426966292, 1, 144.08125, 2.519180338892, 1.0177955885, 141.049247220205, -0.512822440903, 0.996377402209), ('tmp', 4, 0.011235955056, 3, 144.262273352133, 2.700203691025, 1.019074344544, 143.82682946683, 2.264759805721, 1.015998351897), ('warnings', 13, 0.036516853933, 6, 141.390971908779, -0.171097752329, 0.998791358782, 135.434314466574, -6.127755194534, 0.956713297501), ('work', 4, 0.011235955056, 2, 144.08125, 2.519180338892, 1.0177955885, 143.318371998372, 1.756302337264, 1.012406588442)], (45, (-0.165961989558, -0.164245318885, -6.454288672282, 4.558023870339), (0.998827638011, 0.99883976464, 0.954406652236, 1.032198058995), (0.880597693464, 0.0, -1.318669175072, 2.700203691025)), ((12, 12, 0, 0, 21), (['REQUIRED', 'append', 'check', 'dst', 'failures', 'main', 'path', 'rel', 'sdf', 'sorted', 'str', 'warnings'], ['args', 'artifacts', 'base', 'documented', 'ok', 'print', 'rcl_hits', 're', 'read', 'replace', 'self_test', 'target'], [], [], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'bool', 'errors', 'findall', 'list', 'missing', 'name', 'needle', 'parser', 'published', 'read_text', 'root', 's', 'set', 'shutil', 'subscribed', 'tmp', 'work']), [('errors', 23, 10, 3.195205313368, 1.022571055375, -0.171097752329), ('append', 16, 5, -6.454288672282, 0.954406652236, 0.0), ('rel', 16, 7, -6.454288672282, 0.954406652236, 2.678396165112), ('root', 15, 8, 0.58658835058, 1.004143683064, -0.171097752329), ('str', 13, 5, -1.920990343839, 0.986430049035, -0.913628204122), ('warnings', 13, 6, -6.127755194534, 0.956713297501, -0.171097752329), ('REQUIRED', 11, 7, -2.382492627381, 0.983169978843, 2.332615426654), ('ok', 9, 3, -0.238838731838, 0.998312833852, 2.332615426654), ('sorted', 9, 4, -3.764445275162, 0.973407811258, -0.37393536286), ('Path', 8, 5, 0.95935891032, 1.006776948886, 2.332615426654)], [('_', 3, 3, 2.012970818055, 1.014219704635, 2.519180338892), ('bool', 3, 3, 2.012970818055, 1.014219704635, 2.519180338892), ('documented', 3, 1, -0.706651422962, 0.995008186694, -0.531404653039), ('dst', 3, 1, -2.907559677874, 0.979460884651, 0.0), ('findall', 3, 2, 4.558023870339, 1.032198058995, 1.95935891032), ('needle', 3, 2, 2.012970818055, 1.014219704635, 2.519180338892), ('published', 3, 2, 1.853224009347, 1.013091246926, 1.95935891032), ('read_text', 3, 3, 2.740339424922, 1.019357864939, 2.700203691025), ('replace', 3, 2, -0.512822440903, 0.996377402209, 2.519180338892), ('self_test', 3, 2, -0.71332829332, 0.99496102102, -0.171097752329)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-ice inventory")
 if any("identifier-ice" in t for t in md_texts): p.append("md identifier-ice anchor divergence")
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
  self.assertTrue(problems(src,["identifier-ice"]))
if __name__=="__main__": unittest.main()
