import ast,collections,math,os,unittest
# Distinct case-sensitively; Miller-Madow bias correction.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def mm(fs):
 fs=[f for f in fs if f>0]; V=len(fs); N=sum(fs)
 H=-sum((f/N)*math.log(f/N) for f in fs) if N else 0.0
 return H+(V-1)/(2*N) if N else 0.0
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
 H=-sum((f/N)*math.log(f/N) for f in freq.values()) if N else 0.0
 B=(V-1)/(2*N) if N else 0.0; base=H+B; eff=math.exp(base)
 lnV=math.log(V) if V>0 else 0.0; ev=base/lnV if V>1 else 0.0
 fam=tuple(r12(v) for v in (H,H/math.log(2),H/math.log(10),B,base,
  base/math.log(2),base/math.log(10),eff,ev,1-ev,lnV-base,
  B/base if base else 0.0,B/H if H else 0.0))
 C=1-V1/N if N else 0.0; P=sum(f*(f-1) for f in freq.values())
 lam=2*V2/V1 if V1 else 0.0; qz=1-math.exp(-lam)
 Sz=V/qz if qz>0 else float(V)
 Sc=V+V1*V1/(2*V2) if V2>0 else V+V1*(V1-1)/2
 Sbc=V+V1*(V1-1)/(2*(V2+1))
 A10=sum(k*Vk.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*Vk.get(k,0) for k in range(1,11))
 Scb=V+A10*A10/B10 if B10>0 else float(V)
 g2raw=(V/C)*P/(N*(N-1))-1 if N>1 and C>0 else 0.0
 Scl=V/C+N*(1-C)/C*max(g2raw,0.0) if C>0 else float(V)
 Set=V+sum(((-1)**(k+1))*Vk.get(k,0) for k in range(1,11))
 Sj1=V+V1*(N-1)/N if N else float(V)
 Sj2=V+V1*(2*N-3)/N-V2*(N-2)**2/(N*(N-1)) if N>1 else float(V)
 Sboot=V+sum((1-f/N)**N for f in freq.values()) if N else 0.0
 Srich=[Sc,Sbc,Sj1,Sj2,Sboot,V/C if C>0 else float(V),Sz,Scb,Scl,Set,Set]
 variants=[]
 for Sv in Srich:
  Hv=H+(Sv-1)/(2*N) if N else H
  variants.append((r12(Sv),r12(Hv),r12(math.exp(Hv)),
   r12(Hv/lnV) if V>1 else 0.0,r12(Hv-base),r12(Hv/base) if base else 0.0))
 scalevars=[]
 for c in (0.5,2.0,4.0):
  Hv=H+c*B
  scalevars.append((c,r12(Hv),r12(Hv-base),r12(Hv/base) if base else 0.0))
 # sensitivity: only named quantity changed in H_mm formula, H fixed.
 # V_1 does not enter (V-1)/(2N), so delta 0.0 (pinned literally).
 sens_specs=[(V+1,N),(max(V-1,1),N),(V,N+1),(V,max(N-1,1)),(V,N),(V,N)]
 perts=[]
 for Vp,Np in sens_specs:
  Hp=H+(Vp-1)/(2*Np) if Np else H
  perts.append((r12(Hp),r12(Hp-base),r12(Hp/base) if base else 0.0))
 Hcs=0.0
 for f in freq.values():
  qq=C*f/N if N else 0.0; dd=1-(1-qq)**N if N else 0.0
  Hcs+=-qq*math.log(qq)/dd if qq>0 and dd>0 else 0.0
 loo=[]
 for v in freq:
  fs=[freq[u]-1 if u==v else freq[u] for u in freq]; fs=[f for f in fs if f>0]
  Np=sum(fs); Hp=-sum((f/Np)*math.log(f/Np) for f in fs) if Np else 0.0
  loo.append(freq[v]*Hp)
 jack=N*H-(N-1)*(sum(loo)/N) if N else 0.0
 simp=sum((f/N)**2 for f in freq.values()) if N else 0.0
 ent_comps=[Hcs,jack,simp,1-simp,-math.log(simp) if simp>0 else 0.0,
  max(freq.values())/N if N else 0.0]
 rich_comps=[Sc,Sbc,Sz,Scb,Scl,Set,Set,Sj1,Sj2,Sboot,V/C if C>0 else float(V),
  (V-1)/math.log(N) if N>1 else 0.0,V/math.sqrt(N) if N else 0.0,V/N if N else 0.0]
 ent_pairs=[(r12(c-base),r12(c/base) if base else 0.0) for c in ent_comps]
 rich_pairs=[(r12(c-eff),r12(c/eff) if eff else 0.0) for c in rich_comps]
 comp=tuple(r12(v) for v in ent_comps+rich_comps)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0; cumshare=0.0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  share=(obs*(k/N)*(-math.log(k/N))/H) if N and H and k<N else 0.0
  cumshare+=share
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0,r12(share),r12(cumshare)))
 gt2=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 gshare=sum(obs*(k/N)*(-math.log(k/N))/H for k,obs in Vk.items() if k>10 and N and H and k<N)
 spectrum.append((">10",gt2,r12(gt2/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt2)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0,
  r12(gshare),r12(cumshare+gshare)))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; p=f/N if N else 0.0; term=-p*math.log(p) if p>0 else 0.0
  H_occ=mm([(freq[u]-1 if u==v else freq[u]) for u in freq])
  H_type=mm([freq[u] for u in freq if u!=v])
  delta=H_type-base; ratio=H_type/base if base else 0.0; odelta=H_occ-base
  detail.append((v,f,r12(p),r12(term),r12(term/H) if H else 0.0,
   r12(H_occ),r12(odelta),r12(H_occ/base) if base else 0.0,
   r12(H_type),r12(delta),r12(ratio)))
  E.append((v,f,delta,ratio,odelta))
 agg=(len(E),summ([d for _,_,d,_,_ in E]),summ([r for _,_,_,r,_ in E]),
  summ([o for _,_,_,_,o in E]))
 db=[sorted(v for v,_,d,_,_ in E if d<-0.1),
  sorted(v for v,_,d,_,_ in E if -0.1<=d<-0.01),
  sorted(v for v,_,d,_,_ in E if -0.01<=d<0),
  sorted(v for v,_,d,_,_ in E if 0<=d<0.01),
  sorted(v for v,_,d,_,_ in E if 0.01<=d<0.1),
  sorted(v for v,_,d,_,_ in E if d>=0.1)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(v,f,r12(d),r12(o)) for v,f,d,_,o in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,f,r12(d),r12(o)) for v,f,d,_,o in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  fam,variants,scalevars,perts,comp,ent_pairs,rich_pairs,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (4.203165325908, 6.063885771723, 1.825411507569, 0.13904494382, 4.342210269728, 6.264485222633, 1.885797959406, 76.877271197883, 0.942898979703, 0.057101020297, 0.26295991626, 0.032021697519, 0.033081007536), [(122.260869565217, 4.373475535971, 79.318828636228, 0.949688146006, 0.031265266243, 1.007200311432), (120.666666666667, 4.371236486956, 79.141428568951, 0.94920194269, 0.029026217228, 1.006684664129), (131.910112359551, 4.387027843266, 80.401098840865, 0.952630992143, 0.044817573539, 1.010321373392), (140.923975312549, 4.399687763144, 81.425440671824, 0.955380058815, 0.057477493417, 1.013236920795), (115.768496894357, 4.364357035029, 78.598847386114, 0.947708088684, 0.022146765301, 1.005100343817), (109.876543209877, 4.35608181918, 77.951108743434, 0.945911148394, 0.013871549452, 1.003194582618), (131.151121898657, 4.385961845428, 80.315437109023, 0.952399513654, 0.0437515757, 1.010075876796), (181.580263157895, 4.456789291017, 86.210268182064, 0.967779498047, 0.114579021289, 1.02638725768), (147.409193462865, 4.408796215603, 82.170488391951, 0.957357934136, 0.066585945875, 1.015334574269), (121, 4.37170465175, 79.178488473949, 0.949303603383, 0.029494382022, 1.006792481292), (121, 4.37170465175, 79.178488473949, 0.949303603383, 0.029494382022, 1.006792481292)], [(0.5, 4.272687797818, -0.06952247191, 0.983989151241), (2.0, 4.481255213548, 0.13904494382, 1.032021697519), (4.0, 4.759345101188, 0.417134831461, 1.096065092556)], [(4.34361476411, 0.001404494382, 1.00032345149), (4.340805775346, -0.001404494382, 0.99967654851), (4.341820788092, -0.000389481635, 0.999910303368), (4.342601945626, 0.000391675898, 1.000090201965), (4.342210269728, 0.0, 1.0), (4.342210269728, 0.0, 1.0)], (4.411766177961, 4.399912908497, 0.021572402474, 0.978427597526, 3.83634044442, 0.064606741573, 122.260869565217, 120.666666666667, 131.151121898657, 181.580263157895, 147.409193462865, 121, 121, 131.910112359551, 140.923975312549, 115.768496894357, 109.876543209877, 16.851262514485, 5.299989400032, 0.280898876404, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(0.069555908233, 1.01601854906), (0.057702638769, 1.013288771198), (-4.320637867253, 0.004968069516), (-3.363782672202, 0.225329391427), (-0.505869825308, 0.883499463664), (-4.277603528155, 0.014878768544)], [(45.383598367334, 1.590338310143), (43.789395468784, 1.569601324117), (54.273850700774, 1.705980452416), (104.702991960012, 2.361949901818), (70.531922264982, 1.917461314196), (44.122728802117, 1.573937239377), (44.122728802117, 1.573937239377), (55.032841161668, 1.715853207381), (64.046704114667, 1.833103245169), (38.891225696474, 1.505887176931), (32.999272011994, 1.429246141256), (-60.026008683398, 0.21919693886), (-71.577281797851, 0.068940914752), (-76.596372321478, 0.003653861174)], [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449, 0.125639516948, 0.125639516948), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596, 0.159298112143, 0.284937629091), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685, 0.134065210261, 0.419002839352), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247, 0.119990798846, 0.538993638198), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989, 0.099772484898, 0.638766123096), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573, 0.016372778094, 0.65513890119), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427, 0.036760877427, 0.691899778617), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494, 0.040584600071, 0.732484378688), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247, 0.044240809083, 0.776725187771), (10, 0, 0.0, 0.0, 0.93, 0.699438202247, 0.0, 0.776725187771), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0, 0.223274812229, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('Path', 8, 0.022471910112, 0.085291891892, 0.020292300035, 4.343570401109, 0.001360131381, 1.000313234804, 4.330613537743, -0.011596731984, 0.997329302069), ('REQUIRED', 11, 0.030898876404, 0.107436488872, 0.025560852487, 4.344519234294, 0.002308964566, 1.000531748677, 4.336959964395, -0.005250305333, 0.998790868013), ('_', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('append', 16, 0.044943820225, 0.139431101511, 0.033172880603, 4.345616894769, 0.003406625041, 1.000784537097, 4.35310130995, 0.010891040222, 1.00250817891), ('args', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('artifacts', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('base', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('bool', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('check', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('documented', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('dst', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('errors', 23, 0.064606741573, 0.176986066975, 0.04210780525, 4.346666941116, 0.004456671388, 1.001026360105, 4.384622618527, 0.0424123488, 1.009767456241), ('failures', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('findall', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('list', 7, 0.019662921348, 0.077256022676, 0.018380438714, 4.343166606568, 0.00095633684, 1.000220241946, 4.329206268572, -0.013004001155, 0.997005211552), ('main', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('missing', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('name', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('needle', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('ok', 9, 0.025280898876, 0.092975717364, 0.022120404542, 4.343923436524, 0.001713166797, 1.000394537963, 4.33239837371, -0.009811896018, 0.99774034526), ('parser', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('path', 8, 0.022471910112, 0.085291891892, 0.020292300035, 4.343570401109, 0.001360131381, 1.000313234804, 4.330613537743, -0.011596731984, 0.997329302069), ('print', 7, 0.019662921348, 0.077256022676, 0.018380438714, 4.343166606568, 0.00095633684, 1.000220241946, 4.329206268572, -0.013004001155, 0.997005211552), ('published', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('rcl_hits', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('re', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('read', 6, 0.016853932584, 0.068817493173, 0.016372778094, 4.342694924949, 0.000484655221, 1.000111614867, 4.328224790641, -0.013985479087, 0.996779179676), ('read_text', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('rel', 16, 0.044943820225, 0.139431101511, 0.033172880603, 4.345616894769, 0.003406625041, 1.000784537097, 4.35310130995, 0.010891040222, 1.00250817891), ('replace', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('root', 15, 0.042134831461, 0.133435977377, 0.031746545051, 4.345428961987, 0.003218692259, 1.000741256655, 4.349396462199, 0.007186192472, 1.00165496188), ('s', 5, 0.01404494382, 0.059908607, 0.014253212128, 4.342127727384, -8.2542344e-05, 0.999980990708, 4.327734102104, -0.014476167624, 0.996666175352), ('sdf', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('self_test', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('set', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('shutil', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('sorted', 9, 0.025280898876, 0.092975717364, 0.022120404542, 4.343923436524, 0.001713166797, 1.000394537963, 4.33239837371, -0.009811896018, 0.99774034526), ('str', 13, 0.036516853933, 0.120870106332, 0.028756924118, 4.345010684375, 0.002800414647, 1.000644928383, 4.342674638089, 0.000464368362, 1.000106942855), ('subscribed', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('target', 3, 0.008426966292, 0.040249874513, 0.009576086447, 4.340458798897, -0.001751470831, 0.999596640715, 4.328641860632, -0.013568409095, 0.996875229836), ('tmp', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505), ('warnings', 13, 0.036516853933, 0.120870106332, 0.028756924118, 4.345010684375, 0.002800414647, 1.000644928383, 4.342674638089, 0.000464368362, 1.000106942855), ('work', 4, 0.011235955056, 0.050434116514, 0.011999079885, 4.341415976569, -0.000794293159, 0.999817076302, 4.327826326974, -0.014383942754, 0.996687414505)], (45, (-0.010019600279, -0.013568409095, -0.014476167624, 0.0424123488), (0.997692511496, 0.996875229836, 0.996666175352, 1.009767456241), (-4.6644151e-05, -0.000794293159, -0.001751470831, 0.004456671388)), ((0, 36, 3, 3, 3, 0), ([], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['REQUIRED', 'ok', 'sorted'], ['root', 'str', 'warnings'], ['append', 'errors', 'rel'], []), [('errors', 23, 0.0424123488, 0.004456671388), ('append', 16, 0.010891040222, 0.003406625041), ('rel', 16, 0.010891040222, 0.003406625041), ('root', 15, 0.007186192472, 0.003218692259), ('str', 13, 0.000464368362, 0.002800414647), ('warnings', 13, 0.000464368362, 0.002800414647), ('REQUIRED', 11, -0.005250305333, 0.002308964566), ('ok', 9, -0.009811896018, 0.001713166797), ('sorted', 9, -0.009811896018, 0.001713166797), ('Path', 8, -0.011596731984, 0.001360131381)], [('_', 3, -0.013568409095, -0.001751470831), ('bool', 3, -0.013568409095, -0.001751470831), ('documented', 3, -0.013568409095, -0.001751470831), ('dst', 3, -0.013568409095, -0.001751470831), ('findall', 3, -0.013568409095, -0.001751470831), ('needle', 3, -0.013568409095, -0.001751470831), ('published', 3, -0.013568409095, -0.001751470831), ('read_text', 3, -0.013568409095, -0.001751470831), ('replace', 3, -0.013568409095, -0.001751470831), ('self_test', 3, -0.013568409095, -0.001751470831)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-miller-madow inventory")
 if any("identifier-miller-madow" in t for t in md_texts): p.append("md identifier-miller-madow anchor divergence")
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
  self.assertTrue(problems(src,["identifier-miller-madow"]))
if __name__=="__main__": unittest.main()
