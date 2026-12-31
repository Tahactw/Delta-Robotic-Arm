import ast,collections,math,os,unittest
# Distinct case-sensitively; Heaps vocabulary growth.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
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
 freq=collections.Counter(x); n=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 first={}
 for i,name in enumerate(x):
  if name not in first: first[name]=i
 def V(m): return len(set(x[:m]))
 ms=sorted({m for m in (1,2,3,5,10,25,50,100,
  math.ceil(N/8),math.ceil(N/4),math.ceil(3*N/8),math.ceil(N/2),
  math.ceil(5*N/8),math.ceil(3*N/4),math.ceil(7*N/8),N) if 1<=m<=N})
 checks=[(m,V(m),r12(V(m)/m) if m else 0.0,r12(V(m)/n) if n else 0.0) for m in ms]
 incs=[(ms[i],ms[i+1],V(ms[i+1])-V(ms[i]),r12((V(ms[i+1])-V(ms[i]))/(ms[i+1]-ms[i])))
  for i in range(len(ms)-1)]
 pts=[(math.log(m),math.log(V(m))) for m in ms if m>=10 and V(m)>0]
 if len(pts)<2: pts=[(math.log(m),math.log(V(m))) for m in ms if m>1 and V(m)>0]
 if len(pts)>=2:
  mx=sum(p[0] for p in pts)/len(pts); my=sum(p[1] for p in pts)/len(pts)
  beta=sum((p[0]-mx)*(p[1]-my) for p in pts)/sum((p[0]-mx)**2 for p in pts)
  inter=my-beta*mx; K=math.exp(inter)
  ssres=sum((p[1]-(inter+beta*p[0]))**2 for p in pts)
  sstot=sum((p[1]-my)**2 for p in pts)
  R2=1-ssres/sstot if sstot else 0.0
  pred=K*N**beta if N else 0.0
  fit=(r12(beta),r12(inter),r12(K),r12(R2),r12(pred),r12(n/pred) if pred else 0.0)
 else: fit=(0.0,0.0,0.0,0.0,0.0,0.0)
 norm={name:(i/(N-1) if N>=2 else 0.0) for name,i in first.items()}
 detail=sorted((name,first[name],r12(norm[name])) for name in freq)
 single=sorted(v for v,f in freq.items() if f==1)
 two=sorted(v for v,f in freq.items() if f==2)
 elig=sorted(v for v,f in freq.items() if f>=3)
 sf=sorted(first.values()); gaps=[sf[i+1]-sf[i] for i in range(len(sf)-1)]
 gapinfo=(len(gaps),)+summ(gaps) if gaps else (0,0.0,0.0,0.0,0.0)
 mh=N//2; pref=collections.Counter(x[:mh])
 second=sorted(name for name,i in first.items() if i>=mh)
 half=(mh,V(mh),sum(1 for f in pref.values() if f==1),sum(1 for f in pref.values() if f==2),
  len(second),second)
 E=[(v,norm[v]) for v in elig]
 agg=(len(E),summ([v for _,v in E]))
 qbands=[sorted(v for v,p in E if 0<=p<0.25),sorted(v for v,p in E if 0.25<=p<0.5),
  sorted(v for v,p in E if 0.5<=p<0.75),sorted(v for v,p in E if 0.75<=p<=1.0)]
 agg2=(tuple(len(v) for v in qbands),tuple(qbands),
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(-vp[1],vp[0]))[:10]],
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(vp[1],vp[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  checks,incs,fit,detail,(single,len(single),two,len(two),elig,len(elig)),gapinfo,half,agg,agg2,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], [(1, 1, 1.0, 0.006802721088), (2, 2, 1.0, 0.013605442177), (3, 3, 1.0, 0.020408163265), (5, 4, 0.8, 0.027210884354), (10, 9, 0.9, 0.061224489796), (25, 23, 0.92, 0.156462585034), (50, 31, 0.62, 0.210884353741), (59, 34, 0.576271186441, 0.231292517007), (100, 54, 0.54, 0.367346938776), (118, 59, 0.5, 0.401360544218), (177, 70, 0.395480225989, 0.47619047619), (236, 84, 0.35593220339, 0.571428571429), (295, 90, 0.305084745763, 0.612244897959), (354, 110, 0.310734463277, 0.748299319728), (413, 131, 0.317191283293, 0.891156462585), (471, 147, 0.312101910828, 1.0)], [(1, 2, 1, 1.0), (2, 3, 1, 1.0), (3, 5, 1, 0.5), (5, 10, 5, 1.0), (10, 25, 14, 0.933333333333), (25, 50, 8, 0.32), (50, 59, 3, 0.333333333333), (59, 100, 20, 0.487804878049), (100, 118, 5, 0.277777777778), (118, 177, 11, 0.186440677966), (177, 236, 14, 0.237288135593), (236, 295, 6, 0.101694915254), (295, 354, 20, 0.338983050847), (354, 413, 21, 0.35593220339), (413, 471, 16, 0.275862068966)], (0.672125504289, 0.801495722725, 2.228872211351, 0.987713251997, 139.537421949698, 1.05348083651), [('ArgumentParser', 292, 0.621276595745), ('DAMPING', 10, 0.021276595745), ('DT', 15, 0.031914893617), ('DictReader', 215, 0.457446808511), ('FRICTION', 11, 0.023404255319), ('FeedforwardParams', 20, 0.042553191489), ('INTEGRAL_CLAMP', 16, 0.034042553191), ('KD', 8, 0.017021276596), ('KI_PID', 9, 0.01914893617), ('KP', 7, 0.014893617021), ('Q_START', 12, 0.025531914894), ('Q_STEP', 13, 0.027659574468), ('TORQUE_CAP_NM', 69, 0.146808510638), ('T_END', 14, 0.029787234043), ('TorqueController', 63, 0.134042553191), ('_', 59, 0.125531914894), ('__file__', 6, 0.012765957447), ('__name__', 469, 0.997872340426), ('abs', 143, 0.304255319149), ('action', 296, 0.629787234043), ('add_argument', 294, 0.625531914894), ('alpha', 451, 0.959574468085), ('ap', 291, 0.61914893617), ('append', 108, 0.229787234043), ('argparse', 293, 0.623404255319), ('args', 302, 0.642553191489), ('ax', 442, 0.940425531915), ('axes', 389, 0.827659574468), ('axhline', 424, 0.902127659574), ('band', 133, 0.282978723404), ('bench', 310, 0.659574468085), ('c', 384, 0.817021276596), ('cap', 68, 0.144680851064), ('col', 394, 0.83829787234), ('cos', 90, 0.191489361702), ('csv', 216, 0.459574468085), ('ctl', 62, 0.131914893617), ('default', 146, 0.310638297872), ('dirname', 3, 0.006382978723), ('dpi', 463, 0.985106382979), ('dump', 357, 0.759574468085), ('dumps', 465, 0.989361702128), ('e', 140, 0.297872340426), ('effector_mass', 26, 0.055319148936), ('enumerate', 396, 0.842553191489), ('err', 85, 0.18085106383), ('exist_ok', 309, 0.657446808511), ('f', 212, 0.451063829787), ('ff', 88, 0.187234042553), ('fig', 388, 0.825531914894), ('figsize', 392, 0.834042553191), ('float', 228, 0.485106382979), ('gazebo', 330, 0.702127659574), ('grav', 40, 0.085106382979), ('grav_actual', 56, 0.11914893617), ('grav_ff', 60, 0.127659574468), ('gravity', 41, 0.087234042553), ('grid', 449, 0.955319148936), ('help', 298, 0.634042553191), ('i', 236, 0.502127659574), ('indent', 361, 0.768085106383), ('inertia', 30, 0.063829787234), ('insert', 0, 0.0), ('int', 79, 0.168085106383), ('integral', 100, 0.212765957447), ('item', 331, 0.704255319149), ('items', 378, 0.804255319149), ('join', 351, 0.746808510638), ('json', 358, 0.76170212766), ('k', 77, 0.163829787234), ('key', 316, 0.672340425532), ('ki', 53, 0.112765957447), ('l_upper', 38, 0.08085106383), ('label', 334, 0.710638297872), ('legend', 447, 0.951063829787), ('len', 171, 0.363829787234), ('list', 214, 0.455319148936), ('log', 332, 0.706382978723), ('ls', 429, 0.912765957447), ('lw', 431, 0.917021276596), ('m', 377, 0.802127659574), ('main', 290, 0.617021276596), ('makedirs', 305, 0.648936170213), ('math', 91, 0.193617021277), ('matplotlib', 387, 0.823404255319), ('max', 102, 0.217021276596), ('min', 104, 0.221276595745), ('name', 312, 0.663829787234), ('newline', 368, 0.782978723404), ('open', 210, 0.446808510638), ('os', 5, 0.010638297872), ('out', 342, 0.727659574468), ('out_dir', 307, 0.653191489362), ('p', 19, 0.040425531915), ('parse_args', 303, 0.644680851064), ('parse_gazebo_log', 208, 0.442553191489), ('path', 1, 0.002127659574), ('payload', 315, 0.670212765957), ('payload_kg', 18, 0.03829787234), ('payload_mass', 21, 0.044680851064), ('plant_coeffs', 17, 0.036170212766), ('plot', 402, 0.855319148936), ('plt', 391, 0.831914893617), ('print', 464, 0.987234042553), ('q', 70, 0.148936170213), ('qd', 71, 0.151063829787), ('qdd', 114, 0.242553191489), ('qdes', 72, 0.153191489362), ('qq', 139, 0.295744680851), ('r', 220, 0.468085106383), ('range', 78, 0.165957446809), ('rod_mass', 24, 0.051063829787), ('rows', 76, 0.16170212766), ('run_step', 52, 0.110638297872), ('saturation_fraction', 205, 0.436170212766), ('savefig', 456, 0.970212765957), ('sel', 219, 0.465957446809), ('series', 311, 0.66170212766), ('set_title', 432, 0.91914893617), ('set_xlabel', 439, 0.934042553191), ('settling', 135, 0.287234042553), ('sharex', 393, 0.836170212766), ('split', 336, 0.714893617021), ('sqrt', 173, 0.368085106383), ('ss', 147, 0.312765957447), ('stats', 218, 0.463829787234), ('step', 94, 0.2), ('subplots', 390, 0.829787234043), ('sum', 169, 0.359574468085), ('suptitle', 452, 0.96170212766), ('sweep', 326, 0.693617021277), ('sys', 2, 0.004255319149), ('t', 82, 0.174468085106), ('tanh', 119, 0.253191489362), ('tau', 93, 0.197872340426), ('taus', 232, 0.493617021277), ('tight_layout', 454, 0.965957446809), ('tip', 23, 0.048936170213), ('track', 227, 0.482978723404), ('upper_arm_com', 35, 0.074468085106), ('upper_arm_inertia', 31, 0.065957446809), ('upper_arm_mass', 33, 0.070212765957), ('use', 386, 0.821276595745), ('w', 370, 0.787234042553), ('writer', 371, 0.789361702128), ('writerow', 374, 0.795744680851), ('x', 221, 0.470212765957)], (['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 52, ['DAMPING', 'FRICTION', 'TORQUE_CAP_NM', 'add_argument', 'band', 'cos', 'csv', 'ff', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'json', 'l_upper', 'm', 'main', 'parse_gazebo_log', 'payload_mass', 'plot', 'qdd', 'range', 'sel', 'set_title', 'settling', 'sweep', 'upper_arm_com', 'upper_arm_mass', 'writerow'], 32, ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x'], 63), (146, 3.212328767123, 2.0, 1, 54), (235, 84, 31, 22, 63, ['ArgumentParser', '__name__', 'action', 'add_argument', 'alpha', 'ap', 'argparse', 'args', 'ax', 'axes', 'axhline', 'bench', 'c', 'col', 'dpi', 'dump', 'dumps', 'enumerate', 'exist_ok', 'fig', 'figsize', 'gazebo', 'grid', 'help', 'i', 'indent', 'item', 'items', 'join', 'json', 'key', 'label', 'legend', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'name', 'newline', 'out', 'out_dir', 'parse_args', 'payload', 'plot', 'plt', 'print', 'savefig', 'series', 'set_title', 'set_xlabel', 'sharex', 'split', 'subplots', 'suptitle', 'sweep', 'tight_layout', 'use', 'w', 'writer', 'writerow']), (63, (0.352448497129, 0.304255319149, 0.002127659574, 0.940425531915)), ((29, 16, 12, 6), (['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'ctl', 'err', 'inertia', 'k', 'ki', 'math', 'max', 'os', 'p', 'path', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'rows', 'run_step', 't', 'tau', 'tip'], ['abs', 'default', 'e', 'f', 'float', 'len', 'open', 'qq', 'r', 'sqrt', 'ss', 'stats', 'sum', 'taus', 'track', 'x'], ['ap', 'args', 'bench', 'gazebo', 'join', 'key', 'label', 'name', 'out', 'out_dir', 'payload', 'series'], ['ax', 'axes', 'c', 'col', 'fig', 'w']), [('ax', 3, 0.940425531915), ('col', 9, 0.83829787234), ('axes', 9, 0.827659574468), ('fig', 4, 0.825531914894), ('c', 3, 0.817021276596), ('w', 3, 0.787234042553), ('join', 3, 0.746808510638), ('out', 3, 0.727659574468), ('label', 4, 0.710638297872), ('gazebo', 3, 0.702127659574)], [('path', 9, 0.002127659574), ('os', 5, 0.010638297872), ('KP', 3, 0.014893617021), ('KD', 3, 0.017021276596), ('KI_PID', 3, 0.01914893617), ('Q_START', 4, 0.025531914894), ('Q_STEP', 5, 0.027659574468), ('T_END', 3, 0.029787234043), ('DT', 6, 0.031914893617), ('INTEGRAL_CLAMP', 3, 0.034042553191)]), 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-heaps inventory")
 if any("identifier-heaps" in t for t in md_texts): p.append("md identifier-heaps anchor divergence")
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
  self.assertTrue(problems(src,["identifier-heaps"]))
if __name__=="__main__": unittest.main()
