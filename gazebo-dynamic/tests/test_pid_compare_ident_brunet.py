import ast,collections,math,os,unittest
# Distinct case-sensitively; Brunet/Honore richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], [(0.165, 14.902597590055, 2.70153553266, 1.1732619745, 0.06710239567), (0.17, 13.942760715751, 2.634960428461, 1.144348774114, 0.071721807495), (0.2, 9.665689972544, 2.268582498891, 0.985232861011, 0.103458729055)], (0.959836874305, 4.277070743206, 5.236907617511, 0.935592646282, 0.693240755514, 0.648590952962), (52, 32, 0.353741496599, 0.21768707483, 0.646258503401, 952.383305074119, 413.614814050471, 2.302585092994, 942.462645646264, 962.515042362142, -9.920659427855, 10.131737288023), [(1, 52, 0.353741496599, 0.110403397028), (2, 32, 0.21768707483, 0.135881104034), (3, 23, 0.156462585034, 0.146496815287), (4, 12, 0.081632653061, 0.101910828025), (5, 4, 0.027210884354, 0.042462845011), (6, 8, 0.054421768707, 0.101910828025), (7, 3, 0.020408163265, 0.044585987261), (8, 4, 0.027210884354, 0.067940552017), (9, 4, 0.027210884354, 0.076433121019), (10, 0, 0.0, 0.0), ('>10', 5, 0.034013605442, 0.171974522293)], (0.110403397028, 0.135881104034, 0.646258503401, 0.889596602972), [('DT', 6, -0.013896089096, -0.3288775778), ('INTEGRAL_CLAMP', 3, -0.013896089096, -0.3288775778), ('KD', 3, -0.013896089096, -0.3288775778), ('KI_PID', 3, -0.013896089096, -0.3288775778), ('KP', 3, -0.013896089096, -0.3288775778), ('Q_START', 4, -0.013896089096, -0.3288775778), ('Q_STEP', 5, -0.013896089096, -0.3288775778), ('T_END', 3, -0.013896089096, -0.3288775778), ('_', 15, -0.013896089096, -0.3288775778), ('abs', 3, -0.013896089096, -0.3288775778), ('ap', 4, -0.013896089096, -0.3288775778), ('args', 6, -0.013896089096, -0.3288775778), ('ax', 3, -0.013896089096, -0.3288775778), ('axes', 9, -0.013896089096, -0.3288775778), ('bench', 4, -0.013896089096, -0.3288775778), ('c', 3, -0.013896089096, -0.3288775778), ('col', 9, -0.013896089096, -0.3288775778), ('ctl', 5, -0.013896089096, -0.3288775778), ('default', 3, -0.013896089096, -0.3288775778), ('e', 7, -0.013896089096, -0.3288775778), ('err', 3, -0.013896089096, -0.3288775778), ('f', 6, -0.013896089096, -0.3288775778), ('fig', 4, -0.013896089096, -0.3288775778), ('float', 7, -0.013896089096, -0.3288775778), ('gazebo', 3, -0.013896089096, -0.3288775778), ('inertia', 4, -0.013896089096, -0.3288775778), ('join', 3, -0.013896089096, -0.3288775778), ('k', 4, -0.013896089096, -0.3288775778), ('key', 3, -0.013896089096, -0.3288775778), ('ki', 8, -0.013896089096, -0.3288775778), ('label', 4, -0.013896089096, -0.3288775778), ('len', 8, -0.013896089096, -0.3288775778), ('math', 6, -0.013896089096, -0.3288775778), ('max', 8, -0.013896089096, -0.3288775778), ('name', 6, -0.013896089096, -0.3288775778), ('open', 3, -0.013896089096, -0.3288775778), ('os', 5, -0.013896089096, -0.3288775778), ('out', 3, -0.013896089096, -0.3288775778), ('out_dir', 4, -0.013896089096, -0.3288775778), ('p', 12, -0.013896089096, -0.3288775778), ('path', 9, -0.013896089096, -0.3288775778), ('payload', 6, -0.013896089096, -0.3288775778), ('payload_kg', 5, -0.013896089096, -0.3288775778), ('plant_coeffs', 3, -0.013896089096, -0.3288775778), ('q', 6, -0.013896089096, -0.3288775778), ('qd', 6, -0.013896089096, -0.3288775778), ('qdes', 3, -0.013896089096, -0.3288775778), ('qq', 4, -0.013896089096, -0.3288775778), ('r', 18, -0.013896089096, -0.3288775778), ('rows', 18, -0.013896089096, -0.3288775778), ('run_step', 3, -0.013896089096, -0.3288775778), ('series', 3, -0.013896089096, -0.3288775778), ('sqrt', 3, -0.013896089096, -0.3288775778), ('ss', 3, -0.013896089096, -0.3288775778), ('stats', 4, -0.013896089096, -0.3288775778), ('sum', 7, -0.013896089096, -0.3288775778), ('t', 9, -0.013896089096, -0.3288775778), ('tau', 8, -0.013896089096, -0.3288775778), ('taus', 4, -0.013896089096, -0.3288775778), ('tip', 3, -0.013896089096, -0.3288775778), ('track', 4, -0.013896089096, -0.3288775778), ('w', 3, -0.013896089096, -0.3288775778), ('x', 18, -0.013896089096, -0.3288775778)], (63, (-0.013896089096, -0.013896089096, -0.013896089096, -0.013896089096), (-0.3288775778, -0.3288775778, -0.3288775778, -0.3288775778)), ((63, 0, 0, 0), (['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x'], [], [], []), [('DT', 6, -0.013896089096, -0.3288775778), ('INTEGRAL_CLAMP', 3, -0.013896089096, -0.3288775778), ('KD', 3, -0.013896089096, -0.3288775778), ('KI_PID', 3, -0.013896089096, -0.3288775778), ('KP', 3, -0.013896089096, -0.3288775778), ('Q_START', 4, -0.013896089096, -0.3288775778), ('Q_STEP', 5, -0.013896089096, -0.3288775778), ('T_END', 3, -0.013896089096, -0.3288775778), ('_', 15, -0.013896089096, -0.3288775778), ('abs', 3, -0.013896089096, -0.3288775778)], [('DT', 6, -0.013896089096, -0.3288775778), ('INTEGRAL_CLAMP', 3, -0.013896089096, -0.3288775778), ('KD', 3, -0.013896089096, -0.3288775778), ('KI_PID', 3, -0.013896089096, -0.3288775778), ('KP', 3, -0.013896089096, -0.3288775778), ('Q_START', 4, -0.013896089096, -0.3288775778), ('Q_STEP', 5, -0.013896089096, -0.3288775778), ('T_END', 3, -0.013896089096, -0.3288775778), ('_', 15, -0.013896089096, -0.3288775778), ('abs', 3, -0.013896089096, -0.3288775778)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-brunet inventory")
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
