import ast,collections,math,os,unittest
# Distinct case-sensitively; Yule lexical diversity.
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
 Vk=collections.Counter(freq.values())
 lnN=math.log(N) if N>0 else 0.0; lnn=math.log(n) if n>0 else 0.0
 sq=sum(k*k*v for k,v in Vk.items())
 TTR=n/N if N else 0.0
 C=lnn/lnN if lnN else 0.0
 R=n/math.sqrt(N) if N else 0.0
 Rc=n/math.sqrt(2*N) if N else 0.0
 U=lnN**2/(lnN-lnn) if lnN-lnn else 0.0
 a2=(lnN-lnn)/lnN**2 if lnN else 0.0
 S=math.log(lnn)/math.log(lnN) if lnn>0 and lnN>1 else 0.0
 K=10**4*(sq-N)/N**2 if N else 0.0
 idx=tuple(r12(v) for v in (TTR,C,R,Rc,U,a2,S,K,1/K if K else 0.0,
  (N-n)/N if N else 0.0,Vk.get(1,0)/n if n else 0.0,Vk.get(1,0)/N if N else 0.0,
  Vk.get(2,0)/n if n else 0.0))
 pairs=tuple(r12(v) for v in (C-TTR,R-TTR,U-R,S-C,C/S if S else 0.0,
  TTR/C if C else 0.0,a2*U,K/10**4))
 spectrum=[(k,Vk[k],r12(Vk[k]/n) if n else 0.0,r12(k*Vk[k]/N) if N else 0.0,
  r12(k*k*Vk[k]/sq) if sq else 0.0) for k in sorted(Vk)]
 c={name:(f*f/sq if sq else 0.0) for name,f in freq.items()}
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,c[v]) for v in elig]
 agg=(len(E),summ([v for _,v in E]))
 cbands=[sorted(v for v,p in E if 0<=p<0.001),sorted(v for v,p in E if 0.001<=p<0.01),
  sorted(v for v,p in E if 0.01<=p<0.05),sorted(v for v,p in E if 0.05<=p<=1.0)]
 agg2=(tuple(len(v) for v in cbands),tuple(cbands),
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(-vp[1],vp[0]))[:10]],
  [(v,freq[v],r12(p)) for v,p in sorted(E,key=lambda vp:(vp[1],vp[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  idx,pairs,spectrum,agg,agg2,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (0.312101910828, 0.810811965207, 6.773402460486, 4.789518811515, 32.533019864316, 0.030738001088, 0.884594819297, 115.578274529956, 0.008652145086, 0.687898089172, 0.353741496599, 0.110403397028, 0.21768707483), (0.498710054379, 6.461300549658, 25.75961740383, 0.07378285409, 0.916591356313, 0.384925141982, 1.0, 0.011557827453), [(1, 52, 0.353741496599, 0.110403397028, 0.017133443163), (2, 32, 0.21768707483, 0.135881104034, 0.042174629325), (3, 23, 0.156462585034, 0.146496815287, 0.068204283361), (4, 12, 0.081632653061, 0.101910828025, 0.063261943987), (5, 4, 0.027210884354, 0.042462845011, 0.03294892916), (6, 8, 0.054421768707, 0.101910828025, 0.09489291598), (7, 3, 0.020408163265, 0.044585987261, 0.048434925865), (8, 4, 0.027210884354, 0.067940552017, 0.084349258649), (9, 4, 0.027210884354, 0.076433121019, 0.106754530478), (12, 1, 0.006802721088, 0.025477707006, 0.04744645799), (15, 1, 0.006802721088, 0.031847133758, 0.07413509061), (18, 3, 0.020408163265, 0.114649681529, 0.320263591433)], (63, (0.014931617897, 0.005271828666, 0.002965403624, 0.106754530478)), ((0, 39, 20, 4), ([], ['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'ax', 'bench', 'c', 'ctl', 'default', 'err', 'fig', 'gazebo', 'inertia', 'join', 'k', 'key', 'label', 'open', 'os', 'out', 'out_dir', 'payload_kg', 'plant_coeffs', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'taus', 'tip', 'track', 'w'], ['DT', 'args', 'axes', 'col', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'p', 'path', 'payload', 'q', 'qd', 'sum', 't', 'tau'], ['_', 'r', 'rows', 'x']), [('r', 18, 0.106754530478), ('rows', 18, 0.106754530478), ('x', 18, 0.106754530478), ('_', 15, 0.07413509061), ('p', 12, 0.04744645799), ('axes', 9, 0.026688632619), ('col', 9, 0.026688632619), ('path', 9, 0.026688632619), ('t', 9, 0.026688632619), ('ki', 8, 0.021087314662)], [('INTEGRAL_CLAMP', 3, 0.002965403624), ('KD', 3, 0.002965403624), ('KI_PID', 3, 0.002965403624), ('KP', 3, 0.002965403624), ('T_END', 3, 0.002965403624), ('abs', 3, 0.002965403624), ('ax', 3, 0.002965403624), ('c', 3, 0.002965403624), ('default', 3, 0.002965403624), ('err', 3, 0.002965403624)]), 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-yule inventory")
 if any("identifier-yule" in t for t in md_texts): p.append("md identifier-yule anchor divergence")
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
  self.assertTrue(problems(src,["identifier-yule"]))
if __name__=="__main__": unittest.main()
