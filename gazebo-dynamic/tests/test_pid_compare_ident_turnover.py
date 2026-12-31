import ast,collections,math,os,unittest
# Distinct case-sensitively; quartile turnover.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def pair_stats(ca,cb):
 r12=lambda x: round(x,12)
 A=set(ca); B=set(cb); inter=len(A&B); union=len(A|B)
 jac=inter/union if union else 0.0
 dice=2*inter/(len(A)+len(B)) if A or B else 0.0
 simp=inter/min(len(A),len(B)) if min(len(A),len(B)) else 0.0
 ta=sum(ca.values()); tb=sum(cb.values())
 bc=sum(abs(ca.get(k,0)-cb.get(k,0)) for k in A|B)/(ta+tb) if ta+tb else 0.0
 if ta and tb:
  da=sum(v*v for v in ca.values())/ta**2; db=sum(v*v for v in cb.values())/tb**2
  mh=2*sum(ca.get(k,0)*cb.get(k,0) for k in A|B)/((da+db)*ta*tb)
 else: mh=0.0
 na=math.sqrt(sum(v*v for v in ca.values())); nb=math.sqrt(sum(v*v for v in cb.values()))
 cos=sum(ca.get(k,0)*cb.get(k,0) for k in A|B)/(na*nb) if na and nb else 0.0
 return (inter,union,r12(jac),r12(dice),r12(simp),r12(bc),r12(mh),r12(cos))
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
 seq=[x[3] for x in sorted(occ)]
 freq=collections.Counter(seq); n=len(freq); N=len(seq); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 base,rem=divmod(N,4); sizes=[base+1 if i<rem else base for i in range(4)]
 segs=[]; pos=0
 for sz in sizes: segs.append(seq[pos:pos+sz]); pos+=sz
 counters=[collections.Counter(x) for x in segs]
 seginfo=tuple((len(x),len(c),r12(len(c)/len(x)) if x else 0.0,sorted(c),
  sorted(c.items(),key=lambda kv:(-kv[1],kv[0]))[:5]) for x,c in zip(segs,counters))
 pairs=tuple(pair_stats(counters[i],counters[j]) for i in range(4) for j in range(i+1,4))
 pres=collections.Counter()
 for c in counters:
  for k in c: pres[k]+=1
 all4=sorted(k for k,v in pres.items() if v==4); only1=sorted(k for k,v in pres.items() if v==1)
 kcounts=tuple(sum(1 for v in pres.values() if v==k) for k in range(1,5))
 mj=r12(sum(p[2] for p in pairs)/6); mbc=r12(sum(p[5] for p in pairs)/6)
 h1=counters[0]+counters[1]; h2=counters[2]+counters[3]
 hp=pair_stats(h1,h2)
 summary=(all4,len(all4),only1,len(only1),kcounts,mj,mbc,hp[2],hp[5])
 bands=[sorted(i for i,k in freq.items() if k>mu),
  sorted(i for i,k in freq.items() if k*n==N),
  sorted(i for i,k in freq.items() if k<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  seginfo,pairs,summary,r12(mu),r12(med),r12(s),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ((118, 59, 0.5, ['DAMPING', 'DT', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '_', '__file__', 'append', 'cap', 'cos', 'ctl', 'dirname', 'effector_mass', 'err', 'ff', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'inertia', 'insert', 'int', 'integral', 'k', 'ki', 'l_upper', 'math', 'max', 'min', 'os', 'p', 'path', 'payload_kg', 'payload_mass', 'plant_coeffs', 'q', 'qd', 'qdd', 'qdes', 'range', 'rod_mass', 'rows', 'run_step', 'step', 'sys', 't', 'tau', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass'], [('p', 12), ('DT', 4), ('ctl', 4), ('payload_kg', 4), ('q', 4)]), (118, 46, 0.389830508475, ['DT', 'DictReader', 'FRICTION', 'Q_STEP', 'T_END', '_', 'abs', 'band', 'cos', 'csv', 'ctl', 'default', 'e', 'f', 'float', 'grav_actual', 'inertia', 'ki', 'len', 'list', 'math', 'max', 'open', 'parse_gazebo_log', 'path', 'payload_kg', 'q', 'qd', 'qdd', 'qdes', 'qq', 'r', 'rows', 'saturation_fraction', 'sel', 'settling', 'sqrt', 'ss', 'stats', 'sum', 't', 'tanh', 'tau', 'taus', 'track', 'x'], [('_', 14), ('rows', 11), ('e', 7), ('x', 6), ('tau', 5)]), (118, 51, 0.432203389831, ['ArgumentParser', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'action', 'add_argument', 'ap', 'argparse', 'args', 'bench', 'default', 'exist_ok', 'float', 'gazebo', 'help', 'i', 'int', 'item', 'join', 'key', 'ki', 'label', 'len', 'log', 'main', 'makedirs', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'parse_args', 'parse_gazebo_log', 'path', 'payload', 'r', 'range', 'run_step', 'series', 'split', 'sqrt', 'stats', 'sum', 'sweep', 't', 'taus', 'track', 'x'], [('x', 12), ('r', 7), ('float', 5), ('len', 5), ('ap', 4)]), (117, 57, 0.487179487179, ['Q_START', 'Q_STEP', '__name__', 'alpha', 'args', 'ax', 'axes', 'axhline', 'bench', 'c', 'col', 'csv', 'dpi', 'dump', 'dumps', 'enumerate', 'f', 'fig', 'figsize', 'grid', 'indent', 'items', 'join', 'json', 'k', 'label', 'legend', 'ls', 'lw', 'm', 'main', 'matplotlib', 'name', 'newline', 'open', 'os', 'out', 'out_dir', 'path', 'payload', 'plot', 'plt', 'print', 'r', 'rows', 'savefig', 'series', 'set_title', 'set_xlabel', 'sharex', 'subplots', 'suptitle', 'tight_layout', 'use', 'w', 'writer', 'writerow'], [('axes', 9), ('col', 9), ('r', 8), ('rows', 5), ('f', 4)])), ((21, 84, 0.25, 0.4, 0.45652173913, 0.737288135593, 0.245472837022, 0.251598273034), (13, 97, 0.134020618557, 0.236363636364, 0.254901960784, 0.85593220339, 0.097156398104, 0.097473278241), (6, 110, 0.054545454545, 0.103448275862, 0.105263157895, 0.923404255319, 0.06087073993, 0.060993028456), (17, 80, 0.2125, 0.350515463918, 0.369565217391, 0.71186440678, 0.344632768362, 0.348122710511), (7, 96, 0.072916666667, 0.135922330097, 0.152173913043, 0.872340425532, 0.183121011327, 0.185457049016), (14, 94, 0.148936170213, 0.259259259259, 0.274509803922, 0.76170212766, 0.247514602393, 0.247551929464)), (['path'], 1, ['ArgumentParser', 'DAMPING', 'DictReader', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'ap', 'append', 'argparse', 'ax', 'axes', 'axhline', 'band', 'c', 'cap', 'col', 'dirname', 'dpi', 'dump', 'dumps', 'e', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'fig', 'figsize', 'gazebo', 'grav', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'integral', 'item', 'items', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'makedirs', 'matplotlib', 'min', 'newline', 'p', 'parse_args', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qq', 'rod_mass', 'saturation_fraction', 'savefig', 'sel', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow'], 92, (92, 45, 9, 1), 0.145486484997, 0.810421925712, 0.210884353741, 0.749469214437), 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-turnover inventory")
 if any("identifier-turnover" in t for t in md_texts): p.append("md identifier-turnover anchor divergence")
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
  self.assertTrue(problems(src,["identifier-turnover"]))
if __name__=="__main__": unittest.main()
