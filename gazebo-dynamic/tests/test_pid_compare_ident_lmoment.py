import ast,collections,math,os,unittest
# Distinct case-sensitively; unbiased PWMs and L-moments.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 def b(r):
  if n<=r: return 0.0
  return sum((math.comb(i-1,r)/math.comb(n-1,r))*x for i,x in enumerate(xs,1))/n
 b0,b1,b2,b3=b(0),b(1),b(2),b(3)
 L1=b0; L2=2*b1-b0; L3=6*b2-6*b1+b0; L4=20*b3-30*b2+12*b1-b0
 ratio=lambda a,d: r12(a/d) if d else 0.0
 lo=mu-L2; hi=mu+L2
 bands=[sorted(i for i,c in freq.items() if c<lo),
  sorted(i for i,c in freq.items() if lo<=c<mu),
  sorted(i for i,c in freq.items() if mu<=c<hi),
  sorted(i for i,c in freq.items() if c>=hi)] if n else [[],[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) if N else 0.0 for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(s),r12(b0),r12(b1),r12(b2),r12(b3),r12(L1),r12(L2),r12(L3),r12(L4),
  ratio(L2,L1),ratio(L3,L2),ratio(L4,L2),ratio(L2,mu),ratio(L3,mu),ratio(L4,mu),r12(lo),r12(hi),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 2.0, 3.221819267851, 3.204081632653, 2.324666853043, 1.903445062484, 1.638140225386, 3.204081632653, 1.445252073432, 0.676750889302, 0.351373237061, 0.451065933746, 0.468258030376, 0.243122458372, 0.451065933746, 0.211215245706, 0.1096642587, 1.758829559221, 4.649333706085, (52, 55, 12, 28), (['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ['DAMPING', 'FRICTION', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'abs', 'add_argument', 'ax', 'band', 'c', 'cos', 'csv', 'default', 'err', 'ff', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'join', 'json', 'key', 'l_upper', 'm', 'main', 'open', 'out', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'qdd', 'qdes', 'range', 'run_step', 'sel', 'series', 'set_title', 'settling', 'sqrt', 'ss', 'sweep', 'tip', 'upper_arm_com', 'upper_arm_mass', 'w', 'writerow'], ['Q_START', 'ap', 'bench', 'fig', 'inertia', 'k', 'label', 'out_dir', 'qq', 'stats', 'taus', 'track'], ['DT', 'Q_STEP', '_', 'args', 'axes', 'col', 'ctl', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'os', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'r', 'rows', 'sum', 't', 'tau', 'x']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-lmoment inventory")
 if any("identifier-lmoment" in t for t in md_texts): p.append("md identifier-lmoment anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lmoment"]))
if __name__=="__main__": unittest.main()
