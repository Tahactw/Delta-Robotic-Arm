import ast,collections,math,os,unittest
# Distinct case-sensitively; MTLD/MATTR/HD-D.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def mtld(seq,N):
 r12=lambda v: round(v,12); full=[]; types=set(); t=0
 for tok in seq:
  types.add(tok); t+=1
  if t>0 and len(types)/t<=0.72:
   full.append(t); t=0; types=set()
 partial=(1-len(types)/t)/(1-0.72) if t>0 else 0.0
 total=len(full)+partial
 val=N/total if N and total else 0.0
 return (len(full),full,
  r12(sum(full)/len(full)) if full else 0.0,
  r12(min(full)) if full else 0.0,r12(max(full)) if full else 0.0,
  t,len(types),r12(len(types)/t) if t else 0.0,r12(partial),r12(total),r12(val)),val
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
 fwd,fv=mtld(x,N); bwd,bv=mtld(x[::-1],N)
 mt=(fwd,bwd,r12((fv+bv)/2),r12(abs(fv-bv)),r12(bv/fv) if fv else 0.0)
 mattr=[]
 for w in (10,25,50,100):
  if w<=N:
   vals=[len(set(x[i:i+w]))/w for i in range(N-w+1)]
   mattr.append((w,len(vals),r12(sum(vals)/len(vals)),r12(min(vals)),r12(max(vals)),r12(med7(sorted(vals)))))
  else: mattr.append((w,0,0.0,0.0,0.0,0.0))
 m10=mattr[0][2]; m100=mattr[3][2]
 # exact means for diff/ratio
 def meanw(w):
  if w>N: return 0.0
  vals=[len(set(x[i:i+w]))/w for i in range(N-w+1)]; return sum(vals)/len(vals)
 mat=(mattr,r12(meanw(10)-meanw(100)),r12(meanw(100)/meanw(10)) if meanw(10) else 0.0)
 sz=min(42,N); denom=math.comb(N,sz) if sz else 0
 p={}
 for name,f in freq.items():
  if sz==0: p[name]=0.0
  elif N-f<sz: p[name]=1.0
  else: p[name]=1-math.comb(N-f,sz)/denom
 psum=sum(p.values()); hdd=psum/sz if sz else 0.0
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,p[v]) for v in elig]
 agg=(len(E),summ([v for _,v in E]))
 pbands=[sorted(v for v,q in E if 0<=q<0.25),sorted(v for v,q in E if 0.25<=q<0.5),
  sorted(v for v,q in E if 0.5<=q<0.75),sorted(v for v,q in E if 0.75<=q<=1.0)]
 agg2=(tuple(len(v) for v in pbands),tuple(pbands),
  [(v,freq[v],r12(q)) for v,q in sorted(E,key=lambda vq:(-vq[1],vq[0]))[:10]],
  [(v,freq[v],r12(q)) for v,q in sorted(E,key=lambda vq:(vq[1],vq[0]))[:10]])
 hd=(sz,r12(psum),r12(hdd),agg,agg2)
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  mt,mat,hd,r12(n/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], ((36, [44, 3, 50, 31, 23, 13, 16, 10, 9, 2, 7, 17, 6, 9, 7, 3, 7, 3, 9, 3, 3, 7, 5, 3, 12, 20, 7, 13, 25, 16, 3, 23, 10, 2, 20, 5], 12.388888888889, 2, 50, 25, 22, 0.88, 0.428571428571, 36.428571428571, 12.929411764706), (32, [34, 20, 10, 2, 31, 21, 25, 10, 34, 3, 7, 7, 10, 2, 12, 7, 7, 9, 21, 3, 9, 9, 2, 7, 9, 2, 17, 21, 25, 53, 10, 7], 13.9375, 2, 53, 25, 23, 0.92, 0.285714285714, 32.285714285714, 14.588495575221), 13.758953669964, 1.659083810515, 1.128318584071), ([(10, 462, 0.779437229437, 0.3, 1.0, 0.8), (25, 447, 0.623266219239, 0.28, 0.92, 0.64), (50, 422, 0.5236492891, 0.28, 0.74, 0.54), (100, 372, 0.440080645161, 0.29, 0.55, 0.46)], 0.339356584276, 0.564613324256), (42, 34.169418687332, 0.813557587794, (63, (0.382133210492, 0.312613379774, 0.244842867921, 0.819833703443)), ((23, 27, 9, 4), (['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'T_END', 'abs', 'ax', 'c', 'default', 'err', 'gazebo', 'join', 'key', 'open', 'out', 'plant_coeffs', 'qdes', 'run_step', 'series', 'sqrt', 'ss', 'tip', 'w'], ['DT', 'Q_START', 'Q_STEP', 'ap', 'args', 'bench', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'label', 'math', 'name', 'os', 'out_dir', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'stats', 'sum', 'taus', 'track'], ['axes', 'col', 'ki', 'len', 'max', 'p', 'path', 't', 'tau'], ['_', 'r', 'rows', 'x']), [('r', 18, 0.819833703443), ('rows', 18, 0.819833703443), ('x', 18, 0.819833703443), ('_', 15, 0.759088220932), ('p', 12, 0.678504486946), ('axes', 9, 0.57181046038), ('col', 9, 0.57181046038), ('path', 9, 0.57181046038), ('t', 9, 0.57181046038), ('ki', 8, 0.529093214147)], [('INTEGRAL_CLAMP', 3, 0.244842867921), ('KD', 3, 0.244842867921), ('KI_PID', 3, 0.244842867921), ('KP', 3, 0.244842867921), ('T_END', 3, 0.244842867921), ('abs', 3, 0.244842867921), ('ax', 3, 0.244842867921), ('c', 3, 0.244842867921), ('default', 3, 0.244842867921), ('err', 3, 0.244842867921)])), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-mtld inventory")
 if any("identifier-mtld" in t for t in md_texts): p.append("md identifier-mtld anchor divergence")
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
  self.assertTrue(problems(src,["identifier-mtld"]))
if __name__=="__main__": unittest.main()
