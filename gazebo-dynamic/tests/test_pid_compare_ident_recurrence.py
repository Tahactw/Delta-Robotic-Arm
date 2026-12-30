import ast,collections,math,os,unittest
# Distinct case-sensitively; recurrence quantification.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def runs(flags):
 out=[]; cur=0
 for f in flags:
  if f: cur+=1
  else:
   if cur>=2: out.append(cur)
   cur=0
 if cur>=2: out.append(cur)
 return out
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
 RP=sum(f*f for f in freq.values()); off=RP-N
 exp=sum((f/N)**2 for f in freq.values()) if N else 0.0
 rr=RP/N**2 if N else 0.0
 base=(RP,r12(rr),off,r12(off/(N*(N-1))) if N>=2 else 0.0,r12(exp),r12(rr/exp) if exp else 0.0)
 diag=[]
 for d in range(-(N-1),N):
  if d==0: continue
  flags=[x[i]==x[i+d] for i in range(N) if 0<=i+d<N]
  diag+=runs(flags)
 ddist=sorted(collections.Counter(diag).items())
 dpts=sum(diag); Lmax=max(diag) if diag else 0
 entr=-sum((c/len(diag))*math.log(c/len(diag)) for _,c in ddist) if diag else 0.0
 diaginfo=(ddist,len(diag),dpts,r12(dpts/off) if off else 0.0,
  r12(dpts/len(diag)) if diag else 0.0,Lmax,r12(1/Lmax) if Lmax else 0.0,r12(entr))
 vert=[]
 for j in range(N):
  vert+=runs([x[i]==x[j] and i!=j for i in range(N)])
 vdist=sorted(collections.Counter(vert).items()); vpts=sum(vert)
 vertinfo=(vdist,len(vert),vpts,r12(vpts/off) if off else 0.0,
  r12(vpts/len(vert)) if vert else 0.0,max(vert) if vert else 0)
 lags=[]
 for d in range(1,21):
  if d<N:
   c=sum(1 for i in range(N-d) if x[i]==x[i+d]); lags.append((d,c,r12(c/(N-d))))
 if lags:
  rates=[c/(N-d) for d,c,_ in lags]
  laginfo=(lags,lags[rates.index(max(rates))][0],lags[rates.index(min(rates))][0])
 else: laginfo=([],None,None)
 share={name:(f*f/RP if RP else 0.0) for name,f in freq.items()}
 detail=sorted((name,freq[name],freq[name]**2,r12(share[name])) for name in freq)
 single=sorted(v for v,f in freq.items() if f==1)
 two=sorted(v for v,f in freq.items() if f==2)
 elig=sorted(v for v,f in freq.items() if f>=3)
 E=[(v,share[v]) for v in elig]
 esum=sum(freq[v]**2 for v in elig)
 agg=(len(E),esum,r12(esum/RP) if RP else 0.0,summ([sh for _,sh in E]))
 sbands=[sorted(v for v,sh in E if sh<0.01),sorted(v for v,sh in E if 0.01<=sh<0.05),
  sorted(v for v,sh in E if 0.05<=sh<0.10),sorted(v for v,sh in E if sh>=0.10)]
 agg2=(tuple(len(v) for v in sbands),tuple(sbands),
  [(v,freq[v],r12(sh)) for v,sh in sorted(E,key=lambda vs:(-vs[1],vs[0]))[:10]],
  [(v,freq[v],r12(sh)) for v,sh in sorted(E,key=lambda vs:(vs[1],vs[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*n==N),
  sorted(i for i,f in freq.items() if f<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  base,diaginfo,vertinfo,laginfo,detail,(single,len(single),two,len(two),elig,len(elig)),agg,agg2,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (3035, 0.013680969704, 2564, 0.011582418575, 0.013680969704, 1.0), ([(2, 214), (3, 34), (4, 12), (5, 8), (6, 6), (8, 2), (11, 2)], 278, 692, 0.269890795632, 2.489208633094, 11, 0.090909090909, 0.849949593115), ([(2, 215), (3, 30)], 245, 520, 0.202808112324, 2.122448979592, 3), ([(1, 25, 0.053191489362), (2, 38, 0.081023454158), (3, 27, 0.057692307692), (4, 39, 0.083511777302), (5, 28, 0.06008583691), (6, 31, 0.066666666667), (7, 29, 0.0625), (8, 26, 0.056155507559), (9, 19, 0.041125541126), (10, 35, 0.075921908894), (11, 35, 0.076086956522), (12, 33, 0.071895424837), (13, 12, 0.026200873362), (14, 20, 0.043763676149), (15, 19, 0.041666666667), (16, 8, 0.017582417582), (17, 19, 0.041850220264), (18, 11, 0.024282560706), (19, 15, 0.033185840708), (20, 19, 0.042128603104)], 4, 16), [('ArgumentParser', 1, 1, 0.000329489292), ('DAMPING', 2, 4, 0.001317957166), ('DT', 6, 36, 0.011861614498), ('DictReader', 1, 1, 0.000329489292), ('FRICTION', 2, 4, 0.001317957166), ('FeedforwardParams', 1, 1, 0.000329489292), ('INTEGRAL_CLAMP', 3, 9, 0.002965403624), ('KD', 3, 9, 0.002965403624), ('KI_PID', 3, 9, 0.002965403624), ('KP', 3, 9, 0.002965403624), ('Q_START', 4, 16, 0.005271828666), ('Q_STEP', 5, 25, 0.00823723229), ('TORQUE_CAP_NM', 2, 4, 0.001317957166), ('T_END', 3, 9, 0.002965403624), ('TorqueController', 1, 1, 0.000329489292), ('_', 15, 225, 0.07413509061), ('__file__', 1, 1, 0.000329489292), ('__name__', 1, 1, 0.000329489292), ('abs', 3, 9, 0.002965403624), ('action', 1, 1, 0.000329489292), ('add_argument', 2, 4, 0.001317957166), ('alpha', 1, 1, 0.000329489292), ('ap', 4, 16, 0.005271828666), ('append', 1, 1, 0.000329489292), ('argparse', 1, 1, 0.000329489292), ('args', 6, 36, 0.011861614498), ('ax', 3, 9, 0.002965403624), ('axes', 9, 81, 0.026688632619), ('axhline', 1, 1, 0.000329489292), ('band', 2, 4, 0.001317957166), ('bench', 4, 16, 0.005271828666), ('c', 3, 9, 0.002965403624), ('cap', 1, 1, 0.000329489292), ('col', 9, 81, 0.026688632619), ('cos', 2, 4, 0.001317957166), ('csv', 2, 4, 0.001317957166), ('ctl', 5, 25, 0.00823723229), ('default', 3, 9, 0.002965403624), ('dirname', 1, 1, 0.000329489292), ('dpi', 1, 1, 0.000329489292), ('dump', 1, 1, 0.000329489292), ('dumps', 1, 1, 0.000329489292), ('e', 7, 49, 0.016144975288), ('effector_mass', 1, 1, 0.000329489292), ('enumerate', 1, 1, 0.000329489292), ('err', 3, 9, 0.002965403624), ('exist_ok', 1, 1, 0.000329489292), ('f', 6, 36, 0.011861614498), ('ff', 2, 4, 0.001317957166), ('fig', 4, 16, 0.005271828666), ('figsize', 1, 1, 0.000329489292), ('float', 7, 49, 0.016144975288), ('gazebo', 3, 9, 0.002965403624), ('grav', 2, 4, 0.001317957166), ('grav_actual', 2, 4, 0.001317957166), ('grav_ff', 2, 4, 0.001317957166), ('gravity', 1, 1, 0.000329489292), ('grid', 1, 1, 0.000329489292), ('help', 1, 1, 0.000329489292), ('i', 2, 4, 0.001317957166), ('indent', 2, 4, 0.001317957166), ('inertia', 4, 16, 0.005271828666), ('insert', 1, 1, 0.000329489292), ('int', 2, 4, 0.001317957166), ('integral', 2, 4, 0.001317957166), ('item', 2, 4, 0.001317957166), ('items', 1, 1, 0.000329489292), ('join', 3, 9, 0.002965403624), ('json', 2, 4, 0.001317957166), ('k', 4, 16, 0.005271828666), ('key', 3, 9, 0.002965403624), ('ki', 8, 64, 0.021087314662), ('l_upper', 2, 4, 0.001317957166), ('label', 4, 16, 0.005271828666), ('legend', 1, 1, 0.000329489292), ('len', 8, 64, 0.021087314662), ('list', 1, 1, 0.000329489292), ('log', 1, 1, 0.000329489292), ('ls', 1, 1, 0.000329489292), ('lw', 1, 1, 0.000329489292), ('m', 2, 4, 0.001317957166), ('main', 2, 4, 0.001317957166), ('makedirs', 1, 1, 0.000329489292), ('math', 6, 36, 0.011861614498), ('matplotlib', 1, 1, 0.000329489292), ('max', 8, 64, 0.021087314662), ('min', 1, 1, 0.000329489292), ('name', 6, 36, 0.011861614498), ('newline', 1, 1, 0.000329489292), ('open', 3, 9, 0.002965403624), ('os', 5, 25, 0.00823723229), ('out', 3, 9, 0.002965403624), ('out_dir', 4, 16, 0.005271828666), ('p', 12, 144, 0.04744645799), ('parse_args', 1, 1, 0.000329489292), ('parse_gazebo_log', 2, 4, 0.001317957166), ('path', 9, 81, 0.026688632619), ('payload', 6, 36, 0.011861614498), ('payload_kg', 5, 25, 0.00823723229), ('payload_mass', 2, 4, 0.001317957166), ('plant_coeffs', 3, 9, 0.002965403624), ('plot', 2, 4, 0.001317957166), ('plt', 1, 1, 0.000329489292), ('print', 1, 1, 0.000329489292), ('q', 6, 36, 0.011861614498), ('qd', 6, 36, 0.011861614498), ('qdd', 2, 4, 0.001317957166), ('qdes', 3, 9, 0.002965403624), ('qq', 4, 16, 0.005271828666), ('r', 18, 324, 0.106754530478), ('range', 2, 4, 0.001317957166), ('rod_mass', 1, 1, 0.000329489292), ('rows', 18, 324, 0.106754530478), ('run_step', 3, 9, 0.002965403624), ('saturation_fraction', 1, 1, 0.000329489292), ('savefig', 1, 1, 0.000329489292), ('sel', 2, 4, 0.001317957166), ('series', 3, 9, 0.002965403624), ('set_title', 2, 4, 0.001317957166), ('set_xlabel', 1, 1, 0.000329489292), ('settling', 2, 4, 0.001317957166), ('sharex', 1, 1, 0.000329489292), ('split', 1, 1, 0.000329489292), ('sqrt', 3, 9, 0.002965403624), ('ss', 3, 9, 0.002965403624), ('stats', 4, 16, 0.005271828666), ('step', 1, 1, 0.000329489292), ('subplots', 1, 1, 0.000329489292), ('sum', 7, 49, 0.016144975288), ('suptitle', 1, 1, 0.000329489292), ('sweep', 2, 4, 0.001317957166), ('sys', 1, 1, 0.000329489292), ('t', 9, 81, 0.026688632619), ('tanh', 1, 1, 0.000329489292), ('tau', 8, 64, 0.021087314662), ('taus', 4, 16, 0.005271828666), ('tight_layout', 1, 1, 0.000329489292), ('tip', 3, 9, 0.002965403624), ('track', 4, 16, 0.005271828666), ('upper_arm_com', 2, 4, 0.001317957166), ('upper_arm_inertia', 1, 1, 0.000329489292), ('upper_arm_mass', 2, 4, 0.001317957166), ('use', 1, 1, 0.000329489292), ('w', 3, 9, 0.002965403624), ('writer', 1, 1, 0.000329489292), ('writerow', 2, 4, 0.001317957166), ('x', 18, 324, 0.106754530478)], (['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 52, ['DAMPING', 'FRICTION', 'TORQUE_CAP_NM', 'add_argument', 'band', 'cos', 'csv', 'ff', 'grav', 'grav_actual', 'grav_ff', 'i', 'indent', 'int', 'integral', 'item', 'json', 'l_upper', 'm', 'main', 'parse_gazebo_log', 'payload_mass', 'plot', 'qdd', 'range', 'sel', 'set_title', 'settling', 'sweep', 'upper_arm_com', 'upper_arm_mass', 'writerow'], 32, ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', '_', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'r', 'rows', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w', 'x'], 63), (63, 2855, 0.940691927512, (0.014931617897, 0.005271828666, 0.002965403624, 0.106754530478)), ((39, 20, 1, 3), (['INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'ax', 'bench', 'c', 'ctl', 'default', 'err', 'fig', 'gazebo', 'inertia', 'join', 'k', 'key', 'label', 'open', 'os', 'out', 'out_dir', 'payload_kg', 'plant_coeffs', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'taus', 'tip', 'track', 'w'], ['DT', 'args', 'axes', 'col', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'p', 'path', 'payload', 'q', 'qd', 'sum', 't', 'tau'], ['_'], ['r', 'rows', 'x']), [('r', 18, 0.106754530478), ('rows', 18, 0.106754530478), ('x', 18, 0.106754530478), ('_', 15, 0.07413509061), ('p', 12, 0.04744645799), ('axes', 9, 0.026688632619), ('col', 9, 0.026688632619), ('path', 9, 0.026688632619), ('t', 9, 0.026688632619), ('ki', 8, 0.021087314662)], [('INTEGRAL_CLAMP', 3, 0.002965403624), ('KD', 3, 0.002965403624), ('KI_PID', 3, 0.002965403624), ('KP', 3, 0.002965403624), ('T_END', 3, 0.002965403624), ('abs', 3, 0.002965403624), ('ax', 3, 0.002965403624), ('c', 3, 0.002965403624), ('default', 3, 0.002965403624), ('err', 3, 0.002965403624)]), 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-recurrence inventory")
 if any("identifier-recurrence" in t for t in md_texts): p.append("md identifier-recurrence anchor divergence")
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
  self.assertTrue(problems(src,["identifier-recurrence"]))
if __name__=="__main__": unittest.main()
