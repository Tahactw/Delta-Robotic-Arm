import ast,collections,math,os,unittest
# Distinct case-sensitively; Fisher log-series.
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
 freq=collections.Counter(x); V=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/V if V else 0.0; med=med7(xs) if V else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/V) if V else 0.0
 Vk=collections.Counter(freq.values()); V1=Vk.get(1,0); V2=Vk.get(2,0)
 if 0<V<N:
  lo,hi=1e-12,1e12
  for _ in range(200):
   mid=(lo+hi)/2
   if mid*math.log(1+N/mid)<V: lo=mid
   else: hi=mid
  alpha=(lo+hi)/2
 else: alpha=0.0
 Vhat=alpha*math.log(1+N/alpha) if alpha else 0.0
 xv=N/(N+alpha) if N+alpha else 0.0
 fisher=tuple(r12(v) for v in (alpha,alpha/N if N else 0.0,alpha/V if V else 0.0,
  Vhat,V-Vhat,xv,1-xv,-math.log(1-xv) if xv<1 else 0.0,V/alpha if alpha else 0.0))
 spectrum=[]; chi=0.0; esum=0.0
 for k in range(1,11):
  E=alpha*xv**k/k if alpha else 0.0; esum+=E; obs=Vk.get(k,0)
  c=(obs-E)**2/E if E else 0.0; chi+=c
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(E),r12(obs-E),r12(obs/E) if E else 0.0,r12(c)))
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 Egt=Vhat-esum; cgt=(gt-Egt)**2/Egt if Egt else 0.0; chi+=cgt
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12(Egt),r12(gt-Egt),r12(gt/Egt) if Egt else 0.0,r12(cgt)))
 chao=V+V1**2/(2*V2) if V2 else 0.0
 chaobc=V+V1*(V1-1)/(2*(V2+1))
 cover=tuple(r12(v) for v in (1-V1/N if N else 0.0,V1/N if N else 0.0,chao,chaobc,
  chao-V if chao else 0.0,chaobc-V,chao/V if V and chao else 0.0,chaobc/V if V else 0.0))
 def tail(f):
  total=0.0
  for k in range(f,10001):
   term=alpha*xv**k/k if alpha else 0.0
   if term<1e-15: break
   total+=term
  return total
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; Ef=alpha*xv**f/f if alpha else 0.0; T=tail(f)
  ts=T/V if V else 0.0; nl=-math.log10(ts) if ts>0 else 0.0
  detail.append((v,f,r12(Ef),Vk.get(f,0),r12(Vk.get(f,0)/Ef) if Ef else 0.0,
   r12(T),r12(ts),r12(nl)))
  E.append((v,ts,nl))
 agg=(len(E),summ([ts for _,ts,_ in E]),summ([nl for _,_,nl in E]))
 tb=[sorted(v for v,ts,_ in E if 0<=ts<0.001),sorted(v for v,ts,_ in E if 0.001<=ts<0.01),
  sorted(v for v,ts,_ in E if 0.01<=ts<0.05),sorted(v for v,ts,_ in E if ts>=0.05)]
 agg2=(tuple(len(v) for v in tb),tuple(tb),
  [(v,freq[v],r12(ts),r12(nl)) for v,ts,nl in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,freq[v],r12(ts),r12(nl)) for v,ts,nl in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  fisher,spectrum,r12(chi),cover,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], (73.333263037926, 0.155696949125, 0.498865734952, 147.0, 0.0, 0.865278740034, 0.134721259966, 2.004547376052, 2.004547376052), [(1, 52, 0.353741496599, 0.110403397028, 63.453713444031, -11.453713444031, 0.819494985835, 2.067452707456), (2, 32, 0.21768707483, 0.135881104034, 27.452574609662, 4.547425390338, 1.165646590711, 0.753265512423), (3, 23, 0.156462585034, 0.146496815287, 15.836086112623, 7.163913887377, 1.452379068693, 3.240804692571), (4, 12, 0.081632653061, 0.101910828025, 10.276971478949, 1.723028521051, 1.167659171243, 0.288881533868), (5, 4, 0.027210884354, 0.042462845011, 7.113955946136, -3.113955946136, 0.562275059093, 1.363056182509), (6, 8, 0.054421768707, 0.101910828025, 5.129629031441, 2.870370968559, 1.559566968872, 1.606164782414), (7, 3, 0.020408163265, 0.044585987261, 3.804479095857, -0.804479095857, 0.788544219698, 0.170111754951), (8, 4, 0.027210884354, 0.067940552017, 2.88044301873, 1.11955698127, 1.388675274598, 0.435144117124), (9, 4, 0.027210884354, 0.076433121019, 2.215454316432, 1.784545683568, 1.805498750451, 1.437449318237), (10, 0, 0.0, 0.0, 1.725286967572, -1.725286967572, 0.0, 1.725286967572), ('>10', 5, 0.034013605442, 0.171974522293, 7.111405978566, -2.111405978566, 0.703095845613, 0.626885206633)], 13.714502775758, (0.889596602972, 0.110403397028, 189.25, 187.181818181818, 42.25, 40.181818181818, 1.287414965986, 1.273345701917), [('DT', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('INTEGRAL_CLAMP', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('KD', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('KI_PID', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('KP', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('Q_START', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('Q_STEP', 5, 7.113955946136, 4, 0.562275059093, 29.980654354734, 0.203950029624, 0.690476227265), ('T_END', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('_', 15, 0.557892147588, 1, 1.792461149209, 3.127234416119, 0.021273703511, 1.672156897761), ('abs', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('ap', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('args', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('ax', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('axes', 9, 2.215454316432, 4, 1.805498750451, 11.05214726257, 0.075184675256, 1.123870671778), ('bench', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('c', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('col', 9, 2.215454316432, 4, 1.805498750451, 11.05214726257, 0.075184675256, 1.123870671778), ('ctl', 5, 7.113955946136, 4, 0.562275059093, 29.980654354734, 0.203950029624, 0.690476227265), ('default', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('e', 7, 3.804479095857, 3, 0.788544219698, 17.737069377157, 0.120660335899, 0.918435470012), ('err', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('f', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('fig', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('float', 7, 3.804479095857, 3, 0.788544219698, 17.737069377157, 0.120660335899, 0.918435470012), ('gazebo', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('inertia', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('join', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('k', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('key', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('ki', 8, 2.88044301873, 4, 1.388675274598, 13.9325902813, 0.094779525723, 1.023285468841), ('label', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('len', 8, 2.88044301873, 4, 1.388675274598, 13.9325902813, 0.094779525723, 1.023285468841), ('math', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('max', 8, 2.88044301873, 4, 1.388675274598, 13.9325902813, 0.094779525723, 1.023285468841), ('name', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('open', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('os', 5, 7.113955946136, 4, 0.562275059093, 29.980654354734, 0.203950029624, 0.690476227265), ('out', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('out_dir', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('p', 12, 1.076445786406, 1, 0.92898315236, 5.754265857204, 0.039144665695, 1.407327411561), ('path', 9, 2.215454316432, 4, 1.805498750451, 11.05214726257, 0.075184675256, 1.123870671778), ('payload', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('payload_kg', 5, 7.113955946136, 4, 0.562275059093, 29.980654354734, 0.203950029624, 0.690476227265), ('plant_coeffs', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('q', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('qd', 6, 5.129629031441, 8, 1.559566968872, 22.866698408598, 0.155555771487, 0.808113870904), ('qdes', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('qq', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('r', 18, 0.301187609986, 3, 9.960569095577, 1.748223827074, 0.011892679096, 1.924720299676), ('rows', 18, 0.301187609986, 3, 9.960569095577, 1.748223827074, 0.011892679096, 1.924720299676), ('run_step', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('series', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('sqrt', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('ss', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('stats', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('sum', 7, 3.804479095857, 3, 0.788544219698, 17.737069377157, 0.120660335899, 0.918435470012), ('t', 9, 2.215454316432, 4, 1.805498750451, 11.05214726257, 0.075184675256, 1.123870671778), ('tau', 8, 2.88044301873, 4, 1.388675274598, 13.9325902813, 0.094779525723, 1.023285468841), ('taus', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('tip', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('track', 4, 10.276971478949, 12, 1.167659171243, 40.257625833683, 0.273861400229, 0.562469175664), ('w', 3, 15.836086112623, 23, 1.452379068693, 56.093711946307, 0.381589877186, 0.418403154777), ('x', 18, 0.301187609986, 3, 9.960569095577, 1.748223827074, 0.011892679096, 1.924720299676)], (63, (0.242239436294, 0.273861400229, 0.011892679096, 0.381589877186), (0.726941186111, 0.562469175664, 0.418403154777, 1.924720299676)), ((0, 0, 5, 58), ([], [], ['_', 'p', 'r', 'rows', 'x'], ['DT', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'Q_START', 'Q_STEP', 'T_END', 'abs', 'ap', 'args', 'ax', 'axes', 'bench', 'c', 'col', 'ctl', 'default', 'e', 'err', 'f', 'fig', 'float', 'gazebo', 'inertia', 'join', 'k', 'key', 'ki', 'label', 'len', 'math', 'max', 'name', 'open', 'os', 'out', 'out_dir', 'path', 'payload', 'payload_kg', 'plant_coeffs', 'q', 'qd', 'qdes', 'qq', 'run_step', 'series', 'sqrt', 'ss', 'stats', 'sum', 't', 'tau', 'taus', 'tip', 'track', 'w']), [('INTEGRAL_CLAMP', 3, 0.381589877186, 0.418403154777), ('KD', 3, 0.381589877186, 0.418403154777), ('KI_PID', 3, 0.381589877186, 0.418403154777), ('KP', 3, 0.381589877186, 0.418403154777), ('T_END', 3, 0.381589877186, 0.418403154777), ('abs', 3, 0.381589877186, 0.418403154777), ('ax', 3, 0.381589877186, 0.418403154777), ('c', 3, 0.381589877186, 0.418403154777), ('default', 3, 0.381589877186, 0.418403154777), ('err', 3, 0.381589877186, 0.418403154777)], [('r', 18, 0.011892679096, 1.924720299676), ('rows', 18, 0.011892679096, 1.924720299676), ('x', 18, 0.011892679096, 1.924720299676), ('_', 15, 0.021273703511, 1.672156897761), ('p', 12, 0.039144665695, 1.407327411561), ('axes', 9, 0.075184675256, 1.123870671778), ('col', 9, 0.075184675256, 1.123870671778), ('path', 9, 0.075184675256, 1.123870671778), ('t', 9, 0.075184675256, 1.123870671778), ('ki', 8, 0.094779525723, 1.023285468841)]), 0.312101910828, 3.204081632653, 2.0, 3.221819267851, (40, 0, 107), (['DT', 'Q_START', 'Q_STEP', '_', 'ap', 'args', 'axes', 'bench', 'col', 'ctl', 'e', 'f', 'fig', 'float', 'inertia', 'k', 'ki', 'label', 'len', 'math', 'max', 'name', 'os', 'out_dir', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'qq', 'r', 'rows', 'stats', 'sum', 't', 'tau', 'taus', 'track', 'x'], [], ['ArgumentParser', 'DAMPING', 'DictReader', 'FRICTION', 'FeedforwardParams', 'INTEGRAL_CLAMP', 'KD', 'KI_PID', 'KP', 'TORQUE_CAP_NM', 'T_END', 'TorqueController', '__file__', '__name__', 'abs', 'action', 'add_argument', 'alpha', 'append', 'argparse', 'ax', 'axhline', 'band', 'c', 'cap', 'cos', 'csv', 'default', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'err', 'exist_ok', 'ff', 'figsize', 'gazebo', 'grav', 'grav_actual', 'grav_ff', 'gravity', 'grid', 'help', 'i', 'indent', 'insert', 'int', 'integral', 'item', 'items', 'join', 'json', 'key', 'l_upper', 'legend', 'list', 'log', 'ls', 'lw', 'm', 'main', 'makedirs', 'matplotlib', 'min', 'newline', 'open', 'out', 'parse_args', 'parse_gazebo_log', 'payload_mass', 'plant_coeffs', 'plot', 'plt', 'print', 'qdd', 'qdes', 'range', 'rod_mass', 'run_step', 'saturation_fraction', 'savefig', 'sel', 'series', 'set_title', 'set_xlabel', 'settling', 'sharex', 'split', 'sqrt', 'ss', 'step', 'subplots', 'suptitle', 'sweep', 'sys', 'tanh', 'tight_layout', 'tip', 'upper_arm_com', 'upper_arm_inertia', 'upper_arm_mass', 'use', 'w', 'writer', 'writerow']), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-fisher inventory")
 if any("identifier-fisher" in t for t in md_texts): p.append("md identifier-fisher anchor divergence")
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
  self.assertTrue(problems(src,["identifier-fisher"]))
if __name__=="__main__": unittest.main()
