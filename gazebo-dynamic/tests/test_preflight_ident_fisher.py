import ast,collections,math,os,unittest
# Distinct case-sensitively; Fisher log-series.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (72.359452422406, 0.100779181647, 0.418262730765, 173.0, 0.0, 0.908447413135, 0.091552586865, 2.390841751954, 2.390841751954), [(1, 41, 0.236994219653, 0.057103064067, 65.734757369006, -24.734757369006, 0.623718739385, 9.307225683807), (2, 49, 0.28323699422, 0.136490250696, 29.858285142468, 19.141714857532, 1.641085540117, 12.27147660821), (3, 25, 0.14450867052, 0.104456824513, 18.08312126555, 6.91687873445, 1.382504692242, 2.645738571594), (4, 18, 0.104046242775, 0.100278551532, 12.320673551323, 5.679326448677, 1.460959088399, 2.617937142502), (5, 8, 0.046242774566, 0.055710306407, 8.954147212625, -0.954147212625, 0.89344074986, 0.101673211501), (6, 5, 0.028901734104, 0.041782729805, 6.778643226783, -1.778643226783, 0.73761073311, 0.466696892334), (7, 6, 0.034682080925, 0.058495821727, 5.278320774803, 0.721679225197, 1.136725154834, 0.098671703805), (8, 3, 0.017341040462, 0.033426183844, 4.195692246871, -1.195692246871, 0.71501907754, 0.340749479491), (9, 1, 0.005780346821, 0.012534818942, 3.388058460428, -2.388058460428, 0.295154293139, 1.683212753566), (10, 5, 0.028901734104, 0.069637883008, 2.770085649533, 2.229914350467, 1.804998340337, 1.79507735122), ('>10', 12, 0.06936416185, 0.33008356546, 15.638215100609, -3.638215100609, 0.767351000277, 0.846427103934)], 32.174886501964, (0.942896935933, 0.057103064067, 190.15306122449, 189.4, 17.15306122449, 16.4, 1.099150642916, 1.094797687861), [('Check', 33, 0.092230483791, 1, 10.842402196084, 0.809848046845, 0.004681202583, 2.329642564013), ('FAIL', 19, 0.614380933705, 1, 1.627654676668, 4.838637658094, 0.027969003804, 1.553323001992), ('Optional', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('PASS', 13, 1.59753073684, 2, 1.251932093624, 11.445435982194, 0.066158589492, 1.179413762557), ('Path', 12, 1.90507262525, 3, 1.574743114901, 13.350508607445, 0.077170569985, 1.11254829202), ('WARN', 14, 1.347610332051, 1, 0.742054269113, 9.847905245354, 0.056924307777, 1.244702241883), ('action', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('add_argument', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('allow_unbuilt', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('append', 22, 0.397802975702, 1, 2.513807238964, 3.235285300167, 0.018701071099, 1.728133518642), ('arg', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('args', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('argv', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('attrib', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('b', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('base', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('bool', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('c', 6, 6.778643226783, 5, 0.73761073311, 38.049015459028, 0.219936505544, 0.657702679506), ('cand', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('candidates', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('check', 10, 2.770085649533, 5, 1.804998340337, 18.408300750143, 0.106406362718, 0.973032402017), ('checks', 43, 0.027096793193, 1, 36.904736028239, 0.247870265726, 0.001432776102, 2.843821670777), ('colour', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('counts', 10, 2.770085649533, 5, 1.804998340337, 18.408300750143, 0.106406362718, 0.973032402017), ('detail', 10, 2.770085649533, 5, 1.804998340337, 18.408300750143, 0.106406362718, 0.973032402017), ('diffuse', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('exc', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('expected', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('failed', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('found', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('g', 6, 6.778643226783, 5, 0.73761073311, 38.049015459028, 0.219936505544, 0.657702679506), ('get', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('group', 13, 1.59753073684, 2, 1.251932093624, 11.445435982194, 0.066158589492, 1.179413762557), ('help', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('hint', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('is_file', 10, 2.770085649533, 5, 1.804998340337, 18.408300750143, 0.106406362718, 0.973032402017), ('join', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('len', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('line', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('lines', 6, 6.778643226783, 5, 0.73761073311, 38.049015459028, 0.219936505544, 0.657702679506), ('link', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('list', 12, 1.90507262525, 3, 1.574743114901, 13.350508607445, 0.077170569985, 1.11254829202), ('m', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('matched', 6, 6.778643226783, 5, 0.73761073311, 38.049015459028, 0.219936505544, 0.657702679506), ('minimum', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('missing', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('model', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('name', 12, 1.90507262525, 3, 1.574743114901, 13.350508607445, 0.077170569985, 1.11254829202), ('ok', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('os', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('p', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('parser', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('path', 10, 2.770085649533, 5, 1.804998340337, 18.408300750143, 0.106406362718, 0.973032402017), ('plugin', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('print', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('proc', 8, 4.195692246871, 3, 0.71501907754, 25.992051457441, 0.150243072008, 0.823205545002), ('r', 7, 5.278320774803, 6, 1.136725154834, 31.270372232244, 0.180753596718, 0.742913052156), ('readme', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('rel', 9, 3.388058460428, 1, 0.295154293139, 21.79635921057, 0.125990515668, 0.899662146534), ('returncode', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('rgb', 8, 4.195692246871, 3, 0.71501907754, 25.992051457441, 0.150243072008, 0.823205545002), ('root', 23, 0.345670776204, 1, 2.892926069657, 2.837482324466, 0.016401631933, 1.785112938271), ('run', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('s', 6, 6.778643226783, 5, 0.73761073311, 38.049015459028, 0.219936505544, 0.657702679506), ('shutil', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('spec', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('st_size', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('stat', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('status', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('str', 21, 0.458745292814, 1, 2.179858879568, 3.694030592981, 0.021352777994, 1.670545615298), ('strict', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('subprocess', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('tail', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('text', 5, 8.954147212625, 8, 0.89344074986, 47.003162671652, 0.271694581917, 0.565919022116), ('tool', 4, 12.320673551323, 18, 1.460959088399, 59.323836222975, 0.34291234811, 0.464816875867), ('tuple', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('validator', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('visual', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('visuals', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('w', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('which', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455), ('world', 8, 4.195692246871, 3, 0.71501907754, 25.992051457441, 0.150243072008, 0.823205545002), ('wrong', 3, 18.08312126555, 25, 1.382504692242, 77.406957488525, 0.447439060627, 0.349266105455)], (83, (0.281159069284, 0.34291234811, 0.001432776102, 0.447439060627), (0.680215602808, 0.464816875867, 0.349266105455, 2.843821670777)), ((0, 2, 4, 77), ([], ['Check', 'checks'], ['FAIL', 'append', 'root', 'str'], ['Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong']), [('Optional', 3, 0.447439060627, 0.349266105455), ('arg', 3, 0.447439060627, 0.349266105455), ('argv', 3, 0.447439060627, 0.349266105455), ('attrib', 3, 0.447439060627, 0.349266105455), ('base', 3, 0.447439060627, 0.349266105455), ('found', 3, 0.447439060627, 0.349266105455), ('join', 3, 0.447439060627, 0.349266105455), ('line', 3, 0.447439060627, 0.349266105455), ('m', 3, 0.447439060627, 0.349266105455), ('minimum', 3, 0.447439060627, 0.349266105455)], [('checks', 43, 0.001432776102, 2.843821670777), ('Check', 33, 0.004681202583, 2.329642564013), ('root', 23, 0.016401631933, 1.785112938271), ('append', 22, 0.018701071099, 1.728133518642), ('str', 21, 0.021352777994, 1.670545615298), ('FAIL', 19, 0.027969003804, 1.553323001992), ('WARN', 14, 0.056924307777, 1.244702241883), ('PASS', 13, 0.066158589492, 1.179413762557), ('group', 13, 0.066158589492, 1.179413762557), ('Path', 12, 0.077170569985, 1.11254829202)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-fisher inventory")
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
