import ast,collections,math,os,unittest
# Distinct case-sensitively; Heaps vocabulary growth.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], [(1, 1, 1.0, 0.005780346821), (2, 2, 1.0, 0.011560693642), (3, 3, 1.0, 0.017341040462), (5, 5, 1.0, 0.028901734104), (10, 10, 1.0, 0.057803468208), (25, 20, 0.8, 0.115606936416), (50, 26, 0.52, 0.150289017341), (90, 42, 0.466666666667, 0.242774566474), (100, 47, 0.47, 0.271676300578), (180, 60, 0.333333333333, 0.346820809249), (270, 86, 0.318518518519, 0.49710982659), (359, 112, 0.311977715877, 0.647398843931), (449, 131, 0.291759465479, 0.757225433526), (539, 139, 0.257884972171, 0.803468208092), (629, 156, 0.248012718601, 0.901734104046), (718, 173, 0.240947075209, 1.0)], [(1, 2, 1, 1.0), (2, 3, 1, 1.0), (3, 5, 2, 1.0), (5, 10, 5, 1.0), (10, 25, 10, 0.666666666667), (25, 50, 6, 0.24), (50, 90, 16, 0.4), (90, 100, 5, 0.5), (100, 180, 13, 0.1625), (180, 270, 26, 0.288888888889), (270, 359, 26, 0.292134831461), (359, 449, 19, 0.211111111111), (449, 539, 8, 0.088888888889), (539, 629, 17, 0.188888888889), (629, 718, 17, 0.191011235955)], (0.664871521654, 0.759395423737, 2.136983860154, 0.995489054185, 169.33902206532, 1.021619222138), [('ArgumentParser', 620, 0.864714086471), ('COLOUR_GROUPS', 6, 0.008368200837), ('COLOUR_MIN_COUNT', 7, 0.009762900976), ('Check', 9, 0.012552301255), ('ET', 331, 0.461645746165), ('EXPECTED_COLOUR', 54, 0.075313807531), ('FAIL', 2, 0.002789400279), ('ImportError', 184, 0.256624825662), ('Iterable', 650, 0.906555090656), ('ModuleNotFoundError', 185, 0.258019525802), ('OSError', 245, 0.34170153417), ('Optional', 57, 0.07949790795), ('PASS', 0, 0.0), ('ParseError', 423, 0.589958158996), ('Path', 60, 0.083682008368), ('REQUIRED_FILES', 3, 0.004184100418), ('REQUIRED_MODULES', 4, 0.005578800558), ('Sequence', 22, 0.030683403068), ('SystemExit', 716, 0.998605299861), ('TOOLS', 5, 0.006973500697), ('TimeoutExpired', 246, 0.34309623431), ('ValueError', 186, 0.259414225941), ('WARN', 1, 0.001394700139), ('X_OK', 136, 0.189679218968), ('__class__', 190, 0.264993026499), ('__file__', 75, 0.10460251046), ('__name__', 189, 0.26359832636), ('access', 133, 0.18549511855), ('action', 632, 0.881450488145), ('add_argument', 626, 0.873082287308), ('allow_unbuilt', 95, 0.13249651325), ('allow_unbuilt_plugin', 673, 0.938633193863), ('any', 450, 0.627615062762), ('append', 110, 0.153417015342), ('arg', 56, 0.07810320781), ('argparse', 621, 0.866108786611), ('args', 653, 0.910739191074), ('argv', 648, 0.903765690377), ('asdict', 703, 0.980474198047), ('attrib', 345, 0.481171548117), ('b', 29, 0.040446304045), ('base', 65, 0.090655509066), ('bool', 96, 0.133891213389), ('build_parser', 619, 0.863319386332), ('c', 594, 0.828451882845), ('cand', 84, 0.117154811715), ('candidates', 61, 0.085076708508), ('capture_output', 240, 0.334728033473), ('check', 558, 0.778242677824), ('check_colours', 384, 0.535564853556), ('check_files', 92, 0.128312412831), ('check_modules', 173, 0.241283124128), ('check_tools', 208, 0.29009762901), ('check_world_validation', 267, 0.372384937238), ('checks', 99, 0.138075313808), ('classify_colour', 20, 0.027894002789), ('colour', 360, 0.502092050209), ('counts', 591, 0.824267782427), ('cwd', 80, 0.111576011158), ('dataclass', 8, 0.011157601116), ('description', 625, 0.871687587169), ('detail', 16, 0.022315202232), ('dict', 323, 0.450488145049), ('diffuse', 353, 0.492329149233), ('dumps', 697, 0.972105997211), ('endswith', 453, 0.63179916318), ('entries', 447, 0.623430962343), ('environ', 258, 0.359832635983), ('errors', 398, 0.555090655509), ('exc', 191, 0.266387726639), ('executable', 285, 0.397489539749), ('expanduser', 66, 0.092050209205), ('expected', 437, 0.609483960948), ('failed', 603, 0.8410041841), ('file', 665, 0.927475592748), ('find', 354, 0.493723849372), ('find_root', 55, 0.076708507671), ('find_spec', 180, 0.251046025105), ('findall', 351, 0.489539748954), ('float', 23, 0.032078103208), ('found', 333, 0.464435146444), ('g', 28, 0.039051603905), ('get', 257, 0.358437935844), ('getroot', 342, 0.476987447699), ('group', 10, 0.013947001395), ('help', 629, 0.877266387727), ('here', 72, 0.100418410042), ('hint', 18, 0.02510460251), ('importlib', 182, 0.253835425384), ('indent', 707, 0.986052998605), ('int', 652, 0.909344490934), ('is_dir', 166, 0.231520223152), ('is_file', 86, 0.119944211994), ('items', 435, 0.606694560669), ('iter', 341, 0.475592747559), ('join', 411, 0.573221757322), ('json', 694, 0.967921896792), ('len', 25, 0.034867503487), ('line', 569, 0.793584379358), ('lines', 555, 0.774058577406), ('link', 347, 0.483960948396), ('list', 62, 0.086471408647), ('lower', 395, 0.550906555091), ('m', 468, 0.652719665272), ('main', 647, 0.902370990237), ('matched', 440, 0.613668061367), ('max', 38, 0.0529986053), ('metavar', 628, 0.875871687587), ('min', 42, 0.058577405858), ('minimum', 473, 0.659693165969), ('missing', 399, 0.556485355649), ('model', 340, 0.47419804742), ('name', 12, 0.016736401674), ('no_validate_world', 671, 0.935843793584), ('ok', 242, 0.337517433752), ('os', 134, 0.186889818689), ('p', 452, 0.63040446304), ('parent', 77, 0.107391910739), ('parse', 330, 0.460251046025), ('parse_args', 654, 0.912133891213), ('parser', 622, 0.86750348675), ('path', 102, 0.142259414226), ('patterns', 434, 0.60529986053), ('plugin', 144, 0.200836820084), ('print', 664, 0.926080892608), ('proc', 237, 0.330543933054), ('r', 27, 0.037656903766), ('read_text', 396, 0.55230125523), ('readme', 390, 0.543933054393), ('rel', 100, 0.139470013947), ('render_text', 546, 0.761506276151), ('required', 213, 0.297071129707), ('resolve', 73, 0.101813110181), ('results', 164, 0.228730822873), ('returncode', 243, 0.338912133891), ('rgb', 21, 0.029288702929), ('robot_visual_colours', 320, 0.44630404463), ('root', 93, 0.129707112971), ('run', 238, 0.331938633194), ('s', 592, 0.825662482566), ('setdefault', 374, 0.521617852162), ('shutil', 218, 0.304044630404), ('spec', 179, 0.249651324965), ('split', 365, 0.509065550907), ('splitlines', 301, 0.41980474198), ('st_size', 107, 0.149232914923), ('startswith', 455, 0.634588563459), ('stat', 108, 0.150627615063), ('status', 14, 0.019525801953), ('stderr', 305, 0.425383542538), ('stdout', 303, 0.422594142259), ('str', 11, 0.015341701534), ('strict', 552, 0.769874476987), ('strip', 302, 0.42119944212), ('subprocess', 239, 0.333333333333), ('sum', 593, 0.827057182706), ('sys', 286, 0.398884239888), ('t', 363, 0.506276150628), ('tail', 300, 0.418410041841), ('text', 292, 0.407252440725), ('timeout', 241, 0.336122733612), ('tool', 212, 0.295676429568), ('tree', 329, 0.458856345886), ('tuple', 326, 0.454672245467), ('util', 181, 0.252440725244), ('validate_world', 517, 0.721059972106), ('validator', 272, 0.379358437936), ('visual', 350, 0.488145048815), ('visuals', 420, 0.585774058577), ('w', 400, 0.557880055788), ('which', 217, 0.302649930265), ('world', 274, 0.382147838215), ('wrong', 467, 0.651324965132)], (['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 41, ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'OSError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'TOOLS', 'TimeoutExpired', 'ValueError', '__name__', 'argparse', 'build_parser', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dict', 'entries', 'find_root', 'float', 'here', 'items', 'iter', 'json', 'main', 'max', 'min', 'parent', 'patterns', 'render_text', 'required', 'resolve', 'results', 'robot_visual_colours', 'stderr', 'strip', 'sum', 'sys', 't', 'timeout', 'tree', 'validate_world'], 49, ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], 83), (172, 4.162790697674, 2.0, 1, 44), (359, 112, 43, 28, 61, ['ArgumentParser', 'Iterable', 'ParseError', 'SystemExit', 'action', 'add_argument', 'allow_unbuilt_plugin', 'any', 'argparse', 'args', 'argv', 'asdict', 'build_parser', 'c', 'check', 'check_colours', 'colour', 'counts', 'description', 'dumps', 'endswith', 'entries', 'errors', 'expected', 'failed', 'file', 'help', 'indent', 'int', 'items', 'join', 'json', 'line', 'lines', 'lower', 'm', 'main', 'matched', 'metavar', 'minimum', 'missing', 'no_validate_world', 'p', 'parse_args', 'parser', 'patterns', 'print', 'read_text', 'readme', 'render_text', 's', 'setdefault', 'split', 'startswith', 'strict', 'sum', 't', 'validate_world', 'visuals', 'w', 'wrong']), (83, (0.372233704693, 0.333333333333, 0.0, 0.926080892608)), ((35, 21, 12, 15), (['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'allow_unbuilt', 'append', 'arg', 'b', 'base', 'bool', 'cand', 'candidates', 'checks', 'detail', 'g', 'group', 'hint', 'is_file', 'len', 'list', 'name', 'os', 'path', 'plugin', 'r', 'rel', 'rgb', 'root', 'spec', 'st_size', 'stat', 'status', 'str'], ['attrib', 'diffuse', 'exc', 'found', 'get', 'link', 'model', 'ok', 'proc', 'returncode', 'run', 'shutil', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'which', 'world'], ['colour', 'expected', 'join', 'm', 'matched', 'minimum', 'missing', 'p', 'readme', 'visuals', 'w', 'wrong'], ['action', 'add_argument', 'args', 'argv', 'c', 'check', 'counts', 'failed', 'help', 'line', 'lines', 'parser', 'print', 's', 'strict']), [('print', 3, 0.926080892608), ('args', 7, 0.910739191074), ('argv', 3, 0.903765690377), ('action', 4, 0.881450488145), ('help', 5, 0.877266387727), ('add_argument', 5, 0.873082287308), ('parser', 7, 0.86750348675), ('failed', 5, 0.8410041841), ('c', 6, 0.828451882845), ('s', 6, 0.825662482566)], [('PASS', 13, 0.0), ('WARN', 14, 0.001394700139), ('FAIL', 19, 0.002789400279), ('Check', 33, 0.012552301255), ('group', 13, 0.013947001395), ('str', 21, 0.015341701534), ('name', 12, 0.016736401674), ('status', 5, 0.019525801953), ('detail', 10, 0.022315202232), ('hint', 5, 0.02510460251)]), 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-heaps inventory")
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
