import ast,collections,math,os,unittest
# Distinct case-sensitively; recurrence quantification.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (7916, 0.015355250192, 7198, 0.013981966022, 0.015355250192, 1.0), ([(2, 320), (3, 336), (4, 40), (5, 22), (6, 4), (9, 4), (13, 2), (16, 2)], 730, 2036, 0.282856348986, 2.78904109589, 16, 0.0625, 1.07272518599), ([(2, 71), (3, 33)], 104, 241, 0.033481522645, 2.317307692308, 3), ([(1, 23, 0.032078103208), (2, 39, 0.054469273743), (3, 48, 0.067132867133), (4, 60, 0.084033613445), (5, 45, 0.063113604488), (6, 32, 0.044943820225), (7, 53, 0.074542897328), (8, 48, 0.067605633803), (9, 39, 0.055007052186), (10, 40, 0.056497175141), (11, 29, 0.041018387553), (12, 41, 0.058073654391), (13, 35, 0.049645390071), (14, 22, 0.03125), (15, 19, 0.027027027027), (16, 31, 0.04415954416), (17, 24, 0.034236804565), (18, 20, 0.028571428571), (19, 21, 0.030042918455), (20, 26, 0.037249283668)], 4, 15), [('ArgumentParser', 2, 4, 0.00050530571), ('COLOUR_GROUPS', 2, 4, 0.00050530571), ('COLOUR_MIN_COUNT', 2, 4, 0.00050530571), ('Check', 33, 1089, 0.137569479535), ('ET', 2, 4, 0.00050530571), ('EXPECTED_COLOUR', 2, 4, 0.00050530571), ('FAIL', 19, 361, 0.045603840323), ('ImportError', 1, 1, 0.000126326427), ('Iterable', 1, 1, 0.000126326427), ('ModuleNotFoundError', 1, 1, 0.000126326427), ('OSError', 2, 4, 0.00050530571), ('Optional', 3, 9, 0.001136937847), ('PASS', 13, 169, 0.021349166246), ('ParseError', 1, 1, 0.000126326427), ('Path', 12, 144, 0.018191005558), ('REQUIRED_FILES', 2, 4, 0.00050530571), ('REQUIRED_MODULES', 2, 4, 0.00050530571), ('Sequence', 2, 4, 0.00050530571), ('SystemExit', 1, 1, 0.000126326427), ('TOOLS', 2, 4, 0.00050530571), ('TimeoutExpired', 2, 4, 0.00050530571), ('ValueError', 2, 4, 0.00050530571), ('WARN', 14, 196, 0.024759979788), ('X_OK', 1, 1, 0.000126326427), ('__class__', 1, 1, 0.000126326427), ('__file__', 1, 1, 0.000126326427), ('__name__', 2, 4, 0.00050530571), ('access', 1, 1, 0.000126326427), ('action', 4, 16, 0.00202122284), ('add_argument', 5, 25, 0.003158160687), ('allow_unbuilt', 4, 16, 0.00202122284), ('allow_unbuilt_plugin', 1, 1, 0.000126326427), ('any', 1, 1, 0.000126326427), ('append', 22, 484, 0.061141990904), ('arg', 3, 9, 0.001136937847), ('argparse', 2, 4, 0.00050530571), ('args', 7, 49, 0.006189994947), ('argv', 3, 9, 0.001136937847), ('asdict', 1, 1, 0.000126326427), ('attrib', 3, 9, 0.001136937847), ('b', 7, 49, 0.006189994947), ('base', 3, 9, 0.001136937847), ('bool', 4, 16, 0.00202122284), ('build_parser', 2, 4, 0.00050530571), ('c', 6, 36, 0.00454775139), ('cand', 4, 16, 0.00202122284), ('candidates', 4, 16, 0.00202122284), ('capture_output', 2, 4, 0.00050530571), ('check', 10, 100, 0.012632642749), ('check_colours', 2, 4, 0.00050530571), ('check_files', 2, 4, 0.00050530571), ('check_modules', 2, 4, 0.00050530571), ('check_tools', 2, 4, 0.00050530571), ('check_world_validation', 2, 4, 0.00050530571), ('checks', 43, 1849, 0.233577564426), ('classify_colour', 2, 4, 0.00050530571), ('colour', 7, 49, 0.006189994947), ('counts', 10, 100, 0.012632642749), ('cwd', 2, 4, 0.00050530571), ('dataclass', 1, 1, 0.000126326427), ('description', 1, 1, 0.000126326427), ('detail', 10, 100, 0.012632642749), ('dict', 2, 4, 0.00050530571), ('diffuse', 4, 16, 0.00202122284), ('dumps', 1, 1, 0.000126326427), ('endswith', 1, 1, 0.000126326427), ('entries', 2, 4, 0.00050530571), ('environ', 1, 1, 0.000126326427), ('errors', 1, 1, 0.000126326427), ('exc', 4, 16, 0.00202122284), ('executable', 1, 1, 0.000126326427), ('expanduser', 1, 1, 0.000126326427), ('expected', 5, 25, 0.003158160687), ('failed', 5, 25, 0.003158160687), ('file', 1, 1, 0.000126326427), ('find', 1, 1, 0.000126326427), ('find_root', 2, 4, 0.00050530571), ('find_spec', 1, 1, 0.000126326427), ('findall', 1, 1, 0.000126326427), ('float', 2, 4, 0.00050530571), ('found', 3, 9, 0.001136937847), ('g', 6, 36, 0.00454775139), ('get', 4, 16, 0.00202122284), ('getroot', 1, 1, 0.000126326427), ('group', 13, 169, 0.021349166246), ('help', 5, 25, 0.003158160687), ('here', 2, 4, 0.00050530571), ('hint', 5, 25, 0.003158160687), ('importlib', 1, 1, 0.000126326427), ('indent', 1, 1, 0.000126326427), ('int', 1, 1, 0.000126326427), ('is_dir', 1, 1, 0.000126326427), ('is_file', 10, 100, 0.012632642749), ('items', 2, 4, 0.00050530571), ('iter', 2, 4, 0.00050530571), ('join', 3, 9, 0.001136937847), ('json', 2, 4, 0.00050530571), ('len', 4, 16, 0.00202122284), ('line', 3, 9, 0.001136937847), ('lines', 6, 36, 0.00454775139), ('link', 7, 49, 0.006189994947), ('list', 12, 144, 0.018191005558), ('lower', 1, 1, 0.000126326427), ('m', 3, 9, 0.001136937847), ('main', 2, 4, 0.00050530571), ('matched', 6, 36, 0.00454775139), ('max', 2, 4, 0.00050530571), ('metavar', 1, 1, 0.000126326427), ('min', 2, 4, 0.00050530571), ('minimum', 3, 9, 0.001136937847), ('missing', 4, 16, 0.00202122284), ('model', 3, 9, 0.001136937847), ('name', 12, 144, 0.018191005558), ('no_validate_world', 1, 1, 0.000126326427), ('ok', 5, 25, 0.003158160687), ('os', 3, 9, 0.001136937847), ('p', 4, 16, 0.00202122284), ('parent', 2, 4, 0.00050530571), ('parse', 1, 1, 0.000126326427), ('parse_args', 1, 1, 0.000126326427), ('parser', 7, 49, 0.006189994947), ('path', 10, 100, 0.012632642749), ('patterns', 2, 4, 0.00050530571), ('plugin', 4, 16, 0.00202122284), ('print', 3, 9, 0.001136937847), ('proc', 8, 64, 0.008084891359), ('r', 7, 49, 0.006189994947), ('read_text', 1, 1, 0.000126326427), ('readme', 3, 9, 0.001136937847), ('rel', 9, 81, 0.010232440627), ('render_text', 2, 4, 0.00050530571), ('required', 2, 4, 0.00050530571), ('resolve', 2, 4, 0.00050530571), ('results', 2, 4, 0.00050530571), ('returncode', 4, 16, 0.00202122284), ('rgb', 8, 64, 0.008084891359), ('robot_visual_colours', 2, 4, 0.00050530571), ('root', 23, 529, 0.066826680141), ('run', 4, 16, 0.00202122284), ('s', 6, 36, 0.00454775139), ('setdefault', 1, 1, 0.000126326427), ('shutil', 3, 9, 0.001136937847), ('spec', 4, 16, 0.00202122284), ('split', 1, 1, 0.000126326427), ('splitlines', 1, 1, 0.000126326427), ('st_size', 3, 9, 0.001136937847), ('startswith', 1, 1, 0.000126326427), ('stat', 3, 9, 0.001136937847), ('status', 5, 25, 0.003158160687), ('stderr', 2, 4, 0.00050530571), ('stdout', 1, 1, 0.000126326427), ('str', 21, 441, 0.055709954522), ('strict', 4, 16, 0.00202122284), ('strip', 2, 4, 0.00050530571), ('subprocess', 4, 16, 0.00202122284), ('sum', 2, 4, 0.00050530571), ('sys', 2, 4, 0.00050530571), ('t', 2, 4, 0.00050530571), ('tail', 3, 9, 0.001136937847), ('text', 5, 25, 0.003158160687), ('timeout', 2, 4, 0.00050530571), ('tool', 4, 16, 0.00202122284), ('tree', 2, 4, 0.00050530571), ('tuple', 3, 9, 0.001136937847), ('util', 1, 1, 0.000126326427), ('validate_world', 2, 4, 0.00050530571), ('validator', 3, 9, 0.001136937847), ('visual', 3, 9, 0.001136937847), ('visuals', 3, 9, 0.001136937847), ('w', 3, 9, 0.001136937847), ('which', 3, 9, 0.001136937847), ('world', 8, 64, 0.008084891359), ('wrong', 3, 9, 0.001136937847)], (['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], 41, ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'OSError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'TOOLS', 'TimeoutExpired', 'ValueError', '__name__', 'argparse', 'build_parser', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dict', 'entries', 'find_root', 'float', 'here', 'items', 'iter', 'json', 'main', 'max', 'min', 'parent', 'patterns', 'render_text', 'required', 'resolve', 'results', 'robot_visual_colours', 'stderr', 'strip', 'sum', 'sys', 't', 'timeout', 'tree', 'validate_world'], 49, ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], 83), (83, 7679, 0.970060636685, (0.01168747755, 0.00202122284, 0.001136937847, 0.233577564426)), ((65, 13, 3, 2), (['Optional', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'colour', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'help', 'hint', 'join', 'len', 'line', 'lines', 'link', 'm', 'matched', 'minimum', 'missing', 'model', 'ok', 'os', 'p', 'parser', 'plugin', 'print', 'proc', 'r', 'readme', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['FAIL', 'PASS', 'Path', 'WARN', 'check', 'counts', 'detail', 'group', 'is_file', 'list', 'name', 'path', 'rel'], ['append', 'root', 'str'], ['Check', 'checks']), [('checks', 43, 0.233577564426), ('Check', 33, 0.137569479535), ('root', 23, 0.066826680141), ('append', 22, 0.061141990904), ('str', 21, 0.055709954522), ('FAIL', 19, 0.045603840323), ('WARN', 14, 0.024759979788), ('PASS', 13, 0.021349166246), ('group', 13, 0.021349166246), ('Path', 12, 0.018191005558)], [('Optional', 3, 0.001136937847), ('arg', 3, 0.001136937847), ('argv', 3, 0.001136937847), ('attrib', 3, 0.001136937847), ('base', 3, 0.001136937847), ('found', 3, 0.001136937847), ('join', 3, 0.001136937847), ('line', 3, 0.001136937847), ('m', 3, 0.001136937847), ('minimum', 3, 0.001136937847)]), 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-recurrence inventory")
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
