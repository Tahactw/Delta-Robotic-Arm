import ast,collections,math,os,unittest
# Distinct case-sensitively; Brunet/Honore richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], [(0.165, 16.610873448552, 2.810057507947, 1.220392469532, 0.060201530226), (0.17, 15.464964830349, 2.73857713199, 1.18934893669, 0.064662287368), (0.2, 10.446847829118, 2.346300289761, 1.018985268731, 0.095722653987)], (1.145908618203, 5.018117001231, 6.164025619434, 0.931014547685, 0.675517076419, 0.628916225355), (41, 49, 0.236994219653, 0.28323699422, 0.763005780347, 861.916087458593, 374.325400646907, 2.302585092994, 855.435515372438, 868.495599576598, -6.480572086155, 6.579512118005), [(1, 41, 0.236994219653, 0.057103064067), (2, 49, 0.28323699422, 0.136490250696), (3, 25, 0.14450867052, 0.104456824513), (4, 18, 0.104046242775, 0.100278551532), (5, 8, 0.046242774566, 0.055710306407), (6, 5, 0.028901734104, 0.041782729805), (7, 6, 0.034682080925, 0.058495821727), (8, 3, 0.017341040462, 0.033426183844), (9, 1, 0.005780346821, 0.012534818942), (10, 5, 0.028901734104, 0.069637883008), ('>10', 12, 0.06936416185, 0.33008356546)], (0.057103064067, 0.136490250696, 0.763005780347, 0.942896935933), [('Check', 33, -0.009889258222, -0.182662895158), ('FAIL', 19, -0.009889258222, -0.182662895158), ('Optional', 3, -0.009889258222, -0.182662895158), ('PASS', 13, -0.009889258222, -0.182662895158), ('Path', 12, -0.009889258222, -0.182662895158), ('WARN', 14, -0.009889258222, -0.182662895158), ('action', 4, -0.009889258222, -0.182662895158), ('add_argument', 5, -0.009889258222, -0.182662895158), ('allow_unbuilt', 4, -0.009889258222, -0.182662895158), ('append', 22, -0.009889258222, -0.182662895158), ('arg', 3, -0.009889258222, -0.182662895158), ('args', 7, -0.009889258222, -0.182662895158), ('argv', 3, -0.009889258222, -0.182662895158), ('attrib', 3, -0.009889258222, -0.182662895158), ('b', 7, -0.009889258222, -0.182662895158), ('base', 3, -0.009889258222, -0.182662895158), ('bool', 4, -0.009889258222, -0.182662895158), ('c', 6, -0.009889258222, -0.182662895158), ('cand', 4, -0.009889258222, -0.182662895158), ('candidates', 4, -0.009889258222, -0.182662895158), ('check', 10, -0.009889258222, -0.182662895158), ('checks', 43, -0.009889258222, -0.182662895158), ('colour', 7, -0.009889258222, -0.182662895158), ('counts', 10, -0.009889258222, -0.182662895158), ('detail', 10, -0.009889258222, -0.182662895158), ('diffuse', 4, -0.009889258222, -0.182662895158), ('exc', 4, -0.009889258222, -0.182662895158), ('expected', 5, -0.009889258222, -0.182662895158), ('failed', 5, -0.009889258222, -0.182662895158), ('found', 3, -0.009889258222, -0.182662895158), ('g', 6, -0.009889258222, -0.182662895158), ('get', 4, -0.009889258222, -0.182662895158), ('group', 13, -0.009889258222, -0.182662895158), ('help', 5, -0.009889258222, -0.182662895158), ('hint', 5, -0.009889258222, -0.182662895158), ('is_file', 10, -0.009889258222, -0.182662895158), ('join', 3, -0.009889258222, -0.182662895158), ('len', 4, -0.009889258222, -0.182662895158), ('line', 3, -0.009889258222, -0.182662895158), ('lines', 6, -0.009889258222, -0.182662895158), ('link', 7, -0.009889258222, -0.182662895158), ('list', 12, -0.009889258222, -0.182662895158), ('m', 3, -0.009889258222, -0.182662895158), ('matched', 6, -0.009889258222, -0.182662895158), ('minimum', 3, -0.009889258222, -0.182662895158), ('missing', 4, -0.009889258222, -0.182662895158), ('model', 3, -0.009889258222, -0.182662895158), ('name', 12, -0.009889258222, -0.182662895158), ('ok', 5, -0.009889258222, -0.182662895158), ('os', 3, -0.009889258222, -0.182662895158), ('p', 4, -0.009889258222, -0.182662895158), ('parser', 7, -0.009889258222, -0.182662895158), ('path', 10, -0.009889258222, -0.182662895158), ('plugin', 4, -0.009889258222, -0.182662895158), ('print', 3, -0.009889258222, -0.182662895158), ('proc', 8, -0.009889258222, -0.182662895158), ('r', 7, -0.009889258222, -0.182662895158), ('readme', 3, -0.009889258222, -0.182662895158), ('rel', 9, -0.009889258222, -0.182662895158), ('returncode', 4, -0.009889258222, -0.182662895158), ('rgb', 8, -0.009889258222, -0.182662895158), ('root', 23, -0.009889258222, -0.182662895158), ('run', 4, -0.009889258222, -0.182662895158), ('s', 6, -0.009889258222, -0.182662895158), ('shutil', 3, -0.009889258222, -0.182662895158), ('spec', 4, -0.009889258222, -0.182662895158), ('st_size', 3, -0.009889258222, -0.182662895158), ('stat', 3, -0.009889258222, -0.182662895158), ('status', 5, -0.009889258222, -0.182662895158), ('str', 21, -0.009889258222, -0.182662895158), ('strict', 4, -0.009889258222, -0.182662895158), ('subprocess', 4, -0.009889258222, -0.182662895158), ('tail', 3, -0.009889258222, -0.182662895158), ('text', 5, -0.009889258222, -0.182662895158), ('tool', 4, -0.009889258222, -0.182662895158), ('tuple', 3, -0.009889258222, -0.182662895158), ('validator', 3, -0.009889258222, -0.182662895158), ('visual', 3, -0.009889258222, -0.182662895158), ('visuals', 3, -0.009889258222, -0.182662895158), ('w', 3, -0.009889258222, -0.182662895158), ('which', 3, -0.009889258222, -0.182662895158), ('world', 8, -0.009889258222, -0.182662895158), ('wrong', 3, -0.009889258222, -0.182662895158)], (83, (-0.009889258222, -0.009889258222, -0.009889258222, -0.009889258222), (-0.182662895158, -0.182662895158, -0.182662895158, -0.182662895158)), ((0, 83, 0, 0), ([], ['Check', 'FAIL', 'Optional', 'PASS', 'Path', 'WARN', 'action', 'add_argument', 'allow_unbuilt', 'append', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'check', 'checks', 'colour', 'counts', 'detail', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'group', 'help', 'hint', 'is_file', 'join', 'len', 'line', 'lines', 'link', 'list', 'm', 'matched', 'minimum', 'missing', 'model', 'name', 'ok', 'os', 'p', 'parser', 'path', 'plugin', 'print', 'proc', 'r', 'readme', 'rel', 'returncode', 'rgb', 'root', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'str', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], [], []), [('Check', 33, -0.009889258222, -0.182662895158), ('FAIL', 19, -0.009889258222, -0.182662895158), ('Optional', 3, -0.009889258222, -0.182662895158), ('PASS', 13, -0.009889258222, -0.182662895158), ('Path', 12, -0.009889258222, -0.182662895158), ('WARN', 14, -0.009889258222, -0.182662895158), ('action', 4, -0.009889258222, -0.182662895158), ('add_argument', 5, -0.009889258222, -0.182662895158), ('allow_unbuilt', 4, -0.009889258222, -0.182662895158), ('append', 22, -0.009889258222, -0.182662895158)], [('Check', 33, -0.009889258222, -0.182662895158), ('FAIL', 19, -0.009889258222, -0.182662895158), ('Optional', 3, -0.009889258222, -0.182662895158), ('PASS', 13, -0.009889258222, -0.182662895158), ('Path', 12, -0.009889258222, -0.182662895158), ('WARN', 14, -0.009889258222, -0.182662895158), ('action', 4, -0.009889258222, -0.182662895158), ('add_argument', 5, -0.009889258222, -0.182662895158), ('allow_unbuilt', 4, -0.009889258222, -0.182662895158), ('append', 22, -0.009889258222, -0.182662895158)]), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-brunet inventory")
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
