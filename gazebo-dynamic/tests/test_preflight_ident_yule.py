import ast,collections,math,os,unittest
# Distinct case-sensitively; Yule lexical diversity.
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], (0.240947075209, 0.783595444393, 6.456302657957, 4.565295390834, 30.389700210389, 0.032905885648, 0.870526860857, 139.624925318705, 0.007162045013, 0.759052924791, 0.236994219653, 0.057103064067, 0.28323699422), (0.542648369184, 6.215355582748, 23.933397552433, 0.086931416463, 0.900139306009, 0.307489122012, 1.0, 0.013962492532), [(1, 41, 0.236994219653, 0.057103064067, 0.005179383527), (2, 49, 0.28323699422, 0.136490250696, 0.024759979788), (3, 25, 0.14450867052, 0.104456824513, 0.028423446185), (4, 18, 0.104046242775, 0.100278551532, 0.036382011117), (5, 8, 0.046242774566, 0.055710306407, 0.025265285498), (6, 5, 0.028901734104, 0.041782729805, 0.022738756948), (7, 6, 0.034682080925, 0.058495821727, 0.037139969682), (8, 3, 0.017341040462, 0.033426183844, 0.024254674078), (9, 1, 0.005780346821, 0.012534818942, 0.010232440627), (10, 5, 0.028901734104, 0.069637883008, 0.063163213744), (12, 3, 0.017341040462, 0.050139275766, 0.054573016675), (13, 2, 0.011560693642, 0.036211699164, 0.042698332491), (14, 1, 0.005780346821, 0.019498607242, 0.024759979788), (19, 1, 0.005780346821, 0.026462395543, 0.045603840323), (21, 1, 0.005780346821, 0.029247910864, 0.055709954522), (22, 1, 0.005780346821, 0.030640668524, 0.061141990904), (23, 1, 0.005780346821, 0.032033426184, 0.066826680141), (33, 1, 0.005780346821, 0.045961002786, 0.137569479535), (43, 1, 0.005780346821, 0.059888579387, 0.233577564426)], (83, (0.01168747755, 0.00202122284, 0.001136937847, 0.233577564426)), ((0, 65, 13, 5), ([], ['Optional', 'action', 'add_argument', 'allow_unbuilt', 'arg', 'args', 'argv', 'attrib', 'b', 'base', 'bool', 'c', 'cand', 'candidates', 'colour', 'diffuse', 'exc', 'expected', 'failed', 'found', 'g', 'get', 'help', 'hint', 'join', 'len', 'line', 'lines', 'link', 'm', 'matched', 'minimum', 'missing', 'model', 'ok', 'os', 'p', 'parser', 'plugin', 'print', 'proc', 'r', 'readme', 'returncode', 'rgb', 'run', 's', 'shutil', 'spec', 'st_size', 'stat', 'status', 'strict', 'subprocess', 'tail', 'text', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'world', 'wrong'], ['FAIL', 'PASS', 'Path', 'WARN', 'check', 'counts', 'detail', 'group', 'is_file', 'list', 'name', 'path', 'rel'], ['Check', 'append', 'checks', 'root', 'str']), [('checks', 43, 0.233577564426), ('Check', 33, 0.137569479535), ('root', 23, 0.066826680141), ('append', 22, 0.061141990904), ('str', 21, 0.055709954522), ('FAIL', 19, 0.045603840323), ('WARN', 14, 0.024759979788), ('PASS', 13, 0.021349166246), ('group', 13, 0.021349166246), ('Path', 12, 0.018191005558)], [('Optional', 3, 0.001136937847), ('arg', 3, 0.001136937847), ('argv', 3, 0.001136937847), ('attrib', 3, 0.001136937847), ('base', 3, 0.001136937847), ('found', 3, 0.001136937847), ('join', 3, 0.001136937847), ('line', 3, 0.001136937847), ('m', 3, 0.001136937847), ('minimum', 3, 0.001136937847)]), 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-yule inventory")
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
