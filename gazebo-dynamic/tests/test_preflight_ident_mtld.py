import ast,collections,math,os,unittest
# Distinct case-sensitively; MTLD/MATTR/HD-D.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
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
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], ((49, [34, 6, 6, 7, 16, 3, 10, 7, 3, 21, 12, 3, 10, 14, 19, 25, 7, 21, 30, 3, 23, 32, 24, 14, 7, 13, 14, 20, 14, 13, 27, 13, 16, 13, 14, 13, 13, 10, 14, 10, 5, 10, 17, 7, 21, 6, 6, 37, 13], 14.204081632653, 3, 37, 22, 17, 0.772727272727, 0.811688311688, 49.811688311688, 14.414287576587), (54, [24, 9, 3, 21, 23, 6, 6, 6, 12, 6, 10, 10, 7, 12, 3, 20, 10, 9, 3, 20, 21, 10, 5, 6, 13, 25, 10, 19, 30, 13, 20, 19, 3, 31, 23, 30, 23, 3, 3, 32, 10, 19, 10, 10, 10, 17, 3, 3, 10, 20, 7, 5, 5, 17], 13.055555555556, 3, 32, 13, 13, 1.0, 0.0, 54.0, 13.296296296296), 13.855291936442, 1.117991280291, 0.922438672439), ([(10, 709, 0.789985895628, 0.4, 1.0, 0.8), (25, 694, 0.613717579251, 0.24, 0.88, 0.64), (50, 669, 0.510523168909, 0.32, 0.7, 0.52), (100, 619, 0.424248788368, 0.31, 0.55, 0.42)], 0.365737107259, 0.537033370743), (42, 33.424692107104, 0.79582600255, (83, (0.306718980791, 0.214650872631, 0.165639485782, 0.930980081522)), ((43, 28, 9, 3), (['Optional', 'action', 'allow_unbuilt', 'arg', 'argv', 'attrib', 'base', 'bool', 'cand', 'candidates', 'diffuse', 'exc', 'found', 'get', 'join', 'len', 'line', 'm', 'minimum', 'missing', 'model', 'os', 'p', 'plugin', 'print', 'readme', 'returncode', 'run', 'shutil', 'spec', 'st_size', 'stat', 'strict', 'subprocess', 'tail', 'tool', 'tuple', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong'], ['add_argument', 'args', 'b', 'c', 'check', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'help', 'hint', 'is_file', 'lines', 'link', 'matched', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 's', 'status', 'text', 'world'], ['FAIL', 'PASS', 'Path', 'WARN', 'append', 'group', 'list', 'name', 'str'], ['Check', 'checks', 'root']), [('checks', 43, 0.930980081522), ('Check', 33, 0.869487539177), ('root', 23, 0.755547756181), ('append', 22, 0.739848988229), ('str', 21, 0.723167549307), ('FAIL', 19, 0.686613425868), ('WARN', 14, 0.573374462532), ('PASS', 13, 0.546348410385), ('group', 13, 0.546348410385), ('Path', 12, 0.517653580922)], [('Optional', 3, 0.165639485782), ('arg', 3, 0.165639485782), ('argv', 3, 0.165639485782), ('attrib', 3, 0.165639485782), ('base', 3, 0.165639485782), ('found', 3, 0.165639485782), ('join', 3, 0.165639485782), ('line', 3, 0.165639485782), ('m', 3, 0.165639485782), ('minimum', 3, 0.165639485782)])), 0.240947075209, 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-mtld inventory")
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
