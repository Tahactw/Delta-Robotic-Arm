import ast,collections,math,os,unittest
# Distinct case-sensitively; quartile turnover.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def pair_stats(ca,cb):
 r12=lambda x: round(x,12)
 A=set(ca); B=set(cb); inter=len(A&B); union=len(A|B)
 jac=inter/union if union else 0.0
 dice=2*inter/(len(A)+len(B)) if A or B else 0.0
 simp=inter/min(len(A),len(B)) if min(len(A),len(B)) else 0.0
 ta=sum(ca.values()); tb=sum(cb.values())
 bc=sum(abs(ca.get(k,0)-cb.get(k,0)) for k in A|B)/(ta+tb) if ta+tb else 0.0
 if ta and tb:
  da=sum(v*v for v in ca.values())/ta**2; db=sum(v*v for v in cb.values())/tb**2
  mh=2*sum(ca.get(k,0)*cb.get(k,0) for k in A|B)/((da+db)*ta*tb)
 else: mh=0.0
 na=math.sqrt(sum(v*v for v in ca.values())); nb=math.sqrt(sum(v*v for v in cb.values()))
 cos=sum(ca.get(k,0)*cb.get(k,0) for k in A|B)/(na*nb) if na and nb else 0.0
 return (inter,union,r12(jac),r12(dice),r12(simp),r12(bc),r12(mh),r12(cos))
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
 seq=[x[3] for x in sorted(occ)]
 freq=collections.Counter(seq); n=len(freq); N=len(seq); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 base,rem=divmod(N,4); sizes=[base+1 if i<rem else base for i in range(4)]
 segs=[]; pos=0
 for sz in sizes: segs.append(seq[pos:pos+sz]); pos+=sz
 counters=[collections.Counter(x) for x in segs]
 seginfo=tuple((len(x),len(c),r12(len(c)/len(x)) if x else 0.0,sorted(c),
  sorted(c.items(),key=lambda kv:(-kv[1],kv[0]))[:5]) for x,c in zip(segs,counters))
 pairs=tuple(pair_stats(counters[i],counters[j]) for i in range(4) for j in range(i+1,4))
 pres=collections.Counter()
 for c in counters:
  for k in c: pres[k]+=1
 all4=sorted(k for k,v in pres.items() if v==4); only1=sorted(k for k,v in pres.items() if v==1)
 kcounts=tuple(sum(1 for v in pres.values() if v==k) for k in range(1,5))
 mj=r12(sum(p[2] for p in pairs)/6); mbc=r12(sum(p[5] for p in pairs)/6)
 h1=counters[0]+counters[1]; h2=counters[2]+counters[3]
 hp=pair_stats(h1,h2)
 summary=(all4,len(all4),only1,len(only1),kcounts,mj,mbc,hp[2],hp[5])
 bands=[sorted(i for i,k in freq.items() if k>mu),
  sorted(i for i,k in freq.items() if k*n==N),
  sorted(i for i,k in freq.items() if k<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  seginfo,pairs,summary,r12(mu),r12(med),r12(s),
  tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 43, ['checks'], 1, ['ImportError', 'Iterable', 'ModuleNotFoundError', 'ParseError', 'SystemExit', 'X_OK', '__class__', '__file__', 'access', 'allow_unbuilt_plugin', 'any', 'asdict', 'dataclass', 'description', 'dumps', 'endswith', 'environ', 'errors', 'executable', 'expanduser', 'file', 'find', 'find_spec', 'findall', 'getroot', 'importlib', 'indent', 'int', 'is_dir', 'lower', 'metavar', 'no_validate_world', 'parse', 'parse_args', 'read_text', 'setdefault', 'split', 'splitlines', 'startswith', 'stdout', 'util'], ((180, 60, 0.333333333333, ['COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'Check', 'EXPECTED_COLOUR', 'FAIL', 'Optional', 'PASS', 'Path', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'TOOLS', 'WARN', 'X_OK', '__file__', 'access', 'allow_unbuilt', 'append', 'arg', 'b', 'base', 'bool', 'cand', 'candidates', 'check_files', 'check_modules', 'checks', 'classify_colour', 'cwd', 'dataclass', 'detail', 'expanduser', 'find_root', 'float', 'g', 'group', 'here', 'hint', 'is_dir', 'is_file', 'len', 'list', 'max', 'min', 'name', 'os', 'parent', 'path', 'plugin', 'r', 'rel', 'resolve', 'results', 'rgb', 'root', 'spec', 'st_size', 'stat', 'status', 'str'], [('Check', 10), ('checks', 10), ('rel', 9), ('Path', 7), ('append', 7)]), (180, 70, 0.388888888889, ['Check', 'ET', 'FAIL', 'ImportError', 'ModuleNotFoundError', 'OSError', 'PASS', 'Path', 'TOOLS', 'TimeoutExpired', 'ValueError', 'WARN', '__class__', '__name__', 'append', 'attrib', 'capture_output', 'check_tools', 'check_world_validation', 'checks', 'detail', 'dict', 'diffuse', 'environ', 'exc', 'executable', 'find', 'find_spec', 'findall', 'found', 'get', 'getroot', 'hint', 'importlib', 'is_file', 'iter', 'link', 'list', 'model', 'name', 'ok', 'os', 'parse', 'path', 'proc', 'required', 'returncode', 'robot_visual_colours', 'root', 'run', 'shutil', 'spec', 'splitlines', 'stderr', 'stdout', 'str', 'strip', 'subprocess', 'sys', 'tail', 'text', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validator', 'visual', 'which', 'world'], [('Check', 11), ('checks', 9), ('proc', 8), ('str', 8), ('append', 6)]), (179, 68, 0.379888268156, ['COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'Check', 'ET', 'EXPECTED_COLOUR', 'FAIL', 'PASS', 'ParseError', 'Path', 'ValueError', 'WARN', 'allow_unbuilt', 'any', 'append', 'attrib', 'bool', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'checks', 'classify_colour', 'colour', 'detail', 'diffuse', 'endswith', 'entries', 'errors', 'exc', 'expected', 'float', 'found', 'get', 'group', 'is_file', 'items', 'join', 'len', 'link', 'list', 'lower', 'm', 'matched', 'minimum', 'missing', 'name', 'p', 'patterns', 'read_text', 'readme', 'rgb', 'robot_visual_colours', 'root', 'run', 'setdefault', 'split', 'startswith', 'str', 't', 'text', 'tuple', 'validate_world', 'visual', 'visuals', 'w', 'world', 'wrong'], [('checks', 14), ('Check', 10), ('colour', 7), ('append', 6), ('group', 6)]), (179, 59, 0.329608938547, ['ArgumentParser', 'Check', 'FAIL', 'Iterable', 'Optional', 'PASS', 'Path', 'Sequence', 'SystemExit', 'WARN', '__name__', 'action', 'add_argument', 'allow_unbuilt_plugin', 'append', 'argparse', 'args', 'argv', 'asdict', 'bool', 'build_parser', 'c', 'check', 'check_colours', 'checks', 'counts', 'description', 'detail', 'dumps', 'failed', 'file', 'find_root', 'group', 'help', 'hint', 'indent', 'int', 'join', 'json', 'line', 'lines', 'list', 'main', 'metavar', 'name', 'no_validate_world', 'parse_args', 'parser', 'print', 'render_text', 'root', 'run', 's', 'status', 'stderr', 'str', 'strict', 'sum', 'sys'], [('check', 10), ('checks', 10), ('counts', 10), ('root', 9), ('args', 7)])), ((18, 112, 0.160714285714, 0.276923076923, 0.3, 0.655555555556, 0.524728588661, 0.527006822867), (25, 103, 0.242718446602, 0.390625, 0.416666666667, 0.632311977716, 0.519351749633, 0.519674130681), (19, 100, 0.19, 0.319327731092, 0.322033898305, 0.74930362117, 0.319707877098, 0.319773455295), (29, 109, 0.266055045872, 0.420289855072, 0.426470588235, 0.593314763231, 0.577012589457, 0.577980677797), (17, 112, 0.151785714286, 0.263565891473, 0.28813559322, 0.760445682451, 0.317905710681, 0.319952163992), (17, 110, 0.154545454545, 0.267716535433, 0.28813559322, 0.737430167598, 0.382352941176, 0.382941682133)), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'append', 'checks', 'detail', 'list', 'name', 'root', 'str'], 12, ['ArgumentParser', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'SystemExit', 'TimeoutExpired', 'X_OK', '__class__', '__file__', 'access', 'action', 'add_argument', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'args', 'argv', 'asdict', 'b', 'base', 'build_parser', 'c', 'cand', 'candidates', 'capture_output', 'check', 'colour', 'counts', 'cwd', 'dataclass', 'description', 'dict', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'executable', 'expanduser', 'expected', 'failed', 'file', 'find', 'find_spec', 'findall', 'g', 'getroot', 'help', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'json', 'line', 'lines', 'lower', 'm', 'main', 'matched', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'ok', 'p', 'parent', 'parse', 'parse_args', 'parser', 'patterns', 'plugin', 'print', 'proc', 'r', 'read_text', 'readme', 'rel', 'render_text', 'required', 'resolve', 'results', 'returncode', 's', 'setdefault', 'shutil', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 't', 'tail', 'timeout', 'tool', 'tree', 'util', 'validate_world', 'validator', 'visuals', 'w', 'which', 'wrong'], 118, (118, 38, 5, 12), 0.194303157836, 0.68806029462, 0.28323699422, 0.607242339833), 4.150289017341, 2.0, 5.341565922655, (40, 0, 133), (['Check', 'FAIL', 'PASS', 'Path', 'WARN', 'add_argument', 'append', 'args', 'b', 'c', 'check', 'checks', 'colour', 'counts', 'detail', 'expected', 'failed', 'g', 'group', 'help', 'hint', 'is_file', 'lines', 'link', 'list', 'matched', 'name', 'ok', 'parser', 'path', 'proc', 'r', 'rel', 'rgb', 'root', 's', 'status', 'str', 'text', 'world'], [], ['ArgumentParser', 'COLOUR_GROUPS', 'COLOUR_MIN_COUNT', 'ET', 'EXPECTED_COLOUR', 'ImportError', 'Iterable', 'ModuleNotFoundError', 'OSError', 'Optional', 'ParseError', 'REQUIRED_FILES', 'REQUIRED_MODULES', 'Sequence', 'SystemExit', 'TOOLS', 'TimeoutExpired', 'ValueError', 'X_OK', '__class__', '__file__', '__name__', 'access', 'action', 'allow_unbuilt', 'allow_unbuilt_plugin', 'any', 'arg', 'argparse', 'argv', 'asdict', 'attrib', 'base', 'bool', 'build_parser', 'cand', 'candidates', 'capture_output', 'check_colours', 'check_files', 'check_modules', 'check_tools', 'check_world_validation', 'classify_colour', 'cwd', 'dataclass', 'description', 'dict', 'diffuse', 'dumps', 'endswith', 'entries', 'environ', 'errors', 'exc', 'executable', 'expanduser', 'file', 'find', 'find_root', 'find_spec', 'findall', 'float', 'found', 'get', 'getroot', 'here', 'importlib', 'indent', 'int', 'is_dir', 'items', 'iter', 'join', 'json', 'len', 'line', 'lower', 'm', 'main', 'max', 'metavar', 'min', 'minimum', 'missing', 'model', 'no_validate_world', 'os', 'p', 'parent', 'parse', 'parse_args', 'patterns', 'plugin', 'print', 'read_text', 'readme', 'render_text', 'required', 'resolve', 'results', 'returncode', 'robot_visual_colours', 'run', 'setdefault', 'shutil', 'spec', 'split', 'splitlines', 'st_size', 'startswith', 'stat', 'stderr', 'stdout', 'strict', 'strip', 'subprocess', 'sum', 'sys', 't', 'tail', 'timeout', 'tool', 'tree', 'tuple', 'util', 'validate_world', 'validator', 'visual', 'visuals', 'w', 'which', 'wrong']), (0.059888579387, 0.197771587744, 0.296657381616), [('checks', 43), ('Check', 33), ('root', 23), ('append', 22), ('str', 21), ('FAIL', 19), ('WARN', 14), ('PASS', 13), ('group', 13), ('Path', 12)], [('ImportError', 1), ('Iterable', 1), ('ModuleNotFoundError', 1), ('ParseError', 1), ('SystemExit', 1), ('X_OK', 1), ('__class__', 1), ('__file__', 1), ('access', 1), ('allow_unbuilt_plugin', 1)], [(1, 41), (2, 49), (3, 25), (4, 18), (5, 8), (6, 5), (7, 6), (8, 3), (9, 1), (10, 5), (12, 3), (13, 2), (14, 1), (19, 1), (21, 1), (22, 1), (23, 1), (33, 1), (43, 1)]): p.append("identifier-turnover inventory")
 if any("identifier-turnover" in t for t in md_texts): p.append("md identifier-turnover anchor divergence")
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
  self.assertTrue(problems(src,["identifier-turnover"]))
if __name__=="__main__": unittest.main()
