import ast,collections,math,os,unittest
# Distinct case-sensitively; Heaps vocabulary growth.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [(1, 1, 1.0, 0.01), (2, 2, 1.0, 0.02), (3, 2, 0.666666666667, 0.02), (5, 4, 0.8, 0.04), (10, 9, 0.9, 0.09), (25, 16, 0.64, 0.16), (45, 20, 0.444444444444, 0.2), (50, 24, 0.48, 0.24), (89, 33, 0.370786516854, 0.33), (100, 34, 0.34, 0.34), (134, 41, 0.305970149254, 0.41), (178, 50, 0.280898876404, 0.5), (223, 62, 0.27802690583, 0.62), (267, 76, 0.284644194757, 0.76), (312, 84, 0.269230769231, 0.84), (356, 100, 0.280898876404, 1.0)], [(1, 2, 1, 1.0), (2, 3, 0, 0.0), (3, 5, 2, 1.0), (5, 10, 5, 1.0), (10, 25, 7, 0.466666666667), (25, 45, 4, 0.2), (45, 50, 4, 0.8), (50, 89, 9, 0.230769230769), (89, 100, 1, 0.090909090909), (100, 134, 7, 0.205882352941), (134, 178, 9, 0.204545454545), (178, 223, 12, 0.266666666667), (223, 267, 14, 0.318181818182), (267, 312, 8, 0.177777777778), (312, 356, 16, 0.363636363636)], (0.658034207296, 0.589747717025, 1.803533357237, 0.985955010997, 86.112372769071, 1.161273308171), [('ArgumentParser', 306, 0.861971830986), ('EXPECTED_PUBLISH', 1, 0.002816901408), ('EXPECTED_SUBSCRIBE', 0, 0.0), ('JSONDecodeError', 338, 0.952112676056), ('OSError', 337, 0.949295774648), ('Path', 8, 0.022535211268), ('REQUIRED', 5, 0.014084507042), ('ROS2_ARTIFACT_NAMES', 3, 0.008450704225), ('ROS2_ARTIFACT_SUFFIXES', 4, 0.011267605634), ('TemporaryDirectory', 209, 0.588732394366), ('_', 231, 0.650704225352), ('__doc__', 309, 0.870422535211), ('__file__', 318, 0.895774647887), ('__name__', 352, 0.991549295775), ('action', 322, 0.907042253521), ('add_argument', 310, 0.87323943662), ('any', 151, 0.425352112676), ('append', 36, 0.101408450704), ('argparse', 307, 0.864788732394), ('args', 324, 0.912676056338), ('artifacts', 128, 0.360563380282), ('base', 212, 0.597183098592), ('bool', 205, 0.577464788732), ('cases', 199, 0.560563380282), ('check', 17, 0.047887323944), ('contract', 79, 0.222535211268), ('copyfile', 225, 0.633802816901), ('copytree', 252, 0.70985915493), ('default', 314, 0.884507042254), ('description', 308, 0.867605633803), ('documented', 85, 0.239436619718), ('dst', 217, 0.611267605634), ('encoding', 15, 0.042253521127), ('endswith', 152, 0.428169014085), ('error', 347, 0.977464788732), ('errors', 16, 0.045070422535), ('exc', 341, 0.960563380282), ('exist_ok', 224, 0.630985915493), ('exit', 353, 0.994366197183), ('expect_error', 245, 0.69014084507), ('failures', 208, 0.585915492958), ('findall', 48, 0.135211267606), ('get', 88, 0.247887323944), ('help', 319, 0.898591549296), ('int', 198, 0.557746478873), ('is_file', 33, 0.092957746479), ('json', 81, 0.228169014085), ('list', 21, 0.059154929577), ('loads', 80, 0.225352112676), ('lower', 113, 0.318309859155), ('main', 59, 0.166197183099), ('missing', 281, 0.791549295775), ('mkdir', 220, 0.619718309859), ('name', 148, 0.416901408451), ('needle', 244, 0.687323943662), ('ok', 234, 0.659154929577), ('parent', 221, 0.622535211268), ('parents', 223, 0.628169014085), ('parse_args', 325, 0.915492957746), ('parser', 305, 0.859154929577), ('parts', 139, 0.391549295775), ('path', 134, 0.377464788732), ('plugin', 42, 0.118309859155), ('print', 236, 0.664788732394), ('published', 63, 0.177464788732), ('rcl_hits', 131, 0.369014084507), ('re', 49, 0.138028169014), ('read', 6, 0.016901408451), ('read_text', 12, 0.033802816901), ('rel', 9, 0.025352112676), ('relative_to', 145, 0.408450704225), ('replace', 250, 0.704225352113), ('resolve', 316, 0.89014084507), ('rglob', 135, 0.380281690141), ('root', 7, 0.019718309859), ('run_sh', 119, 0.335211267606), ('s', 86, 0.242253521127), ('sdf', 100, 0.281690140845), ('search', 123, 0.346478873239), ('self_test', 195, 0.549295774648), ('set', 47, 0.132394366197), ('shutil', 226, 0.63661971831), ('sorted', 55, 0.154929577465), ('startswith', 90, 0.253521126761), ('str', 10, 0.028169014085), ('subscribed', 46, 0.129577464789), ('suffix', 160, 0.450704225352), ('sys', 354, 0.997183098592), ('systems', 104, 0.292957746479), ('target', 256, 0.721126760563), ('tempfile', 210, 0.591549295775), ('text', 162, 0.456338028169), ('tmp', 211, 0.594366197183), ('tuple', 20, 0.056338028169), ('type', 312, 0.878873239437), ('unlink', 288, 0.811267605634), ('warning', 342, 0.96338028169), ('warnings', 28, 0.078873239437), ('work', 247, 0.695774647887), ('write_text', 259, 0.729577464789)], (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 32, ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], 23, ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], 45), (99, 3.575757575758, 2.0, 1, 33), (178, 50, 12, 15, 50, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'argparse', 'args', 'base', 'bool', 'cases', 'copyfile', 'copytree', 'default', 'description', 'dst', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'failures', 'help', 'int', 'missing', 'mkdir', 'needle', 'ok', 'parent', 'parents', 'parse_args', 'parser', 'print', 'replace', 'resolve', 'self_test', 'shutil', 'sys', 'target', 'tempfile', 'tmp', 'type', 'unlink', 'warning', 'work', 'write_text']), (45, (0.34034428795, 0.242253521127, 0.0, 0.912676056338)), ((23, 5, 14, 3), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'check', 'documented', 'errors', 'findall', 'list', 'main', 'published', 're', 'read', 'read_text', 'rel', 'root', 's', 'set', 'sorted', 'str', 'subscribed', 'warnings'], ['artifacts', 'name', 'path', 'rcl_hits', 'sdf'], ['_', 'base', 'bool', 'dst', 'failures', 'needle', 'ok', 'print', 'replace', 'self_test', 'shutil', 'target', 'tmp', 'work'], ['args', 'missing', 'parser']), [('args', 4, 0.912676056338), ('parser', 4, 0.859154929577), ('missing', 4, 0.791549295775), ('target', 3, 0.721126760563), ('replace', 3, 0.704225352113), ('work', 4, 0.695774647887), ('needle', 3, 0.687323943662), ('print', 7, 0.664788732394), ('ok', 9, 0.659154929577), ('_', 3, 0.650704225352)], [('EXPECTED_SUBSCRIBE', 4, 0.0), ('EXPECTED_PUBLISH', 5, 0.002816901408), ('REQUIRED', 11, 0.014084507042), ('read', 6, 0.016901408451), ('root', 15, 0.019718309859), ('Path', 8, 0.022535211268), ('rel', 16, 0.025352112676), ('str', 13, 0.028169014085), ('read_text', 3, 0.033802816901), ('errors', 23, 0.045070422535)]), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-heaps inventory")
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
