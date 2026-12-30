import ast,collections,math,os,unittest
# Distinct case-sensitively; Margalef richness.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def summ(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0.0,0.0,0.0,0.0)
 return (r12(sum(xs)/len(xs)),r12(med7(sorted(xs))),r12(min(xs)),r12(max(xs)))
def marg(N,V):
 return (V-1)/math.log(N) if N>1 else 0.0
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
 lnN=math.log(N) if N>0 else 0.0
 Dmg=marg(N,V); Dmn=V/math.sqrt(N) if N else 0.0
 gle=V/lnN if lnN else 0.0; ttr=V/N if N else 0.0
 rich=tuple(r12(v) for v in (Dmg,(V-1)/math.log10(N) if N>1 else 0.0,
  (V-1)/math.log2(N) if N>1 else 0.0,gle,Dmn,ttr,lnN,
  math.log10(N) if N>0 else 0.0,math.log2(N) if N>0 else 0.0,math.sqrt(N) if N else 0.0))
 vals=[Dmg,Dmn,gle,ttr]; pairs=[]
 for i in range(4):
  for j in range(i+1,4):
   pairs.append((r12(vals[i]-vals[j]),r12(vals[i]/vals[j]) if vals[j] else 0.0))
 shares5=tuple(r12(v) for v in (V1/V if V else 0.0,V2/V if V else 0.0,
  (V-V1)/V if V else 0.0,V1/N if N else 0.0,2*V2/N if N else 0.0))
 tok=marg(N+1,V)-Dmg; typ=marg(N,V+1)-Dmg
 sens=tuple(r12(v) for v in (1/lnN if lnN else 0.0,
  -(V-1)/(N*lnN**2) if N and lnN else 0.0,V/(V-1) if V>1 else 0.0,
  -1/lnN if lnN else 0.0,tok,typ,typ/tok if tok else 0.0,typ-tok))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0))
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0))
 Docc=marg(N-1,V)
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]; Dtype=(V-2)/math.log(N-f) if N-f>1 else 0.0
  delta=Dtype-Dmg; ratio=Dtype/Dmg if Dmg else 0.0
  detail.append((v,f,r12(f/N) if N else 0.0,r12(Docc),r12(Docc-Dmg),
   r12(Docc/Dmg) if Dmg else 0.0,r12(Dtype),r12(delta),r12(ratio)))
  E.append((v,delta,ratio))
 agg=(len(E),summ([d for _,d,_ in E]),summ([r for _,_,r in E]))
 db=[sorted(v for v,d,_ in E if d<-0.1),sorted(v for v,d,_ in E if -0.1<=d<-0.01),
  sorted(v for v,d,_ in E if -0.01<=d<0),sorted(v for v,d,_ in E if d>=0)]
 agg2=(tuple(len(v) for v in db),tuple(db),
  [(v,freq[v],r12(d),r12(r)) for v,d,r in sorted(E,key=lambda e:(-e[1],e[0]))[:10]],
  [(v,freq[v],r12(d),r12(r)) for v,d,r in sorted(E,key=lambda e:(e[1],e[0]))[:10]])
 bands=[sorted(i for i,f in freq.items() if f>mu),
  sorted(i for i,f in freq.items() if f*V==N),
  sorted(i for i,f in freq.items() if f<mu)] if V else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(f for _,f in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,V,fmax,sorted(i for i,f in freq.items() if f==fmax),fmin,sorted(i for i,f in freq.items() if f==fmin),
  rich,pairs,shares5,sens,spectrum,detail,agg,agg2,r12(ttr),
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (16.851262514485, 38.801465863981, 11.68040510079, 17.021477287358, 5.299989400032, 0.280898876404, 5.874930730852, 2.551449997973, 8.475733430966, 18.867962264113), [(11.551273114453, 3.17948985226), (-0.170214772874, 0.99), (16.57036363808, 59.990494551565), (-11.721487887326, 0.311370705994), (5.019090523627, 18.867962264113), (16.740578410954, 60.596459142995)], (0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), (0.170214772874, -0.008057117476, 1.010101010101, -0.170214772874, -0.008041982713, 0.170214772874, -21.165772043022, 0.178256755586), [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('Path', 8, 0.022471910112, 16.859334834434, 0.008072319949, 1.000479033541, 16.74583207582, -0.105430438665, 0.993743469454), ('REQUIRED', 11, 0.030898876404, 16.859334834434, 0.008072319949, 1.000479033541, 16.770643466724, -0.08061904776, 0.995215845241), ('_', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('append', 16, 0.044943820225, 16.859334834434, 0.008072319949, 1.000479033541, 16.812646133449, -0.038616381035, 0.997708398347), ('args', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('artifacts', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('base', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('bool', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('check', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('documented', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('dst', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('errors', 23, 0.064606741573, 16.859334834434, 0.008072319949, 1.000479033541, 16.872864288205, 0.021601773721, 1.001281908326), ('failures', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('findall', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('list', 7, 0.019662921348, 16.859334834434, 0.008072319949, 1.000479033541, 16.737625310525, -0.113637203959, 0.993256457558), ('main', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('missing', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('name', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('needle', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('ok', 9, 0.025280898876, 16.859334834434, 0.008072319949, 1.000479033541, 16.754070544342, -0.097191970142, 0.994232362705), ('parser', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('path', 8, 0.022471910112, 16.859334834434, 0.008072319949, 1.000479033541, 16.74583207582, -0.105430438665, 0.993743469454), ('print', 7, 0.019662921348, 16.859334834434, 0.008072319949, 1.000479033541, 16.737625310525, -0.113637203959, 0.993256457558), ('published', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('rcl_hits', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('re', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('read', 6, 0.016853932584, 16.859334834434, 0.008072319949, 1.000479033541, 16.729450032217, -0.121812482267, 0.992771314187), ('read_text', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('rel', 16, 0.044943820225, 16.859334834434, 0.008072319949, 1.000479033541, 16.812646133449, -0.038616381035, 0.997708398347), ('replace', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('root', 15, 0.042134831461, 16.859334834434, 0.008072319949, 1.000479033541, 16.804179504942, -0.047083009542, 0.997205965458), ('s', 5, 0.01404494382, 16.859334834434, 0.008072319949, 1.000479033541, 16.721306026761, -0.129956487723, 0.992288026632), ('sdf', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('self_test', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('set', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('shutil', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('sorted', 9, 0.025280898876, 16.859334834434, 0.008072319949, 1.000479033541, 16.754070544342, -0.097191970142, 0.994232362705), ('str', 13, 0.036516853933, 16.859334834434, 0.008072319949, 1.000479033541, 16.787345850745, -0.063916663739, 0.996207010384), ('subscribed', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('target', 3, 0.008426966292, 16.859334834434, 0.008072319949, 1.000479033541, 16.705110988234, -0.146151526251, 0.991326968758), ('tmp', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231), ('warnings', 13, 0.036516853933, 16.859334834434, 0.008072319949, 1.000479033541, 16.787345850745, -0.063916663739, 0.996207010384), ('work', 4, 0.011235955056, 16.859334834434, 0.008072319949, 1.000479033541, 16.713193082101, -0.138069432383, 0.99180658231)], (45, (-0.120044648585, -0.138069432383, -0.146151526251, 0.021601773721), (0.992876222272, 0.99180658231, 0.991326968758, 1.001281908326)), ((36, 8, 0, 1), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'subscribed', 'target', 'tmp', 'work'], ['REQUIRED', 'append', 'ok', 'rel', 'root', 'sorted', 'str', 'warnings'], [], ['errors']), [('errors', 23, 0.021601773721, 1.001281908326), ('append', 16, -0.038616381035, 0.997708398347), ('rel', 16, -0.038616381035, 0.997708398347), ('root', 15, -0.047083009542, 0.997205965458), ('str', 13, -0.063916663739, 0.996207010384), ('warnings', 13, -0.063916663739, 0.996207010384), ('REQUIRED', 11, -0.08061904776, 0.995215845241), ('ok', 9, -0.097191970142, 0.994232362705), ('sorted', 9, -0.097191970142, 0.994232362705), ('Path', 8, -0.105430438665, 0.993743469454)], [('_', 3, -0.146151526251, 0.991326968758), ('bool', 3, -0.146151526251, 0.991326968758), ('documented', 3, -0.146151526251, 0.991326968758), ('dst', 3, -0.146151526251, 0.991326968758), ('findall', 3, -0.146151526251, 0.991326968758), ('needle', 3, -0.146151526251, 0.991326968758), ('published', 3, -0.146151526251, 0.991326968758), ('read_text', 3, -0.146151526251, 0.991326968758), ('replace', 3, -0.146151526251, 0.991326968758), ('self_test', 3, -0.146151526251, 0.991326968758)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-margalef inventory")
 if any("identifier-margalef" in t for t in md_texts): p.append("md identifier-margalef anchor divergence")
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
  self.assertTrue(problems(src,["identifier-margalef"]))
if __name__=="__main__": unittest.main()
