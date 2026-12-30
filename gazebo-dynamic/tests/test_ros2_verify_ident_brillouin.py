import ast,collections,math,os,unittest
# Distinct case-sensitively; Brillouin diversity.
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
 freq=collections.Counter(x); V=len(freq); N=len(x); xs=sorted(freq.values()); r12=lambda v: round(v,12)
 mu=N/V if V else 0.0; med=med7(xs) if V else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/V) if V else 0.0
 Vk=collections.Counter(freq.values()); V1=Vk.get(1,0); V2=Vk.get(2,0)
 lgN=math.lgamma(N+1) if N else 0.0
 sumlg=sum(math.lgamma(f+1) for f in freq.values())
 HB=(lgN-sumlg)/N if N else 0.0
 HBb=HB/math.log(2); HBl=HB/math.log(10)
 HBu=(lgN-V*math.lgamma(mu+1))/N if N else 0.0
 EB=HB/HBu if HBu else 0.0
 H=-sum((f/N)*math.log(f/N) for f in freq.values()) if N else 0.0
 mm=(V-1)/(2*N) if N else 0.0; HMM=H+mm
 eff=[math.exp(HB),math.exp(H),2**HBb]
 effpairs=[r12(eff[i]/eff[j]) if eff[j] else 0.0 for i in range(3) for j in range(i+1,3)]
 brill=tuple(r12(v) for v in (HB,HBb,HBl,HBu,EB,H,H/math.log(2),
  H-HB,H/HB if HB else 0.0,HBu-HB,mm,HMM,HMM-HB,HMM/HB if HB else 0.0,
  eff[0],eff[1],eff[2]))+tuple(effpairs)+tuple(r12(v) for v in (
  V1/V if V else 0.0,V2/V if V else 0.0,(V-V1)/V if V else 0.0,
  V1/N if N else 0.0,2*V2/N if N else 0.0))
 spectrum=[]; ct=0; ck=0
 for k in range(1,11):
  obs=Vk.get(k,0); ct+=obs; ck+=k*obs
  spectrum.append((k,obs,r12(obs/V) if V else 0.0,r12(k*obs/N) if N else 0.0,
   r12(ct/V) if V else 0.0,r12(ck/N) if N else 0.0))
 gt=sum(c for k,c in Vk.items() if k>10); gttok=sum(k*c for k,c in Vk.items() if k>10)
 spectrum.append((">10",gt,r12(gt/V) if V else 0.0,r12(gttok/N) if N else 0.0,
  r12((ct+gt)/V) if V else 0.0,r12((ck+gttok)/N) if N else 0.0))
 elig=sorted(v for v,f in freq.items() if f>=3)
 detail=[]; E=[]
 for v in elig:
  f=freq[v]
  Hocc=(math.lgamma(N)-(sumlg-math.lgamma(f+1)+math.lgamma(f)))/(N-1) if N>1 else 0.0
  Htype=(math.lgamma(N-f+1)-(sumlg-math.lgamma(f+1)))/(N-f) if N-f>0 else 0.0
  delta=Htype-HB; ratio=Htype/HB if HB else 0.0
  detail.append((v,f,r12(f/N) if N else 0.0,r12(Hocc),r12(Hocc-HB),
   r12(Hocc/HB) if HB else 0.0,r12(Htype),r12(delta),r12(ratio)))
  E.append((v,delta,ratio))
 agg=(len(E),summ([d for _,d,_ in E]),summ([r for _,_,r in E]))
 db=[sorted(v for v,d,_ in E if d<-0.01),sorted(v for v,d,_ in E if -0.01<=d<-0.001),
  sorted(v for v,d,_ in E if -0.001<=d<0),sorted(v for v,d,_ in E if d>=0)]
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
  brill,spectrum,detail,agg,agg2,r12(V/N) if N else 0.0,
  r12(mu),r12(med),r12(s),tuple(len(v) for v in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(Vk.items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], (3.817733827313, 5.507825660099, 1.658020734578, 4.172979058946, 0.914870113985, 4.203165325908, 6.063885771723, 0.385431498594, 1.100958190389, 0.355245231633, 0.13904494382, 4.342210269728, 0.524476442414, 1.137378996582, 45.50097832224, 66.897749439794, 45.50097832224, 0.680157086049, 1.0, 1.470248594789, 0.32, 0.23, 0.68, 0.089887640449, 0.129213483146), [(1, 32, 0.32, 0.089887640449, 0.32, 0.089887640449), (2, 23, 0.23, 0.129213483146, 0.55, 0.219101123596), (3, 14, 0.14, 0.11797752809, 0.69, 0.337078651685), (4, 10, 0.1, 0.112359550562, 0.79, 0.449438202247), (5, 7, 0.07, 0.098314606742, 0.86, 0.547752808989), (6, 1, 0.01, 0.016853932584, 0.87, 0.564606741573), (7, 2, 0.02, 0.039325842697, 0.89, 0.60393258427), (8, 2, 0.02, 0.044943820225, 0.91, 0.648876404494), (9, 2, 0.02, 0.050561797753, 0.93, 0.699438202247), (10, 0, 0.0, 0.0, 0.93, 0.699438202247), ('>10', 7, 0.07, 0.300561797753, 1.0, 1.0)], [('EXPECTED_PUBLISH', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('EXPECTED_SUBSCRIBE', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('Path', 8, 0.022471910112, 3.817796488266, 6.2660953e-05, 1.000016413128, 3.80114255592, -0.016591271393, 0.995654157114), ('REQUIRED', 11, 0.030898876404, 3.81869354103, 0.000959713716, 1.000251383087, 3.803325647445, -0.014408179868, 0.996225986273), ('_', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('append', 16, 0.044943820225, 3.819749015535, 0.002015188222, 1.000527849324, 3.812142032038, -0.005591795276, 0.998535310336), ('args', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('artifacts', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('base', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('bool', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('check', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('documented', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('dst', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('errors', 23, 0.064606741573, 3.820771284531, 0.003037457218, 1.00079561786, 3.832800748105, 0.015066920791, 1.003946561356), ('failures', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('findall', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('list', 7, 0.019662921348, 3.817420343498, -0.000313483815, 0.999917887462, 3.801069455131, -0.016664372182, 0.995635009423), ('main', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('missing', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('name', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('needle', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('ok', 9, 0.025280898876, 3.818128271465, 0.000394444152, 1.000103318924, 3.801563779705, -0.016170047608, 0.995764490575), ('parser', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('path', 8, 0.022471910112, 3.817796488266, 6.2660953e-05, 1.000016413128, 3.80114255592, -0.016591271393, 0.995654157114), ('print', 7, 0.019662921348, 3.817420343498, -0.000313483815, 0.999917887462, 3.801069455131, -0.016664372182, 0.995635009423), ('published', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('rcl_hits', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('re', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('read', 6, 0.016853932584, 3.816986116231, -0.000747711083, 0.999804147927, 3.801386465275, -0.016347362039, 0.995718045632), ('read_text', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('rel', 16, 0.044943820225, 3.819749015535, 0.002015188222, 1.000527849324, 3.812142032038, -0.005591795276, 0.998535310336), ('replace', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('root', 15, 0.042134831461, 3.819567216884, 0.001833389571, 1.000480229805, 3.80993426583, -0.007799561484, 0.997957018002), ('s', 5, 0.01404494382, 3.816472534381, -0.001261292933, 0.999669622611, 3.80214897322, -0.015584854093, 0.995917773528), ('sdf', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('self_test', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('set', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('shutil', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('sorted', 9, 0.025280898876, 3.818128271465, 0.000394444152, 1.000103318924, 3.801563779705, -0.016170047608, 0.995764490575), ('str', 13, 0.036516853933, 3.819164115916, 0.001430288603, 1.000374643353, 3.806160403211, -0.011573424102, 0.996968509428), ('subscribed', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('target', 3, 0.008426966292, 3.815033588962, -0.002700238352, 0.999292711731, 3.805350301868, -0.012383525446, 0.996756315132), ('tmp', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474), ('warnings', 13, 0.036516853933, 3.819164115916, 0.001430288603, 1.000374643353, 3.806160403211, -0.011573424102, 0.996968509428), ('work', 4, 0.011235955056, 3.815843960997, -0.001889866317, 0.999504976931, 3.803433189953, -0.01430063736, 0.996254155474)], (45, (-0.012936438049, -0.01430063736, -0.016664372182, 0.015066920791), (0.996611487695, 0.996254155474, 0.995635009423, 1.003946561356)), ((41, 3, 0, 1), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'replace', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], ['append', 'rel', 'root'], [], ['errors']), [('errors', 23, 0.015066920791, 1.003946561356), ('append', 16, -0.005591795276, 0.998535310336), ('rel', 16, -0.005591795276, 0.998535310336), ('root', 15, -0.007799561484, 0.997957018002), ('str', 13, -0.011573424102, 0.996968509428), ('warnings', 13, -0.011573424102, 0.996968509428), ('_', 3, -0.012383525446, 0.996756315132), ('bool', 3, -0.012383525446, 0.996756315132), ('documented', 3, -0.012383525446, 0.996756315132), ('dst', 3, -0.012383525446, 0.996756315132)], [('list', 7, -0.016664372182, 0.995635009423), ('print', 7, -0.016664372182, 0.995635009423), ('Path', 8, -0.016591271393, 0.995654157114), ('path', 8, -0.016591271393, 0.995654157114), ('read', 6, -0.016347362039, 0.995718045632), ('ok', 9, -0.016170047608, 0.995764490575), ('sorted', 9, -0.016170047608, 0.995764490575), ('EXPECTED_PUBLISH', 5, -0.015584854093, 0.995917773528), ('base', 5, -0.015584854093, 0.995917773528), ('check', 5, -0.015584854093, 0.995917773528)]), 0.280898876404, 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-brillouin inventory")
 if any("identifier-brillouin" in t for t in md_texts): p.append("md identifier-brillouin anchor divergence")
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
  self.assertTrue(problems(src,["identifier-brillouin"]))
if __name__=="__main__": unittest.main()
