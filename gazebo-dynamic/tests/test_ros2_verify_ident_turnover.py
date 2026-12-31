import ast,collections,math,os,unittest
# Distinct case-sensitively; quartile turnover.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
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
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], ((89, 33, 0.370786516854, ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'append', 'check', 'contract', 'documented', 'encoding', 'errors', 'findall', 'get', 'is_file', 'json', 'list', 'loads', 'main', 'plugin', 'published', 're', 'read', 'read_text', 'rel', 'root', 's', 'set', 'sorted', 'str', 'subscribed', 'tuple', 'warnings'], [('errors', 8), ('root', 7), ('str', 6), ('REQUIRED', 5), ('rel', 5)]), (89, 39, 0.438202247191, ['EXPECTED_PUBLISH', 'REQUIRED', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'any', 'append', 'artifacts', 'contract', 'documented', 'encoding', 'endswith', 'errors', 'findall', 'is_file', 'list', 'lower', 'name', 'parts', 'path', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'relative_to', 'rglob', 'root', 'run_sh', 's', 'sdf', 'search', 'set', 'sorted', 'startswith', 'str', 'suffix', 'systems', 'text', 'warnings'], [('path', 8), ('append', 7), ('rel', 6), ('root', 4), ('sdf', 4)]), (89, 42, 0.47191011236, ['Path', 'REQUIRED', 'TemporaryDirectory', '_', 'append', 'artifacts', 'base', 'bool', 'cases', 'check', 'copyfile', 'copytree', 'dst', 'errors', 'exist_ok', 'expect_error', 'failures', 'int', 'list', 'mkdir', 'name', 'needle', 'ok', 'parent', 'parents', 'print', 'rcl_hits', 'read_text', 'rel', 'replace', 'root', 'self_test', 'shutil', 'sorted', 'str', 'target', 'tempfile', 'tmp', 'tuple', 'warnings', 'work', 'write_text'], [('warnings', 6), ('append', 5), ('rel', 5), ('base', 4), ('errors', 4)]), (89, 47, 0.52808988764, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'Path', 'REQUIRED', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'argparse', 'args', 'base', 'bool', 'check', 'copytree', 'default', 'description', 'error', 'errors', 'exc', 'exit', 'expect_error', 'failures', 'help', 'int', 'json', 'main', 'missing', 'name', 'ok', 'parents', 'parse_args', 'parser', 'print', 'resolve', 'root', 'self_test', 'shutil', 'sys', 'tmp', 'type', 'unlink', 'warning', 'warnings', 'work'], [('errors', 8), ('ok', 6), ('print', 6), ('args', 4), ('missing', 4)])), ((22, 50, 0.44, 0.611111111111, 0.666666666667, 0.494382022472, 0.610271903323, 0.611882461596), (13, 62, 0.209677419355, 0.346666666667, 0.393939393939, 0.640449438202, 0.527508090615, 0.533452252937), (8, 72, 0.111111111111, 0.2, 0.242424242424, 0.786516853933, 0.324921135647, 0.327281115353), (13, 68, 0.191176470588, 0.320987654321, 0.333333333333, 0.651685393258, 0.487719298246, 0.489178924944), (5, 81, 0.061728395062, 0.116279069767, 0.128205128205, 0.898876404494, 0.139931740614, 0.140091752225), (21, 68, 0.308823529412, 0.47191011236, 0.5, 0.651685393258, 0.431734317343, 0.43192255735)), (['REQUIRED', 'errors', 'root', 'warnings'], 4, ['ArgumentParser', 'EXPECTED_SUBSCRIBE', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'args', 'cases', 'copyfile', 'default', 'description', 'dst', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'get', 'help', 'loads', 'lower', 'missing', 'mkdir', 'needle', 'parent', 'parse_args', 'parser', 'parts', 'path', 'plugin', 'published', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'sdf', 'search', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'type', 'unlink', 'warning', 'write_text'], 56, (56, 31, 9, 4), 0.220419487588, 0.687265917603, 0.18, 0.702247191011), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-turnover inventory")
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
