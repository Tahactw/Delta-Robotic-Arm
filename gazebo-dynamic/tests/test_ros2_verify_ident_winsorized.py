import ast,collections,math,os,unittest
# Distinct case-sensitively; winsorized/trimmed by alpha.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values())
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 var=sum((f-mu)**2 for f in freq.values())/n if n else 0.0; s=math.sqrt(var); r12=lambda x: round(x,12)
 profiles=[]
 for alpha in (0.05,0.10,0.25):
  k=math.floor(alpha*n)
  if n==0 or k==0:
   profiles.append((alpha,k,0.0,0.0,r12(mu),r12(var),r12(s),r12(mu),r12(mu/mu) if mu else 0.0,r12(mu/mu) if mu else 0.0,(0,0,0,0),[],[]))
  else:
   L=xs[k]; U=xs[n-k-1]; w=[min(max(f,L),U) for f in freq.values()]; wm=sum(w)/n
   wvar=sum((v-wm)**2 for v in w)/n; trimmed=sum(xs[k:n-k])/(n-2*k)
   profiles.append((alpha,k,L,U,r12(wm),r12(wvar),r12(math.sqrt(wvar)),r12(trimmed),
    r12(wm/mu) if mu else 0.0,r12(trimmed/mu) if mu else 0.0,
    (sum(1 for f in freq.values() if f<L),sum(1 for f in freq.values() if f==L),
     sum(1 for f in freq.values() if f>U),sum(1 for f in freq.values() if f==U)),
    sorted(i for i,c in freq.items() if c<L),sorted(i for i,c in freq.items() if c>U)))
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(med),r12(s),tuple(profiles),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, 3.829673615336, ((0.05, 5, 1, 13, 3.38, 10.0156, 3.164743275528, 2.977777777778, 0.949438202247, 0.83645443196, (0, 32, 4, 2), [], ['append', 'errors', 'rel', 'root']), (0.1, 10, 1, 8, 3.03, 5.0491, 2.24702024913, 2.6625, 0.851123595506, 0.747893258427, (0, 32, 9, 2), [], ['REQUIRED', 'append', 'errors', 'ok', 'rel', 'root', 'sorted', 'str', 'warnings']), (0.25, 25, 1, 4, 2.44, 1.5064, 1.227354879405, 2.38, 0.685393258427, 0.668539325843, (0, 32, 21, 10), [], ['EXPECTED_PUBLISH', 'Path', 'REQUIRED', 'append', 'base', 'check', 'errors', 'failures', 'list', 'main', 'ok', 'path', 'print', 're', 'read', 'rel', 'root', 's', 'sorted', 'str', 'warnings'])), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-winsorized inventory")
 if any("identifier-winsorized" in t for t in md_texts): p.append("md identifier-winsorized anchor divergence")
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
  self.assertTrue(problems(src,["identifier-winsorized"]))
if __name__=="__main__": unittest.main()
