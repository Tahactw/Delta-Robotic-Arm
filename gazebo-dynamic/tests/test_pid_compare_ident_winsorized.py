import ast,collections,math,os,unittest
# Distinct case-sensitively; winsorized/trimmed by alpha.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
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
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 2.0, 3.221819267851, ((0.05, 7, 1, 9, 2.959183673469, 5.522143551298, 2.349924158627, 2.744360902256, 0.923566878981, 0.856520281596, (0, 52, 5, 4), [], ['_', 'p', 'r', 'rows', 'x']), (0.1, 14, 1, 7, 2.809523809524, 4.018140589569, 2.004530017128, 2.529411764706, 0.876857749469, 0.789434245036, (0, 52, 13, 3), [], ['_', 'axes', 'col', 'ki', 'len', 'max', 'p', 'path', 'r', 'rows', 't', 'tau', 'x']), (0.25, 36, 1, 4, 2.34693877551, 1.47827294183, 1.215842482326, 2.2, 0.732484076433, 0.686624203822, (0, 52, 28, 12), [], ['DT', 'Q_STEP', '_', 'args', 'axes', 'col', 'ctl', 'e', 'f', 'float', 'ki', 'len', 'math', 'max', 'name', 'os', 'p', 'path', 'payload', 'payload_kg', 'q', 'qd', 'r', 'rows', 'sum', 't', 'tau', 'x'])), (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('ArgumentParser', 1), ('DictReader', 1), ('FeedforwardParams', 1), ('TorqueController', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('alpha', 1), ('append', 1), ('argparse', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-winsorized inventory")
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
