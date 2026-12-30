import ast,collections,math,os,unittest
# Distinct case-sensitively; type-7 quantiles, Tukey/extreme fences.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/pid_compare.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids); xs=sorted(freq.values())
 def Q(q):
  h=(n-1)*q; lo=math.floor(h); hi=math.ceil(h)
  return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
 if n==0:
  mu=q1=med=q3=iqr=mid=tri=coef=tf_lo=tf_hi=ef_lo=ef_hi=0.0
  counts=(0,0,0,0); out_lo=[]; out_hi=[]
 else:
  mu=N/n; q1=Q(0.25); med=Q(0.5); q3=Q(0.75); iqr=q3-q1; mid=(q1+q3)/2; tri=(q1+2*med+q3)/4
  coef=(q3-q1)/(q3+q1) if q3+q1 else 0.0
  tf_lo=q1-1.5*iqr; tf_hi=q3+1.5*iqr; ef_lo=q1-3*iqr; ef_hi=q3+3*iqr
  out_lo=sorted(i for i,c in freq.items() if c<tf_lo); out_hi=sorted(i for i,c in freq.items() if c>tf_hi)
  counts=(len(out_lo),len(out_hi),sum(1 for c in freq.values() if c<ef_lo),sum(1 for c in freq.values() if c>ef_hi))
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 r12=lambda x: round(x,12)
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  r12(mu),r12(q1),r12(med),r12(q3),r12(iqr),r12(mid),r12(tri),r12(coef),r12(tf_lo),r12(tf_hi),r12(ef_lo),r12(ef_hi),counts,out_lo,out_hi,
  shares,ranked[:10],sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], 3.204081632653, 1.0, 2.0, 4.0, 3.0, 2.5, 2.25, 0.6, -3.5, 8.5, -8.0, 13.0, (0, 9, 0, 4), [], ['_', 'axes', 'col', 'p', 'path', 'r', 'rows', 't', 'x'], (0.03821656051, 0.171974522293, 0.265392781316), [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-interquartile inventory")
 if any("identifier-interquartile" in t for t in md_texts): p.append("md identifier-interquartile anchor divergence")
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
  self.assertTrue(problems(src,["identifier-interquartile"]))
if __name__=="__main__": unittest.main()
