import ast,collections,math,os,unittest
# Distinct case-sensitively; Zipf log-log OLS over rank-frequency.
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
 freq=collections.Counter(ids); n=len(freq); N=len(ids)
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 xs=[math.log(r) for r in range(1,n+1)]; ys=[math.log(c) for _,c in ranked]
 mx=sum(xs)/n; my=sum(ys)/n
 sxx=sum((x-mx)**2 for x in xs); syy=sum((y-my)**2 for y in ys); sxy=sum((x-mx)*(y-my) for x,y in zip(xs,ys))
 if n<=1 or sxx==0: b=0.0; a=math.log(max(freq.values())) if N>0 else 0.0
 else: b=sxy/sxx; a=my-b*mx
 rxy=sxy/math.sqrt(sxx*syy) if sxx and syy else 0.0
 ss_res=sum((y-(a+b*x))**2 for x,y in zip(xs,ys)); ss_tot=syy
 r2=1-ss_res/ss_tot if ss_tot else (1.0 if ss_res==0 else 0.0)
 mxf=max(freq.values()); mnf=min(freq.values())
 return (N,n,mxf,sorted(i for i,c in freq.items() if c==mxf),mnf,sorted(i for i,c in freq.items() if c==mnf),
  round(b,12),round(a,12),round(-b,12),round(rxy,12),round(r2,12),ranked[:10],ranked[-10:],
  sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 18, ['r', 'rows', 'x'], 1, ['ArgumentParser', 'DictReader', 'FeedforwardParams', 'TorqueController', '__file__', '__name__', 'action', 'alpha', 'append', 'argparse', 'axhline', 'cap', 'dirname', 'dpi', 'dump', 'dumps', 'effector_mass', 'enumerate', 'exist_ok', 'figsize', 'gravity', 'grid', 'help', 'insert', 'items', 'legend', 'list', 'log', 'ls', 'lw', 'makedirs', 'matplotlib', 'min', 'newline', 'parse_args', 'plt', 'print', 'rod_mass', 'saturation_fraction', 'savefig', 'set_xlabel', 'sharex', 'split', 'step', 'subplots', 'suptitle', 'sys', 'tanh', 'tight_layout', 'upper_arm_inertia', 'use', 'writer'], -0.784262681939, 3.975415784481, 0.784262681939, -0.95320731446, 0.90860418434, [('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('ki', 8)], [('split', 1), ('step', 1), ('subplots', 1), ('suptitle', 1), ('sys', 1), ('tanh', 1), ('tight_layout', 1), ('upper_arm_inertia', 1), ('use', 1), ('writer', 1)], [(1, 52), (2, 32), (3, 23), (4, 12), (5, 4), (6, 8), (7, 3), (8, 4), (9, 4), (12, 1), (15, 1), (18, 3)]): p.append("identifier-zipf inventory")
 if any("identifier-zipf" in t for t in md_texts): p.append("md identifier-zipf anchor divergence")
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
  self.assertTrue(problems(src,["identifier-zipf"]))
if __name__=="__main__": unittest.main()
