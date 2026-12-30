import ast,collections,math,os,statistics,unittest
# Distinct case-sensitively; Lorenz shares from ascending frequencies.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 freq=collections.Counter(ids); n=len(freq); N=len(ids)
 xs=sorted(freq.values()); prefix=[0]
 for x in xs: prefix.append(prefix[-1]+x)
 if N==0 or n==0:
  deciles=tuple(0.0 for _ in range(9)); bottom_half=bottom_q=top_decile=top_q=0.0; points=[(0.0,0.0)]
 else:
  deciles=tuple(round(prefix[math.floor(d*n/10)]/N,12) for d in range(1,10))
  bottom_half=round(prefix[math.floor(n/2)]/N,12); bottom_q=round(prefix[math.floor(n/4)]/N,12)
  top_decile=round(1-prefix[math.floor(9*n/10)]/N,12); top_q=round(1-prefix[math.floor(3*n/4)]/N,12)
  points=[(round(k/n,12),round(prefix[k]/N,12)) for k in range(n+1)]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 shares=tuple(round(sum(c for _,c in ranked[:k])/N,12) for k in (1,5,10))
 mx=max(freq.values()); mn=min(freq.values())
 return (N,n,mx,sorted(i for i,c in freq.items() if c==mx),mn,sorted(i for i,c in freq.items() if c==mn),
  round(N/n,12),statistics.median(freq.values()),deciles,bottom_half,bottom_q,top_decile,top_q,points,
  shares,ranked[:10],sorted(collections.Counter(freq.values()).items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 3.56, 2.0, (0.02808988764, 0.056179775281, 0.084269662921, 0.134831460674, 0.191011235955, 0.261235955056, 0.348314606742, 0.463483146067, 0.626404494382), 0.191011235955, 0.070224719101, 0.373595505618, 0.595505617978, [(0.0, 0.0), (0.01, 0.002808988764), (0.02, 0.005617977528), (0.03, 0.008426966292), (0.04, 0.011235955056), (0.05, 0.01404494382), (0.06, 0.016853932584), (0.07, 0.019662921348), (0.08, 0.022471910112), (0.09, 0.025280898876), (0.1, 0.02808988764), (0.11, 0.030898876404), (0.12, 0.033707865169), (0.13, 0.036516853933), (0.14, 0.039325842697), (0.15, 0.042134831461), (0.16, 0.044943820225), (0.17, 0.047752808989), (0.18, 0.050561797753), (0.19, 0.053370786517), (0.2, 0.056179775281), (0.21, 0.058988764045), (0.22, 0.061797752809), (0.23, 0.064606741573), (0.24, 0.067415730337), (0.25, 0.070224719101), (0.26, 0.073033707865), (0.27, 0.075842696629), (0.28, 0.078651685393), (0.29, 0.081460674157), (0.3, 0.084269662921), (0.31, 0.087078651685), (0.32, 0.089887640449), (0.33, 0.095505617978), (0.34, 0.101123595506), (0.35, 0.106741573034), (0.36, 0.112359550562), (0.37, 0.11797752809), (0.38, 0.123595505618), (0.39, 0.129213483146), (0.4, 0.134831460674), (0.41, 0.140449438202), (0.42, 0.14606741573), (0.43, 0.151685393258), (0.44, 0.157303370787), (0.45, 0.162921348315), (0.46, 0.168539325843), (0.47, 0.174157303371), (0.48, 0.179775280899), (0.49, 0.185393258427), (0.5, 0.191011235955), (0.51, 0.196629213483), (0.52, 0.202247191011), (0.53, 0.207865168539), (0.54, 0.213483146067), (0.55, 0.219101123596), (0.56, 0.227528089888), (0.57, 0.23595505618), (0.58, 0.244382022472), (0.59, 0.252808988764), (0.6, 0.261235955056), (0.61, 0.269662921348), (0.62, 0.27808988764), (0.63, 0.286516853933), (0.64, 0.294943820225), (0.65, 0.303370786517), (0.66, 0.311797752809), (0.67, 0.320224719101), (0.68, 0.328651685393), (0.69, 0.337078651685), (0.7, 0.348314606742), (0.71, 0.359550561798), (0.72, 0.370786516854), (0.73, 0.38202247191), (0.74, 0.393258426966), (0.75, 0.404494382022), (0.76, 0.415730337079), (0.77, 0.426966292135), (0.78, 0.438202247191), (0.79, 0.449438202247), (0.8, 0.463483146067), (0.81, 0.477528089888), (0.82, 0.491573033708), (0.83, 0.505617977528), (0.84, 0.519662921348), (0.85, 0.533707865169), (0.86, 0.547752808989), (0.87, 0.564606741573), (0.88, 0.584269662921), (0.89, 0.60393258427), (0.9, 0.626404494382), (0.91, 0.648876404494), (0.92, 0.674157303371), (0.93, 0.699438202247), (0.94, 0.730337078652), (0.95, 0.766853932584), (0.96, 0.803370786517), (0.97, 0.845505617978), (0.98, 0.890449438202), (0.99, 0.935393258427), (1.0, 1.0)], (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-lorenz inventory")
 if any("identifier-lorenz" in t for t in md_texts): p.append("md identifier-lorenz anchor divergence")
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
  self.assertTrue(problems(src,["identifier-lorenz"]))
if __name__=="__main__": unittest.main()
