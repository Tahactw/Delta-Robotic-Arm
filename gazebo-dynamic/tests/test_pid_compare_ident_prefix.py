import ast,collections,os,unittest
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
 pref=[i.split("_")[0] for i in ids]; c=collections.Counter(pref)
 return (len(ids),len(set(ids)),len(c),max(c.values()),sum(1 for i in ids if "_" not in i),sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 135, 18, 393, [('', 17), ('ArgumentParser', 1), ('DAMPING', 2), ('DT', 6), ('DictReader', 1), ('FRICTION', 2), ('FeedforwardParams', 1), ('INTEGRAL', 3), ('KD', 3), ('KI', 3), ('KP', 3), ('Q', 9), ('T', 3), ('TORQUE', 2), ('TorqueController', 1), ('abs', 3), ('action', 1), ('add', 2), ('alpha', 1), ('ap', 4), ('append', 1), ('argparse', 1), ('args', 6), ('ax', 3), ('axes', 9), ('axhline', 1), ('band', 2), ('bench', 4), ('c', 3), ('cap', 1), ('col', 9), ('cos', 2), ('csv', 2), ('ctl', 5), ('default', 3), ('dirname', 1), ('dpi', 1), ('dump', 1), ('dumps', 1), ('e', 7), ('effector', 1), ('enumerate', 1), ('err', 3), ('exist', 1), ('f', 6), ('ff', 2), ('fig', 4), ('figsize', 1), ('float', 7), ('gazebo', 3), ('grav', 6), ('gravity', 1), ('grid', 1), ('help', 1), ('i', 2), ('indent', 2), ('inertia', 4), ('insert', 1), ('int', 2), ('integral', 2), ('item', 2), ('items', 1), ('join', 3), ('json', 2), ('k', 4), ('key', 3), ('ki', 8), ('l', 2), ('label', 4), ('legend', 1), ('len', 8), ('list', 1), ('log', 1), ('ls', 1), ('lw', 1), ('m', 2), ('main', 2), ('makedirs', 1), ('math', 6), ('matplotlib', 1), ('max', 8), ('min', 1), ('name', 6), ('newline', 1), ('open', 3), ('os', 5), ('out', 7), ('p', 12), ('parse', 3), ('path', 9), ('payload', 13), ('plant', 3), ('plot', 2), ('plt', 1), ('print', 1), ('q', 6), ('qd', 6), ('qdd', 2), ('qdes', 3), ('qq', 4), ('r', 18), ('range', 2), ('rod', 1), ('rows', 18), ('run', 3), ('saturation', 1), ('savefig', 1), ('sel', 2), ('series', 3), ('set', 3), ('settling', 2), ('sharex', 1), ('split', 1), ('sqrt', 3), ('ss', 3), ('stats', 4), ('step', 1), ('subplots', 1), ('sum', 7), ('suptitle', 1), ('sweep', 2), ('sys', 1), ('t', 9), ('tanh', 1), ('tau', 8), ('taus', 4), ('tight', 1), ('tip', 3), ('track', 4), ('upper', 5), ('use', 1), ('w', 3), ('writer', 1), ('writerow', 2), ('x', 18)]): p.append("identifier-prefix inventory")
 if any("identifier-prefix" in t for t in md_texts): p.append("md identifier-prefix anchor divergence")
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
  self.assertTrue(problems(src+"\nzz_top=1\n",[]))
  self.assertTrue(problems(src,["identifier-prefix"]))
if __name__=="__main__": unittest.main()
