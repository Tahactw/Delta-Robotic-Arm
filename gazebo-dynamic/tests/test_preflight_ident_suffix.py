import ast,collections,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/preflight.py")
def inventory(src_text):
 ids=[]
 for node in ast.walk(ast.parse(src_text)):
  if isinstance(node,ast.Name): ids.append(node.id)
  elif isinstance(node,ast.arg): ids.append(node.arg)
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): ids.append(node.name)
  elif isinstance(node,ast.Attribute): ids.append(node.attr)
  elif isinstance(node,ast.keyword) and node.arg: ids.append(node.arg)
 suf=[i.rsplit("_",1)[-1] for i in ids]; c=collections.Counter(suf)
 return (len(ids),len(set(ids)),len(c),max(c.values()),sum(1 for i in ids if "_" not in i),sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(718, 173, 159, 43, 651, [('', 4), ('ArgumentParser', 2), ('COLOUR', 2), ('COUNT', 2), ('Check', 33), ('ET', 2), ('FAIL', 19), ('FILES', 2), ('GROUPS', 2), ('ImportError', 1), ('Iterable', 1), ('MODULES', 2), ('ModuleNotFoundError', 1), ('OK', 1), ('OSError', 2), ('Optional', 3), ('PASS', 13), ('ParseError', 1), ('Path', 12), ('Sequence', 2), ('SystemExit', 1), ('TOOLS', 2), ('TimeoutExpired', 2), ('ValueError', 2), ('WARN', 14), ('access', 1), ('action', 4), ('any', 1), ('append', 22), ('arg', 3), ('argparse', 2), ('args', 8), ('argument', 5), ('argv', 3), ('asdict', 1), ('attrib', 3), ('b', 7), ('base', 3), ('bool', 4), ('c', 6), ('cand', 4), ('candidates', 4), ('check', 10), ('checks', 43), ('colour', 9), ('colours', 4), ('counts', 10), ('cwd', 2), ('dataclass', 1), ('description', 1), ('detail', 10), ('dict', 2), ('diffuse', 4), ('dir', 1), ('dumps', 1), ('endswith', 1), ('entries', 2), ('environ', 1), ('errors', 1), ('exc', 4), ('executable', 1), ('expanduser', 1), ('expected', 5), ('failed', 5), ('file', 11), ('files', 2), ('find', 1), ('findall', 1), ('float', 2), ('found', 3), ('g', 6), ('get', 4), ('getroot', 1), ('group', 13), ('help', 5), ('here', 2), ('hint', 5), ('importlib', 1), ('indent', 1), ('int', 1), ('items', 2), ('iter', 2), ('join', 3), ('json', 2), ('len', 4), ('line', 3), ('lines', 6), ('link', 7), ('list', 12), ('lower', 1), ('m', 3), ('main', 2), ('matched', 6), ('max', 2), ('metavar', 1), ('min', 2), ('minimum', 3), ('missing', 4), ('model', 3), ('modules', 2), ('name', 12), ('ok', 5), ('os', 3), ('output', 2), ('p', 4), ('parent', 2), ('parse', 1), ('parser', 9), ('path', 10), ('patterns', 2), ('plugin', 5), ('print', 3), ('proc', 8), ('r', 7), ('readme', 3), ('rel', 9), ('required', 2), ('resolve', 2), ('results', 2), ('returncode', 4), ('rgb', 8), ('root', 25), ('run', 4), ('s', 6), ('setdefault', 1), ('shutil', 3), ('size', 3), ('spec', 5), ('split', 1), ('splitlines', 1), ('startswith', 1), ('stat', 3), ('status', 5), ('stderr', 2), ('stdout', 1), ('str', 21), ('strict', 4), ('strip', 2), ('subprocess', 4), ('sum', 2), ('sys', 2), ('t', 2), ('tail', 3), ('text', 8), ('timeout', 2), ('tool', 4), ('tools', 2), ('tree', 2), ('tuple', 3), ('unbuilt', 4), ('util', 1), ('validation', 2), ('validator', 3), ('visual', 3), ('visuals', 3), ('w', 3), ('which', 3), ('world', 11), ('wrong', 3)]): p.append("identifier-suffix inventory")
 if any("identifier-suffix" in t for t in md_texts): p.append("md identifier-suffix anchor divergence")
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
  self.assertTrue(problems(src+"\ntop_zz=1\n",[]))
  self.assertTrue(problems(src,["identifier-suffix"]))
if __name__=="__main__": unittest.main()
