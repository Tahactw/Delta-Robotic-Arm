import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]; counts={}
 for typ in ['FSTRING_START','FSTRING_MIDDLE','FSTRING_END']:
  vals=[t.string for t in toks if tokenize.tok_name[t.type]==typ]
  counts[typ]=(len(vals),sorted(collections.Counter(vals).items()))
 if counts!={'FSTRING_START': (15, [('f"', 15)]), 'FSTRING_MIDDLE': (24, [(' chars', 1), (' command ', 1), (' command must be a number, got ', 1), (' command must be finite, got ', 1), (' m/s outside [', 1), (' rad outside limits [', 1), (', ', 3), (', got ', 1), (']', 2), ('belt command ', 1), ('belt command must be a number, got ', 1), ('belt command must be finite, got ', 1), ('got ', 1), ('joint command must be a sequence, got ', 1), ('joint command needs exactly 3 values ', 1), ('label contains control/CSV characters: ', 1), ('label longer than ', 1), ('label must be str, got ', 1), ('torque must be a number, got ', 1), ('torque must be finite, got ', 1), ('trajectory joints must be exactly ', 1)]), 'FSTRING_END': (15, [('"', 15)])}: p.append("fstring-token inventory")
 if re.search(r"\bfstring-token\b",md): p.append("md fstring-token anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=f'{1}'\n",md))
  self.assertTrue(problems(src,md+"\nfstring-token\n"))
if __name__=="__main__": unittest.main()
