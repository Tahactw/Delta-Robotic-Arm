import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]; counts={}
 for typ in ['FSTRING_START','FSTRING_MIDDLE','FSTRING_END']:
  vals=[t.string for t in toks if tokenize.tok_name[t.type]==typ]
  counts[typ]=(len(vals),sorted(collections.Counter(vals).items()))
 if counts!={'FSTRING_START': (6, [('f"', 6)]), 'FSTRING_MIDDLE': (6, [('dropped belt_cmd_vel: ', 1), ('dropped joint_cmd: ', 1), ('dropped phase_cmd: ', 1), ('dropped suction_cmd: ', 1), ('dropped trajectory: ', 1), ('estop=', 1)]), 'FSTRING_END': (6, [('"', 6)])}: p.append("fstring-token inventory")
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
