import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]; counts={}
 for typ in ['FSTRING_START','FSTRING_MIDDLE','FSTRING_END']:
  vals=[t.string for t in toks if tokenize.tok_name[t.type]==typ]
  counts[typ]=(len(vals),sorted(collections.Counter(vals).items()))
 if counts!={'FSTRING_START': (12, [('f"', 12)]), 'FSTRING_MIDDLE': (18, [(' != ', 3), (' (errors=', 1), (')', 1), (': ', 1), ('ERROR: ', 1), ('FAIL: ', 1), ('ROS2 artifacts now present (update report): ', 1), ('WARN: ', 1), ('hardware_interface.json topics ', 1), ('main.py publishes ', 1), ('missing required file: ', 1), ('plugin subscriptions ', 1), ('rclpy/rclcpp usage now present (update report): ', 1), ('self-test ', 1), ('self-test clean copy: ', 1), ('self-test missing contract: ', 1)]), 'FSTRING_END': (12, [('"', 12)])}: p.append("fstring-token inventory")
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
