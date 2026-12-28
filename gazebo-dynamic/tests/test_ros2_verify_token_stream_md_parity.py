import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2_VERIFY.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]
 if (len(toks),sorted(collections.Counter(tokenize.tok_name[t.type] for t in toks).items()))!=(1377, [('COMMENT', 2), ('DEDENT', 33), ('ENDMARKER', 1), ('FSTRING_END', 12), ('FSTRING_MIDDLE', 18), ('FSTRING_START', 12), ('INDENT', 33), ('NAME', 472), ('NEWLINE', 124), ('NL', 30), ('NUMBER', 22), ('OP', 539), ('STRING', 79)]): p.append("token-stream inventory")
 if re.search(r"\btoken-stream\b",md): p.append("md token-stream anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\ntoken-stream\n"))
if __name__=="__main__": unittest.main()
