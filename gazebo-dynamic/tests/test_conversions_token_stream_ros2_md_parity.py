import collections,io,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=[t for t in tokenize.generate_tokens(io.StringIO(src_text).readline)]
 if (len(toks),sorted(collections.Counter(tokenize.tok_name[t.type] for t in toks).items()))!=(792, [('COMMENT', 13), ('DEDENT', 25), ('ENDMARKER', 1), ('FSTRING_END', 15), ('FSTRING_MIDDLE', 24), ('FSTRING_START', 15), ('INDENT', 25), ('NAME', 266), ('NEWLINE', 73), ('NL', 31), ('NUMBER', 9), ('OP', 277), ('STRING', 18)]): p.append("token-stream inventory")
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
