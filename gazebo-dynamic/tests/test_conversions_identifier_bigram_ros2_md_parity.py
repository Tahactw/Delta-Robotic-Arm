import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/conversions.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); grams=[]
 for t in toks:
  if t.type==tokenize.NAME and not keyword.iskeyword(t.string): grams += [t.string[i:i+2] for i in range(len(t.string)-1)]
 c=collections.Counter(grams)
 if (len(grams),len(c),max(c.values()),sorted(c.items()))!=(953, 172, 34, [('3d', 1), ('AM', 9), ('AP', 3), ('AX', 9), ('BE', 7), ('CA', 3), ('EL', 7), ('EN', 3), ('ES', 6), ('E_', 6), ('Er', 16), ('GZ', 1), ('IC', 1), ('IN', 12), ('JO', 6), ('LE', 3), ('LT', 7), ('MA', 9), ('ME', 9), ('MI', 6), ('NA', 9), ('NM', 3), ('NT', 6), ('OI', 6), ('OP', 1), ('OR', 3), ('PI', 1), ('P_', 3), ('QU', 3), ('Q_', 6), ('RQ', 3), ('TO', 4), ('T_', 13), ('Ty', 1), ('UE', 3), ('Va', 15), ('X_', 3), ('Z_', 1), ('_C', 3), ('_G', 1), ('_L', 3), ('_M', 12), ('_N', 12), ('_T', 1), ('_b', 1), ('_c', 8), ('_e', 4), ('_j', 3), ('_l', 3), ('_n', 4), ('_p', 1), ('_t', 1), ('_v', 1), ('ab', 3), ('aj', 1), ('al', 34), ('am', 13), ('an', 11), ('ap', 1), ('as', 1), ('at', 14), ('au', 9), ('ax', 1), ('be', 4), ('bo', 3), ('by', 2), ('ce', 7), ('cl', 1), ('cm', 8), ('ct', 4), ('d_', 1), ('da', 4), ('di', 1), ('eE', 16), ('e_', 8), ('ec', 2), ('ed', 2), ('el', 4), ('em', 8), ('en', 4), ('es', 11), ('ex', 12), ('fi', 3), ('fl', 6), ('ha', 1), ('ic', 1), ('id', 4), ('in', 21), ('io', 3), ('ip', 2), ('is', 12), ('it', 12), ('iz', 3), ('je', 1), ('jo', 6), ('la', 4), ('le', 4), ('li', 6), ('ll', 4), ('lo', 10), ('lt', 1), ('lu', 26), ('ma', 5), ('md', 8), ('me', 12), ('mi', 1), ('mp', 5), ('ms', 4), ('n_', 1), ('na', 12), ('nc', 7), ('nd', 1), ('ni', 6), ('ns', 9), ('nt', 10), ('ny', 1), ('oa', 6), ('oi', 7), ('ol', 3), ('on', 3), ('oo', 3), ('or', 23), ('os', 2), ('ou', 3), ('ow', 4), ('p_', 1), ('pe', 2), ('ph', 1), ('pl', 1), ('po', 3), ('pp', 1), ('pt', 4), ('q0', 2), ('q1', 2), ('q2', 2), ('qu', 1), ('r3', 1), ('ra', 1), ('rd', 2), ('ro', 16), ('rq', 1), ('rr', 16), ('rt', 2), ('ry', 1), ('sa', 3), ('se', 1), ('sf', 3), ('si', 9), ('so', 2), ('st', 10), ('su', 1), ('t_', 8), ('ta', 16), ('te', 25), ('th', 4), ('ti', 6), ('to', 3), ('tr', 2), ('tu', 1), ('ty', 4), ('uc', 1), ('ue', 27), ('up', 1), ('ut', 3), ('va', 15), ('ve', 1), ('w_', 4), ('xt', 12), ('y_', 3), ('yp', 1), ('ze', 3), ('zi', 2)]): p.append("identifier-bigram inventory")
 if re.search(r"\bidentifier-bigram\b",md): p.append("md identifier-bigram anchor divergence")
 return p
class T(unittest.TestCase):
 def test_parity(self):
  self.assertEqual(problems(open(SRC).read(),open(MD).read()),[])
 def test_mutations(self):
  src,md=open(SRC).read(),open(MD).read()
  self.assertTrue(problems(src+"\nzz=1\n",md))
  self.assertTrue(problems(src,md+"\nidentifier-bigram\n"))
if __name__=="__main__": unittest.main()
