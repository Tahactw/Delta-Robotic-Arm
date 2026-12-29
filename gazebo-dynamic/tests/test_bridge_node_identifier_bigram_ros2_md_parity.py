import collections,io,keyword,os,re,tokenize,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"ros2/delta_bridge/delta_bridge/bridge_node.py")
MD=os.path.join(ROOT,"gazebo-dynamic/ROS2.md")
def problems(src_text,md):
 p=[]; toks=list(tokenize.generate_tokens(io.StringIO(src_text).readline)); grams=[]
 for t in toks:
  if t.type==tokenize.NAME and not keyword.iskeyword(t.string): grams += [t.string[i:i+2] for i in range(len(t.string)-1)]
 c=collections.Counter(grams)
 if (len(grams),len(c),max(c.values()),sorted(c.items()))!=(1462, 198, 54, [('10', 4), ('13', 1), ('3d', 6), ('4M', 2), ('64', 4), ('Ar', 2), ('BE', 2), ('Bo', 5), ('Br', 2), ('De', 2), ('Do', 3), ('EL', 2), ('Er', 5), ('Fl', 4), ('GZ', 2), ('Gz', 2), ('IC', 2), ('Jo', 2), ('LT', 2), ('Ms', 5), ('Mu', 2), ('No', 5), ('OP', 2), ('PI', 2), ('St', 8), ('TO', 2), ('T_', 2), ('Tr', 2), ('Va', 5), ('Ve', 3), ('Z_', 2), ('_G', 2), ('_T', 2), ('__', 6), ('_b', 6), ('_c', 16), ('_e', 4), ('_i', 2), ('_j', 5), ('_l', 9), ('_m', 2), ('_n', 3), ('_p', 11), ('_q', 5), ('_s', 13), ('_t', 2), ('_v', 2), ('aB', 2), ('ab', 1), ('ad', 5), ('ai', 2), ('aj', 8), ('al', 10), ('am', 2), ('an', 6), ('ar', 10), ('as', 6), ('at', 25), ('ay', 2), ('b2', 4), ('b_', 10), ('be', 7), ('bl', 9), ('bo', 2), ('bs', 6), ('cl', 5), ('cm', 16), ('co', 2), ('cr', 12), ('ct', 20), ('d_', 7), ('da', 15), ('de', 11), ('dg', 2), ('do', 2), ('ds', 4), ('dv', 5), ('eE', 5), ('e_', 16), ('ea', 10), ('ec', 14), ('el', 53), ('en', 3), ('er', 16), ('es', 6), ('et', 8), ('fi', 4), ('fo', 1), ('gM', 5), ('g_', 1), ('ge', 18), ('gg', 8), ('gm', 1), ('gs', 9), ('gz', 11), ('ha', 6), ('hu', 1), ('iA', 2), ('id', 7), ('ie', 4), ('in', 38), ('io', 15), ('ip', 6), ('is', 10), ('it', 5), ('iz', 1), ('je', 8), ('jo', 8), ('la', 1), ('ld', 4), ('le', 8), ('lf', 40), ('li', 10), ('lo', 12), ('lp', 5), ('lt', 10), ('lu', 5), ('ma', 2), ('md', 16), ('me', 2), ('ms', 23), ('n_', 15), ('na', 2), ('nd', 3), ('nf', 1), ('ng', 16), ('ni', 11), ('no', 5), ('ns', 4), ('nt', 15), ('nv', 2), ('oa', 4), ('od', 10), ('og', 8), ('oi', 15), ('ol', 7), ('on', 29), ('oo', 7), ('op', 4), ('or', 20), ('os', 1), ('ou', 4), ('ow', 1), ('oy', 1), ('pb', 4), ('pe', 1), ('ph', 6), ('pi', 1), ('po', 7), ('pt', 6), ('pu', 15), ('py', 5), ('r3', 6), ('ra', 11), ('rc', 5), ('re', 6), ('rg', 3), ('ri', 17), ('rn', 7), ('ro', 6), ('rr', 7), ('rs', 2), ('rt', 6), ('ry', 8), ('s1', 4), ('sa', 1), ('sc', 6), ('se', 54), ('sg', 28), ('sh', 6), ('si', 3), ('sp', 2), ('st', 7), ('su', 13), ('t1', 1), ('t6', 4), ('tT', 2), ('t_', 23), ('ta', 12), ('td', 2), ('te', 11), ('ti', 21), ('to', 18), ('tr', 17), ('ts', 2), ('ub', 25), ('uc', 6), ('ue', 5), ('ul', 2), ('up', 1), ('ut', 1), ('va', 5), ('ve', 10), ('wa', 7), ('wn', 1), ('y_', 5), ('zN', 2), ('ze', 1)]): p.append("identifier-bigram inventory")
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
