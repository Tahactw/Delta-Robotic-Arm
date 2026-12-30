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
 grams=[]
 for i in ids: grams += [i[j:j+4] for j in range(len(i)-3)]
 c=collections.Counter(grams)
 return (len(ids),len(set(ids)),len(grams),len(c),max(c.values()),sum(1 for i in ids if len(i)<4),sorted(c.items()))
def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(471, 147, 819, 351, 18, 235, [('AL_C', 3), ('AMPI', 2), ('AP_N', 2), ('Argu', 1), ('CAP_', 2), ('CLAM', 3), ('CTIO', 2), ('Cont', 1), ('DAMP', 2), ('Dict', 1), ('EGRA', 3), ('E_CA', 2), ('FRIC', 2), ('Feed', 1), ('GRAL', 3), ('ICTI', 2), ('INTE', 3), ('I_PI', 3), ('KI_P', 3), ('LAMP', 3), ('L_CL', 3), ('MPIN', 2), ('NTEG', 3), ('ORQU', 2), ('PING', 2), ('P_NM', 2), ('Para', 1), ('Pars', 1), ('QUE_', 2), ('Q_ST', 9), ('RAL_', 3), ('RICT', 2), ('RQUE', 2), ('Read', 1), ('STAR', 4), ('STEP', 5), ('TART', 4), ('TEGR', 3), ('TION', 2), ('TORQ', 2), ('T_EN', 3), ('Torq', 1), ('UE_C', 2), ('_CAP', 2), ('_CLA', 3), ('_END', 3), ('_PID', 3), ('_STA', 4), ('_STE', 5), ('__fi', 1), ('__na', 1), ('_act', 2), ('_arg', 3), ('_arm', 5), ('_coe', 3), ('_com', 2), ('_dir', 4), ('_fil', 1), ('_fra', 1), ('_gaz', 2), ('_ine', 1), ('_lay', 1), ('_log', 2), ('_mas', 6), ('_nam', 1), ('_ste', 3), ('_tit', 2), ('_upp', 2), ('_xla', 1), ('abel', 5), ('acti', 2), ('actu', 2), ('ad_k', 5), ('ad_m', 2), ('add_', 2), ('ader', 1), ('aked', 1), ('alph', 1), ('ame_', 1), ('ange', 2), ('ant_', 3), ('appe', 1), ('aram', 1), ('ardP', 1), ('arex', 1), ('argp', 1), ('args', 7), ('argu', 2), ('arm_', 5), ('arse', 5), ('atio', 1), ('atpl', 1), ('atur', 1), ('ault', 3), ('av_a', 2), ('av_f', 2), ('avef', 1), ('avit', 1), ('axes', 9), ('axhl', 1), ('aylo', 13), ('ayou', 1), ('azeb', 5), ('band', 2), ('benc', 4), ('bo_l', 2), ('bplo', 1), ('coef', 3), ('ctRe', 1), ('ctio', 2), ('ctor', 1), ('ctua', 2), ('dPar', 1), ('d_ar', 2), ('d_kg', 5), ('d_ma', 3), ('dd_a', 2), ('defa', 3), ('dent', 2), ('dfor', 1), ('dirn', 1), ('dirs', 1), ('dump', 2), ('eCon', 1), ('e_ar', 1), ('e_ga', 2), ('eade', 1), ('ebo_', 2), ('ecto', 1), ('edfo', 1), ('edir', 1), ('eedf', 1), ('efau', 3), ('effe', 1), ('effs', 3), ('efig', 1), ('egen', 1), ('egra', 2), ('ench', 4), ('entP', 1), ('enum', 1), ('er_a', 5), ('erat', 1), ('erie', 3), ('erow', 2), ('erti', 5), ('et_t', 2), ('et_x', 1), ('ettl', 2), ('ewli', 1), ('exis', 1), ('faul', 3), ('fect', 1), ('ffec', 1), ('figs', 1), ('file', 1), ('floa', 7), ('forw', 1), ('frac', 1), ('gaze', 5), ('gend', 1), ('ght_', 1), ('gpar', 1), ('gral', 2), ('grav', 7), ('grid', 1), ('gsiz', 1), ('gume', 3), ('hare', 1), ('help', 1), ('hlin', 1), ('ht_l', 1), ('ictR', 1), ('ight', 1), ('igsi', 1), ('ile_', 1), ('inde', 2), ('iner', 5), ('inse', 1), ('inte', 2), ('ion_', 1), ('irna', 1), ('ist_', 1), ('item', 3), ('iter', 3), ('itle', 3), ('join', 3), ('json', 2), ('kedi', 1), ('l_up', 2), ('labe', 5), ('lant', 3), ('layo', 1), ('le__', 1), ('lege', 1), ('line', 2), ('ling', 2), ('list', 1), ('ller', 1), ('load', 13), ('loat', 7), ('lotl', 1), ('lots', 1), ('lpha', 1), ('m_co', 2), ('m_in', 1), ('m_ma', 2), ('main', 2), ('make', 1), ('mass', 6), ('math', 6), ('matp', 1), ('me__', 1), ('ment', 3), ('mera', 1), ('n_fr', 1), ('n_st', 3), ('name', 8), ('nden', 2), ('nert', 5), ('newl', 1), ('nser', 1), ('ntPa', 1), ('nt_c', 3), ('nteg', 2), ('ntro', 1), ('nume', 1), ('o_lo', 2), ('oad_', 7), ('od_m', 1), ('oeff', 3), ('olle', 1), ('on_f', 1), ('ontr', 1), ('open', 3), ('or_m', 1), ('orqu', 1), ('orwa', 1), ('otli', 1), ('out_', 4), ('pars', 4), ('path', 9), ('payl', 13), ('pend', 1), ('per_', 5), ('plan', 3), ('plit', 1), ('plot', 4), ('ppen', 1), ('pper', 7), ('prin', 1), ('ptit', 1), ('qdes', 3), ('queC', 1), ('r_ar', 5), ('r_ma', 1), ('rack', 4), ('ract', 1), ('rams', 1), ('rang', 2), ('rate', 1), ('rati', 1), ('rav_', 4), ('ravi', 1), ('rdPa', 1), ('rgpa', 1), ('rgum', 3), ('ries', 3), ('rint', 1), ('rite', 3), ('rm_c', 2), ('rm_i', 1), ('rm_m', 2), ('rnam', 1), ('rod_', 1), ('roll', 1), ('rows', 18), ('rque', 1), ('rse_', 3), ('rser', 1), ('rtia', 5), ('run_', 3), ('rwar', 1), ('satu', 1), ('save', 1), ('se_a', 1), ('se_g', 2), ('seri', 3), ('sert', 1), ('set_', 3), ('sett', 2), ('shar', 1), ('size', 1), ('spli', 1), ('sqrt', 3), ('st_o', 1), ('stat', 4), ('step', 4), ('subp', 1), ('supt', 1), ('swee', 2), ('tPar', 1), ('tRea', 1), ('t_co', 3), ('t_di', 4), ('t_la', 1), ('t_ok', 1), ('t_ti', 2), ('t_xl', 1), ('tanh', 1), ('tats', 4), ('taus', 4), ('tegr', 2), ('tems', 1), ('tero', 2), ('tigh', 1), ('tion', 3), ('titl', 3), ('tlib', 1), ('tlin', 2), ('tor_', 1), ('tplo', 1), ('trac', 4), ('trol', 1), ('ttli', 2), ('tual', 2), ('tura', 1), ('ubpl', 1), ('ueCo', 1), ('umen', 3), ('umer', 1), ('umps', 1), ('un_s', 3), ('uppe', 7), ('upti', 1), ('urat', 1), ('ut_d', 4), ('v_ac', 2), ('v_ff', 2), ('vefi', 1), ('vity', 1), ('ward', 1), ('weep', 2), ('wlin', 1), ('writ', 3), ('xhli', 1), ('xist', 1), ('xlab', 1), ('yloa', 13), ('yout', 1), ('zebo', 5)]): p.append("identifier-quadgram inventory")
 if any("identifier-quadgram" in t for t in md_texts): p.append("md identifier-quadgram anchor divergence")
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
  self.assertTrue(problems(src+"\nzzzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-quadgram"]))
if __name__=="__main__": unittest.main()
