import ast,collections,os,unittest
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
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
 if inventory(src_text)!=(356, 100, 1084, 326, 29, 71, [('2_AR', 4), ('ACT_', 4), ('AMES', 2), ('ARTI', 4), ('Argu', 1), ('BLIS', 5), ('BSCR', 4), ('CRIB', 4), ('CTED', 9), ('CT_N', 2), ('CT_S', 2), ('D_PU', 5), ('D_SU', 4), ('Deco', 1), ('Dire', 1), ('ECTE', 9), ('ED_P', 5), ('ED_S', 4), ('EQUI', 11), ('EXPE', 9), ('Erro', 2), ('FACT', 4), ('FFIX', 2), ('FIXE', 2), ('IFAC', 4), ('IRED', 11), ('IXES', 2), ('JSON', 1), ('LISH', 5), ('NAME', 2), ('NDec', 1), ('ONDe', 1), ('OS2_', 4), ('OSEr', 1), ('PECT', 9), ('PUBL', 5), ('Pars', 1), ('Path', 8), ('QUIR', 11), ('REQU', 11), ('RIBE', 4), ('ROS2', 4), ('RTIF', 4), ('S2_A', 4), ('SCRI', 4), ('SErr', 1), ('SOND', 1), ('SUBS', 4), ('SUFF', 2), ('TED_', 9), ('TIFA', 4), ('T_NA', 2), ('T_SU', 2), ('Temp', 1), ('UBLI', 5), ('UBSC', 4), ('UFFI', 2), ('UIRE', 11), ('XPEC', 9), ('_ART', 4), ('_NAM', 2), ('_PUB', 5), ('_SUB', 4), ('_SUF', 2), ('__do', 1), ('__fi', 1), ('__na', 1), ('_arg', 3), ('_doc', 1), ('_err', 2), ('_fil', 3), ('_hit', 4), ('_nam', 1), ('_tes', 3), ('_tex', 4), ('acti', 1), ('acts', 4), ('ad_t', 3), ('add_', 2), ('ailu', 5), ('ame_', 1), ('appe', 16), ('arch', 2), ('aren', 3), ('arge', 3), ('argp', 1), ('args', 5), ('argu', 2), ('arni', 15), ('arse', 7), ('arti', 4), ('arts', 3), ('aryD', 1), ('ases', 2), ('ativ', 1), ('ault', 1), ('base', 5), ('blis', 3), ('bool', 3), ('bscr', 3), ('case', 2), ('chec', 5), ('cl_h', 4), ('code', 1), ('codi', 2), ('cont', 2), ('copy', 3), ('crib', 3), ('crip', 1), ('ct_e', 2), ('ctio', 1), ('ctor', 1), ('cume', 3), ('d_ar', 2), ('d_te', 3), ('dall', 3), ('dd_a', 2), ('deEr', 1), ('defa', 1), ('desc', 1), ('ding', 2), ('doc_', 1), ('docu', 3), ('dswi', 1), ('eErr', 1), ('e_ar', 1), ('e_te', 1), ('e_to', 1), ('ead_', 3), ('earc', 2), ('ecod', 1), ('ect_', 2), ('ecto', 1), ('edle', 3), ('eedl', 3), ('efau', 1), ('elat', 1), ('elf_', 3), ('empf', 1), ('empo', 1), ('enco', 2), ('ends', 1), ('entP', 1), ('ente', 3), ('ents', 2), ('epla', 3), ('erro', 27), ('escr', 1), ('esol', 1), ('exis', 1), ('exit', 1), ('expe', 2), ('f_te', 3), ('fact', 4), ('fail', 5), ('faul', 1), ('ffix', 1), ('file', 5), ('find', 3), ('glob', 1), ('gpar', 1), ('gume', 3), ('heck', 5), ('help', 2), ('hits', 4), ('huti', 3), ('ibed', 3), ('ifac', 4), ('ile_', 1), ('ilur', 5), ('inda', 3), ('ings', 13), ('ipti', 1), ('irec', 1), ('is_f', 2), ('ishe', 3), ('issi', 4), ('ist_', 1), ('ite_', 1), ('ive_', 1), ('json', 2), ('kdir', 1), ('l_hi', 4), ('lace', 3), ('lati', 1), ('le__', 1), ('lf_t', 3), ('link', 1), ('lish', 3), ('list', 7), ('load', 1), ('lowe', 2), ('lugi', 2), ('lure', 5), ('main', 5), ('me__', 1), ('ment', 6), ('miss', 4), ('mkdi', 1), ('mpfi', 1), ('mpor', 1), ('n_sh', 2), ('name', 5), ('ncod', 2), ('ndal', 3), ('ndsw', 1), ('need', 3), ('ning', 15), ('nlin', 1), ('ntPa', 1), ('nted', 3), ('ntra', 2), ('oads', 1), ('oc__', 1), ('ocum', 3), ('odeE', 1), ('odin', 2), ('olve', 1), ('ontr', 2), ('opyf', 1), ('opyt', 2), ('orar', 1), ('orte', 9), ('ower', 2), ('pare', 3), ('pars', 6), ('part', 2), ('path', 8), ('pect', 2), ('pend', 16), ('pfil', 1), ('plac', 3), ('plug', 2), ('pora', 1), ('ppen', 16), ('prin', 7), ('ptio', 1), ('publ', 3), ('pyfi', 1), ('pytr', 2), ('ract', 2), ('rary', 1), ('rcl_', 4), ('read', 9), ('rect', 1), ('rela', 1), ('rent', 3), ('repl', 3), ('reso', 1), ('rget', 3), ('rglo', 1), ('rgpa', 1), ('rgum', 3), ('ribe', 3), ('rint', 7), ('ript', 1), ('rite', 1), ('rnin', 15), ('root', 15), ('rors', 23), ('rror', 29), ('rse_', 1), ('rser', 5), ('rted', 9), ('rtif', 4), ('rtsw', 1), ('run_', 2), ('ryDi', 1), ('s_fi', 2), ('scri', 4), ('se_a', 1), ('sear', 2), ('self', 3), ('shed', 3), ('shut', 3), ('sing', 4), ('solv', 1), ('sort', 9), ('ssin', 4), ('st_o', 1), ('star', 1), ('stem', 2), ('subs', 3), ('suff', 1), ('swit', 2), ('syst', 2), ('tPar', 1), ('t_er', 2), ('t_ok', 1), ('targ', 3), ('tart', 1), ('te_t', 1), ('temp', 1), ('tems', 2), ('test', 3), ('text', 6), ('tifa', 4), ('tion', 2), ('tive', 1), ('tory', 1), ('trac', 2), ('tree', 2), ('tswi', 1), ('tupl', 2), ('type', 1), ('ubli', 3), ('ubsc', 3), ('uffi', 1), ('ugin', 2), ('umen', 6), ('un_s', 2), ('unli', 1), ('uple', 2), ('ures', 5), ('util', 3), ('ve_t', 1), ('warn', 15), ('with', 2), ('work', 4), ('writ', 1), ('xist', 1), ('xpec', 2), ('yDir', 1), ('yfil', 1), ('yste', 2), ('ytre', 2)]): p.append("identifier-quadgram inventory")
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
