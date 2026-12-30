import ast,collections,math,os,unittest
# Distinct case-sensitively; burstiness of occurrence gaps.
ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC=os.path.join(ROOT,"gazebo-dynamic/scripts/ros2_verify.py")
def med7(xs):
 n=len(xs); h=(n-1)*0.5; lo=math.floor(h); hi=math.ceil(h); return xs[lo]+(h-lo)*(xs[hi]-xs[lo])
def stats(xs):
 r12=lambda x: round(x,12)
 if not xs: return (0,0.0,0.0,0.0,0.0,0.0,0,0)
 m=sum(xs)/len(xs); sd=math.sqrt(sum((x-m)**2 for x in xs)/len(xs))
 return (len(xs),r12(m),r12(med7(sorted(xs))),r12(sd),r12(sd/m) if m else 0.0,
  r12((sd-m)/(sd+m)) if sd+m else 0.0,min(xs),max(xs))
def lag1(g):
 if len(g)-1<2: return 0.0
 a=g[:-1]; b=g[1:]; ma=sum(a)/len(a); mb=sum(b)/len(b)
 sa=math.sqrt(sum((x-ma)**2 for x in a)/len(a)); sb=math.sqrt(sum((x-mb)**2 for x in b)/len(b))
 if not sa or not sb: return 0.0
 return sum((x-ma)*(y-mb) for x,y in zip(a,b))/len(a)/(sa*sb)
def inventory(src_text):
 occ=[]
 for node in ast.walk(ast.parse(src_text)):
  name=None
  if isinstance(node,ast.Name): name=node.id
  elif isinstance(node,ast.arg): name=node.arg
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): name=node.name
  elif isinstance(node,ast.Attribute): name=node.attr
  elif isinstance(node,ast.keyword) and node.arg: name=node.arg
  if name is not None: occ.append((node.lineno,node.col_offset,len(occ),name))
 seq=[x[3] for x in sorted(occ)]
 pos={}
 for i,name in enumerate(seq): pos.setdefault(name,[]).append(i)
 freq={k:len(v) for k,v in pos.items()}; n=len(freq); N=len(seq); xs=sorted(freq.values()); r12=lambda x: round(x,12)
 mu=N/n if n else 0.0; med=med7(xs) if n else 0.0
 s=math.sqrt(sum((f-mu)**2 for f in freq.values())/n) if n else 0.0
 positions=sorted((k,tuple(v)) for k,v in pos.items())
 single=sorted(k for k,v in freq.items() if v==1)
 two=sorted(k for k,v in freq.items() if v==2)
 elig=sorted(k for k,v in freq.items() if v>=3)
 detail=[]
 for k in elig:
  g=[pos[k][i+1]-pos[k][i] for i in range(len(pos[k])-1)]
  st=stats(g)
  detail.append((k,freq[k],st[0],tuple(g),st[1],st[2],st[3],st[4],st[5],st[6],st[7],r12(lag1(g))))
 Bs=[d[8] for d in detail]
 if Bs:
  agg=(len(Bs),r12(sum(Bs)/len(Bs)),r12(med7(sorted(Bs))),r12(min(Bs)),r12(max(Bs)),
   r12(sum(d[7] for d in detail)/len(detail)),r12(sum(d[11] for d in detail)/len(detail)))
 else: agg=(0,0.0,0.0,0.0,0.0,0.0,0.0)
 bbands=[sorted(d[0] for d in detail if d[8]<-0.5),
  sorted(d[0] for d in detail if -0.5<=d[8]<0),
  sorted(d[0] for d in detail if 0<=d[8]<=0.5),
  sorted(d[0] for d in detail if d[8]>0.5)]
 topB=sorted(detail,key=lambda d:(-d[8],d[0]))[:10]
 botB=sorted(detail,key=lambda d:(d[8],d[0]))[:10]
 agg2=(tuple(len(x) for x in bbands),tuple(bbands),
  [(d[0],d[1],d[8]) for d in topB],[(d[0],d[1],d[8]) for d in botB])
 pooled=[]
 for k,v in pos.items():
  if len(v)>=2: pooled+=[v[i+1]-v[i] for i in range(len(v)-1)]
 pool=(stats(pooled),sorted(collections.Counter(pooled).items()))
 bands=[sorted(i for i,k in freq.items() if k>mu),
  sorted(i for i,k in freq.items() if k*n==N),
  sorted(i for i,k in freq.items() if k<mu)] if n else [[],[],[]]
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0])); bottom=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 shares=tuple(round(sum(k for _,k in ranked[:j])/N,12) if N else 0.0 for j in (1,5,10))
 fmax=max(freq.values()); fmin=min(freq.values())
 return (N,n,fmax,sorted(i for i,k in freq.items() if k==fmax),fmin,sorted(i for i,k in freq.items() if k==fmin),
  positions,(single,len(single),two,len(two),elig,len(elig)),detail,agg,agg2,pool,
  r12(mu),r12(med),r12(s),tuple(len(x) for x in bands),tuple(bands),shares,ranked[:10],bottom[:10],
  sorted(collections.Counter(freq.values()).items()))

def problems(src_text,md_texts):
 p=[]
 if inventory(src_text)!=(356, 100, 23, ['errors'], 1, ['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], [('ArgumentParser', (306,)), ('EXPECTED_PUBLISH', (1, 69, 75, 93, 99)), ('EXPECTED_SUBSCRIBE', (0, 2, 52, 58)), ('JSONDecodeError', (338,)), ('OSError', (337,)), ('Path', (8, 19, 197, 213, 248, 282, 313, 317)), ('REQUIRED', (5, 32, 45, 62, 84, 103, 122, 206, 207, 216, 290)), ('ROS2_ARTIFACT_NAMES', (3, 150)), ('ROS2_ARTIFACT_SUFFIXES', (4, 156)), ('TemporaryDirectory', (209,)), ('_', (231, 268, 292)), ('__doc__', (309,)), ('__file__', (318,)), ('__name__', (352,)), ('action', (322,)), ('add_argument', (310, 320)), ('any', (151,)), ('append', (36, 53, 70, 77, 94, 111, 117, 126, 157, 172, 176, 180, 183, 187, 189, 191)), ('argparse', (307,)), ('args', (324, 328, 331, 336)), ('artifacts', (128, 158, 175, 179)), ('base', (212, 218, 233, 254, 286)), ('bool', (205, 272, 296)), ('cases', (199, 246)), ('check', (17, 232, 269, 293, 334)), ('contract', (79, 89)), ('copyfile', (225,)), ('copytree', (252, 284)), ('default', (314,)), ('description', (308,)), ('documented', (85, 92, 97)), ('dst', (217, 222, 229)), ('encoding', (15, 165)), ('endswith', (152,)), ('error', (347, 350)), ('errors', (16, 25, 37, 39, 40, 54, 71, 78, 95, 112, 166, 193, 230, 235, 239, 267, 273, 278, 291, 297, 332, 346, 348)), ('exc', (341,)), ('exist_ok', (224,)), ('exit', (353,)), ('expect_error', (245, 274)), ('failures', (208, 240, 279, 300, 302)), ('findall', (48, 65, 107)), ('get', (88,)), ('help', (319, 323)), ('int', (198, 304)), ('is_file', (33, 137)), ('json', (81, 339)), ('list', (21, 23, 26, 29, 129, 132, 200)), ('loads', (80,)), ('lower', (113, 115)), ('main', (59, 67, 76, 303, 355)), ('missing', (281, 287, 289, 294)), ('mkdir', (220,)), ('name', (148, 242, 251, 276)), ('needle', (244, 264, 266)), ('ok', (234, 237, 241, 271, 277, 280, 295, 299, 301)), ('parent', (221,)), ('parents', (223, 315)), ('parse_args', (325,)), ('parser', (305, 311, 321, 326)), ('parts', (139, 141)), ('path', (134, 138, 140, 142, 146, 149, 161, 164)), ('plugin', (42, 50)), ('print', (236, 275, 298, 340, 344, 349, 351)), ('published', (63, 68, 73)), ('rcl_hits', (131, 173, 182, 186)), ('re', (49, 66, 108, 124, 168)), ('read', (6, 43, 60, 82, 101, 120)), ('read_text', (12, 163, 262)), ('rel', (9, 14, 31, 35, 38, 143, 153, 159, 170, 171, 174, 215, 219, 228, 243, 258)), ('relative_to', (145,)), ('replace', (250, 261, 265)), ('resolve', (316,)), ('rglob', (135,)), ('root', (7, 13, 18, 34, 44, 61, 83, 102, 121, 136, 147, 196, 227, 330, 335)), ('run_sh', (119, 125)), ('s', (86, 87, 91, 154, 155)), ('sdf', (100, 109, 114, 116)), ('search', (123, 167)), ('self_test', (195, 327, 329)), ('set', (47, 64, 106)), ('shutil', (226, 253, 285)), ('sorted', (55, 57, 72, 74, 96, 98, 105, 178, 185)), ('startswith', (90,)), ('str', (10, 11, 22, 24, 27, 30, 130, 133, 144, 202, 203, 204, 238)), ('subscribed', (46, 51, 56)), ('suffix', (160,)), ('sys', (354,)), ('systems', (104, 110)), ('target', (256, 260, 263)), ('tempfile', (210,)), ('text', (162, 169)), ('tmp', (211, 214, 249, 283)), ('tuple', (20, 201)), ('type', (312,)), ('unlink', (288,)), ('warning', (342, 345)), ('warnings', (28, 41, 118, 127, 177, 181, 184, 188, 190, 192, 194, 333, 343)), ('work', (247, 255, 257, 270)), ('write_text', (259,))], (['ArgumentParser', 'JSONDecodeError', 'OSError', 'TemporaryDirectory', '__doc__', '__file__', '__name__', 'action', 'any', 'argparse', 'copyfile', 'default', 'description', 'endswith', 'exc', 'exist_ok', 'exit', 'get', 'loads', 'mkdir', 'parent', 'parse_args', 'relative_to', 'resolve', 'rglob', 'startswith', 'suffix', 'sys', 'tempfile', 'type', 'unlink', 'write_text'], 32, ['ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'add_argument', 'cases', 'contract', 'copytree', 'encoding', 'error', 'expect_error', 'help', 'int', 'is_file', 'json', 'lower', 'parents', 'parts', 'plugin', 'run_sh', 'search', 'systems', 'text', 'tuple', 'warning'], 23, ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', '_', 'append', 'args', 'artifacts', 'base', 'bool', 'check', 'documented', 'dst', 'errors', 'failures', 'findall', 'list', 'main', 'missing', 'name', 'needle', 'ok', 'parser', 'path', 'print', 'published', 'rcl_hits', 're', 'read', 'read_text', 'rel', 'replace', 'root', 's', 'sdf', 'self_test', 'set', 'shutil', 'sorted', 'str', 'subscribed', 'target', 'tmp', 'warnings', 'work'], 45), [('EXPECTED_PUBLISH', 5, 4, (68, 6, 18, 6), 24.5, 12.0, 25.588083163848, 1.044411557708, 0.021723393972, 6, 68, -0.649622863179), ('EXPECTED_SUBSCRIBE', 4, 3, (2, 50, 6), 19.333333333333, 6.0, 21.746008573733, 1.124793546917, 0.0587320811, 2, 50, -1.0), ('Path', 8, 7, (11, 178, 16, 35, 34, 31, 4), 44.142857142857, 31.0, 55.778717322313, 1.263595538046, 0.116449928274, 4, 178, -0.367121329944), ('REQUIRED', 11, 10, (27, 13, 17, 22, 19, 19, 84, 1, 9, 74), 28.5, 19.0, 26.238330739588, 0.920643183845, -0.041317833954, 1, 84, -0.350495158036), ('_', 3, 2, (37, 24), 30.5, 30.5, 6.5, 0.213114754098, -0.648648648649, 24, 37, 0.0), ('append', 16, 15, (17, 17, 7, 17, 17, 6, 9, 31, 15, 4, 4, 3, 4, 2, 2), 10.333333333333, 7.0, 8.047083667737, 0.778750032362, -0.124385081441, 2, 31, 0.351405289302), ('args', 4, 3, (4, 3, 5), 4.0, 4.0, 0.816496580928, 0.204124145232, -0.660958305603, 3, 5, -1.0), ('artifacts', 4, 3, (30, 17, 4), 17.0, 17.0, 10.61445555206, 0.624379738356, -0.231239194121, 4, 30, 1.0), ('base', 5, 4, (6, 15, 21, 32), 18.5, 18.0, 9.447221813846, 0.510660638586, -0.32392408256, 6, 32, 0.960175865018), ('bool', 3, 2, (67, 24), 45.5, 45.5, 21.5, 0.472527472527, -0.358208955224, 24, 67, 0.0), ('check', 5, 4, (215, 37, 24, 41), 79.25, 39.0, 78.626887894664, 0.992137386683, -0.003946822829, 24, 215, 0.233516400913), ('documented', 3, 2, (7, 5), 6.0, 6.0, 1.0, 0.166666666667, -0.714285714286, 5, 7, 0.0), ('dst', 3, 2, (5, 7), 6.0, 6.0, 1.0, 0.166666666667, -0.714285714286, 5, 7, 0.0), ('errors', 23, 22, (9, 12, 2, 1, 14, 17, 7, 17, 17, 54, 27, 37, 5, 4, 28, 6, 5, 13, 6, 35, 14, 2), 15.090909090909, 12.5, 13.249044874354, 0.877948756734, -0.06499178576, 1, 54, 0.159459518084), ('failures', 5, 4, (32, 39, 21, 2), 23.5, 26.5, 13.973188612482, 0.594603770744, -0.254230070626, 2, 39, 0.61847813771), ('findall', 3, 2, (17, 42), 29.5, 29.5, 12.5, 0.423728813559, -0.404761904762, 17, 42, 0.0), ('list', 7, 6, (2, 3, 3, 100, 3, 68), 29.833333333333, 3.0, 39.401424114139, 1.320718126731, 0.138197794483, 2, 100, -0.390484143299), ('main', 5, 4, (8, 9, 227, 52), 74.0, 30.5, 90.102719159857, 1.217604312971, 0.098125852163, 8, 227, -0.326260096886), ('missing', 4, 3, (6, 2, 5), 4.333333333333, 5.0, 1.699673171198, 0.392232270276, -0.436541906619, 2, 6, -1.0), ('name', 4, 3, (94, 9, 25), 42.666666666667, 25.0, 36.88119062913, 0.86440290537, -0.07272950189, 9, 94, -1.0), ('needle', 3, 2, (20, 2), 11.0, 11.0, 9.0, 0.818181818182, -0.1, 2, 20, 0.0), ('ok', 9, 8, (3, 4, 30, 6, 3, 15, 4, 2), 8.375, 4.0, 9.040706554247, 1.079487349761, 0.038224493056, 2, 30, -0.246351080359), ('parser', 4, 3, (6, 10, 5), 7.0, 6.0, 2.160246899469, 0.308606699924, -0.528343084378, 5, 10, -1.0), ('path', 8, 7, (4, 2, 2, 4, 3, 12, 3), 4.285714285714, 3.0, 3.238795442501, 0.755718936584, -0.139134492615, 2, 12, -0.179531069619), ('print', 7, 6, (39, 23, 42, 4, 5, 2), 19.166666666667, 14.0, 16.60739460468, 0.866472761983, -0.071539880322, 2, 42, 0.276804155467), ('published', 3, 2, (5, 5), 5.0, 5.0, 0.0, 0.0, -1.0, 5, 5, 0.0), ('rcl_hits', 4, 3, (42, 9, 4), 18.333333333333, 9.0, 16.858891488536, 0.919575899375, -0.041896806816, 4, 42, 1.0), ('re', 5, 4, (17, 42, 16, 44), 29.75, 29.5, 13.273563952458, 0.446170216889, -0.382963068, 16, 44, -0.999546622313), ('read', 6, 5, (37, 17, 22, 19, 19), 22.8, 19.0, 7.277362159464, 0.319182550854, -0.516090399093, 17, 37, -0.833485295162), ('read_text', 3, 2, (151, 99), 125.0, 125.0, 26.0, 0.208, -0.655629139073, 99, 151, 0.0), ('rel', 16, 15, (5, 17, 4, 3, 105, 10, 6, 11, 1, 3, 41, 4, 9, 15, 15), 16.6, 9.0, 25.463176026045, 1.533926266629, 0.210711050933, 1, 105, -0.178751189605), ('replace', 3, 2, (11, 4), 7.5, 7.5, 3.5, 0.466666666667, -0.363636363636, 4, 11, 0.0), ('root', 15, 14, (6, 5, 16, 10, 17, 22, 19, 19, 15, 11, 49, 31, 103, 5), 23.428571428571, 16.5, 24.74069604551, 1.056005319016, 0.027239870684, 5, 103, -0.023283724461), ('s', 5, 4, (1, 4, 63, 1), 17.25, 2.5, 26.442153845706, 1.532878483809, 0.210384543599, 1, 63, -0.5), ('sdf', 4, 3, (9, 5, 2), 5.333333333333, 5.0, 2.867441755681, 0.53764532919, -0.300690062938, 2, 9, 1.0), ('self_test', 3, 2, (132, 2), 67.0, 67.0, 65.0, 0.970149253731, -0.015151515152, 2, 132, 0.0), ('set', 3, 2, (17, 42), 29.5, 29.5, 12.5, 0.423728813559, -0.404761904762, 17, 42, 0.0), ('shutil', 3, 2, (27, 32), 29.5, 29.5, 2.5, 0.084745762712, -0.84375, 27, 32, 0.0), ('sorted', 9, 8, (2, 15, 2, 22, 2, 7, 73, 7), 16.25, 7.0, 22.459686106444, 1.382134529627, 0.160416855083, 2, 73, -0.275231493279), ('str', 13, 12, (1, 11, 2, 3, 3, 100, 3, 11, 58, 1, 1, 34), 19.0, 3.0, 29.529646120467, 1.554191901077, 0.216973478321, 1, 100, -0.2549539601), ('subscribed', 3, 2, (5, 5), 5.0, 5.0, 0.0, 0.0, -1.0, 5, 5, 0.0), ('target', 3, 2, (4, 3), 3.5, 3.5, 0.5, 0.142857142857, -0.75, 3, 4, 0.0), ('tmp', 4, 3, (3, 35, 34), 24.0, 34.0, 14.854853303438, 0.618952220977, -0.235366908354, 3, 35, -1.0), ('warnings', 13, 12, (13, 77, 9, 50, 4, 3, 4, 2, 2, 2, 139, 10), 26.25, 6.5, 40.706520771657, 1.550724600825, 0.21590907958, 2, 139, -0.219993352406), ('work', 4, 3, (8, 2, 13), 7.666666666667, 8.0, 4.496912521077, 0.586553807097, -0.260593867698, 2, 13, -1.0)], (45, -0.247798102093, -0.231239194121, -1.0, 0.216973478321, 0.718583702565, -0.159894933603), ((11, 22, 12, 0), (['_', 'args', 'documented', 'dst', 'parser', 'published', 'read', 'read_text', 'shutil', 'subscribed', 'target'], ['REQUIRED', 'append', 'artifacts', 'base', 'bool', 'check', 'errors', 'failures', 'findall', 'missing', 'name', 'needle', 'path', 'print', 'rcl_hits', 're', 'replace', 'sdf', 'self_test', 'set', 'tmp', 'work'], ['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'list', 'main', 'ok', 'rel', 'root', 's', 'sorted', 'str', 'warnings'], []), [('str', 13, 0.216973478321), ('warnings', 13, 0.21590907958), ('rel', 16, 0.210711050933), ('s', 5, 0.210384543599), ('sorted', 9, 0.160416855083), ('list', 7, 0.138197794483), ('Path', 8, 0.116449928274), ('main', 5, 0.098125852163), ('EXPECTED_SUBSCRIBE', 4, 0.0587320811), ('ok', 9, 0.038224493056)], [('published', 3, -1.0), ('subscribed', 3, -1.0), ('shutil', 3, -0.84375), ('target', 3, -0.75), ('documented', 3, -0.714285714286), ('dst', 3, -0.714285714286), ('args', 4, -0.660958305603), ('read_text', 3, -0.655629139073), ('_', 3, -0.648648648649), ('parser', 4, -0.528343084378)]), ((256, 25.609375, 10.5, 39.703143447457, 1.55033629081, 0.215789695184, 1, 258), [(1, 8), (2, 25), (3, 19), (4, 21), (5, 16), (6, 14), (7, 7), (8, 3), (9, 9), (10, 6), (11, 6), (12, 2), (13, 4), (14, 2), (15, 7), (16, 3), (17, 15), (18, 1), (19, 6), (20, 1), (21, 2), (22, 4), (23, 1), (24, 3), (25, 1), (27, 3), (28, 1), (29, 1), (30, 2), (31, 3), (32, 4), (34, 3), (35, 3), (37, 4), (39, 2), (41, 2), (42, 5), (44, 2), (47, 1), (49, 1), (50, 2), (52, 1), (54, 1), (58, 1), (63, 1), (67, 1), (68, 2), (73, 1), (74, 1), (77, 1), (84, 1), (92, 1), (94, 1), (99, 1), (100, 2), (103, 1), (104, 1), (105, 1), (106, 1), (132, 1), (139, 1), (147, 1), (150, 1), (151, 1), (152, 1), (178, 1), (181, 1), (215, 1), (227, 1), (258, 1)]), 3.56, 2.0, 3.829673615336, (31, 0, 69), (['EXPECTED_PUBLISH', 'EXPECTED_SUBSCRIBE', 'Path', 'REQUIRED', 'append', 'args', 'artifacts', 'base', 'check', 'errors', 'failures', 'list', 'main', 'missing', 'name', 'ok', 'parser', 'path', 'print', 'rcl_hits', 're', 'read', 'rel', 'root', 's', 'sdf', 'sorted', 'str', 'tmp', 'warnings', 'work'], [], ['ArgumentParser', 'JSONDecodeError', 'OSError', 'ROS2_ARTIFACT_NAMES', 'ROS2_ARTIFACT_SUFFIXES', 'TemporaryDirectory', '_', '__doc__', '__file__', '__name__', 'action', 'add_argument', 'any', 'argparse', 'bool', 'cases', 'contract', 'copyfile', 'copytree', 'default', 'description', 'documented', 'dst', 'encoding', 'endswith', 'error', 'exc', 'exist_ok', 'exit', 'expect_error', 'findall', 'get', 'help', 'int', 'is_file', 'json', 'loads', 'lower', 'mkdir', 'needle', 'parent', 'parents', 'parse_args', 'parts', 'plugin', 'published', 'read_text', 'relative_to', 'replace', 'resolve', 'rglob', 'run_sh', 'search', 'self_test', 'set', 'shutil', 'startswith', 'subscribed', 'suffix', 'sys', 'systems', 'target', 'tempfile', 'text', 'tuple', 'type', 'unlink', 'warning', 'write_text']), (0.064606741573, 0.233146067416, 0.373595505618), [('errors', 23), ('append', 16), ('rel', 16), ('root', 15), ('str', 13), ('warnings', 13), ('REQUIRED', 11), ('ok', 9), ('sorted', 9), ('Path', 8)], [('ArgumentParser', 1), ('JSONDecodeError', 1), ('OSError', 1), ('TemporaryDirectory', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1), ('action', 1), ('any', 1), ('argparse', 1)], [(1, 32), (2, 23), (3, 14), (4, 10), (5, 7), (6, 1), (7, 2), (8, 2), (9, 2), (11, 1), (13, 2), (15, 1), (16, 2), (23, 1)]): p.append("identifier-burstiness inventory")
 if any("identifier-burstiness" in t for t in md_texts): p.append("md identifier-burstiness anchor divergence")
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
  self.assertTrue(problems(src+"\nzz=1\n",[]))
  self.assertTrue(problems(src,["identifier-burstiness"]))
if __name__=="__main__": unittest.main()
