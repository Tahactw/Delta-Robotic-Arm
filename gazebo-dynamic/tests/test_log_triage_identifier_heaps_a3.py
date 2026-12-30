"""Identifier-heaps vocabulary-growth profile parity (static, stdlib only).

Issue #5331: pin identifier-heaps profile of gazebo-dynamic/scripts/log_triage.py
vs documented identifier-heaps anchors in repo Markdown. Zero anchors exist
(code search 0 at claim); code-only divergence pinned, no anchors invented.
Parse target with ast only; no target import/execution.
Checkpoint increment for first checkpoint is pinned as 0 / rate 0.0.
"""
import unittest
from pathlib import Path
import ast, math
from collections import Counter
def r12(x): return round(float(x),12)
def q7(sorted_vals,p):
 if not sorted_vals: return 0.0
 if len(sorted_vals)==1: return float(sorted_vals[0])
 h=(len(sorted_vals)-1)*p; lo=math.floor(h); hi=math.ceil(h)
 return sorted_vals[lo]+(sorted_vals[hi]-sorted_vals[lo])*(h-lo)
def collect(src):
 tree=ast.parse(src); occ=[]
 for node in ast.walk(tree):
  name=None
  if isinstance(node,ast.Name): name=node.id
  elif isinstance(node,ast.arg): name=node.arg
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): name=node.name
  elif isinstance(node,ast.Attribute): name=node.attr
  elif isinstance(node,ast.keyword):
   if node.arg is None: continue
   name=node.arg
  else: continue
  occ.append((getattr(node,'lineno',0),getattr(node,'col_offset',0),len(occ),name))
 occ.sort()
 return [o[3] for o in occ]
def profile(src):
 x=collect(src); N=len(x); freq=Counter(x); n=len(freq)
 vals=sorted(freq.values()); mu=N/n if n else 0.0
 median=q7(vals,0.5)
 var=sum((v-mu)**2 for v in vals)/n if n else 0.0
 std=math.sqrt(var)
 cps=sorted({m for m in [1,2,3,5,10,25,50,100,math.ceil(N/8),math.ceil(N/4),math.ceil(3*N/8),math.ceil(N/2),math.ceil(5*N/8),math.ceil(3*N/4),math.ceil(7*N/8),N] if 1<=m<=N}) if N else []
 rows=[]; prev=None
 for m in cps:
  V=len(set(x[:m]))
  inc = V-prev[1] if prev else 0
  rate = inc/(m-prev[0]) if prev and m!=prev[0] else 0.0
  rows.append([m,V,r12(V/m if m else 0),r12(V/n if n else 0),inc,r12(rate)])
  prev=(m,V)
 pts=[(math.log(m),math.log(len(set(x[:m])))) for m in cps if m>=10 and len(set(x[:m]))>0]
 if len(pts)<2: pts=[(math.log(m),math.log(len(set(x[:m])))) for m in cps if m>1 and len(set(x[:m]))>0]
 if len(pts)>=2:
  mx=sum(p[0] for p in pts)/len(pts); my=sum(p[1] for p in pts)/len(pts)
  sxx=sum((p[0]-mx)**2 for p in pts); sxy=sum((p[0]-mx)*(p[1]-my) for p in pts)
  beta=sxy/sxx if sxx else 0.0; inter=my-beta*mx
  ss_tot=sum((p[1]-my)**2 for p in pts); ss_res=sum((p[1]-(inter+beta*p[0]))**2 for p in pts)
  R2=1-ss_res/ss_tot if ss_tot else 0.0
 else: beta=inter=R2=0.0
 K=math.exp(inter) if pts and len(pts)>=2 else 0.0
 # if slope zero case per spec K=exp(intercept); when fallback 0, K=1? spec: slope/intercept/R2 0, K=exp(intercept)=1, pred=N^0=1
 if len(pts)<2: K=math.exp(0.0)
 pred=K*(N**beta) if N else 0.0
 heaps=[r12(beta),r12(inter),r12(K),r12(R2),r12(pred),r12(n/pred if pred else 0)]
 first={}
 for i,name in enumerate(x):
  if name not in first: first[name]=i
 norm={k:(r12(v/(N-1)) if N>=2 else 0.0) for k,v in first.items()}
 first_sorted=sorted(first.items(), key=lambda kv:(kv[1],kv[0]))
 gaps=[first_sorted[i+1][1]-first_sorted[i][1] for i in range(len(first_sorted)-1)]
 gap_agg=[len(gaps),r12(sum(gaps)/len(gaps) if gaps else 0),r12(q7(sorted(gaps),0.5) if gaps else 0),min(gaps) if gaps else 0,max(gaps) if gaps else 0]
 single=sorted(k for k,v in freq.items() if v==1)
 exactly2=sorted(k for k,v in freq.items() if v==2)
 eligible=sorted(k for k,v in freq.items() if v>=3)
 mh=N//2; pref=Counter(x[:mh])
 second=sorted(k for k,v in first.items() if v>=mh)
 half=[mh,len(pref),sum(1 for v in pref.values() if v==1),sum(1 for v in pref.values() if v==2),len(second),second]
 en=[norm[k] for k in eligible]
 bands=[]
 for lo,hi,inc_hi in [(0,0.25,False),(0.25,0.5,False),(0.5,0.75,False),(0.75,1.0,True)]:
  lst=sorted(k for k in eligible if lo<=norm[k]<hi or (inc_hi and norm[k]==1.0))
  bands.append([len(lst),lst])
 elig_agg=[len(eligible),r12(sum(en)/len(en) if en else 0),r12(q7(sorted(en),0.5) if en else 0),r12(min(en) if en else 0),r12(max(en) if en else 0),bands,
   [[k,freq[k],norm[k]] for k in sorted(eligible,key=lambda k:(-norm[k],k))[:10]],
   [[k,freq[k],norm[k]] for k in sorted(eligible,key=lambda k:(norm[k],k))[:10]]]
 above=sorted(k for k,v in freq.items() if v>mu); equal=sorted(k for k,v in freq.items() if v==mu); below=sorted(k for k,v in freq.items() if v<mu)
 maxf=max(vals) if vals else 0; minf=min(vals) if vals else 0
 desc=sorted(freq.values(),reverse=True)
 shares=[r12(sum(desc[:min(k,n)])/N if N else 0) for k in (1,5,10)]
 top10=[[k,freq[k]] for k in sorted(freq,key=lambda k:(-freq[k],k))[:10]]
 bot10=[[k,freq[k]] for k in sorted(freq,key=lambda k:(freq[k],k))[:10]]
 fof=sorted(Counter(vals).items())
 return {
  "total":N,"distinct":n,"max_freq":maxf,"max_ids":sorted(k for k,v in freq.items() if v==maxf),
  "min_freq":minf,"min_ids":sorted(k for k,v in freq.items() if v==minf),
  "mu":r12(mu),"median":r12(median),"pop_std":r12(std),
  "checkpoints":rows,"heaps_beta_lnK_K_R2_pred_ratio":heaps,
  "first":[[k,first[k],norm[k]] for k,_ in first_sorted],
  "singleton":[len(single),single],"exactly_two":[len(exactly2),exactly2],"eligible_ids":[len(eligible),eligible],
  "first_gaps":gap_agg,"half":half,"eligible_agg":elig_agg,
  "above":[len(above),above],"equal":[len(equal),equal],"below":[len(below),below],
  "shares":shares,"top10":top10,"bottom10":bot10,"fof":[[a,b] for a,b in fof],
 }

ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(__file__).resolve().parents[1] / "scripts" / "log_triage.py"
EXPECTED = {'total': 1063, 'distinct': 207, 'max_freq': 35, 'max_ids': ['r'], 'min_freq': 1, 'min_ids': ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'], 'mu': 5.135265700483, 'median': 3.0, 'pop_std': 5.387502338853, 'checkpoints': [[1, 1, 1.0, 0.004830917874, 0, 0.0], [2, 2, 1.0, 0.009661835749, 1, 1.0], [3, 3, 1.0, 0.014492753623, 1, 1.0], [5, 5, 1.0, 0.024154589372, 2, 1.0], [10, 9, 0.9, 0.04347826087, 4, 0.8], [25, 20, 0.8, 0.096618357488, 11, 0.733333333333], [50, 32, 0.64, 0.154589371981, 12, 0.48], [100, 52, 0.52, 0.251207729469, 20, 0.4], [133, 61, 0.458646616541, 0.294685990338, 9, 0.272727272727], [266, 100, 0.375939849624, 0.48309178744, 39, 0.293233082707], [399, 124, 0.310776942356, 0.599033816425, 24, 0.18045112782], [532, 141, 0.265037593985, 0.68115942029, 17, 0.127819548872], [665, 152, 0.228571428571, 0.734299516908, 11, 0.082706766917], [798, 171, 0.214285714286, 0.826086956522, 19, 0.142857142857], [931, 191, 0.205155746509, 0.92270531401, 20, 0.15037593985], [1063, 207, 0.194731890875, 1.0, 16, 0.121212121212]], 'heaps_beta_lnK_K_R2_pred_ratio': [0.648345462259, 0.875311560222, 2.399622804526, 0.99297979634, 219.97943840327, 0.940997038189], 'first': [['DEFAULT_TORQUE_CAP', 0, 0.0], ['DEFAULT_CLOSURE_WARN_MM', 1, 0.000941619586], ['DEFAULT_CLOSURE_FAIL_MM', 2, 0.001883239171], ['DEFAULT_BURST_ROWS', 3, 0.002824858757], ['DEFAULT_MAX_SATURATION_PCT', 4, 0.003766478343], ['DEFAULT_STALE_GAP_FACTOR', 5, 0.004708097928], ['TORQUE_COLUMNS', 6, 0.005649717514], ['FROZEN_COLUMNS', 7, 0.0065913371], ['REQUIRED_COLUMNS', 8, 0.007532956685], ['DataError', 10, 0.009416195857], ['Exception', 11, 0.010357815443], ['dataclass', 12, 0.011299435028], ['SeedTriage', 13, 0.012241054614], ['seed', 14, 0.0131826742], ['int', 15, 0.014124293785], ['rows', 16, 0.015065913371], ['missed_pick', 18, 0.016949152542], ['Optional', 19, 0.017890772128], ['unsorted', 21, 0.019774011299], ['final_outside_box', 24, 0.022598870056], ['missing_events', 27, 0.025423728814], ['closure_max_mm', 30, 0.028248587571], ['float', 32, 0.030131826742], ['closure_warn_rows', 33, 0.031073446328], ['closure_breach_rows', 35, 0.032956685499], ['closure_breach_episodes', 37, 0.03483992467], ['saturated_rows', 39, 0.036723163842], ['saturation_pct', 41, 0.038606403013], ['saturation_max_run', 43, 0.040489642185], ['saturation_bursts', 45, 0.042372881356], ['stale_nonincreasing_t', 47, 0.044256120527], ['stale_gaps', 49, 0.046139359699], ['stale_frozen_rows', 51, 0.04802259887], ['anomalies', 53, 0.049905838041], ['list', 54, 0.050847457627], ['str', 55, 0.051789077213], ['field', 56, 0.052730696798], ['default_factory', 57, 0.053672316384], ['property', 59, 0.055555555556], ['stale_rows', 60, 0.056497175141], ['self', 61, 0.057438794727], ['frozen', 70, 0.065913370998], ['Thresholds', 71, 0.066854990584], ['torque_cap', 72, 0.067796610169], ['closure_warn_mm', 75, 0.070621468927], ['closure_fail_mm', 78, 0.073446327684], ['burst_rows', 81, 0.076271186441], ['max_saturation_pct', 84, 0.079096045198], ['stale_gap_factor', 87, 0.081920903955], ['validate', 90, 0.084745762712], ['name', 92, 0.086629001883], ['value', 93, 0.087570621469], ['isfinite', 104, 0.097928436911], ['math', 105, 0.098870056497], ['_parse_finite', 121, 0.113935969868], ['raw', 122, 0.114877589454], ['object', 123, 0.11581920904], ['path', 124, 0.116760828625], ['Path', 125, 0.117702448211], ['column', 126, 0.118644067797], ['row_number', 128, 0.120527306968], ['strip', 133, 0.125235404896], ['TypeError', 136, 0.128060263653], ['ValueError', 137, 0.129001883239], ['_runs', 152, 0.143126177024], ['flags', 153, 0.14406779661], ['Sequence', 154, 0.145009416196], ['bool', 155, 0.145951035782], ['lengths', 158, 0.148775894539], ['current', 161, 0.151600753296], ['flag', 162, 0.152542372881], ['append', 167, 0.15725047081], ['triage_result_json', 176, 0.165725047081], ['triage', 179, 0.168549905838], ['exists', 181, 0.170433145009], ['result', 183, 0.172316384181], ['loads', 184, 0.173258003766], ['json', 185, 0.174199623352], ['read_text', 186, 0.175141242938], ['encoding', 188, 0.177024482109], ['OSError', 189, 0.177966101695], ['UnicodeDecodeError', 190, 0.178907721281], ['JSONDecodeError', 191, 0.179849340866], ['exc', 195, 0.183615819209], ['isinstance', 196, 0.184557438795], ['dict', 198, 0.186440677966], ['key', 201, 0.189265536723], ['get', 203, 0.191148775895], ['cubes', 213, 0.200564971751], ['sorted_count', 214, 0.201506591337], ['verified', 215, 0.202448210923], ['max', 221, 0.208097928437], ['final', 229, 0.215630885122], ['sum', 237, 0.223163841808], ['entry', 238, 0.224105461394], ['values', 239, 0.225047080979], ['events', 246, 0.231638418079], ['len', 256, 0.241054613936], ['triage_control_log', 258, 0.242937853107], ['thresholds', 263, 0.247645951036], ['open', 269, 0.25329566855], ['newline', 271, 0.255178907721], ['handle', 273, 0.257062146893], ['reader', 274, 0.258003766478], ['DictReader', 275, 0.258945386064], ['csv', 276, 0.25988700565], ['fieldnames', 278, 0.261770244821], ['missing', 281, 0.264595103578], ['c', 282, 0.265536723164], ['join', 290, 0.273069679849], ['Error', 299, 0.281544256121], ['times', 307, 0.289077212806], ['closure', 310, 0.291902071563], ['saturated', 313, 0.29472693032], ['frozen_rows', 316, 0.297551789077], ['previous', 317, 0.298493408663], ['index', 320, 0.30131826742], ['row', 321, 0.302259887006], ['enumerate', 322, 0.303201506591], ['any', 342, 0.322033898305], ['abs', 343, 0.322975517891], ['all', 356, 0.335216572505], ['v', 381, 0.358757062147], ['breach', 386, 0.363465160075], ['saturation_runs', 401, 0.377589453861], ['r', 422, 0.39736346516], ['deltas', 427, 0.402071563089], ['b', 428, 0.403013182674], ['a', 429, 0.40395480226], ['zip', 432, 0.406779661017], ['d', 438, 0.412429378531], ['positive', 441, 0.415254237288], ['gap_limit', 447, 0.420903954802], ['median', 450, 0.423728813559], ['statistics', 451, 0.424670433145], ['classify', 463, 0.435969868173], ['triage_seed', 496, 0.467043314501], ['results_dir', 497, 0.467984934087], ['render_text', 520, 0.489642184557], ['results', 521, 0.490583804143], ['lines', 527, 0.496233521657], ['missed', 542, 0.510357815443], ['verdict', 548, 0.516007532957], ['bad', 598, 0.563088512241], ['map', 609, 0.573446327684], ['_write_fixture', 614, 0.578154425612], ['directory', 615, 0.579096045198], ['taus', 624, 0.587570621469], ['i', 640, 0.60263653484], ['range', 642, 0.604519774011], ['write_text', 650, 0.612052730697], ['dumps', 653, 0.614877589454], ['tuple', 665, 0.626177024482], ['t', 673, 0.633709981168], ['cl', 674, 0.634651600753], ['tau', 675, 0.635593220339], ['pose', 681, 0.641242937853], ['self_test', 699, 0.658192090395], ['checks', 701, 0.660075329567], ['check', 707, 0.665725047081], ['ok', 710, 0.668549905838], ['detail', 712, 0.670433145009], ['TemporaryDirectory', 721, 0.678907721281], ['tempfile', 722, 0.679849340866], ['tmp', 723, 0.680790960452], ['outcome', 727, 0.684557438795], ['kwargs', 728, 0.68549905838], ['clean', 736, 0.693032015066], ['warn_only', 744, 0.700564971751], ['burst', 778, 0.732580037665], ['isolated', 791, 0.744821092279], ['stale', 804, 0.757062146893], ['main', 835, 0.786252354049], ['failed', 861, 0.810734463277], ['print', 870, 0.819209039548], ['parse_seeds', 883, 0.831450094162], ['seeds', 888, 0.83615819209], ['part', 890, 0.838041431262], ['split', 892, 0.839924670433], ['argv', 903, 0.850282485876], ['parser', 908, 0.854990583804], ['ArgumentParser', 909, 0.85593220339], ['argparse', 910, 0.856873822976], ['description', 911, 0.857815442561], ['splitlines', 912, 0.858757062147], ['__doc__', 913, 0.859698681733], ['add_argument', 914, 0.860640301318], ['nargs', 916, 0.86252354049], ['default', 917, 0.863465160075], ['help', 918, 0.864406779661], ['type', 925, 0.870998116761], ['action', 961, 0.904896421846], ['args', 967, 0.91054613936], ['parse_args', 968, 0.911487758945], ['beside_script', 980, 0.922787193974], ['parent', 981, 0.923728813559], ['resolve', 983, 0.925612052731], ['__file__', 985, 0.927495291902], ['is_dir', 988, 0.930320150659], ['file', 1025, 0.96516007533], ['stderr', 1026, 0.966101694915], ['sys', 1027, 0.967043314501], ['payload', 1030, 0.969868173258], ['asdict', 1034, 0.973634651601], ['indent', 1049, 0.987758945386], ['__name__', 1059, 0.997175141243], ['exit', 1060, 0.998116760829]], 'singleton': [38, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values']], 'exactly_two': [40, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip']], 'eligible_ids': [129, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only']], 'first_gaps': [206, 5.145631067961, 2.0, 1, 50], 'half': [531, 141, 29, 43, 66, ['ArgumentParser', 'TemporaryDirectory', '__doc__', '__file__', '__name__', '_write_fixture', 'action', 'add_argument', 'argparse', 'args', 'argv', 'asdict', 'bad', 'beside_script', 'burst', 'check', 'checks', 'cl', 'clean', 'default', 'description', 'detail', 'directory', 'dumps', 'exit', 'failed', 'file', 'help', 'i', 'indent', 'is_dir', 'isolated', 'kwargs', 'main', 'map', 'missed', 'nargs', 'ok', 'outcome', 'parent', 'parse_args', 'parse_seeds', 'parser', 'part', 'payload', 'pose', 'print', 'range', 'resolve', 'seeds', 'self_test', 'split', 'splitlines', 'stale', 'stderr', 'sys', 't', 'tau', 'taus', 'tempfile', 'tmp', 'tuple', 'type', 'verdict', 'warn_only', 'write_text']], 'eligible_agg': [129, 0.300471539731, 0.191148775895, 0.0, 0.969868173258, [[74, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', 'anomalies', 'append', 'bool', 'burst_rows', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'dict', 'encoding', 'entry', 'events', 'exc', 'final', 'final_outside_box', 'float', 'frozen', 'get', 'int', 'isinstance', 'json', 'key', 'len', 'lengths', 'list', 'max', 'max_saturation_pct', 'missed_pick', 'missing_events', 'name', 'path', 'raw', 'result', 'row_number', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'seed', 'self', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'thresholds', 'torque_cap', 'triage', 'unsorted', 'value', 'verified']], [22, ['breach', 'c', 'closure', 'd', 'deltas', 'fieldnames', 'frozen_rows', 'join', 'lines', 'missing', 'positive', 'previous', 'r', 'reader', 'results', 'results_dir', 'row', 'saturated', 'saturation_runs', 'times', 'triage_seed', 'v']], [19, ['_write_fixture', 'bad', 'burst', 'check', 'checks', 'clean', 'detail', 'directory', 'i', 'isolated', 'missed', 'ok', 'outcome', 'pose', 'range', 'self_test', 'taus', 'tuple', 'warn_only']], [14, ['add_argument', 'args', 'beside_script', 'default', 'failed', 'help', 'main', 'parser', 'part', 'payload', 'print', 'seeds', 'stale', 'type']]], [['payload', 3, 0.969868173258], ['beside_script', 3, 0.922787193974], ['args', 12, 0.91054613936], ['type', 6, 0.870998116761], ['help', 4, 0.864406779661], ['default', 8, 0.863465160075], ['add_argument', 10, 0.860640301318], ['parser', 12, 0.854990583804], ['part', 3, 0.838041431262], ['seeds', 4, 0.83615819209]], [['DEFAULT_TORQUE_CAP', 3, 0.0], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.000941619586], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.001883239171], ['DEFAULT_BURST_ROWS', 3, 0.002824858757], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.003766478343], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.004708097928], ['TORQUE_COLUMNS', 3, 0.005649717514], ['DataError', 16, 0.009416195857], ['SeedTriage', 9, 0.012241054614], ['seed', 14, 0.0131826742]]], 'above': [62, ['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified']], 'equal': [0, []], 'below': [145, ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']], 'shares': [0.032925682032, 0.13640639699, 0.222953904045], 'top10': [['r', 35], ['triage', 31], ['int', 29], ['str', 26], ['thresholds', 24], ['anomalies', 22], ['float', 20], ['path', 19], ['DataError', 16], ['append', 15]], 'bottom10': [['ArgumentParser', 1], ['DictReader', 1], ['Error', 1], ['Exception', 1], ['JSONDecodeError', 1], ['TemporaryDirectory', 1], ['TypeError', 1], ['__doc__', 1], ['__file__', 1], ['__name__', 1]], 'fof': [[1, 38], [2, 40], [3, 27], [4, 23], [5, 17], [6, 8], [7, 18], [8, 5], [9, 7], [10, 3], [11, 1], [12, 3], [13, 2], [14, 5], [15, 1], [16, 1], [19, 1], [20, 1], [22, 1], [24, 1], [26, 1], [29, 1], [31, 1], [35, 1]]}
class TestIdentifierHeaps(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = profile(TARGET.read_text(encoding="utf-8"))
    def test_totals_and_anchors(self):
        for k in ("total","distinct","max_freq","max_ids","min_freq","min_ids","mu","median","pop_std"):
            self.assertEqual(self.p[k], EXPECTED[k], k)
        hits=[]
        for md in ROOT.rglob("*.md"):
            if ".git" in md.parts: continue
            try: txt=md.read_text(encoding="utf-8",errors="ignore")
            except OSError: continue
            if "identifier-heaps" in txt: hits.append(str(md.relative_to(ROOT)))
        self.assertEqual(sorted(hits), [])
    def test_checkpoints_and_heaps_fit(self):
        self.assertEqual(self.p["checkpoints"], EXPECTED["checkpoints"])
        self.assertEqual(self.p["heaps_beta_lnK_K_R2_pred_ratio"], EXPECTED["heaps_beta_lnK_K_R2_pred_ratio"])
    def test_first_occurrence_and_half(self):
        for k in ("first","singleton","exactly_two","eligible_ids","first_gaps","half"):
            self.assertEqual(self.p[k], EXPECTED[k], k)
    def test_eligible_aggregate(self):
        self.assertEqual(self.p["eligible_agg"], EXPECTED["eligible_agg"])
    def test_frequency_lists(self):
        for k in ("above","equal","below","shares","top10","bottom10","fof"):
            self.assertEqual(self.p[k], EXPECTED[k], k)
if __name__ == "__main__":
    unittest.main()
