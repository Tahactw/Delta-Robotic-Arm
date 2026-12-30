"""Identifier-heaps vocabulary-growth profile parity (static, stdlib only).

Issue #5329: pin identifier-heaps profile of gazebo-dynamic/scripts/hw_interface_check.py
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
TARGET = Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
EXPECTED = {'total': 200, 'distinct': 59, 'max_freq': 16, 'max_ids': ['get'], 'min_freq': 1, 'min_ids': ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'], 'mu': 3.389830508475, 'median': 2.0, 'pop_std': 3.025411859636, 'checkpoints': [[1, 1, 1.0, 0.016949152542, 0, 0.0], [2, 2, 1.0, 0.033898305085, 1, 1.0], [3, 3, 1.0, 0.050847457627, 1, 1.0], [5, 5, 1.0, 0.084745762712, 2, 1.0], [10, 9, 0.9, 0.152542372881, 4, 0.8], [25, 15, 0.6, 0.254237288136, 6, 0.4], [50, 16, 0.32, 0.271186440678, 1, 0.04], [75, 18, 0.24, 0.305084745763, 2, 0.08], [100, 29, 0.29, 0.491525423729, 11, 0.44], [125, 36, 0.288, 0.610169491525, 7, 0.28], [150, 49, 0.326666666667, 0.830508474576, 13, 0.52], [175, 54, 0.308571428571, 0.915254237288, 5, 0.2], [200, 59, 0.295, 1.0, 5, 0.2]], 'heaps_beta_lnK_K_R2_pred_ratio': [0.630705116931, 0.566163408155, 1.761495929805, 0.895898376871, 49.791250825647, 1.184947134721], 'first': [['EXPECTED', 0, 0.0], ['PID', 1, 0.005025125628], ['REQUIRED_SIGNALS', 2, 0.010050251256], ['check', 3, 0.015075376884], ['contract', 4, 0.020100502513], ['errors', 5, 0.025125628141], ['names', 6, 0.030150753769], ['get', 7, 0.035175879397], ['s', 8, 0.040201005025], ['missing', 12, 0.060301507538], ['append', 16, 0.08040201005], ['sorted', 18, 0.090452261307], ['limits', 20, 0.100502512563], ['key', 23, 0.115577889447], ['want', 24, 0.120603015075], ['items', 25, 0.125628140704], ['freeze', 55, 0.276381909548], ['suction', 63, 0.316582914573], ['cols', 76, 0.381909547739], ['len', 79, 0.396984924623], ['i', 82, 0.412060301508], ['range', 84, 0.422110552764], ['walk', 87, 0.437185929648], ['v', 88, 0.442211055276], ['path', 89, 0.447236180905], ['isinstance', 90, 0.452261306533], ['float', 92, 0.462311557789], ['isfinite', 93, 0.467336683417], ['math', 94, 0.472361809045], ['dict', 101, 0.507537688442], ['k', 102, 0.51256281407], ['x', 103, 0.517587939698], ['list', 112, 0.562814070352], ['enumerate', 115, 0.577889447236], ['text', 123, 0.618090452261], ['dumps', 124, 0.623115577889], ['json', 125, 0.628140703518], ['ensure_ascii', 127, 0.638190954774], ['count', 128, 0.643216080402], ['self_test', 133, 0.668341708543], ['good', 134, 0.673366834171], ['loads', 135, 0.678391959799], ['read_text', 137, 0.688442211055], ['parent', 138, 0.693467336683], ['resolve', 140, 0.70351758794], ['Path', 141, 0.708542713568], ['__file__', 142, 0.713567839196], ['exists', 143, 0.718592964824], ['bad', 149, 0.748743718593], ['print', 157, 0.788944723618], ['main', 158, 0.793969849246], ['argv', 159, 0.798994974874], ['args', 160, 0.804020100503], ['sys', 164, 0.824120603015], ['file', 180, 0.904522613065], ['stderr', 181, 0.909547738693], ['e', 189, 0.949748743719], ['__name__', 196, 0.984924623116], ['exit', 197, 0.989949748744]], 'singleton': [16, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr']], 'exactly_two': [14, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text']], 'eligible_ids': [29, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x']], 'first_gaps': [58, 3.396551724138, 1.0, 1, 30], 'half': [100, 29, 8, 9, 30, ['Path', '__file__', '__name__', 'args', 'argv', 'bad', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'good', 'json', 'k', 'list', 'loads', 'main', 'parent', 'print', 'read_text', 'resolve', 'self_test', 'stderr', 'sys', 'text', 'x']], 'eligible_agg': [29, 0.40408941258, 0.437185929648, 0.015075376884, 0.824120603015, [[10, ['append', 'check', 'contract', 'errors', 'get', 'items', 'key', 'limits', 'missing', 'want']], [8, ['cols', 'freeze', 'i', 'isinstance', 'path', 'suction', 'v', 'walk']], [7, ['Path', '__file__', 'good', 'json', 'parent', 'resolve', 'x']], [4, ['args', 'argv', 'print', 'sys']]], [['sys', 3, 0.824120603015], ['args', 4, 0.804020100503], ['argv', 4, 0.798994974874], ['print', 4, 0.788944723618], ['__file__', 3, 0.713567839196], ['Path', 4, 0.708542713568], ['resolve', 3, 0.70351758794], ['parent', 6, 0.693467336683], ['good', 4, 0.673366834171], ['json', 3, 0.628140703518]], [['check', 5, 0.015075376884], ['contract', 6, 0.020100502513], ['errors', 15, 0.025125628141], ['get', 16, 0.035175879397], ['missing', 3, 0.060301507538], ['append', 9, 0.08040201005], ['limits', 7, 0.100502512563], ['key', 8, 0.115577889447], ['want', 6, 0.120603015075], ['items', 3, 0.125628140704]]], 'above': [20, ['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x']], 'equal': [0, []], 'below': [39, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']], 'shares': [0.08, 0.28, 0.44], 'top10': [['get', 16], ['errors', 15], ['append', 9], ['key', 8], ['path', 8], ['limits', 7], ['v', 7], ['contract', 6], ['parent', 6], ['want', 6]], 'bottom10': [['__name__', 1], ['count', 1], ['dict', 1], ['dumps', 1], ['ensure_ascii', 1], ['enumerate', 1], ['exit', 1], ['file', 1], ['float', 1], ['isfinite', 1]], 'fof': [[1, 16], [2, 14], [3, 9], [4, 9], [5, 1], [6, 3], [7, 2], [8, 2], [9, 1], [15, 1], [16, 1]]}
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
