"""Identifier-heaps vocabulary-growth profile parity (static, stdlib only).

Issue #5330: pin identifier-heaps profile of gazebo-dynamic/scripts/kinematics.py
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
TARGET = Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
EXPECTED = {'total': 201, 'distinct': 58, 'max_freq': 26, 'max_ids': ['np'], 'min_freq': 1, 'min_ids': ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'], 'mu': 3.465517241379, 'median': 3.0, 'pop_std': 3.792985891595, 'checkpoints': [[1, 1, 1.0, 0.01724137931, 0, 0.0], [2, 2, 1.0, 0.034482758621, 1, 1.0], [3, 3, 1.0, 0.051724137931, 1, 1.0], [5, 5, 1.0, 0.086206896552, 2, 1.0], [10, 10, 1.0, 0.172413793103, 5, 1.0], [25, 17, 0.68, 0.293103448276, 7, 0.466666666667], [26, 18, 0.692307692308, 0.310344827586, 1, 1.0], [50, 26, 0.52, 0.448275862069, 8, 0.333333333333], [51, 27, 0.529411764706, 0.465517241379, 1, 1.0], [76, 34, 0.447368421053, 0.586206896552, 7, 0.28], [100, 38, 0.38, 0.655172413793, 4, 0.166666666667], [101, 38, 0.376237623762, 0.655172413793, 0, 0.0], [126, 43, 0.34126984127, 0.741379310345, 5, 0.2], [151, 49, 0.324503311258, 0.844827586207, 6, 0.24], [176, 56, 0.318181818182, 0.965517241379, 7, 0.28], [201, 58, 0.28855721393, 1.0, 2, 0.08]], 'heaps_beta_lnK_K_R2_pred_ratio': [0.583624738574, 0.97053024588, 2.639343589444, 0.99805885126, 58.303969960857, 0.994786462036], 'first': [['Rb', 0, 0.0], ['Rp', 1, 0.005], ['L1', 2, 0.01], ['L2', 3, 0.015], ['ZB', 4, 0.02], ['PHIS', 5, 0.025], ['deg2rad', 6, 0.03], ['np', 7, 0.035], ['ik', 8, 0.04], ['p', 9, 0.045], ['asarray', 11, 0.055], ['float', 14, 0.07], ['shape', 15, 0.075], ['all', 17, 0.085], ['isfinite', 19, 0.095], ['ValueError', 22, 0.11], ['qs', 24, 0.12], ['elbows', 25, 0.125], ['phi', 26, 0.13], ['u', 28, 0.14], ['array', 29, 0.145], ['cos', 31, 0.155], ['sin', 34, 0.17], ['S', 37, 0.185], ['A', 43, 0.215], ['d', 47, 0.235], ['du', 50, 0.25], ['dz', 51, 0.255], ['t', 55, 0.275], ['dt', 64, 0.32], ['abs', 67, 0.335], ['L2e', 72, 0.36], ['sqrt', 73, 0.365], ['max', 75, 0.375], ['c', 78, 0.39], ['r2', 84, 0.42], ['h2', 90, 0.45], ['h', 99, 0.495], ['base', 103, 0.515], ['perp', 110, 0.55], ['cands', 117, 0.585], ['e', 122, 0.61], ['key', 125, 0.625], ['v', 126, 0.63], ['a', 128, 0.64], ['negb', 129, 0.645], ['b', 131, 0.655], ['append', 133, 0.665], ['arctan2', 135, 0.675], ['__name__', 161, 0.805], ['q', 163, 0.815], ['print', 167, 0.835], ['round', 169, 0.845], ['rad2deg', 170, 0.85], ['i', 173, 0.865], ['enumerate', 175, 0.875], ['norm', 195, 0.975], ['linalg', 196, 0.98]], 'singleton': [12, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape']], 'exactly_two': [16, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v']], 'eligible_ids': [30, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u']], 'first_gaps': [57, 3.438596491228, 2.0, 1, 26], 'half': [100, 38, 12, 12, 20, ['__name__', 'a', 'append', 'arctan2', 'b', 'base', 'cands', 'e', 'enumerate', 'i', 'key', 'linalg', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'v']], 'eligible_agg': [30, 0.272, 0.2, 0.005, 0.865, [[17, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'array', 'cos', 'd', 'elbows', 'np', 'p', 'phi', 'qs', 'sin', 'u']], [7, ['c', 'dt', 'du', 'dz', 'h2', 'max', 'r2']], [5, ['a', 'b', 'base', 'e', 'perp']], [1, ['i']]], [['i', 3, 0.865], ['b', 3, 0.655], ['a', 3, 0.64], ['e', 4, 0.61], ['perp', 3, 0.55], ['base', 3, 0.515], ['h2', 5, 0.45], ['r2', 5, 0.42], ['c', 3, 0.39], ['max', 3, 0.375]], [['Rp', 3, 0.005], ['L1', 4, 0.01], ['L2', 3, 0.015], ['PHIS', 3, 0.025], ['np', 26, 0.035], ['p', 15, 0.045], ['ValueError', 5, 0.11], ['qs', 6, 0.12], ['elbows', 3, 0.125], ['phi', 8, 0.13]]], 'above': [15, ['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u']], 'equal': [0, []], 'below': [43, ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']], 'shares': [0.129353233831, 0.323383084577, 0.452736318408], 'top10': [['np', 26], ['p', 15], ['array', 9], ['phi', 8], ['u', 7], ['qs', 6], ['ValueError', 5], ['du', 5], ['dz', 5], ['h2', 5]], 'bottom10': [['__name__', 1], ['abs', 1], ['arctan2', 1], ['asarray', 1], ['deg2rad', 1], ['enumerate', 1], ['float', 1], ['key', 1], ['linalg', 1], ['norm', 1]], 'fof': [[1, 12], [2, 16], [3, 15], [4, 4], [5, 5], [6, 1], [7, 1], [8, 1], [9, 1], [15, 1], [26, 1]]}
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
