"""Identifier-fisher parity for hw_interface_check.py (Issue #5449, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp.
Fisher alpha solves V=alpha*ln(1+N/alpha) by 200-iteration bisection
on [1e-12,1e12] if 0<V<N else 0.0; pin alpha,alpha/N,alpha/V,V_hat,
residual,x=N/(N+alpha),1-x,-ln(1-x),V/alpha.
Log-series spectrum k=1..10 and f_i>10: V_k,type share,token share,
E_k=alpha*x**k/k (aggregated expected V_hat-sum E_1..10),diff,ratio,
chi contribution; total chi. Coverage C=1-V1/N, unseen V1/N, Chao1,
bias-corrected Chao1, unseen estimates and ratios.
Eligible f_i>=3: per-id [id,f_i,E_f,V_f,ratio,tail T_i,tail share,
-log10(tail share)], T_i=sum_{k=f_i}^{10000} alpha*x**k/k stopping
when a term <1e-15; aggregate count + mean/median/min/max of tail
share and -log10 over rounded per-id values; tail-share bands
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf); top/bottom-10 eligible
by tail share.
Zero identifier-fisher anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
MD_ANCHORS = []

def _profile(seq, freq):
    total=len(seq); n=len(freq)
    def r(x):
        v=round(x,12); return 0.0 if v==0 else v
    def q(vals,p):
        if not vals: return 0.0
        s=sorted(vals); h=(len(s)-1)*p
        lo,hi=math.floor(h),math.ceil(h)
        return s[lo]+(h-lo)*(s[hi]-s[lo])
    def mean(vals): return sum(vals)/len(vals) if vals else 0.0
    def pstd(vals,m=None):
        if not vals: return 0.0
        m=mean(vals) if m is None else m
        return math.sqrt(sum((v-m)**2 for v in vals)/len(vals))
    def agg4(vals):
        if not vals: return [0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(min(vals)),r(max(vals))]
    V1=sum(1 for f in freq.values() if f==1)
    V2=sum(1 for f in freq.values() if f==2)
    if 0<n<total:
        lo,hi=1e-12,1e12
        for _ in range(200):
            mid=(lo+hi)/2
            if mid*math.log(1+total/mid)<n: lo=mid
            else: hi=mid
        alpha=(lo+hi)/2
    else:
        alpha=0.0
    vhat=alpha*math.log(1+total/alpha) if alpha else 0.0
    x=total/(total+alpha) if (total+alpha) else 0.0
    fisher=[r(alpha),r(alpha/total) if total else 0.0,r(alpha/n) if n else 0.0,
            r(vhat),r(n-vhat),r(x),r(1-x),
            r(-math.log(1-x)) if 0<=x<1 else 0.0,
            r(n/alpha) if alpha else 0.0]
    spectrum=[]; chi_total=0.0; e_sum=0.0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        ek=alpha*(x**k)/k if alpha else 0.0
        e_sum+=ek
        chi=(vk-ek)**2/ek if ek else 0.0
        chi_total+=chi
        spectrum.append([k,vk,r(vk/n) if n else 0.0,r(k*vk/total) if total else 0.0,
                         r(ek),r(vk-ek),r(vk/ek) if ek else 0.0,r(chi)])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    e_gt=vhat-e_sum
    chi_gt=(vk_gt-e_gt)**2/e_gt if e_gt else 0.0
    chi_total+=chi_gt
    spectrum.append([">10",vk_gt,r(vk_gt/n) if n else 0.0,
                     r(tok_gt/total) if total else 0.0,r(e_gt),r(vk_gt-e_gt),
                     r(vk_gt/e_gt) if e_gt else 0.0,r(chi_gt)])
    chao1=n+V1**2/(2*V2) if V2 else 0.0
    chao1_bc=n+V1*(V1-1)/(2*(V2+1))
    coverage=[r(1-V1/total) if total else 0.0,r(V1/total) if total else 0.0,
              r(chao1),r(chao1_bc),r(chao1-n),r(chao1_bc-n),
              r(chao1/n) if n else 0.0,r(chao1_bc/n) if n else 0.0]
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        ef=alpha*(x**f)/f if alpha else 0.0
        vf=sum(1 for g in freq.values() if g==f)
        tail=0.0
        if alpha:
            for k in range(f,10001):
                term=alpha*(x**k)/k
                tail+=term
                if term<1e-15: break
        share=tail/n if n else 0.0
        per_id.append([v,f,r(ef),vf,r(vf/ef) if ef else 0.0,r(tail),r(share),
                       r(-math.log10(share)) if share>0 else 0.0])
    tails=[p[6] for p in per_id]; negs=[p[7] for p in per_id]
    agg=[len(per_id),agg4(tails),agg4(negs)]
    bands=[sorted(p[0] for p in per_id if p[6]<0.001),
           sorted(p[0] for p in per_id if 0.001<=p[6]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[6]<0.05),
           sorted(p[0] for p in per_id if p[6]>=0.05)]
    top_elig=[[p[0],p[1],p[6],p[7]] for p in sorted(per_id,key=lambda p:(-p[6],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[6],p[7]] for p in sorted(per_id,key=lambda p:(p[6],p[0]))[:10]]
    ttr=r(n/total) if total else 0.0
    if n==0 or total==0:
        return (fisher,spectrum,r(chi_total),coverage,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    mu=total/n; fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (fisher,spectrum,r(chi_total),coverage,per_id,singletons,exactly_two,
            eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
            agg,bands,[len(b) for b in bands],top_elig,bot_elig,
            ttr,r(mu),r(q(fs,0.5)),r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


def _ids():
    tree=ast.parse(TARGET.read_text()); out=[]
    for idx,node in enumerate(ast.walk(tree)):
        v=None
        if isinstance(node,ast.Name): v=node.id
        elif isinstance(node,ast.arg): v=node.arg
        elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): v=node.name
        elif isinstance(node,ast.Attribute): v=node.attr
        elif isinstance(node,ast.keyword) and node.arg is not None: v=node.arg
        if v is not None:
            out.append((getattr(node,"lineno",0),getattr(node,"col_offset",0),idx,v))
    return [v for _,_,_,v in sorted(out)]


class TestHwInterfaceCheckIdentFisher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.fisher,cls.spectrum,cls.chi_total,cls.coverage,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.ttr, 0.295)
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_fisher(self):
        self.assertEqual(self.fisher, [28.230152436944, 0.141150762185, 0.478477159948, 59.0, 0.0, 0.876308401254, 0.123691598746, 2.089963918253, 2.089963918253])

    def test_spectrum_coverage(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 24.738319749178, -8.738319749178, 0.646769876136, 3.086637767362], [2, 14, 0.237288135593, 0.14, 10.839198714558, 3.160801285442, 1.291608389945, 0.921716173783], [3, 9, 0.152542372881, 0.135, 6.33232059762, 2.66767940238, 1.42127990225, 1.123839717869], [4, 9, 0.152542372881, 0.18, 4.161799304346, 4.838200695654, 2.16252619164, 5.62453502911], [5, 1, 0.016949152542, 0.025, 2.917615755786, -1.917615755786, 0.342745612755, 1.260361368541], [6, 3, 0.050847457627, 0.09, 2.130609332022, 0.869390667978, 1.40804790203, 0.354753038113], [7, 2, 0.033898305085, 0.07, 1.600346449235, 0.399653550765, 1.249729395129, 0.099805239494], [8, 2, 0.033898305085, 0.08, 1.227097408584, 0.772902591416, 1.629862459173, 0.48682232693], [9, 1, 0.016949152542, 0.045, 0.955836238489, 0.044163761511, 1.046204317992, 0.002040556481], [10, 0, 0.0, 0.0, 0.75384659341, -0.75384659341, 0.0, 0.75384659341], ['>10', 2, 0.033898305085, 0.155, 3.343009856771, -1.343009856771, 0.598263267441, 0.539536391654]])
        self.assertEqual(self.chi_total, 14.253894202745)
        self.assertEqual(self.coverage, [0.92, 0.08, 68.142857142857, 67.0, 9.142857142857, 8.0, 1.154963680387, 1.135593220339])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['__file__', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['append', 9, 0.955836238489, 1, 1.046204317992, 5.05269268867, 0.08563885913, 1.067329126955], ['args', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['argv', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['check', 5, 2.917615755786, 1, 0.342745612755, 12.928361634298, 0.219124773463, 0.659308519884], ['cols', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['contract', 6, 2.130609332022, 3, 1.40804790203, 10.010745878512, 0.169673658958, 0.770385574637], ['errors', 15, 0.25970277741, 1, 3.850555662021, 1.552303662632, 0.02631023157, 1.579875329446], ['freeze', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['get', 16, 0.213355992819, 1, 4.687002163787, 1.292600885222, 0.02190848958, 1.659387562634], ['good', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['i', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['isinstance', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['items', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['json', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['key', 8, 1.227097408584, 2, 1.629862459173, 6.279790097254, 0.106437120292, 0.972906884008], ['limits', 7, 1.600346449235, 2, 1.249729395129, 7.88013654649, 0.133561636381, 0.874318268661], ['missing', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['parent', 6, 2.130609332022, 3, 1.40804790203, 10.010745878512, 0.169673658958, 0.770385574637], ['path', 8, 1.227097408584, 2, 1.629862459173, 6.279790097254, 0.106437120292, 0.972906884008], ['print', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['resolve', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['suction', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['sys', 3, 6.33232059762, 9, 1.42127990225, 23.422481536264, 0.396991212479, 0.401219106371], ['v', 7, 1.600346449235, 2, 1.249729395129, 7.88013654649, 0.133561636381, 0.874318268661], ['walk', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136], ['want', 6, 2.130609332022, 3, 1.40804790203, 10.010745878512, 0.169673658958, 0.770385574637], ['x', 4, 4.161799304346, 9, 2.16252619164, 17.090160938644, 0.289663744723, 0.538105859136]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.259375705475, 0.289663744723, 0.02190848958, 0.396991212479], [0.669842491646, 0.538105859136, 0.401219106371, 1.659387562634]])
        self.assertEqual(self.bands, [[], [], ['errors', 'get'], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x']])
        self.assertEqual(self.band_counts, [0, 0, 2, 27])
        self.assertEqual(self.top_elig, [['__file__', 3, 0.396991212479, 0.401219106371], ['cols', 3, 0.396991212479, 0.401219106371], ['freeze', 3, 0.396991212479, 0.401219106371], ['isinstance', 3, 0.396991212479, 0.401219106371], ['items', 3, 0.396991212479, 0.401219106371], ['json', 3, 0.396991212479, 0.401219106371], ['missing', 3, 0.396991212479, 0.401219106371], ['resolve', 3, 0.396991212479, 0.401219106371], ['sys', 3, 0.396991212479, 0.401219106371], ['Path', 4, 0.289663744723, 0.538105859136]])
        self.assertEqual(self.bot_elig, [['get', 16, 0.02190848958, 1.659387562634], ['errors', 15, 0.02631023157, 1.579875329446], ['append', 9, 0.08563885913, 1.067329126955], ['key', 8, 0.106437120292, 0.972906884008], ['path', 8, 0.106437120292, 0.972906884008], ['limits', 7, 0.133561636381, 0.874318268661], ['v', 7, 0.133561636381, 0.874318268661], ['contract', 6, 0.169673658958, 0.770385574637], ['parent', 6, 0.169673658958, 0.770385574637], ['want', 6, 0.169673658958, 0.770385574637]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-fisher" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

