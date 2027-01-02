"""Identifier-fisher parity for kinematics.py (Issue #5450, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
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


class TestKinematicsIdentFisher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.fisher,cls.spectrum,cls.chi_total,cls.coverage,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.ttr, 0.28855721393)
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])

    def test_fisher(self):
        self.assertEqual(self.fisher, [27.316872032825, 0.135904835984, 0.47098055229, 58.0, 0.0, 0.88035543852, 0.11964456148, 2.123229919235, 2.123229919235])

    def test_spectrum_coverage(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 24.048556857455, -12.048556857455, 0.498990441345, 6.036442153589], [2, 16, 0.275862068966, 0.1592039801, 10.585638909011, 5.414361090989, 1.511481747822, 2.769346874157], [3, 15, 0.258620689655, 0.223880597015, 6.212749855838, 8.787250144162, 2.414389819011, 12.428597141007], [4, 4, 0.068965517241, 0.07960199005, 4.102071092814, -0.102071092814, 0.97511718093, 0.002539816535], [5, 5, 0.086206896552, 0.124378109453, 2.889024476604, 2.110975523396, 1.730688002297, 1.542464488087], [6, 1, 0.01724137931, 0.029850746269, 2.119473674997, -1.119473674997, 0.471815249133, 0.59128892413], [7, 1, 0.01724137931, 0.034825870647, 1.599334437072, -0.599334437072, 0.625260093712, 0.224594530784], [8, 1, 0.01724137931, 0.039800995025, 1.231984923478, -0.231984923478, 0.811698244794, 0.043683168272], [9, 1, 0.01724137931, 0.044776119403, 0.964075224496, 0.035924775504, 1.037263456825, 0.001338681321], [10, 0, 0.0, 0.0, 0.763855980325, -0.763855980325, 0.0, 0.763855980325], ['>10', 2, 0.034482758621, 0.203980099502, 3.483234567909, -1.483234567909, 0.57417895953, 0.631592486969]])
        self.assertEqual(self.chi_total, 25.035744245175)
        self.assertEqual(self.coverage, [0.940298507463, 0.059701492537, 62.5, 61.882352941176, 4.5, 3.882352941176, 1.077586206897, 1.066937119675])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 4.102071092814, 4, 0.97511718093, 17.153054377696, 0.295742316857, 0.529086529168], ['L1', 4, 4.102071092814, 4, 0.97511718093, 17.153054377696, 0.295742316857, 0.529086529168], ['L2', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['PHIS', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['Rp', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['S', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['ValueError', 5, 2.889024476604, 5, 1.730688002297, 13.050983284881, 0.225016953188, 0.647784760118], ['a', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['array', 9, 0.964075224496, 1, 1.037263456825, 5.211165772731, 0.089847685737, 1.046493104807], ['b', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['base', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['c', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['cos', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['d', 4, 4.102071092814, 4, 0.97511718093, 17.153054377696, 0.295742316857, 0.529086529168], ['dt', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['du', 5, 2.889024476604, 5, 1.730688002297, 13.050983284881, 0.225016953188, 0.647784760118], ['dz', 5, 2.889024476604, 5, 1.730688002297, 13.050983284881, 0.225016953188, 0.647784760118], ['e', 4, 4.102071092814, 4, 0.97511718093, 17.153054377696, 0.295742316857, 0.529086529168], ['elbows', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['h2', 5, 2.889024476604, 5, 1.730688002297, 13.050983284881, 0.225016953188, 0.647784760118], ['i', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['max', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['np', 26, 0.038244321378, 1, 26.147672751435, 0.259851121116, 0.004480191743, 2.348703398655], ['p', 15, 0.269283957683, 1, 3.71355207567, 1.64992761079, 0.028447027772, 1.545963103243], ['perp', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['phi', 8, 1.231984923478, 1, 0.811698244794, 6.443150696208, 0.111088805107, 0.954329704562], ['qs', 6, 2.119473674997, 1, 0.471815249133, 10.161958808277, 0.17520618635, 0.756450563407], ['r2', 5, 2.889024476604, 5, 1.730688002297, 13.050983284881, 0.225016953188, 0.647784760118], ['sin', 3, 6.212749855838, 15, 2.414389819011, 23.365804233534, 0.402858693682, 0.394847259854], ['u', 7, 1.599334437072, 1, 0.625260093712, 8.04248513328, 0.138663536781, 0.858037726792]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.296622262403, 0.349300505269, 0.004480191743, 0.402858693682], [0.626265213885, 0.461966894511, 0.394847259854, 2.348703398655]])
        self.assertEqual(self.bands, [[], ['np'], ['p'], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u']])
        self.assertEqual(self.band_counts, [0, 1, 1, 28])
        self.assertEqual(self.top_elig, [['L2', 3, 0.402858693682, 0.394847259854], ['PHIS', 3, 0.402858693682, 0.394847259854], ['Rp', 3, 0.402858693682, 0.394847259854], ['S', 3, 0.402858693682, 0.394847259854], ['a', 3, 0.402858693682, 0.394847259854], ['b', 3, 0.402858693682, 0.394847259854], ['base', 3, 0.402858693682, 0.394847259854], ['c', 3, 0.402858693682, 0.394847259854], ['cos', 3, 0.402858693682, 0.394847259854], ['dt', 3, 0.402858693682, 0.394847259854]])
        self.assertEqual(self.bot_elig, [['np', 26, 0.004480191743, 2.348703398655], ['p', 15, 0.028447027772, 1.545963103243], ['array', 9, 0.089847685737, 1.046493104807], ['phi', 8, 0.111088805107, 0.954329704562], ['u', 7, 0.138663536781, 0.858037726792], ['qs', 6, 0.17520618635, 0.756450563407], ['ValueError', 5, 0.225016953188, 0.647784760118], ['du', 5, 0.225016953188, 0.647784760118], ['dz', 5, 0.225016953188, 0.647784760118], ['h2', 5, 0.225016953188, 0.647784760118]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-fisher" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

