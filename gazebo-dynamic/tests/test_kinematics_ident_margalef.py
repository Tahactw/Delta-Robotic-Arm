"""Identifier-margalef parity for kinematics.py (Issue #5480, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [D_Mg=(V-1)/ln(N),(V-1)/log10(N),(V-1)/log2(N),Gleason V/ln(N),
Menhinick V/sqrt(N),TTR V/N,ln(N),log10(N),log2(N),sqrt(N),V1/V,V2/V,
(V-V1)/V,V1/N,2*V2/N]. Pairs: differences then ratios for ordered pairs
(D_Mg,D_Mn),(D_Mg,Gleason),(D_Mg,TTR),(D_Mn,Gleason),(D_Mn,TTR),
(Gleason,TTR).
Sensitivity [dD_Mg/dV=1/ln(N),dD_Mg/dN=-(V-1)/(N*ln(N)**2),
elasticity V/(V-1),elasticity -1/ln(N),one-token FD D_Mg(N+1,V)-D_Mg,
one-type FD D_Mg(N,V+1)-D_Mg,FD_token/FD_type,FD_token-FD_type].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,D_occ=(V-1)/ln(N-1),delta_occ,
ratio_occ,D_type=(V-2)/ln(N-f_i),delta_type,ratio_type]; aggregate
count + mean/median/min/max of rounded delta_type and ratio_type;
delta_type bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,inf);
top/bottom-10 eligible by delta_type.
Zero identifier-margalef anchors in repo Markdown (code search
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
    def div(a,b): return a/b if b else 0.0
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
    lnN=math.log(total) if total>0 else 0.0
    log10N=math.log10(total) if total>0 else 0.0
    log2N=math.log2(total) if total>0 else 0.0
    sqrtN=math.sqrt(total) if total>0 else 0.0
    d_mg=div(n-1,lnN) if lnN>0 else 0.0
    d_mg10=div(n-1,log10N) if log10N>0 else 0.0
    d_mg2=div(n-1,log2N) if log2N>0 else 0.0
    gleason=div(n,lnN) if lnN>0 else 0.0
    d_mn=div(n,sqrtN)
    ttr_v=div(n,total)
    indices=[r(d_mg),r(d_mg10),r(d_mg2),r(gleason),r(d_mn),r(ttr_v),
             r(lnN),r(log10N),r(log2N),r(sqrtN),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),
             r(div(V1,total)),r(div(2*V2,total))]
    vals=[d_mg,d_mn,gleason,ttr_v]
    pairs=[r(vals[i]-vals[j]) for i in range(4) for j in range(i+1,4)]
    pairs+=[r(div(vals[i],vals[j])) for i in range(4) for j in range(i+1,4)]
    d_dv=div(1,lnN) if lnN>0 else 0.0
    d_dn=-(n-1)/(total*lnN**2) if total>0 and lnN>0 else 0.0
    elast_v=div(n,n-1) if n>1 else 0.0
    elast_n=div(-1,lnN) if lnN>0 else 0.0
    def mg(nn,vv):
        return (vv-1)/math.log(nn) if nn>1 else 0.0
    fd_token=mg(total+1,n)-d_mg if total>0 else 0.0
    fd_type=mg(total,n+1)-d_mg if total>1 else 0.0
    sensitivity=[r(d_dv),r(d_dn),r(elast_v),r(elast_n),r(fd_token),r(fd_type),
                 r(div(fd_token,fd_type)),r(fd_token-fd_type)]
    spectrum=[]; cum_type=0; cum_tok=0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        cum_type+=vk; cum_tok+=k*vk
        spectrum.append([k,vk,r(div(vk,n)),r(div(k*vk,total)),
                         r(div(cum_type,n)),r(div(cum_tok,total))])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",vk_gt,r(div(vk_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+vk_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    d_occ=mg(total-1,n) if total>2 else 0.0
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        d_type=mg(total-f,n-1) if total-f>1 else 0.0
        per_id.append([v,f,r(div(f,total)),r(d_occ),r(d_occ-d_mg),
                       r(div(d_occ,d_mg)),r(d_type),r(d_type-d_mg),
                       r(div(d_type,d_mg))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
    ttr=r(ttr_v)
    if n==0 or total==0:
        return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    mu=total/n; fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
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


class TestKinematicsIdentMargalef(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.pairs,cls.sensitivity,cls.spectrum,cls.per_id,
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

    def test_indices_pairs_sensitivity(self):
        self.assertEqual(self.indices, [10.748014867744, 24.748218813746, 7.449956202193, 10.936576532091, 4.09100457198, 0.28855721393, 5.303304908059, 2.30319605742, 7.651051691179, 14.177446878758, 0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801])
        self.assertEqual(self.pairs, [6.657010295764, -0.188561664346, 10.459457653814, -6.845571960111, 3.80244735805, 10.64801931816, 2.62723120413, 0.98275862069, 37.247430834769, 0.374066286646, 14.177446878758, 37.900894533624])
        self.assertEqual(self.sensitivity, [0.188561664346, -0.010082903343, 1.017543859649, -0.188561664346, -0.01004850107, 0.188561664346, -0.053290265041, -0.198610165416])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 10.758132451612, 0.010117583868, 1.000941344424, 10.59962910296, -0.148385764784, 0.986194123602], ['L1', 4, 0.019900497512, 10.758132451612, 0.010117583868, 1.000941344424, 10.59962910296, -0.148385764784, 0.986194123602], ['L2', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['PHIS', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['Rp', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['S', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['ValueError', 5, 0.024875621891, 10.758132451612, 0.010117583868, 1.000941344424, 10.609849087319, -0.138165780426, 0.987144995413], ['a', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['array', 9, 0.044776119403, 10.758132451612, 0.010117583868, 1.000941344424, 10.651459685147, -0.096555182597, 0.991016463618], ['b', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['base', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['c', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['cos', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['d', 4, 0.019900497512, 10.758132451612, 0.010117583868, 1.000941344424, 10.59962910296, -0.148385764784, 0.986194123602], ['dt', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['du', 5, 0.024875621891, 10.758132451612, 0.010117583868, 1.000941344424, 10.609849087319, -0.138165780426, 0.987144995413], ['dz', 5, 0.024875621891, 10.758132451612, 0.010117583868, 1.000941344424, 10.609849087319, -0.138165780426, 0.987144995413], ['e', 4, 0.019900497512, 10.758132451612, 0.010117583868, 1.000941344424, 10.59962910296, -0.148385764784, 0.986194123602], ['elbows', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['h2', 5, 0.024875621891, 10.758132451612, 0.010117583868, 1.000941344424, 10.609849087319, -0.138165780426, 0.987144995413], ['i', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['max', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['np', 26, 0.129353233831, 10.758132451612, 0.010117583868, 1.000941344424, 10.842656459094, 0.09464159135, 1.008805495016], ['p', 15, 0.074626865672, 10.758132451612, 0.010117583868, 1.000941344424, 10.716171964801, -0.031842902943, 0.997037322395], ['perp', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['phi', 8, 0.039800995025, 10.758132451612, 0.010117583868, 1.000941344424, 10.64094559814, -0.107069269605, 0.990038228368], ['qs', 6, 0.029850746269, 10.758132451612, 0.010117583868, 1.000941344424, 10.620141226648, -0.127873641096, 0.988102580554], ['r2', 5, 0.024875621891, 10.758132451612, 0.010117583868, 1.000941344424, 10.609849087319, -0.138165780426, 0.987144995413], ['sin', 3, 0.014925373134, 10.758132451612, 0.010117583868, 1.000941344424, 10.589480386478, -0.158534481266, 0.985249882586], ['u', 7, 0.034825870647, 10.758132451612, 0.010117583868, 1.000941344424, 10.630506423878, -0.117508443866, 0.989066963033]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.1349532343, -0.153460123025, -0.158534481266, 0.09464159135], [0.987443892108, 0.985722003094, 0.985249882586, 1.008805495016]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], ['array', 'p'], [], ['np']])
        self.assertEqual(self.band_counts, [27, 2, 0, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.09464159135, 1.008805495016], ['p', 15, -0.031842902943, 0.997037322395], ['array', 9, -0.096555182597, 0.991016463618], ['phi', 8, -0.107069269605, 0.990038228368], ['u', 7, -0.117508443866, 0.989066963033], ['qs', 6, -0.127873641096, 0.988102580554], ['ValueError', 5, -0.138165780426, 0.987144995413], ['du', 5, -0.138165780426, 0.987144995413], ['dz', 5, -0.138165780426, 0.987144995413], ['h2', 5, -0.138165780426, 0.987144995413]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.158534481266, 0.985249882586], ['PHIS', 3, -0.158534481266, 0.985249882586], ['Rp', 3, -0.158534481266, 0.985249882586], ['S', 3, -0.158534481266, 0.985249882586], ['a', 3, -0.158534481266, 0.985249882586], ['b', 3, -0.158534481266, 0.985249882586], ['base', 3, -0.158534481266, 0.985249882586], ['c', 3, -0.158534481266, 0.985249882586], ['cos', 3, -0.158534481266, 0.985249882586], ['dt', 3, -0.158534481266, 0.985249882586]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-margalef" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

