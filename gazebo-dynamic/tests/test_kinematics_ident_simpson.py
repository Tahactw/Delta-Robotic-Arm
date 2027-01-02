"""Identifier-simpson parity for kinematics.py (Issue #5540, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [D=sum p_i^2,D_u=sum f_i(f_i-1)/(N(N-1)),1-D,1-D_u,1/D,1/D_u,
(1/D)/V,(1/D_u)/V,1/V,D-1/V,D_u-1/V,D/(1/V),D_u/(1/V),Shannon H nats,
H/ln2,exp(H),ln(1/D),H-ln(1/D),H/ln(1/D),Berger-Parker max p_i,1/BP,
V1/V,V2/V,(V-V1)/V,V1/N,2*V2/N, pairwise diffs then ratios among
(D,D_u,1-D,1/D) i<j].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,dominance
contribution V_k*(k/N)^2,dominance share,cumulative type,token,
dominance shares].
Eligible f_i>=3: per-id [id,f_i,p_i,c_i=p_i^2,c_i/D,D_occ
leave-one-occurrence-out,delta_occ,ratio_occ,D_type
leave-one-type-out,delta_type,ratio_type] per Issue formulas;
aggregate count + mean/median/min/max of rounded c_i/D, delta_type,
ratio_type; c_i/D bands [0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 eligible by c_i.
Zero identifier-simpson anchors in repo Markdown (code search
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
    def div(a,b): return a/b if b>0 else 0.0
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
    mu=div(total,n)
    sumsq=sum(f*f for f in freq.values())
    D=div(sumsq,total*total) if total>0 else 0.0
    Du=div(sum(f*(f-1) for f in freq.values()),total*(total-1)) if total>1 else 0.0
    invD=div(1,D); invDu=div(1,Du); Dunif=div(1,n)
    h=-sum((f/total)*math.log(f/total) for f in freq.values()) if total>0 else 0.0
    lninv=math.log(invD) if invD>0 else 0.0
    bp=div(max(freq.values()),total) if freq and total>0 else 0.0
    vals=[D,Du,1-D,invD]
    pairs=[r(vals[i]-vals[j]) for i in range(4) for j in range(i+1,4)]+[r(div(vals[i],vals[j])) for i in range(4) for j in range(i+1,4)]
    indices=[r(D),r(Du),r(1-D),r(1-Du),r(invD),r(invDu),r(div(invD,n)),r(div(invDu,n)),
             r(Dunif),r(D-Dunif),r(Du-Dunif),r(div(D,Dunif)),r(div(Du,Dunif)),
             r(h),r(h/math.log(2)),r(math.exp(h)) if h else 0.0,r(lninv),r(h-lninv),r(div(h,lninv)),
             r(bp),r(div(1,bp)),r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]+pairs
    spectrum=[]; cum_type=0; cum_tok=0; cum_dom=0.0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        dom=vk*(k/total)**2 if total>0 else 0.0
        cum_type+=vk; cum_tok+=k*vk; cum_dom+=dom
        spectrum.append([k,vk,r(div(vk,n)),r(div(k*vk,total)),r(dom),r(div(dom,D)),
                         r(div(cum_type,n)),r(div(cum_tok,total)),r(div(cum_dom,D))])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    dom_gt=sum((f/total)**2 for f in freq.values() if f>10) if total>0 else 0.0
    spectrum.append([">10",vk_gt,r(div(vk_gt,n)),r(div(tok_gt,total)),r(dom_gt),r(div(dom_gt,D)),
                     r(div(cum_type+vk_gt,n)),r(div(cum_tok+tok_gt,total)),r(div(cum_dom+dom_gt,D))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); c=p*p
        d_occ=div(sumsq-2*f+1,(total-1)**2) if total>1 else 0.0
        d_type=div(sumsq-f*f,(total-f)**2) if total-f>0 else 0.0
        per_id.append([v,f,r(p),r(c),r(div(c,D)),r(d_occ),r(d_occ-D),r(div(d_occ,D)),
                       r(d_type),r(d_type-D),r(div(d_type,D))])
    agg=[len(per_id),agg4([p[4] for p in per_id]),agg4([p[9] for p in per_id]),agg4([p[10] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if 0<=p[4]<0.001),
           sorted(p[0] for p in per_id if 0.001<=p[4]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[4]<0.05),
           sorted(p[0] for p in per_id if p[4]>=0.05)]
    top_elig=[[p[0],p[1],p[3],p[4],p[9],p[10]] for p in sorted(per_id,key=lambda p:(-p[3],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[4],p[9],p[10]] for p in sorted(per_id,key=lambda p:(p[3],p[0]))[:10]]
    ttr=r(div(n,total))
    if n==0 or total==0:
        return (indices,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,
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


class TestKinematicsIdentSimpson(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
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

    def test_indices(self):
        self.assertEqual(self.indices, [0.037895101606, 0.033084577114, 0.962104898394, 0.966915422886, 26.388634879164, 30.225563909774, 0.454976463434, 0.521130412237, 0.01724137931, 0.020653722296, 0.015843197804, 2.197915893171, 1.918905472637, 3.710525481442, 5.353156711168, 40.875280085633, 3.27293342046, 0.437592060981, 1.133700263576, 0.129353233831, 7.730769230769, 0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801, 0.004810524492, -0.924209796787, -26.350739777558, -0.929020321279, -26.35555030205, -25.42652998077, 1.145400815472, 0.039387702598, 0.001436038726, 0.034387702598, 0.001253743411, 0.036459062881])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.000297022351, 0.00783801437, 0.206896551724, 0.059701492537, 0.00783801437], [2, 16, 0.275862068966, 0.1592039801, 0.001584119205, 0.041802743305, 0.48275862069, 0.218905472637, 0.049640757675], [3, 15, 0.258620689655, 0.223880597015, 0.003341501448, 0.088177661659, 0.741379310345, 0.442786069652, 0.137818419334], [4, 4, 0.068965517241, 0.07960199005, 0.001584119205, 0.041802743305, 0.810344827586, 0.522388059701, 0.179621162639], [5, 5, 0.086206896552, 0.124378109453, 0.003093982822, 0.081645983018, 0.896551724138, 0.646766169154, 0.261267145656], [6, 1, 0.01724137931, 0.029850746269, 0.000891067053, 0.023514043109, 0.913793103448, 0.676616915423, 0.284781188766], [7, 1, 0.01724137931, 0.034825870647, 0.001212841266, 0.032005225343, 0.931034482759, 0.71144278607, 0.316786414108], [8, 1, 0.01724137931, 0.039800995025, 0.001584119205, 0.041802743305, 0.948275862069, 0.751243781095, 0.358589157413], [9, 1, 0.01724137931, 0.044776119403, 0.002004900869, 0.052906596995, 0.965517241379, 0.796019900498, 0.411495754409], [10, 0, 0.0, 0.0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.411495754409], ['>10', 2, 0.034482758621, 0.203980099502, 0.022301428182, 0.588504245591, 1.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.000396029801, 0.010450685826, 0.0381, 0.000204898394, 1.005406988896, 0.0390373367, 0.001142235094, 1.030142024838], ['L1', 4, 0.019900497512, 0.000396029801, 0.010450685826, 0.0381, 0.000204898394, 1.005406988896, 0.0390373367, 0.001142235094, 1.030142024838], ['L2', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['PHIS', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['Rp', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['S', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['ValueError', 5, 0.024875621891, 0.000618796564, 0.016329196604, 0.03805, 0.000154898394, 1.004087557152, 0.03920241566, 0.001307314054, 1.034498233237], ['a', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['array', 9, 0.044776119403, 0.002004900869, 0.052906596995, 0.03785, -4.5101606e-05, 0.998809830176, 0.039333767361, 0.001438665755, 1.037964425314], ['b', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['base', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['c', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['cos', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['d', 4, 0.019900497512, 0.000396029801, 0.010450685826, 0.0381, 0.000204898394, 1.005406988896, 0.0390373367, 0.001142235094, 1.030142024838], ['dt', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['du', 5, 0.024875621891, 0.000618796564, 0.016329196604, 0.03805, 0.000154898394, 1.004087557152, 0.03920241566, 0.001307314054, 1.034498233237], ['dz', 5, 0.024875621891, 0.000618796564, 0.016329196604, 0.03805, 0.000154898394, 1.004087557152, 0.03920241566, 0.001307314054, 1.034498233237], ['e', 4, 0.019900497512, 0.000396029801, 0.010450685826, 0.0381, 0.000204898394, 1.005406988896, 0.0390373367, 0.001142235094, 1.030142024838], ['elbows', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['h2', 5, 0.024875621891, 0.000618796564, 0.016329196604, 0.03805, 0.000154898394, 1.004087557152, 0.03920241566, 0.001307314054, 1.034498233237], ['i', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['max', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['np', 26, 0.129353233831, 0.016732259102, 0.441541476159, 0.037, -0.000895101606, 0.976379490529, 0.027918367347, -0.009976734259, 0.736727602341], ['p', 15, 0.074626865672, 0.00556916908, 0.146962769432, 0.03755, -0.000345101606, 0.990893239713, 0.037750028905, -0.000145072701, 0.996171729454], ['perp', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['phi', 8, 0.039800995025, 0.001584119205, 0.041802743305, 0.0379, 4.898394e-06, 1.00012926192, 0.039383607614, 0.001488506007, 1.03927964154], ['qs', 6, 0.029850746269, 0.000891067053, 0.023514043109, 0.038, 0.000104898394, 1.002768125408, 0.039316239316, 0.00142113771, 1.037501884138], ['r2', 5, 0.024875621891, 0.000618796564, 0.016329196604, 0.03805, 0.000154898394, 1.004087557152, 0.03920241566, 0.001307314054, 1.034498233237], ['sin', 3, 0.014925373134, 0.000222766763, 0.005878510777, 0.03815, 0.000254898394, 1.00672642064, 0.038822569126, 0.000927467519, 1.024474601727], ['u', 7, 0.034825870647, 0.001212841266, 0.032005225343, 0.03795, 5.4898394e-05, 1.001448693664, 0.03937719205, 0.001482090444, 1.039110343579]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.031678641411, 0.008164598302, 0.005878510777, 0.441541476159], [0.000690870546, 0.000927467519, -0.009976734259, 0.001488506007], [1.018231130594, 1.024474601727, 0.736727602341, 1.03927964154]])
        self.assertEqual(self.bands, [[], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'phi', 'qs', 'r2', 'u'], ['array', 'np', 'p']])
        self.assertEqual(self.band_counts, [0, 15, 12, 3])
        self.assertEqual(self.top_elig, [['np', 26, 0.016732259102, 0.441541476159, -0.009976734259, 0.736727602341], ['p', 15, 0.00556916908, 0.146962769432, -0.000145072701, 0.996171729454], ['array', 9, 0.002004900869, 0.052906596995, 0.001438665755, 1.037964425314], ['phi', 8, 0.001584119205, 0.041802743305, 0.001488506007, 1.03927964154], ['u', 7, 0.001212841266, 0.032005225343, 0.001482090444, 1.039110343579], ['qs', 6, 0.000891067053, 0.023514043109, 0.00142113771, 1.037501884138], ['ValueError', 5, 0.000618796564, 0.016329196604, 0.001307314054, 1.034498233237], ['du', 5, 0.000618796564, 0.016329196604, 0.001307314054, 1.034498233237], ['dz', 5, 0.000618796564, 0.016329196604, 0.001307314054, 1.034498233237], ['h2', 5, 0.000618796564, 0.016329196604, 0.001307314054, 1.034498233237]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['PHIS', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['Rp', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['S', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['a', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['b', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['base', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['c', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['cos', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727], ['dt', 3, 0.000222766763, 0.005878510777, 0.000927467519, 1.024474601727]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-simpson" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

