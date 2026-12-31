"""Identifier-renyi parity for kinematics.py (Issue #5570, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [renyi_rows,pairs,shares]: renyi_rows for q in
[0,0.5,1,1.5,2,3,4,inf] each [q,H_q nats,H_q/ln2,H_q/ln10,exp(H_q),
exp(H_q)/V,H_q-H_1,H_q/H_1,H_q-ln(V),H_q/ln(V)] with
H_q=ln(sum p_i^q)/(1-q) q!=1, H_1=Shannon, H_0=ln(V),
H_inf=-ln(max p_i); pairs pairwise diffs then ratios among
(H_0,H_1,H_2,H_inf) i<j; shares [V1/V,V2/V,(V-V1)/V,V1/N,2*V2/N,
Berger-Parker max p_i].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,q=2 contribution V_k*(k/N)^2,contribution share,cumulative type,token,
contribution shares].
Eligible f_i>=3: per-id [id,f_i,p_i,c_i=p_i^2,c_i/sum p_j^2,H2_occ
leave-one-occurrence-out H_2,delta_occ,ratio_occ,H2_type
leave-one-type-out H_2,delta_type,ratio_type] per Issue formulas;
aggregate count + mean/median/min/max of rounded c_i share, delta_type,
ratio_type; c_i share bands [0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf);
top/bottom-10 eligible by c_i.
Zero identifier-renyi anchors in repo Markdown (code search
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
    ps=[f/total for f in freq.values()] if total>0 else []
    def hq(qv):
        if not ps: return 0.0
        if qv==0: return math.log(n) if n>0 else 0.0
        if qv==1: return -sum(p*math.log(p) for p in ps)
        if qv==float("inf"):
            mp=max(ps); return -math.log(mp) if mp>0 else 0.0
        s=sum(p**qv for p in ps)
        return math.log(s)/(1-qv) if s>0 else 0.0
    qs=[0,0.5,1,1.5,2,3,4,float("inf")]
    hs={qv:hq(qv) for qv in qs}
    h1=hs[1]; lnv=math.log(n) if n>0 else 0.0
    renyi_rows=[]
    for qv in qs:
        h=hs[qv]; eff=math.exp(h) if ps else 0.0
        renyi_rows.append([qv if qv!=float("inf") else "inf",r(h),r(div(h,math.log(2))),
            r(div(h,math.log(10))),r(eff),r(div(eff,n)),r(h-h1),r(div(h,h1)),
            r(h-lnv),r(div(h,lnv))])
    vals=[hs[0],hs[1],hs[2],hs[float("inf")]]
    pairs=[r(vals[i]-vals[j]) for i in range(4) for j in range(i+1,4)]+[r(div(vals[i],vals[j])) for i in range(4) for j in range(i+1,4)]
    bp=max(ps) if ps else 0.0
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total)),r(bp)]
    indices=[renyi_rows,pairs,shares]
    sumsq=sum(f*f for f in freq.values())
    D=div(sumsq,total*total) if total>0 else 0.0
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
    h2=hs[2]
    def h2_of(sumsq2,tot2):
        d=div(sumsq2,tot2*tot2) if tot2>0 else 0.0
        return -math.log(d) if d>0 else 0.0
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); c=p*p
        h_occ=h2_of(sumsq-2*f+1,total-1)
        h_type=h2_of(sumsq-f*f,total-f)
        per_id.append([v,f,r(p),r(c),r(div(c,D)),r(h_occ),r(h_occ-h2),r(div(h_occ,h2)),
                       r(h_type),r(h_type-h2),r(div(h_type,h2))])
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


class TestKinematicsIdentRenyi(unittest.TestCase):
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
        self.assertEqual(self.indices, [[[0, 4.060443010546, 5.857980995128, 1.763427993563, 58.0, 1.0, 0.349917529105, 1.094304036141, 0.0, 1.0], [0.5, 3.900709270024, 5.627533919813, 1.69405651148, 49.437501211003, 0.852370710535, 0.190183788582, 1.051255216959, -0.159733740523, 0.960661006667], [1, 3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.704746208373, 0.0, 1.0, -0.349917529105, 0.913822819777], [1.5, 3.494293863287, 5.041200427973, 1.517552542974, 32.927028758025, 0.56770739238, -0.216231618155, 0.941724799025, -0.56614914726, 0.860569611299], [2, 3.27293342046, 4.721844814858, 1.421416924143, 26.388634879164, 0.454976463434, -0.437592060981, 0.882067361302, -0.787509590086, 0.806053283339], [3, 2.908378838592, 4.195903727464, 1.263092880885, 18.327063342924, 0.31598385074, -0.80214664285, 0.78381858665, -1.152064171954, 0.716271311046], [4, 2.679050190864, 3.865052424653, 1.163496714634, 14.571246817822, 0.251228393411, -1.031475290577, 0.722013688968, -1.381392819682, 0.65979258517], ['inf', 2.045208370038, 2.950611973038, 0.88822270945, 7.730769230769, 0.133289124668, -1.665317111404, 0.551191032178, -2.015234640509, 0.50369094326]], [0.349917529105, 0.787509590086, 2.015234640509, 0.437592060981, 1.665317111404, 1.227725050423, 1.094304036141, 1.240612774205, 1.985344412839, 1.133700263576, 1.81425302957, 1.600293382527], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801, 0.129353233831]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.000297022351, 0.00783801437, 0.206896551724, 0.059701492537, 0.00783801437], [2, 16, 0.275862068966, 0.1592039801, 0.001584119205, 0.041802743305, 0.48275862069, 0.218905472637, 0.049640757675], [3, 15, 0.258620689655, 0.223880597015, 0.003341501448, 0.088177661659, 0.741379310345, 0.442786069652, 0.137818419334], [4, 4, 0.068965517241, 0.07960199005, 0.001584119205, 0.041802743305, 0.810344827586, 0.522388059701, 0.179621162639], [5, 5, 0.086206896552, 0.124378109453, 0.003093982822, 0.081645983018, 0.896551724138, 0.646766169154, 0.261267145656], [6, 1, 0.01724137931, 0.029850746269, 0.000891067053, 0.023514043109, 0.913793103448, 0.676616915423, 0.284781188766], [7, 1, 0.01724137931, 0.034825870647, 0.001212841266, 0.032005225343, 0.931034482759, 0.71144278607, 0.316786414108], [8, 1, 0.01724137931, 0.039800995025, 0.001584119205, 0.041802743305, 0.948275862069, 0.751243781095, 0.358589157413], [9, 1, 0.01724137931, 0.044776119403, 0.002004900869, 0.052906596995, 0.965517241379, 0.796019900498, 0.411495754409], [10, 0, 0.0, 0.0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.411495754409], ['>10', 2, 0.034482758621, 0.203980099502, 0.022301428182, 0.588504245591, 1.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.000396029801, 0.010450685826, 3.267540996849, -0.005392423611, 0.998352418788, 3.243236739533, -0.029696680928, 0.990926585692], ['L1', 4, 0.019900497512, 0.000396029801, 0.010450685826, 3.267540996849, -0.005392423611, 0.998352418788, 3.243236739533, -0.029696680928, 0.990926585692], ['L2', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['PHIS', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['Rp', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['S', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['ValueError', 5, 0.024875621891, 0.000618796564, 0.016329196604, 3.268854194674, -0.004079225786, 0.998753648406, 3.239016910101, -0.033916510359, 0.989637274578], ['a', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['array', 9, 0.044776119403, 0.002004900869, 0.052906596995, 3.274124299099, 0.001190878638, 1.000363856665, 3.235671908641, -0.03726151182, 0.988615255175], ['b', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['base', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['c', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['cos', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['d', 4, 0.019900497512, 0.000396029801, 0.010450685826, 3.267540996849, -0.005392423611, 0.998352418788, 3.243236739533, -0.029696680928, 0.990926585692], ['dt', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['du', 5, 0.024875621891, 0.000618796564, 0.016329196604, 3.268854194674, -0.004079225786, 0.998753648406, 3.239016910101, -0.033916510359, 0.989637274578], ['dz', 5, 0.024875621891, 0.000618796564, 0.016329196604, 3.268854194674, -0.004079225786, 0.998753648406, 3.239016910101, -0.033916510359, 0.989637274578], ['e', 4, 0.019900497512, 0.000396029801, 0.010450685826, 3.267540996849, -0.005392423611, 0.998352418788, 3.243236739533, -0.029696680928, 0.990926585692], ['elbows', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['h2', 5, 0.024875621891, 0.000618796564, 0.016329196604, 3.268854194674, -0.004079225786, 0.998753648406, 3.239016910101, -0.033916510359, 0.989637274578], ['i', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['max', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['np', 26, 0.129353233831, 0.016732259102, 0.441541476159, 3.296837366338, 0.023903945877, 1.007303523417, 3.57847047891, 0.30553705845, 1.093352665392], ['p', 15, 0.074626865672, 0.00556916908, 0.146962769432, 3.282081900772, 0.009148480312, 1.002795192916, 3.27676903759, 0.00383561713, 1.001171920304], ['perp', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['phi', 8, 0.039800995025, 0.001584119205, 0.041802743305, 3.272804166894, -0.000129253567, 0.999960508342, 3.234405599667, -0.038527820794, 0.988228351804], ['qs', 6, 0.029850746269, 0.000891067053, 0.023514043109, 3.270169119256, -0.002764301205, 0.99915540561, 3.236117631303, -0.036815789158, 0.988751439633], ['r2', 5, 0.024875621891, 0.000618796564, 0.016329196604, 3.268854194674, -0.004079225786, 0.998753648406, 3.239016910101, -0.033916510359, 0.989637274578], ['sin', 3, 0.014925373134, 0.000222766763, 0.005878510777, 3.266229521252, -0.006703899209, 0.997951715373, 3.248753522967, -0.024179897493, 0.992612163345], ['u', 7, 0.034825870647, 0.001212841266, 0.032005225343, 3.27148577514, -0.00144764532, 0.999557691791, 3.234568512271, -0.03836490819, 0.98827812752]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.031678641411, 0.008164598302, 0.005878510777, 0.441541476159], [-0.016422169743, -0.024179897493, -0.038527820794, 0.30553705845], [0.994982430855, 0.992612163345, 0.988228351804, 1.093352665392]])
        self.assertEqual(self.bands, [[], ['L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'dt', 'elbows', 'i', 'max', 'perp', 'sin'], ['A', 'L1', 'ValueError', 'd', 'du', 'dz', 'e', 'h2', 'phi', 'qs', 'r2', 'u'], ['array', 'np', 'p']])
        self.assertEqual(self.band_counts, [0, 15, 12, 3])
        self.assertEqual(self.top_elig, [['np', 26, 0.016732259102, 0.441541476159, 0.30553705845, 1.093352665392], ['p', 15, 0.00556916908, 0.146962769432, 0.00383561713, 1.001171920304], ['array', 9, 0.002004900869, 0.052906596995, -0.03726151182, 0.988615255175], ['phi', 8, 0.001584119205, 0.041802743305, -0.038527820794, 0.988228351804], ['u', 7, 0.001212841266, 0.032005225343, -0.03836490819, 0.98827812752], ['qs', 6, 0.000891067053, 0.023514043109, -0.036815789158, 0.988751439633], ['ValueError', 5, 0.000618796564, 0.016329196604, -0.033916510359, 0.989637274578], ['du', 5, 0.000618796564, 0.016329196604, -0.033916510359, 0.989637274578], ['dz', 5, 0.000618796564, 0.016329196604, -0.033916510359, 0.989637274578], ['h2', 5, 0.000618796564, 0.016329196604, -0.033916510359, 0.989637274578]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['PHIS', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['Rp', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['S', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['a', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['b', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['base', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['c', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['cos', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345], ['dt', 3, 0.000222766763, 0.005878510777, -0.024179897493, 0.992612163345]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-renyi" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

