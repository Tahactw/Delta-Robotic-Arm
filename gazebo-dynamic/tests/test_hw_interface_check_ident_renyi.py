"""Identifier-renyi parity for hw_interface_check.py (Issue #5569, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentRenyi(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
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

    def test_indices(self):
        self.assertEqual(self.indices, [[[0, 4.077537443906, 5.882643049362, 1.770852011642, 59.0, 1.0, 0.301955629259, 1.079975920026, 0.0, 1.0], [0.5, 3.927826891234, 5.666656377453, 1.705833544734, 50.796471384349, 0.860957142108, 0.152245076588, 1.040323606814, -0.149710552672, 0.963284076546], [1, 3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.739370870595, 0.0, 1.0, -0.301955629259, 0.925946571083], [1.5, 3.628049251414, 5.234168663116, 1.575641769962, 37.639320103419, 0.637954578024, -0.147532563232, 0.960924548725, -0.449488192491, 0.889764790961], [2, 3.491669284826, 5.037413961643, 1.516412703031, 32.840722495895, 0.556622415185, -0.28391252982, 0.924802972427, -0.585868159079, 0.856318141246], [3, 3.266804427066, 4.713002546482, 1.418755136132, 26.227393737983, 0.444532097254, -0.508777387581, 0.865245301901, -0.81073301684, 0.801170920441], [4, 3.106388404942, 4.481571146884, 1.349087342914, 22.340214717489, 0.378647707076, -0.669193409705, 0.82275753975, -0.971149038964, 0.761829522764], ['inf', 2.525728644308, 3.643856189775, 1.096910013008, 12.5, 0.21186440678, -1.249853170338, 0.668964087736, -1.551808799597, 0.619425003217]], [0.301955629259, 0.585868159079, 1.551808799597, 0.28391252982, 1.249853170338, 0.965940640518, 1.079975920026, 1.167790277741, 1.614400443648, 1.081311403418, 1.49484855515, 1.382440387131], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14, 0.08]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.0004, 0.013136288998, 0.271186440678, 0.08, 0.013136288998], [2, 14, 0.237288135593, 0.14, 0.0014, 0.045977011494, 0.508474576271, 0.22, 0.059113300493], [3, 9, 0.152542372881, 0.135, 0.002025, 0.066502463054, 0.661016949153, 0.355, 0.125615763547], [4, 9, 0.152542372881, 0.18, 0.0036, 0.118226600985, 0.813559322034, 0.535, 0.243842364532], [5, 1, 0.016949152542, 0.025, 0.000625, 0.02052545156, 0.830508474576, 0.56, 0.264367816092], [6, 3, 0.050847457627, 0.09, 0.0027, 0.088669950739, 0.881355932203, 0.65, 0.353037766831], [7, 2, 0.033898305085, 0.07, 0.00245, 0.080459770115, 0.915254237288, 0.72, 0.433497536946], [8, 2, 0.033898305085, 0.08, 0.0032, 0.105090311987, 0.949152542373, 0.8, 0.538587848933], [9, 1, 0.016949152542, 0.045, 0.002025, 0.066502463054, 0.966101694915, 0.845, 0.605090311987], [10, 0, 0.0, 0.0, 0.0, 0.0, 0.966101694915, 0.845, 0.605090311987], ['>10', 2, 0.033898305085, 0.155, 0.012025, 0.394909688013, 1.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['__file__', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['append', 9, 0.045, 0.002025, 0.066502463054, 3.495699827369, 0.004030542543, 1.001154331128, 3.468398362343, -0.023270922484, 0.993335301661], ['args', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['argv', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['check', 5, 0.025, 0.000625, 0.02052545156, 3.489060798834, -0.002608485992, 0.999252940133, 3.46177269503, -0.029896589797, 0.991437737266], ['cols', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['contract', 6, 0.03, 0.0009, 0.029556650246, 3.490716428351, -0.000952856475, 0.999727105749, 3.460753120161, -0.030916164666, 0.991145735136], ['errors', 15, 0.075, 0.005625, 0.184729064039, 3.505741752758, 0.014072467932, 1.004030298056, 3.539980986111, 0.048311701285, 1.013836276389], ['freeze', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['get', 16, 0.08, 0.0064, 0.210180623974, 3.507425254839, 0.015755970013, 1.004512446262, 3.560857064552, 0.069187779726, 1.019815101054], ['good', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['i', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['isinstance', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['items', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['json', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['key', 8, 0.04, 0.0016, 0.052545155993, 3.494035933474, 0.002366648648, 1.000677798627, 3.464001296988, -0.027667987839, 0.992075999878], ['limits', 7, 0.035, 0.001225, 0.040229885057, 3.492374803524, 0.000705518698, 1.000202057709, 3.461476416338, -0.030192868489, 0.991352884244], ['missing', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['parent', 6, 0.03, 0.0009, 0.029556650246, 3.490716428351, -0.000952856475, 0.999727105749, 3.460753120161, -0.030916164666, 0.991145735136], ['path', 8, 0.04, 0.0016, 0.052545155993, 3.494035933474, 0.002366648648, 1.000677798627, 3.464001296988, -0.027667987839, 0.992075999878], ['print', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['resolve', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['suction', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['sys', 3, 0.015, 0.000225, 0.007389162562, 3.485757740505, -0.005911544321, 0.99830695755, 3.468858606861, -0.022810677965, 0.993467113835], ['v', 7, 0.035, 0.001225, 0.040229885057, 3.492374803524, 0.000705518698, 1.000202057709, 3.461476416338, -0.030192868489, 0.991352884244], ['walk', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505], ['want', 6, 0.03, 0.0009, 0.029556650246, 3.490716428351, -0.000952856475, 0.999727105749, 3.460753120161, -0.030916164666, 0.991145735136], ['x', 4, 0.02, 0.0004, 0.013136288998, 3.487407905896, -0.00426137893, 0.998779558262, 3.464487203366, -0.02718208146, 0.992215161505]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.032444368948, 0.013136288998, 0.007389162562, 0.210180623974], [-0.020485278371, -0.02718208146, -0.030916164666, 0.069187779726], [0.994133098899, 0.992215161505, 0.991145735136, 1.019815101054]])
        self.assertEqual(self.bands, [[], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'check', 'contract', 'good', 'i', 'limits', 'parent', 'print', 'suction', 'v', 'walk', 'want', 'x'], ['append', 'errors', 'get', 'key', 'path']])
        self.assertEqual(self.band_counts, [0, 9, 15, 5])
        self.assertEqual(self.top_elig, [['get', 16, 0.0064, 0.210180623974, 0.069187779726, 1.019815101054], ['errors', 15, 0.005625, 0.184729064039, 0.048311701285, 1.013836276389], ['append', 9, 0.002025, 0.066502463054, -0.023270922484, 0.993335301661], ['key', 8, 0.0016, 0.052545155993, -0.027667987839, 0.992075999878], ['path', 8, 0.0016, 0.052545155993, -0.027667987839, 0.992075999878], ['limits', 7, 0.001225, 0.040229885057, -0.030192868489, 0.991352884244], ['v', 7, 0.001225, 0.040229885057, -0.030192868489, 0.991352884244], ['contract', 6, 0.0009, 0.029556650246, -0.030916164666, 0.991145735136], ['parent', 6, 0.0009, 0.029556650246, -0.030916164666, 0.991145735136], ['want', 6, 0.0009, 0.029556650246, -0.030916164666, 0.991145735136]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['cols', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['freeze', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['isinstance', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['items', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['json', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['missing', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['resolve', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['sys', 3, 0.000225, 0.007389162562, -0.022810677965, 0.993467113835], ['Path', 4, 0.0004, 0.013136288998, -0.02718208146, 0.992215161505]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-renyi" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

