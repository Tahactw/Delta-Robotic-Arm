"""Identifier-simpson parity for hw_interface_check.py (Issue #5539, static, no sim).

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


class TestHwInterfaceCheckIdentSimpson(unittest.TestCase):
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
        self.assertEqual(self.indices, [0.03045, 0.025577889447, 0.96955, 0.974422110553, 32.840722495895, 39.09626719057, 0.556622415185, 0.66264859645, 0.016949152542, 0.013500847458, 0.008628736905, 1.79655, 1.509095477387, 3.775581814646, 5.447013160461, 43.622881365092, 3.491669284826, 0.28391252982, 1.081311403418, 0.08, 12.5, 0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14, 0.004872110553, -0.9391, -32.810272495895, -0.943972110553, -32.815144606448, -31.871172495895, 1.190481335953, 0.031406322521, 0.0009272025, 0.026381196893, 0.000778846734, 0.0295227975])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.0004, 0.013136288998, 0.271186440678, 0.08, 0.013136288998], [2, 14, 0.237288135593, 0.14, 0.0014, 0.045977011494, 0.508474576271, 0.22, 0.059113300493], [3, 9, 0.152542372881, 0.135, 0.002025, 0.066502463054, 0.661016949153, 0.355, 0.125615763547], [4, 9, 0.152542372881, 0.18, 0.0036, 0.118226600985, 0.813559322034, 0.535, 0.243842364532], [5, 1, 0.016949152542, 0.025, 0.000625, 0.02052545156, 0.830508474576, 0.56, 0.264367816092], [6, 3, 0.050847457627, 0.09, 0.0027, 0.088669950739, 0.881355932203, 0.65, 0.353037766831], [7, 2, 0.033898305085, 0.07, 0.00245, 0.080459770115, 0.915254237288, 0.72, 0.433497536946], [8, 2, 0.033898305085, 0.08, 0.0032, 0.105090311987, 0.949152542373, 0.8, 0.538587848933], [9, 1, 0.016949152542, 0.045, 0.002025, 0.066502463054, 0.966101694915, 0.845, 0.605090311987], [10, 0, 0.0, 0.0, 0.0, 0.0, 0.966101694915, 0.845, 0.605090311987], ['>10', 2, 0.033898305085, 0.155, 0.012025, 0.394909688013, 1.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['__file__', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['append', 9, 0.045, 0.002025, 0.066502463054, 0.030327516982, -0.000122483018, 0.995977569192, 0.031166908802, 0.000716908802, 1.023543803016], ['args', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['argv', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['check', 5, 0.025, 0.000625, 0.02052545156, 0.030529532083, 7.9532083e-05, 1.002611891052, 0.031374095989, 0.000924095989, 1.03034797995], ['cols', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['contract', 6, 0.03, 0.0009, 0.029556650246, 0.030479028307, 2.9028307e-05, 1.000953310587, 0.031406100542, 0.000956100542, 1.031399032579], ['errors', 15, 0.075, 0.005625, 0.184729064039, 0.030024494331, -0.000425505669, 0.986026086402, 0.029013878744, -0.001436121256, 0.952836740348], ['freeze', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['get', 16, 0.08, 0.0064, 0.210180623974, 0.029973990556, -0.000476009444, 0.984367505937, 0.028414461248, -0.002035538752, 0.933151436704], ['good', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['i', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['isinstance', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['items', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['json', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['key', 8, 0.04, 0.0016, 0.052545155993, 0.030378020757, -7.1979243e-05, 0.997636149657, 0.031304253472, 0.000854253472, 1.028054301222], ['limits', 7, 0.035, 0.001225, 0.040229885057, 0.030428524532, -2.1475468e-05, 0.999294730122, 0.031383392843, 0.000933392843, 1.030653295329], ['missing', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['parent', 6, 0.03, 0.0009, 0.029556650246, 0.030479028307, 2.9028307e-05, 1.000953310587, 0.031406100542, 0.000956100542, 1.031399032579], ['path', 8, 0.04, 0.0016, 0.052545155993, 0.030378020757, -7.1979243e-05, 0.997636149657, 0.031304253472, 0.000854253472, 1.028054301222], ['print', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['resolve', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['suction', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['sys', 3, 0.015, 0.000225, 0.007389162562, 0.030630539633, 0.000180539633, 1.005929051982, 0.031152567703, 0.000702567703, 1.023072830981], ['v', 7, 0.035, 0.001225, 0.040229885057, 0.030428524532, -2.1475468e-05, 0.999294730122, 0.031383392843, 0.000933392843, 1.030653295329], ['walk', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425], ['want', 6, 0.03, 0.0009, 0.029556650246, 0.030479028307, 2.9028307e-05, 1.000953310587, 0.031406100542, 0.000956100542, 1.031399032579], ['x', 4, 0.02, 0.0004, 0.013136288998, 0.030580035858, 0.000130035858, 1.004270471517, 0.031289046231, 0.000839046231, 1.027554884425]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.032444368948, 0.013136288998, 0.007389162562, 0.210180623974], [0.000637498774, 0.000839046231, -0.002035538752, 0.000956100542], [1.020935920328, 1.027554884425, 0.933151436704, 1.031399032579]])
        self.assertEqual(self.bands, [[], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'args', 'argv', 'check', 'contract', 'good', 'i', 'limits', 'parent', 'print', 'suction', 'v', 'walk', 'want', 'x'], ['append', 'errors', 'get', 'key', 'path']])
        self.assertEqual(self.band_counts, [0, 9, 15, 5])
        self.assertEqual(self.top_elig, [['get', 16, 0.0064, 0.210180623974, -0.002035538752, 0.933151436704], ['errors', 15, 0.005625, 0.184729064039, -0.001436121256, 0.952836740348], ['append', 9, 0.002025, 0.066502463054, 0.000716908802, 1.023543803016], ['key', 8, 0.0016, 0.052545155993, 0.000854253472, 1.028054301222], ['path', 8, 0.0016, 0.052545155993, 0.000854253472, 1.028054301222], ['limits', 7, 0.001225, 0.040229885057, 0.000933392843, 1.030653295329], ['v', 7, 0.001225, 0.040229885057, 0.000933392843, 1.030653295329], ['contract', 6, 0.0009, 0.029556650246, 0.000956100542, 1.031399032579], ['parent', 6, 0.0009, 0.029556650246, 0.000956100542, 1.031399032579], ['want', 6, 0.0009, 0.029556650246, 0.000956100542, 1.031399032579]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['cols', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['freeze', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['isinstance', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['items', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['json', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['missing', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['resolve', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['sys', 3, 0.000225, 0.007389162562, 0.000702567703, 1.023072830981], ['Path', 4, 0.0004, 0.013136288998, 0.000839046231, 1.027554884425]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-simpson" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

