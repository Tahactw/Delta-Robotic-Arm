"""Identifier-brillouin parity for hw_interface_check.py (Issue #5509, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [H_B=(lgamma(N+1)-sum lgamma(f_i+1))/N,H_B/ln2,H_B/ln10,
H_B_uniform=(lgamma(N+1)-V*lgamma(mu+1))/N,E_B=H_B/H_B_uniform,
Shannon H nats,H/ln2,H-H_B,H/H_B,H_B_uniform-H_B,Miller-Madow (V-1)/(2N),
H_MM,H_MM-H_B,H_MM/H_B,exp(H_B),exp(H),2**(H_B/ln2),exp(H_B)/exp(H),
exp(H_B)/2**(H_B/ln2),exp(H)/2**(H_B/ln2),V1/V,V2/V,(V-V1)/V,V1/N,2*V2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,H_occ leave-one-occurrence-out
Brillouin,delta_occ,ratio_occ,H_type leave-one-type-out Brillouin,
delta_type,ratio_type] per Issue lgamma formulas; aggregate count +
mean/median/min/max of rounded delta_type and ratio_type; delta_type
bands (-inf,-0.01),[-0.01,-0.001),[-0.001,0),[0,inf); top/bottom-10
eligible by delta_type.
Zero identifier-brillouin anchors in repo Markdown (code search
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
    s_lgamma=sum(math.lgamma(f+1) for f in freq.values())
    hb=div(math.lgamma(total+1)-s_lgamma,total) if total>0 else 0.0
    hb_bits=hb/math.log(2); hb_log10=hb/math.log(10)
    hb_uniform=div(math.lgamma(total+1)-n*math.lgamma(mu+1),total) if total>0 else 0.0
    eb=div(hb,hb_uniform)
    h=-sum((f/total)*math.log(f/total) for f in freq.values()) if total>0 else 0.0
    h_bits=h/math.log(2)
    mm=div(n-1,2*total); h_mm=h+mm
    eff=[math.exp(hb),math.exp(h),2**hb_bits]
    indices=[r(hb),r(hb_bits),r(hb_log10),r(hb_uniform),r(eb),r(h),r(h_bits),
             r(h-hb),r(div(h,hb)),r(hb_uniform-hb),r(mm),r(h_mm),
             r(h_mm-hb),r(div(h_mm,hb)),r(eff[0]),r(eff[1]),r(eff[2]),
             r(div(eff[0],eff[1])),r(div(eff[0],eff[2])),r(div(eff[1],eff[2])),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
             r(div(2*V2,total))]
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
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        h_occ=div(math.lgamma(total)-(s_lgamma-math.lgamma(f+1)+math.lgamma(f)),total-1) if total>1 else 0.0
        h_type=div(math.lgamma(total-f+1)-(s_lgamma-math.lgamma(f+1)),total-f) if total-f>0 else 0.0
        per_id.append([v,f,r(div(f,total)),r(h_occ),r(h_occ-hb),
                       r(div(h_occ,hb)),r(h_type),r(h_type-hb),
                       r(div(h_type,hb))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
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


class TestHwInterfaceCheckIdentBrillouin(unittest.TestCase):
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
        self.assertEqual(self.indices, [3.37320937046, 4.866512430642, 1.464966215895, 3.636996568709, 0.927471144593, 3.775581814646, 5.447013160461, 0.402372444187, 1.119284752293, 0.263787198249, 0.145, 3.920581814646, 0.547372444187, 1.162270521652, 29.172000739153, 43.622881365092, 29.172000739153, 0.668731634094, 1.0, 1.495368170156, 0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['__file__', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['append', 9, 0.045, 3.374576790466, 0.001367420006, 1.000405376559, 3.35047879939, -0.02273057107, 0.99326144079], ['args', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['argv', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['check', 5, 0.025, 3.371623088632, -0.001586281827, 0.999529741071, 3.348657221666, -0.024552148794, 0.992721427549], ['cols', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['contract', 6, 0.03, 3.37253927736, -0.0006700931, 0.9998013485, 3.347973804822, -0.025235565638, 0.992518826178], ['errors', 15, 0.075, 3.377143753399, 0.00393438294, 1.001166361915, 3.370835420641, -0.002373949819, 0.999296234073], ['freeze', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['get', 16, 0.08, 3.377468067576, 0.004258697116, 1.001262506014, 3.375852096281, 0.002642725822, 1.000783445536], ['good', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['i', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['isinstance', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['items', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['json', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['key', 8, 0.04, 3.373984915915, 0.000775545455, 1.000229913228, 3.348967299366, -0.024242071094, 0.992813351194], ['limits', 7, 0.035, 3.373313903892, 0.000104533432, 1.00003098931, 3.3481086535, -0.02510071696, 0.992558802552], ['missing', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['parent', 6, 0.03, 3.37253927736, -0.0006700931, 0.9998013485, 3.347973804822, -0.025235565638, 0.992518826178], ['path', 8, 0.04, 3.373984915915, 0.000775545455, 1.000229913228, 3.348967299366, -0.024242071094, 0.992813351194], ['print', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['resolve', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['suction', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['sys', 3, 0.015, 3.369056125699, -0.004153244761, 0.998768755715, 3.353064692077, -0.020144678383, 0.994028037939], ['v', 7, 0.035, 3.373313903892, 0.000104533432, 1.00003098931, 3.3481086535, -0.02510071696, 0.992558802552], ['walk', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929], ['want', 6, 0.03, 3.37253927736, -0.0006700931, 0.9998013485, 3.347973804822, -0.025235565638, 0.992518826178], ['x', 4, 0.02, 3.370501764254, -0.002707606206, 0.999197320442, 3.350289974345, -0.022919396115, 0.993205462929]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.020999409909, -0.022919396115, -0.025235565638, 0.002642725822], [0.993774649717, 0.993205462929, 0.992518826178, 1.000783445536]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['errors'], [], ['get']])
        self.assertEqual(self.band_counts, [27, 1, 0, 1])
        self.assertEqual(self.top_elig, [['get', 16, 0.002642725822, 1.000783445536], ['errors', 15, -0.002373949819, 0.999296234073], ['__file__', 3, -0.020144678383, 0.994028037939], ['cols', 3, -0.020144678383, 0.994028037939], ['freeze', 3, -0.020144678383, 0.994028037939], ['isinstance', 3, -0.020144678383, 0.994028037939], ['items', 3, -0.020144678383, 0.994028037939], ['json', 3, -0.020144678383, 0.994028037939], ['missing', 3, -0.020144678383, 0.994028037939], ['resolve', 3, -0.020144678383, 0.994028037939]])
        self.assertEqual(self.bot_elig, [['contract', 6, -0.025235565638, 0.992518826178], ['parent', 6, -0.025235565638, 0.992518826178], ['want', 6, -0.025235565638, 0.992518826178], ['limits', 7, -0.02510071696, 0.992558802552], ['v', 7, -0.02510071696, 0.992558802552], ['check', 5, -0.024552148794, 0.992721427549], ['key', 8, -0.024242071094, 0.992813351194], ['path', 8, -0.024242071094, 0.992813351194], ['Path', 4, -0.022919396115, 0.993205462929], ['args', 4, -0.022919396115, 0.993205462929]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-brillouin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

