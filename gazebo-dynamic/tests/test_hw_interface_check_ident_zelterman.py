"""Identifier-zelterman parity for hw_interface_check.py (Issue #5719, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [core,fit,sensitivity,comparators,pairs_vs,shares]:
core [V_1,V_2,V_2/V_1,V_1/V,V_2/V,2V_2/N,V_1/N,lambda_z=2V_2/V_1
(0 if V_1=0),q_z=1-exp(-lambda_z),S_z=V/q_z (V if q_z<=0),unseen,
completeness V/S_z,unseen share,unseen/observed,log S_z,log unseen
(0 if unseen<=0)]; fit [expected singletons S_z lambda exp(-lambda),
expected doubletons S_z lambda^2/2 exp(-lambda),residuals V_1-e1,
V_2-e2,ratios V_1/e1,V_2/e2,expected unseen S_z exp(-lambda),
unseen-expected,unseen/expected]; sensitivity [dS_z/dlambda=
-V exp(-lambda)/q_z^2 (0 if q_z<=0),elasticity, then for
(V_1+1,V_2),(max(V_1-1,0),V_2),(V_1,V_2+1),(V_1,max(V_2-1,0)):
S_z perturbed,delta,ratio (V unchanged)];
comparators [Chao1,Chao1_bc,jackknife-1,jackknife-2 (0 if N<2),
bootstrap,Good-Turing 1-V_1/N,GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N,Menhinick V/sqrt N,TTR]; pairs_vs diffs then
ratios S_z vs each comparator; shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_z,delta,ratio,lot S_z,
delta,ratio] loo=f_i-1 (N-1,V unchanged), lot=exclude type
(N-f_i,V-1), same Zelterman fallback; aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-zelterman anchors in repo Markdown (code search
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
    def vk(k,fr=None):
        fr=freq if fr is None else fr
        return sum(1 for f in fr.values() if f==k)
    V1,V2=vk(1),vk(2)
    mu=div(total,n)
    def sz_raw(V,v1,v2):
        lam=2*v2/v1 if v1>0 else 0.0
        qq=1-math.exp(-lam) if lam>0 else 0.0
        return lam,qq,(V/qq if qq>0 else float(V))
    lam,qz,Sz=sz_raw(n,V1,V2)
    unseen=Sz-n
    core=[V1,V2,r(div(V2,V1)),r(div(V1,n)),r(div(V2,n)),r(div(2*V2,total)),r(div(V1,total)),
        r(lam),r(qz),r(Sz),r(unseen),r(div(n,Sz)),r(div(unseen,Sz)),r(div(unseen,n)),
        r(math.log(Sz)) if Sz>0 else 0.0, r(math.log(unseen)) if unseen>0 else 0.0]
    e1=Sz*lam*math.exp(-lam) if lam>0 else 0.0
    e2=Sz*(lam*lam/2)*math.exp(-lam) if lam>0 else 0.0
    eu=Sz*math.exp(-lam) if lam>0 else 0.0
    fit=[r(e1),r(e2),r(V1-e1),r(V2-e2),r(div(V1,e1)),r(div(V2,e2)),r(eu),r(unseen-eu),r(div(unseen,eu))]
    deriv=-n*math.exp(-lam)/(qz*qz) if qz>0 else 0.0
    elast=div(lam,Sz)*deriv
    sens=[r(deriv),r(elast)]
    for v1p,v2p in [(V1+1,V2),(max(V1-1,0),V2),(V1,V2+1),(V1,max(V2-1,0))]:
        _,_,sp=sz_raw(n,v1p,v2p)
        sens += [r(sp),r(sp-Sz),r(div(sp,Sz))]
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    jack1=n + div(V1*(total-1),total) if total>0 else 0.0
    jack2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    boot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    gt=1-div(V1,total)
    gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(Sz-x) for x in comps]+[r(div(Sz,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,fit,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=vk(k);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        _,_,loo=sz_raw(n,sum(1 for x in loo_fr.values() if x==1),sum(1 for x in loo_fr.values() if x==2))
        lot_fr={k:x for k,x in freq.items() if k!=v}
        _,_,lot=sz_raw(n-1,sum(1 for x in lot_fr.values() if x==1),sum(1 for x in lot_fr.values() if x==2))
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-Sz),r(div(loo,Sz)),r(lot),r(lot-Sz),r(div(lot,Sz))])
    agg=[len(per_id),agg4([p[7] for p in per_id]),agg4([p[8] for p in per_id]),agg4([p[4] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[7]<-1),
           sorted(p[0] for p in per_id if -1<=p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<0),
           sorted(p[0] for p in per_id if 0<=p[7]<0.1),
           sorted(p[0] for p in per_id if p[7]>=0.1)]
    top_elig=[[p[0],p[1],p[7],p[8],p[4]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8],p[4]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestHwInterfaceCheckIdentZelterman(unittest.TestCase):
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
        self.assertEqual(self.indices, [[16, 14, 0.875, 0.271186440678, 0.237288135593, 0.14, 0.08, 1.75, 0.82622605655, 71.40902847629, 12.40902847629, 0.82622605655, 0.17377394345, 0.210322516547, 4.268424310599, 2.518424310599], [21.715799833508, 19.001324854319, -5.715799833508, -5.001324854319, 0.736790729454, 0.736790729454, 12.40902847629, 0.0, 1.0], [-15.01892657333, -0.368064403958, 73.075476157262, 1.666447680971, 1.023336652473, 69.792607739149, -1.616420737141, 0.977363916417, 69.686819965308, -1.722208510982, 0.975882482261, 73.466389907986, 2.057361431696, 1.028810942756], [68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 0.92, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [3.266171333433, 4.40902847629, -3.51097152371, -5.560619764916, 4.050296654041, 70.48902847629, 7.278593693681, 60.46215685886, 67.237098467289, 71.11402847629, 1.047931235501, 1.065806395169, 0.953137059214, 0.927755681727, 1.060130239161, 77.618509213359, 1.113496715224, 6.523236132832, 17.116545177467, 242.064503309458], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['__file__', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['append', 9, 0.045, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['args', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['argv', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['check', 5, 0.025, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['cols', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['contract', 6, 0.03, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['errors', 15, 0.075, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['freeze', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['get', 16, 0.08, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['good', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['i', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['isinstance', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['items', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['json', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['key', 8, 0.04, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['limits', 7, 0.035, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['missing', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['parent', 6, 0.03, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['path', 8, 0.04, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['print', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['resolve', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['suction', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['sys', 3, 0.015, 69.686819965308, -1.722208510982, 0.975882482261, 70.198705959743, -1.210322516547, 0.983050847458], ['v', 7, 0.035, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['walk', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['want', 6, 0.03, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458], ['x', 4, 0.02, 71.40902847629, 0.0, 1.0, 70.198705959743, -1.210322516547, 0.983050847458]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-1.210322516547, -1.210322516547, -1.210322516547, -1.210322516547], [0.983050847458, 0.983050847458, 0.983050847458, 0.983050847458], [-0.534478503408, 0.0, -1.722208510982, 0.0]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], []])
        self.assertEqual(self.band_counts, [29, 0, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -1.210322516547, 0.983050847458, 0.0], ['errors', 15, -1.210322516547, 0.983050847458, 0.0], ['append', 9, -1.210322516547, 0.983050847458, 0.0], ['key', 8, -1.210322516547, 0.983050847458, 0.0], ['path', 8, -1.210322516547, 0.983050847458, 0.0], ['limits', 7, -1.210322516547, 0.983050847458, 0.0], ['v', 7, -1.210322516547, 0.983050847458, 0.0], ['contract', 6, -1.210322516547, 0.983050847458, 0.0], ['parent', 6, -1.210322516547, 0.983050847458, 0.0], ['want', 6, -1.210322516547, 0.983050847458, 0.0]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['cols', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['freeze', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['isinstance', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['items', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['json', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['missing', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['resolve', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['sys', 3, -1.210322516547, 0.983050847458, -1.722208510982], ['Path', 4, -1.210322516547, 0.983050847458, 0.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-zelterman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

