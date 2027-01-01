"""Identifier-chao-bunge parity for hw_interface_check.py (Issue #5749, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]:
rows for cutoff r=3,5,10,15,inf: [r,D_r=sum_{k<=r}V_k,A_r=sum kV_k,
B_r=sum k(k-1)V_k,unseen_r=A_r^2/B_r (0 if B_r<=0),S_cb(r)=V+unseen_r,
completeness V/S_cb,unseen share,unseen/observed,log S_cb,log unseen
(0 if unseen<=0),D_r/V,A_r/N,B_r/N]; primary S_cb(10).
pairs: diffs then ratios S_cb(r) vs S_cb(10) for r=3,5,15,inf.
succ: successive diff,ratio 3->5->10->15->inf.
gamma at r=10: [truncated mean m=A_10/D_10,second moment
sum k^2 V_k/D_10,variance, variance/mean,shape m^2/var,scale var/m
(0 if var<=0),CV sqrt(var)/m].
sens: S_cb(10) at (V_1+1),(max(V_1-1,0)),(V_2+1),(max(V_2-1,0))
adjusting V_k, V and N unchanged: [S,delta,ratio] each.
comparators [lambda_z=2V_2/V_1 (0 if V_1=0),q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0),Chao1,Chao1_bc,jackknife-1,jackknife-2
(0 if N<2),bootstrap,Good-Turing 1-V_1/N,GT richness V/(1-V_1/N)
(V if denom<=0),Margalef (V-1)/ln N,Menhinick V/sqrt N,TTR];
pairs_vs diffs then ratios S_cb(10) vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_cb(10),delta,ratio,
lot S_cb(10),delta,ratio] loo=f_i-1 (N-1,V unchanged), lot=exclude
type (N-f_i,V-1), V_k rebuilt, same fallback; aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-bunge anchors in repo Markdown (code search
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
    def vk_of(fr):
        c=collections.Counter(fr.values())
        return c
    def cb(fr, V):
        # returns S_cb(10) raw
        c=vk_of(fr)
        A=sum(k*c.get(k,0) for k in range(1,11))
        B=sum(k*(k-1)*c.get(k,0) for k in range(1,11))
        unseen=A*A/B if B>0 else 0.0
        return V+unseen
    c0=vk_of(freq); V1,V2=c0.get(1,0),c0.get(2,0)
    mu=div(total,n)
    cutoffs=[3,5,10,15,None]
    rows=[]; S={}
    for rr in cutoffs:
        ks=range(1,rr+1) if rr is not None else sorted(c0)
        D=sum(c0.get(k,0) for k in ks)
        A=sum(k*c0.get(k,0) for k in ks)
        B=sum(k*(k-1)*c0.get(k,0) for k in ks)
        unseen=A*A/B if B>0 else 0.0
        s=n+unseen; S[rr]=s
        rows.append([rr if rr is not None else "inf",D,A,B,r(unseen),r(s),r(div(n,s)),r(div(unseen,s)),r(div(unseen,n)),
            r(math.log(s)) if s>0 else 0.0, r(math.log(unseen)) if unseen>0 else 0.0,
            r(div(D,n)),r(div(A,total)),r(div(B,total))])
    primary=S[10]
    pairs=[r(S[rr]-primary) for rr in [3,5,15,None]]+[r(div(S[rr],primary)) for rr in [3,5,15,None]]
    succ=[]
    order=[3,5,10,15,None]
    for a,b in zip(order,order[1:]):
        succ += [r(S[b]-S[a]),r(div(S[b],S[a]))]
    # gamma diagnostics r=10
    D10=sum(c0.get(k,0) for k in range(1,11))
    A10=sum(k*c0.get(k,0) for k in range(1,11))
    m=div(A10,D10)
    second=div(sum(k*k*c0.get(k,0) for k in range(1,11)),D10)
    var=second-m*m
    gamma=[r(m),r(second),r(var),r(div(var,m)),
        r(div(m*m,var)) if var>0 else 0.0,
        r(div(var,m)) if var>0 else 0.0,
        r(div(math.sqrt(var),m)) if var>0 and m>0 else 0.0]
    # sensitivity V1/V2 perturbations, V,N unchanged: adjust freq counter manually via cb on synthetic freq dict
    sens=[]
    for dv1,dv2 in [(1,0),(-1,0),(0,1),(0,-1)]:
        # build synthetic frequency multiset: adjust counts V1,V2 then cb needs fr values; construct list
        vals=[]
        for k,cnt in c0.items():
            cc=cnt
            if k==1: cc=max(cnt+dv1,0) if dv1<0 else cnt+dv1
            if k==2: cc=max(cnt+dv2,0) if dv2<0 else cnt+dv2
            vals += [k]*cc
        # cb from vals: A,B truncated
        A=sum(k for k in vals if k<=10); B=sum(k*(k-1) for k in vals if k<=10)
        unseen=A*A/B if B>0 else 0.0; sp=n+unseen
        sens += [r(sp),r(sp-primary),r(div(sp,primary))]
    lam=2*V2/V1 if V1>0 else 0.0
    qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    jack1=n + div(V1*(total-1),total) if total>0 else 0.0
    jack2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    boot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[lam,qz,Sz,Sc,Sbc,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=c0.get(k,0);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1; loo=cb(loo_fr,n)
        lot_fr={k:x for k,x in freq.items() if k!=v}; lot=cb(lot_fr,n-1)
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),r(lot),r(lot-primary),r(div(lot,primary))])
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
        return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
                [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
                [len(b) for b in bands],top_elig,bot_elig,ttr,0.0,0.0,0.0,
                [[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
            [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
            [len(b) for b in bands],top_elig,bot_elig,ttr,r(mu),r(q(fs,0.5)),
            r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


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


class TestHwInterfaceCheckIdentChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,cls.exactly_two,
         cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,cls.band_counts,
         cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,cls.median,cls.pop_std,
         cls.lists,cls.counts,cls.top_shares)=_profile(cls.seq,cls.freq)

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
        self.assertEqual(self.indices, [[[3, 39, 71, 82, 61.475609756098, 120.475609756098, 0.489725680737, 0.510274319263, 1.041959487391, 4.79144732378, 4.118640506818, 0.661016949153, 0.355, 0.41], [5, 49, 112, 210, 59.733333333333, 118.733333333333, 0.496911847277, 0.503088152723, 1.012429378531, 4.776880082187, 4.089890211873, 0.830508474576, 0.56, 1.05], [10, 57, 169, 568, 50.283450704225, 109.283450704225, 0.539880463325, 0.460119536675, 0.852261876343, 4.693944972046, 3.917676011125, 0.966101694915, 0.845, 2.84], [15, 58, 184, 778, 43.516709511568, 102.516709511568, 0.575515935706, 0.424484064294, 0.737571347654, 4.630025804917, 3.77314499104, 0.983050847458, 0.92, 3.89], ['inf', 59, 200, 1018, 39.292730844794, 98.292730844794, 0.600247846335, 0.399752153665, 0.665978488895, 4.587950075739, 3.671039535986, 1.0, 1.0, 5.09]], [11.192159051872, 9.449882629108, -6.766741192657, -10.990719859432, 1.102414034145, 1.086471305291, 0.938080824232, 0.899429238475], [-1.742276422764, 0.985538347336, -9.449882629108, 0.920410870614, -6.766741192657, 0.938080824232, -4.223978666774, 0.958797168902], [2.964912280702, 12.929824561404, 4.139119729147, 1.39603446486, 2.123810232005, 1.39603446486, 0.686186462217], [109.880281690141, 0.596830985916, 1.005461311681, 108.69014084507, -0.593309859155, 0.994570908447, 110.3, 1.016549295775, 1.009301950929, 108.273851590106, -1.009599114119, 0.990761646822], [1.75, 0.82622605655, 71.40902847629, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 0.92, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [107.533450704225, 108.457224647676, 37.874422227935, 41.140593561368, 42.283450704225, 34.363450704225, 32.313802463019, 41.924718881976, 108.363450704225, 45.153015921617, 98.336579086796, 105.111520695225, 108.988450704225, 62.4476861167, 132.26822107331, 1.530387025788, 1.603740366729, 1.631096279168, 1.458668589218, 1.419825258416, 1.622409563657, 118.786359461115, 1.704080926235, 9.983075943836, 26.194938665906, 370.452375268561], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['__file__', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['append', 9, 0.045, 110.130434782609, 0.846984078383, 1.007750341638, 109.612903225806, 0.329452521581, 1.003014660678], ['args', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['argv', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['check', 5, 0.025, 109.4, 0.116549295775, 1.001066486234, 107.080291970803, -2.203158733422, 0.979839960038], ['cols', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['contract', 6, 0.03, 109.58064516129, 0.297194457065, 1.002719482732, 107.384758364312, -1.898692339913, 0.982625984743], ['errors', 15, 0.075, 109.283450704225, 0.0, 1.0, 108.283450704225, -1.0, 0.990849483672], ['freeze', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['get', 16, 0.08, 109.283450704225, 0.0, 1.0, 108.283450704225, -1.0, 0.990849483672], ['good', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['i', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['isinstance', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['items', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['json', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['key', 8, 0.04, 109.945848375451, 0.662397671226, 1.006061280706, 108.626953125, -0.656497579225, 0.993992708182], ['limits', 7, 0.035, 109.762589928058, 0.479139223832, 1.004384371291, 107.893536121673, -1.389914582552, 0.987281563918], ['missing', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['parent', 6, 0.03, 109.58064516129, 0.297194457065, 1.002719482732, 107.384758364312, -1.898692339913, 0.982625984743], ['path', 8, 0.04, 109.945848375451, 0.662397671226, 1.006061280706, 108.626953125, -0.656497579225, 0.993992708182], ['print', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['resolve', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['suction', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['sys', 3, 0.015, 109.042553191489, -0.240897512736, 0.997795663376, 107.032028469751, -2.251422234474, 0.979398324083], ['v', 7, 0.035, 109.762589928058, 0.479139223832, 1.004384371291, 107.893536121673, -1.389914582552, 0.987281563918], ['walk', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547], ['want', 6, 0.03, 109.58064516129, 0.297194457065, 1.002719482732, 107.384758364312, -1.898692339913, 0.982625984743], ['x', 4, 0.02, 109.220640569395, -0.06281013483, 0.999425254836, 106.965827338129, -2.317623366096, 0.978792549547]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-1.889104067595, -2.251422234474, -2.317623366096, 0.329452521581], [0.982713722385, 0.979398324083, 0.978792549547, 1.003014660678], [0.048442127841, -0.06281013483, -0.240897512736, 0.846984078383]])
        self.assertEqual(self.bands, [['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'limits', 'missing', 'parent', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['errors', 'get', 'key', 'path'], [], [], ['append']])
        self.assertEqual(self.band_counts, [24, 4, 0, 0, 1])
        self.assertEqual(self.top_elig, [['get', 16, -1.0, 0.990849483672, 0.0], ['errors', 15, -1.0, 0.990849483672, 0.0], ['append', 9, 0.329452521581, 1.003014660678, 0.846984078383], ['key', 8, -0.656497579225, 0.993992708182, 0.662397671226], ['path', 8, -0.656497579225, 0.993992708182, 0.662397671226], ['limits', 7, -1.389914582552, 0.987281563918, 0.479139223832], ['v', 7, -1.389914582552, 0.987281563918, 0.479139223832], ['contract', 6, -1.898692339913, 0.982625984743, 0.297194457065], ['parent', 6, -1.898692339913, 0.982625984743, 0.297194457065], ['want', 6, -1.898692339913, 0.982625984743, 0.297194457065]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['cols', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['freeze', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['isinstance', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['items', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['json', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['missing', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['resolve', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['sys', 3, -2.251422234474, 0.979398324083, -0.240897512736], ['Path', 4, -2.317623366096, 0.978792549547, -0.06281013483]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-bunge" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

