"""Identifier-efron-thisted parity for hw_interface_check.py (Issue #5809, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Efron-Thisted: t in 0.25,0.5,1.0,2.0,4.0, K in 1..10,
a_k(t)=(-1)^(k+1) V_k t^k, U_K(t)=sum a_k(t) k<=K, S_K(t)=V+U_K(t).
Indices [rows,pairs_K,succ_K,pairs_t,succ_t,damped,sens,comparators,
pairs_vs,shares]:
rows per (t,K): [t,K,terms a_1..a_K,U_K,S_K,unseen share U_K/S_K,
completeness V/S_K,log S_K (0 if S_K<=0),sum abs a_k,
cancellation abs(U_K)/sum abs a_k]; primary S_10(1.0), unseen U_10(1.0).
pairs_K diffs then ratios S_K(1.0) vs primary K=1..9;
succ_K successive diff,ratio K=1->...->10 at t=1.0;
pairs_t diffs then ratios S_10(t) vs primary t=0.25,0.5,2.0,4.0;
succ_t successive diff,ratio t=0.25->0.5->1.0->2.0->4.0 at K=10.
damped d in 0.5,0.75,0.9: [d,U_d=sum (-1)^(k+1)V_k d^(k-1) k<=10,
S_d=V+U_d,unseen share,completeness,diff vs primary,ratio].
sens: primary recomputed at (V_1+1),(max(V_1-1,0)),(V_2+1),
(max(V_2-1,0)),(V_3+1),(max(V_3-1,0)), V/other V_k unchanged,
[k,delta,S,delta vs primary,ratio] each.
comparators [Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), lambda_z=2V_2/V_1 (0 if V_1=0),
q_z=1-exp(-lambda_z), S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing 1-V_1/N,
GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios primary vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,Efron-Thisted signed term at t=1.0
(0.0 beyond truncation),abs share V_k/sum V_j j<=10
(0.0 beyond truncation)].
Eligible f_i>=3: per-id [id,f_i,p_i,loo primary,delta,ratio,
lot primary,delta,ratio] loo=remove one occurrence (spectrum rebuilt,
V drops only if f_i becomes 0), lot=exclude type entirely
(V and spectrum rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-efron-thisted anchors in repo Markdown (code search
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
    c0=collections.Counter(freq.values())
    Vk={k:c0.get(k,0) for k in range(1,11)}
    V1,V2,V3=Vk[1],Vk[2],Vk[3]
    mu=div(total,n)
    def U_of(vk,K,t):
        return sum(((-1)**(k+1))*vk.get(k,0)*(t**k) for k in range(1,K+1))
    def primary_of_freq(fr):
        vv=len(fr); cc=collections.Counter(fr.values())
        vk={k:cc.get(k,0) for k in range(1,11)}
        return vv+U_of(vk,10,1.0)
    rows=[]; S={}
    for t in [0.25,0.5,1.0,2.0,4.0]:
        for K in range(1,11):
            terms=[((-1)**(k+1))*Vk[k]*(t**k) for k in range(1,K+1)]
            U=sum(terms); s=n+U; S[(t,K)]=s
            abs_sum=sum(abs(x) for x in terms)
            rows.append([t,K,[r(x) for x in terms],r(U),r(s),r(div(U,s)),r(div(n,s)),
                         r(math.log(s)) if s>0 else 0.0,r(abs_sum),r(div(abs(U),abs_sum))])
    primary=S[(1.0,10)]
    pairs_K=[r(S[(1.0,K)]-primary) for K in range(1,10)]+[r(div(S[(1.0,K)],primary)) for K in range(1,10)]
    succ_K=[]
    for K in range(1,10):
        succ_K+=[r(S[(1.0,K+1)]-S[(1.0,K)]),r(div(S[(1.0,K+1)],S[(1.0,K)]))]
    pairs_t=[r(S[(t,10)]-primary) for t in [0.25,0.5,2.0,4.0]]+[r(div(S[(t,10)],primary)) for t in [0.25,0.5,2.0,4.0]]
    succ_t=[]
    for a,b in zip([0.25,0.5,1.0,2.0],[0.5,1.0,2.0,4.0]):
        succ_t+=[r(S[(b,10)]-S[(a,10)]),r(div(S[(b,10)],S[(a,10)]))]
    damped=[]
    for d in [0.5,0.75,0.9]:
        Ud=sum(((-1)**(k+1))*Vk[k]*(d**(k-1)) for k in range(1,11))
        sd=n+Ud
        damped.append([d,r(Ud),r(sd),r(div(Ud,sd)),r(div(n,sd)),r(sd-primary),r(div(sd,primary))])
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            sp=n+U_of(vk,10,1.0)
            sens.append([k,delta,r(sp),r(sp-primary),r(div(sp,primary))])
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,lam,qz,Sz,Scb,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[rows,pairs_K,succ_K,pairs_t,succ_t,damped,sens,comparators,pairs_vs,shares]
    denom10=sum(Vk.values())
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),
                         r(((-1)**(k+1))*v),r(div(v,denom10))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),0.0,0.0])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=primary_of_freq(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=primary_of_freq(lot_fr)
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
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


class TestHwInterfaceCheckIdentEfronThisted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[[0.25, 1, [4.0], 4.0, 63.0, 0.063492063492, 0.936507936508, 4.143134726392, 4.0, 1.0], [0.25, 2, [4.0, -0.875], 3.125, 62.125, 0.050301810865, 0.949698189135, 4.129148484417, 4.875, 0.641025641026], [0.25, 3, [4.0, -0.875, 0.140625], 3.265625, 62.265625, 0.052446675031, 0.947553324969, 4.131409507865, 5.015625, 0.651090342679], [0.25, 4, [4.0, -0.875, 0.140625, -0.03515625], 3.23046875, 62.23046875, 0.051911367774, 0.948088632226, 4.130844731093, 5.05078125, 0.639597834493], [0.25, 5, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625], 3.2314453125, 62.2314453125, 0.051926245587, 0.948073754413, 4.130860423645, 5.0517578125, 0.63966750435], [0.25, 6, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625, -0.000732421875], 3.230712890625, 62.230712890625, 0.051915087271, 0.948084912729, 4.130848654254, 5.052490234375, 0.639429813965], [0.25, 7, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625, -0.000732421875, 0.000122070312], 3.230834960938, 62.230834960938, 0.051916947008, 0.948083052992, 4.130850615829, 5.052612304688, 0.639438525283], [0.25, 8, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625, -0.000732421875, 0.000122070312, -3.0517578e-05], 3.230804443359, 62.230804443359, 0.051916482074, 0.948083517926, 4.130850125436, 5.052642822266, 0.639428623199], [0.25, 9, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625, -0.000732421875, 0.000122070312, -3.0517578e-05, 3.814697e-06], 3.230808258057, 62.230808258057, 0.051916540191, 0.948083459809, 4.130850186735, 5.052646636963, 0.639428895427], [0.25, 10, [4.0, -0.875, 0.140625, -0.03515625, 0.0009765625, -0.000732421875, 0.000122070312, -3.0517578e-05, 3.814697e-06, 0.0], 3.230808258057, 62.230808258057, 0.051916540191, 0.948083459809, 4.130850186735, 5.052646636963, 0.639428895427], [0.5, 1, [8.0], 8.0, 67.0, 0.119402985075, 0.880597014925, 4.204692619391, 8.0, 1.0], [0.5, 2, [8.0, -3.5], 4.5, 63.5, 0.070866141732, 0.929133858268, 4.151039905899, 11.5, 0.391304347826], [0.5, 3, [8.0, -3.5, 1.125], 5.625, 64.625, 0.087040618956, 0.912959381044, 4.168601332829, 12.625, 0.445544554455], [0.5, 4, [8.0, -3.5, 1.125, -0.5625], 5.0625, 64.0625, 0.079024390244, 0.920975609756, 4.159859169333, 13.1875, 0.383886255924], [0.5, 5, [8.0, -3.5, 1.125, -0.5625, 0.03125], 5.09375, 64.09375, 0.079473427596, 0.920526572404, 4.160346855273, 13.21875, 0.385342789598], [0.5, 6, [8.0, -3.5, 1.125, -0.5625, 0.03125, -0.046875], 5.046875, 64.046875, 0.078799707246, 0.921200292754, 4.159615237145, 13.265625, 0.380447585395], [0.5, 7, [8.0, -3.5, 1.125, -0.5625, 0.03125, -0.046875, 0.015625], 5.0625, 64.0625, 0.079024390244, 0.920975609756, 4.159859169333, 13.28125, 0.381176470588], [0.5, 8, [8.0, -3.5, 1.125, -0.5625, 0.03125, -0.046875, 0.015625, -0.0078125], 5.0546875, 64.0546875, 0.078912062447, 0.921087937553, 4.159737210677, 13.2890625, 0.380364491476], [0.5, 9, [8.0, -3.5, 1.125, -0.5625, 0.03125, -0.046875, 0.015625, -0.0078125, 0.001953125], 5.056640625, 64.056640625, 0.078940146965, 0.921059853035, 4.159767701735, 13.291015625, 0.380455547392], [0.5, 10, [8.0, -3.5, 1.125, -0.5625, 0.03125, -0.046875, 0.015625, -0.0078125, 0.001953125, 0.0], 5.056640625, 64.056640625, 0.078940146965, 0.921059853035, 4.159767701735, 13.291015625, 0.380455547392], [1.0, 1, [16.0], 16.0, 75.0, 0.213333333333, 0.786666666667, 4.317488113536, 16.0, 1.0], [1.0, 2, [16.0, -14.0], 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 30.0, 0.066666666667], [1.0, 3, [16.0, -14.0, 9.0], 11.0, 70.0, 0.157142857143, 0.842857142857, 4.248495242049, 39.0, 0.282051282051], [1.0, 4, [16.0, -14.0, 9.0, -9.0], 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 48.0, 0.041666666667], [1.0, 5, [16.0, -14.0, 9.0, -9.0, 1.0], 3.0, 62.0, 0.048387096774, 0.951612903226, 4.127134385045, 49.0, 0.061224489796], [1.0, 6, [16.0, -14.0, 9.0, -9.0, 1.0, -3.0], 0.0, 59.0, 0.0, 1.0, 4.077537443906, 52.0, 0.0], [1.0, 7, [16.0, -14.0, 9.0, -9.0, 1.0, -3.0, 2.0], 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 54.0, 0.037037037037], [1.0, 8, [16.0, -14.0, 9.0, -9.0, 1.0, -3.0, 2.0, -2.0], 0.0, 59.0, 0.0, 1.0, 4.077537443906, 56.0, 0.0], [1.0, 9, [16.0, -14.0, 9.0, -9.0, 1.0, -3.0, 2.0, -2.0, 1.0], 1.0, 60.0, 0.016666666667, 0.983333333333, 4.094344562222, 57.0, 0.017543859649], [1.0, 10, [16.0, -14.0, 9.0, -9.0, 1.0, -3.0, 2.0, -2.0, 1.0, 0.0], 1.0, 60.0, 0.016666666667, 0.983333333333, 4.094344562222, 57.0, 0.017543859649], [2.0, 1, [32.0], 32.0, 91.0, 0.351648351648, 0.648351648352, 4.510859506517, 32.0, 1.0], [2.0, 2, [32.0, -56.0], -24.0, 35.0, -0.685714285714, 1.685714285714, 3.555348061489, 88.0, 0.272727272727], [2.0, 3, [32.0, -56.0, 72.0], 48.0, 107.0, 0.448598130841, 0.551401869159, 4.672828834462, 160.0, 0.3], [2.0, 4, [32.0, -56.0, 72.0, -144.0], -96.0, -37.0, 0.0, 0.0, 0.0, 304.0, 0.315789473684], [2.0, 5, [32.0, -56.0, 72.0, -144.0, 32.0], -64.0, -5.0, 0.0, 0.0, 0.0, 336.0, 0.190476190476], [2.0, 6, [32.0, -56.0, 72.0, -144.0, 32.0, -192.0], -256.0, -197.0, 0.0, 0.0, 0.0, 528.0, 0.484848484848], [2.0, 7, [32.0, -56.0, 72.0, -144.0, 32.0, -192.0, 256.0], 0.0, 59.0, 0.0, 1.0, 4.077537443906, 784.0, 0.0], [2.0, 8, [32.0, -56.0, 72.0, -144.0, 32.0, -192.0, 256.0, -512.0], -512.0, -453.0, 0.0, 0.0, 0.0, 1296.0, 0.395061728395], [2.0, 9, [32.0, -56.0, 72.0, -144.0, 32.0, -192.0, 256.0, -512.0, 512.0], 0.0, 59.0, 0.0, 1.0, 4.077537443906, 1808.0, 0.0], [2.0, 10, [32.0, -56.0, 72.0, -144.0, 32.0, -192.0, 256.0, -512.0, 512.0, 0.0], 0.0, 59.0, 0.0, 1.0, 4.077537443906, 1808.0, 0.0], [4.0, 1, [64.0], 64.0, 123.0, 0.520325203252, 0.479674796748, 4.812184355372, 64.0, 1.0], [4.0, 2, [64.0, -224.0], -160.0, -101.0, 0.0, 0.0, 0.0, 288.0, 0.555555555556], [4.0, 3, [64.0, -224.0, 576.0], 416.0, 475.0, 0.875789473684, 0.124210526316, 6.163314804035, 864.0, 0.481481481481], [4.0, 4, [64.0, -224.0, 576.0, -2304.0], -1888.0, -1829.0, 0.0, 0.0, 0.0, 3168.0, 0.59595959596], [4.0, 5, [64.0, -224.0, 576.0, -2304.0, 1024.0], -864.0, -805.0, 0.0, 0.0, 0.0, 4192.0, 0.206106870229], [4.0, 6, [64.0, -224.0, 576.0, -2304.0, 1024.0, -12288.0], -13152.0, -13093.0, 0.0, 0.0, 0.0, 16480.0, 0.798058252427], [4.0, 7, [64.0, -224.0, 576.0, -2304.0, 1024.0, -12288.0, 32768.0], 19616.0, 19675.0, 0.997001270648, 0.002998729352, 9.887104073286, 49248.0, 0.398310591293], [4.0, 8, [64.0, -224.0, 576.0, -2304.0, 1024.0, -12288.0, 32768.0, -131072.0], -111456.0, -111397.0, 0.0, 0.0, 0.0, 180320.0, 0.618101153505], [4.0, 9, [64.0, -224.0, 576.0, -2304.0, 1024.0, -12288.0, 32768.0, -131072.0, 262144.0], 150688.0, 150747.0, 0.99960861576, 0.00039138424, 11.923358213894, 442464.0, 0.340565560136], [4.0, 10, [64.0, -224.0, 576.0, -2304.0, 1024.0, -12288.0, 32768.0, -131072.0, 262144.0, 0.0], 150688.0, 150747.0, 0.99960861576, 0.00039138424, 11.923358213894, 442464.0, 0.340565560136]], [15.0, 1.0, 10.0, 1.0, 2.0, -1.0, 1.0, -1.0, 0.0, 1.25, 1.016666666667, 1.166666666667, 1.016666666667, 1.033333333333, 0.983333333333, 1.016666666667, 0.983333333333, 1.0], [-14.0, 0.813333333333, 9.0, 1.147540983607, -9.0, 0.871428571429, 1.0, 1.016393442623, -3.0, 0.951612903226, 2.0, 1.033898305085, -2.0, 0.967213114754, 1.0, 1.016949152542, 0.0, 1.0], [2.230808258057, 4.056640625, -1.0, 150687.0, 1.037180137634, 1.067610677083, 0.983333333333, 2512.45], [1.825832366943, 1.02933968589, -4.056640625, 0.936671036985, -1.0, 0.983333333333, 150688.0, 2555.033898305085], [[0.5, 10.11328125, 69.11328125, 0.146329056689, 0.853670943311, 9.11328125, 1.151888020833], [0.75, 6.559219360352, 65.559219360352, 0.100050296882, 0.899949703118, 5.559219360352, 1.092653656006], [0.9, 3.55038541, 62.55038541, 0.056760408217, 0.943239591783, 2.55038541, 1.0425064235]], [[1, 1, 61.0, 1.0, 1.016666666667], [1, -1, 59.0, -1.0, 0.983333333333], [2, 1, 59.0, -1.0, 0.983333333333], [2, -1, 61.0, 1.0, 1.016666666667], [3, 1, 61.0, 1.0, 1.016666666667], [3, -1, 59.0, -1.0, 0.983333333333]], [68.142857142857, 67.0, 1.75, 0.82622605655, 71.40902847629, 109.283450704225, 74.92, 76.969648241206, 67.358731822249, 0.92, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [-8.142857142857, -7.0, 58.25, 59.17377394345, -11.40902847629, -49.283450704225, -14.92, -16.969648241206, -7.358731822249, 59.08, -4.130434782609, 49.05312838257, 55.828069990999, 59.705, 0.880503144654, 0.89552238806, 34.285714285714, 72.619350992837, 0.840229888016, 0.549030979653, 0.800854244527, 0.779528052564, 0.890753112133, 65.217391304348, 0.935593220339, 5.481017965395, 14.381832837692, 203.389830508475], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 16, 0.280701754386], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, -14, 0.245614035088], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 9, 0.157894736842], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, -9, 0.157894736842], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 1, 0.017543859649], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, -3, 0.052631578947], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 2, 0.035087719298], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, -2, 0.035087719298], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 1, 0.017543859649], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['__file__', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['append', 9, 0.045, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['args', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['argv', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['check', 5, 0.025, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['cols', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['contract', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['errors', 15, 0.075, 60.0, 0.0, 1.0, 59.0, -1.0, 0.983333333333], ['freeze', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['get', 16, 0.08, 60.0, 0.0, 1.0, 59.0, -1.0, 0.983333333333], ['good', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['i', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['isinstance', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['items', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['json', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['key', 8, 0.04, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['limits', 7, 0.035, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['missing', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['parent', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['path', 8, 0.04, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['print', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['resolve', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['suction', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['sys', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['v', 7, 0.035, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['walk', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['want', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['x', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.965517241379, -1.0, -2.0, 0.0], [0.983908045977, 0.983333333333, 0.966666666667, 1.0], [0.068965517241, 0.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['__file__', 'append', 'check', 'cols', 'freeze', 'isinstance', 'items', 'json', 'limits', 'missing', 'resolve', 'sys', 'v'], ['errors', 'get'], [], ['Path', 'args', 'argv', 'contract', 'good', 'i', 'key', 'parent', 'path', 'print', 'suction', 'walk', 'want', 'x'], []])
        self.assertEqual(self.band_counts, [13, 2, 0, 14, 0])
        self.assertEqual(self.top_elig, [['get', 16, -1.0, 0.983333333333, 0.0], ['errors', 15, -1.0, 0.983333333333, 0.0], ['append', 9, -2.0, 0.966666666667, -2.0], ['key', 8, 0.0, 1.0, 2.0], ['path', 8, 0.0, 1.0, 2.0], ['limits', 7, -2.0, 0.966666666667, -2.0], ['v', 7, -2.0, 0.966666666667, -2.0], ['contract', 6, 0.0, 1.0, 2.0], ['parent', 6, 0.0, 1.0, 2.0], ['want', 6, 0.0, 1.0, 2.0]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -2.0, 0.966666666667, -2.0], ['cols', 3, -2.0, 0.966666666667, -2.0], ['freeze', 3, -2.0, 0.966666666667, -2.0], ['isinstance', 3, -2.0, 0.966666666667, -2.0], ['items', 3, -2.0, 0.966666666667, -2.0], ['json', 3, -2.0, 0.966666666667, -2.0], ['missing', 3, -2.0, 0.966666666667, -2.0], ['resolve', 3, -2.0, 0.966666666667, -2.0], ['sys', 3, -2.0, 0.966666666667, -2.0], ['Path', 4, 0.0, 1.0, 2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-efron-thisted" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

