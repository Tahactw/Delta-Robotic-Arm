"""Identifier-efron-thisted parity for kinematics.py (Issue #5810, static, no sim).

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


class TestKinematicsIdentEfronThisted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[[0.25, 1, [3.0], 3.0, 61.0, 0.049180327869, 0.950819672131, 4.110873864173, 3.0, 1.0], [0.25, 2, [3.0, -1.0], 2.0, 60.0, 0.033333333333, 0.966666666667, 4.094344562222, 4.0, 0.5], [0.25, 3, [3.0, -1.0, 0.234375], 2.234375, 60.234375, 0.037094682231, 0.962905317769, 4.098243202638, 4.234375, 0.527675276753], [0.25, 4, [3.0, -1.0, 0.234375, -0.015625], 2.21875, 60.21875, 0.036844836533, 0.963155163467, 4.097983765615, 4.25, 0.522058823529], [0.25, 5, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125], 2.2236328125, 60.2236328125, 0.036922927241, 0.963077072759, 4.098064846915, 4.2548828125, 0.5226072986], [0.25, 6, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125, -0.000244140625], 2.223388671875, 60.223388671875, 0.036919023006, 0.963080976994, 4.098060793006, 4.255126953125, 0.522519938034], [0.25, 7, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125, -0.000244140625, 6.1035156e-05], 2.223449707031, 60.223449707031, 0.036919999068, 0.963080000932, 4.098061806485, 4.255187988281, 0.522526786867], [0.25, 8, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125, -0.000244140625, 6.1035156e-05, -1.5258789e-05], 2.223434448242, 60.223434448242, 0.036919755052, 0.963080244948, 4.098061553115, 4.25520324707, 0.522521327218], [0.25, 9, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125, -0.000244140625, 6.1035156e-05, -1.5258789e-05, 3.814697e-06], 2.223438262939, 60.223438262939, 0.036919816056, 0.963080183944, 4.098061616458, 4.255207061768, 0.522521755267], [0.25, 10, [3.0, -1.0, 0.234375, -0.015625, 0.0048828125, -0.000244140625, 6.1035156e-05, -1.5258789e-05, 3.814697e-06, 0.0], 2.223438262939, 60.223438262939, 0.036919816056, 0.963080183944, 4.098061616458, 4.255207061768, 0.522521755267], [0.5, 1, [6.0], 6.0, 64.0, 0.09375, 0.90625, 4.15888308336, 6.0, 1.0], [0.5, 2, [6.0, -4.0], 2.0, 60.0, 0.033333333333, 0.966666666667, 4.094344562222, 10.0, 0.2], [0.5, 3, [6.0, -4.0, 1.875], 3.875, 61.875, 0.062626262626, 0.937373737374, 4.125116220889, 11.875, 0.326315789474], [0.5, 4, [6.0, -4.0, 1.875, -0.25], 3.625, 61.625, 0.058823529412, 0.941176470588, 4.121067632363, 12.125, 0.298969072165], [0.5, 5, [6.0, -4.0, 1.875, -0.25, 0.15625], 3.78125, 61.78125, 0.061203844208, 0.938796155792, 4.123599920371, 12.28125, 0.307888040712], [0.5, 6, [6.0, -4.0, 1.875, -0.25, 0.15625, -0.015625], 3.765625, 61.765625, 0.060966354667, 0.939033645333, 4.123346979937, 12.296875, 0.306226175349], [0.5, 7, [6.0, -4.0, 1.875, -0.25, 0.15625, -0.015625, 0.0078125], 3.7734375, 61.7734375, 0.061085114456, 0.938914885544, 4.123473458151, 12.3046875, 0.306666666667], [0.5, 8, [6.0, -4.0, 1.875, -0.25, 0.15625, -0.015625, 0.0078125, -0.00390625], 3.76953125, 61.76953125, 0.061025738317, 0.938974261683, 4.123410221044, 12.30859375, 0.306251983497], [0.5, 9, [6.0, -4.0, 1.875, -0.25, 0.15625, -0.015625, 0.0078125, -0.00390625, 0.001953125], 3.771484375, 61.771484375, 0.061055427325, 0.938944572675, 4.123441840097, 12.310546875, 0.306362049818], [0.5, 10, [6.0, -4.0, 1.875, -0.25, 0.15625, -0.015625, 0.0078125, -0.00390625, 0.001953125, 0.0], 3.771484375, 61.771484375, 0.061055427325, 0.938944572675, 4.123441840097, 12.310546875, 0.306362049818], [1.0, 1, [12.0], 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 12.0, 1.0], [1.0, 2, [12.0, -16.0], -4.0, 54.0, -0.074074074074, 1.074074074074, 3.988984046564, 28.0, 0.142857142857], [1.0, 3, [12.0, -16.0, 15.0], 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 43.0, 0.255813953488], [1.0, 4, [12.0, -16.0, 15.0, -4.0], 7.0, 65.0, 0.107692307692, 0.892307692308, 4.174387269896, 47.0, 0.148936170213], [1.0, 5, [12.0, -16.0, 15.0, -4.0, 5.0], 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 52.0, 0.230769230769], [1.0, 6, [12.0, -16.0, 15.0, -4.0, 5.0, -1.0], 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 53.0, 0.207547169811], [1.0, 7, [12.0, -16.0, 15.0, -4.0, 5.0, -1.0, 1.0], 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 54.0, 0.222222222222], [1.0, 8, [12.0, -16.0, 15.0, -4.0, 5.0, -1.0, 1.0, -1.0], 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 55.0, 0.2], [1.0, 9, [12.0, -16.0, 15.0, -4.0, 5.0, -1.0, 1.0, -1.0, 1.0], 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 56.0, 0.214285714286], [1.0, 10, [12.0, -16.0, 15.0, -4.0, 5.0, -1.0, 1.0, -1.0, 1.0, 0.0], 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 56.0, 0.214285714286], [2.0, 1, [24.0], 24.0, 82.0, 0.292682926829, 0.707317073171, 4.406719247264, 24.0, 1.0], [2.0, 2, [24.0, -64.0], -40.0, 18.0, -2.222222222222, 3.222222222222, 2.890371757896, 88.0, 0.454545454545], [2.0, 3, [24.0, -64.0, 120.0], 80.0, 138.0, 0.579710144928, 0.420289855072, 4.927253685157, 208.0, 0.384615384615], [2.0, 4, [24.0, -64.0, 120.0, -64.0], 16.0, 74.0, 0.216216216216, 0.783783783784, 4.304065093204, 272.0, 0.058823529412], [2.0, 5, [24.0, -64.0, 120.0, -64.0, 160.0], 176.0, 234.0, 0.752136752137, 0.247863247863, 5.455321115358, 432.0, 0.407407407407], [2.0, 6, [24.0, -64.0, 120.0, -64.0, 160.0, -64.0], 112.0, 170.0, 0.658823529412, 0.341176470588, 5.13579843705, 496.0, 0.225806451613], [2.0, 7, [24.0, -64.0, 120.0, -64.0, 160.0, -64.0, 128.0], 240.0, 298.0, 0.805369127517, 0.194630872483, 5.697093486505, 624.0, 0.384615384615], [2.0, 8, [24.0, -64.0, 120.0, -64.0, 160.0, -64.0, 128.0, -256.0], -16.0, 42.0, -0.380952380952, 1.380952380952, 3.737669618283, 880.0, 0.018181818182], [2.0, 9, [24.0, -64.0, 120.0, -64.0, 160.0, -64.0, 128.0, -256.0, 512.0], 496.0, 554.0, 0.895306859206, 0.104693140794, 6.317164686747, 1392.0, 0.35632183908], [2.0, 10, [24.0, -64.0, 120.0, -64.0, 160.0, -64.0, 128.0, -256.0, 512.0, 0.0], 496.0, 554.0, 0.895306859206, 0.104693140794, 6.317164686747, 1392.0, 0.35632183908], [4.0, 1, [48.0], 48.0, 106.0, 0.452830188679, 0.547169811321, 4.663439094112, 48.0, 1.0], [4.0, 2, [48.0, -256.0], -208.0, -150.0, 0.0, 0.0, 0.0, 304.0, 0.684210526316], [4.0, 3, [48.0, -256.0, 960.0], 752.0, 810.0, 0.928395061728, 0.071604938272, 6.697034247666, 1264.0, 0.594936708861], [4.0, 4, [48.0, -256.0, 960.0, -1024.0], -272.0, -214.0, 0.0, 0.0, 0.0, 2288.0, 0.118881118881], [4.0, 5, [48.0, -256.0, 960.0, -1024.0, 5120.0], 4848.0, 4906.0, 0.988177741541, 0.011822258459, 8.498214224818, 7408.0, 0.654427645788], [4.0, 6, [48.0, -256.0, 960.0, -1024.0, 5120.0, -4096.0], 752.0, 810.0, 0.928395061728, 0.071604938272, 6.697034247666, 11504.0, 0.065368567455], [4.0, 7, [48.0, -256.0, 960.0, -1024.0, 5120.0, -4096.0, 16384.0], 17136.0, 17194.0, 0.996626730255, 0.003373269745, 9.752315764734, 27888.0, 0.614457831325], [4.0, 8, [48.0, -256.0, 960.0, -1024.0, 5120.0, -4096.0, 16384.0, -65536.0], -48400.0, -48342.0, 0.0, 0.0, 0.0, 93424.0, 0.518068162357], [4.0, 9, [48.0, -256.0, 960.0, -1024.0, 5120.0, -4096.0, 16384.0, -65536.0, 262144.0], 213744.0, 213802.0, 0.999728720966, 0.000271279034, 12.272805632066, 355568.0, 0.601133960311], [4.0, 10, [48.0, -256.0, 960.0, -1024.0, 5120.0, -4096.0, 16384.0, -65536.0, 262144.0, 0.0], 213744.0, 213802.0, 0.999728720966, 0.000271279034, 12.272805632066, 355568.0, 0.601133960311]], [0.0, -16.0, -1.0, -5.0, 0.0, -1.0, 0.0, -1.0, 0.0, 1.0, 0.771428571429, 0.985714285714, 0.928571428571, 1.0, 0.985714285714, 1.0, 0.985714285714, 1.0], [-16.0, 0.771428571429, 15.0, 1.277777777778, -4.0, 0.942028985507, 5.0, 1.076923076923, -1.0, 0.985714285714, 1.0, 1.014492753623, -1.0, 0.985714285714, 1.0, 1.014492753623, 0.0, 1.0], [-9.776561737061, -8.228515625, 484.0, 213732.0, 0.860334832328, 0.882449776786, 7.914285714286, 3054.314285714286], [1.548046112061, 1.025705043696, 8.228515625, 1.133208967022, 484.0, 7.914285714286, 213248.0, 385.924187725632], [[0.5, 7.54296875, 65.54296875, 0.115084331605, 0.884915668395, -4.45703125, 0.936328125], [0.75, 8.239334106445, 66.239334106445, 0.124387332958, 0.875612667042, -3.760665893555, 0.946276201521], [0.9, 10.00762131, 68.00762131, 0.147154408833, 0.852845591167, -1.99237869, 0.971537447286]], [[1, 1, 71.0, 1.0, 1.014285714286], [1, -1, 69.0, -1.0, 0.985714285714], [2, 1, 69.0, -1.0, 0.985714285714], [2, -1, 71.0, 1.0, 1.014285714286], [3, 1, 71.0, 1.0, 1.014285714286], [3, -1, 69.0, -1.0, 0.985714285714]], [62.5, 61.882352941176, 2.666666666667, 0.930516548777, 62.33097098189, 112.468085106383, 69.940298507463, 66.059303482587, 65.382883441714, 0.940298507463, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [7.5, 8.117647058824, 67.333333333333, 69.069483451223, 7.66902901811, -42.468085106383, 0.059701492537, 3.940696517413, 4.617116558286, 69.059701492537, 8.31746031746, 59.251985132256, 65.90899542802, 69.71144278607, 1.12, 1.131178707224, 26.25, 75.22703394366, 1.123037214041, 0.622398789255, 1.000853606487, 1.059653921699, 1.070616594363, 74.444444444444, 1.134843026248, 6.512830588844, 17.110711750225, 242.586206896552], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 12, 0.214285714286], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, -16, 0.285714285714], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 15, 0.267857142857], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, -4, 0.071428571429], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 5, 0.089285714286], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, -1, 0.017857142857], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 1, 0.017857142857], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, -1, 0.017857142857], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 1, 0.017857142857], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['L1', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['L2', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['PHIS', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['Rp', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['S', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['ValueError', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['a', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['array', 9, 0.044776119403, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['b', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['base', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['c', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['cos', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['d', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['dt', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['du', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['dz', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['e', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['elbows', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['h2', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['i', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['max', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['np', 26, 0.129353233831, 70.0, 0.0, 1.0, 69.0, -1.0, 0.985714285714], ['p', 15, 0.074626865672, 70.0, 0.0, 1.0, 69.0, -1.0, 0.985714285714], ['perp', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['phi', 8, 0.039800995025, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['qs', 6, 0.029850746269, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['r2', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['sin', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['u', 7, 0.034825870647, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-1.533333333333, -2.0, -2.0, 0.0], [0.978095238096, 0.971428571429, 0.971428571429, 1.0], [-1.066666666667, -2.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'dt', 'du', 'dz', 'elbows', 'h2', 'i', 'max', 'perp', 'r2', 'sin', 'u'], ['np', 'p'], [], ['A', 'L1', 'd', 'e', 'phi', 'qs'], []])
        self.assertEqual(self.band_counts, [22, 2, 0, 6, 0])
        self.assertEqual(self.top_elig, [['np', 26, -1.0, 0.985714285714, 0.0], ['p', 15, -1.0, 0.985714285714, 0.0], ['array', 9, -2.0, 0.971428571429, -2.0], ['phi', 8, 0.0, 1.0, 2.0], ['u', 7, -2.0, 0.971428571429, -2.0], ['qs', 6, 0.0, 1.0, 2.0], ['ValueError', 5, -2.0, 0.971428571429, -2.0], ['du', 5, -2.0, 0.971428571429, -2.0], ['dz', 5, -2.0, 0.971428571429, -2.0], ['h2', 5, -2.0, 0.971428571429, -2.0]])
        self.assertEqual(self.bot_elig, [['L2', 3, -2.0, 0.971428571429, -2.0], ['PHIS', 3, -2.0, 0.971428571429, -2.0], ['Rp', 3, -2.0, 0.971428571429, -2.0], ['S', 3, -2.0, 0.971428571429, -2.0], ['a', 3, -2.0, 0.971428571429, -2.0], ['b', 3, -2.0, 0.971428571429, -2.0], ['base', 3, -2.0, 0.971428571429, -2.0], ['c', 3, -2.0, 0.971428571429, -2.0], ['cos', 3, -2.0, 0.971428571429, -2.0], ['dt', 3, -2.0, 0.971428571429, -2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-efron-thisted" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

