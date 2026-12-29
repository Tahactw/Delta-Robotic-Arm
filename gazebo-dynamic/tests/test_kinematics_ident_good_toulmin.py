"""Identifier-good-toulmin parity for kinematics.py (Issue #5900, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated;
raw signed values pinned even if negative).
Good-Toulmin: t in 0.25/0.5/1/2/4, K=1..10,
term_k(t)=(-1)^(k+1)*t^k*V_k, U_K(t)=sum k<=K term_k(t),
S_K(t)=V+U_K(t); primary S_10(1.0) (Efron-Thisted form).
Indices [core,rows,pairs_t,succ,damped,sens,comparators,pairs_vs,shares]:
core [U_10(1),S_10(1),U/S,V/S,ln S (0 if S<=0),
cancellation sum k<=10 |term_k(1)|, |U|/cancellation].
rows per t,K [t,K,U_K,S_K,U/S,V/S,ln S,cancellation,|U|/cancellation].
pairs_t pairwise t<j at K=10: U diff,ratio,S diff,ratio.
succ per t,K>1 [t,K,U_K-U_(K-1),ratio,S diff,ratio].
damped d=0.5/0.75/0.9 U=sum term_k(1)*d^(k-1), S=V+U:
[d,U,S,S-primary,S/primary,U-U_primary,U/U_primary].
sens V_k k=1,2,3 plus 1 / max(V_k-1,0), only that V_k changed:
[k,delta,V_k_new,U,S,U delta,ratio,S delta,ratio].
comparators richness [Chao1 classic V+V_1^2/(2V_2) if V_2>0
else V+V_1(V_1-1)/2, Chao1_bc V+V_1(V_1-1)/(2(V_2+1)),
Zelterman S_z=V/q_z q_z=1-exp(-2V_2/V_1) (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 (unseen 0 if B10<=0),
Chao-Lee S_cl=V/C+N(1-C)/C*max(gamma2_raw,0) C=1-V_1/N
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1) (V if C<=0),
Efron-Thisted S_10(1.0), Chao-Shen effective exp(H_cs)
H_cs=sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i,
abundance jack1 V+V_1(N-1)/N, jack2
V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap V+sum(1-p_i)^N,
Good-Turing V/C (V if C<=0), Margalef (V-1)/ln N,
Menhinick V/sqrt N, TTR]; pairs_vs diffs then ratios vs primary;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,term_k(1.0),cumulative U_k(1.0)];
f_i>10 term 0.0, cumulative full totals.
Eligible f_i>=3: per-id [id,f_i,p_i,loo S,delta,ratio,
lot S,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type entirely (rebuilt), primary S_10(1.0).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,1),[1,inf);
top/bottom-10 eligible by f_i incl lot delta,loo delta.
Zero identifier-good-toulmin anchors in repo Markdown (code search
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
        v=round(float(x),12); return 0.0 if v==0 else v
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
        c=collections.Counter(fr.values()); return {k:c.get(k,0) for k in range(1,11)}
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    def gt(fr,t=1.0,K=10,Vk_override=None):
        VV=len(fr); vk=Vk_override if Vk_override is not None else vk_of(fr)
        U=sum(((-1)**(k+1))*(t**k)*vk[k] for k in range(1,K+1))
        return U,VV+U
    Uprim,primary=gt(freq)
    ts=[0.25,0.5,1.0,2.0,4.0]
    rows=[]; at10=[]
    for t in ts:
        for K in range(1,11):
            U,S=gt(freq,t,K)
            canc=sum(abs(((-1)**(k+1))*(t**k)*Vk[k]) for k in range(1,K+1))
            row=[r(t),K,r(U),r(S),r(div(U,S)),r(div(n,S)),
                 r(math.log(S) if S>0 else 0.0),r(canc),r(div(abs(U),canc))]
            rows.append(row)
            if K==10: at10.append((U,S))
    pairs_t=[]
    for i in range(len(ts)):
        for j in range(i+1,len(ts)):
            pairs_t+=[r(at10[j][0]-at10[i][0]),r(div(at10[j][0],at10[i][0])),
                      r(at10[j][1]-at10[i][1]),r(div(at10[j][1],at10[i][1]))]
    succ=[]
    for t in ts:
        prev=None
        for K in range(1,11):
            U,S=gt(freq,t,K)
            if prev is not None:
                succ+=[r(t),K,r(U-prev[0]),r(div(U,prev[0])),r(S-prev[1]),r(div(S,prev[1]))]
            prev=(U,S)
    damped=[]
    for d in [0.5,0.75,0.9]:
        U=sum(((-1)**(k+1))*Vk[k]*(d**(k-1)) for k in range(1,11)); S=n+U
        damped.append([r(d),r(U),r(S),r(S-primary),r(div(S,primary)),r(U-Uprim),r(div(U,Uprim))])
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            U,S=gt(freq,1.0,10,vk)
            sens.append([k,delta,vk[k],r(U),r(S),r(U-Uprim),r(div(U,Uprim)),r(S-primary),r(div(S,primary))])
    # comparators
    C=1-div(V1,total) if total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    Set_=float(primary)
    # Chao-Shen effective
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    eff_cs=math.exp(Hcs)
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    rich=[Sc,Sbc,Sz,Scb,Scl,Set_,eff_cs,jack1,jack2,boot,GT,marg,menh,div(n,total)]
    comparators=[r(x) for x in rich]
    pairs_vs=[r(x-primary) for x in rich]+[r(div(x,primary)) for x in rich]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    canc10=sum(abs(((-1)**(k+1))*Vk[k]) for k in range(1,11))
    core=[r(Uprim),r(primary),r(div(Uprim,primary)),r(div(n,primary)),
          r(math.log(primary) if primary>0 else 0.0),r(canc10),r(div(abs(Uprim),canc10))]
    indices=[core,rows,pairs_t,succ,damped,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0;cumU=0.0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        term=((-1)**(k+1))*v; cumU+=term
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),r(term),r(cumU)])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),0.0,r(cumU)])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=gt(loo_fr)[1] if loo_fr else 0.0
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=gt(lot_fr)[1] if lot_fr else 0.0
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[7] for p in per_id]),agg4([p[8] for p in per_id]),agg4([p[4] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[7]<-1),
           sorted(p[0] for p in per_id if -1<=p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<0),
           sorted(p[0] for p in per_id if 0<=p[7]<0.1),
           sorted(p[0] for p in per_id if 0.1<=p[7]<1),
           sorted(p[0] for p in per_id if p[7]>=1)]
    top_elig=[[p[0],p[1],p[7],p[4]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[4]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentGoodToulmin(unittest.TestCase):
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
        self.assertEqual(self.indices, [[12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 56.0, 0.214285714286], [[0.25, 1, 3.0, 61.0, 0.049180327869, 0.950819672131, 4.110873864173, 3.0, 1.0], [0.25, 2, 2.0, 60.0, 0.033333333333, 0.966666666667, 4.094344562222, 4.0, 0.5], [0.25, 3, 2.234375, 60.234375, 0.037094682231, 0.962905317769, 4.098243202638, 4.234375, 0.527675276753], [0.25, 4, 2.21875, 60.21875, 0.036844836533, 0.963155163467, 4.097983765615, 4.25, 0.522058823529], [0.25, 5, 2.2236328125, 60.2236328125, 0.036922927241, 0.963077072759, 4.098064846915, 4.2548828125, 0.5226072986], [0.25, 6, 2.223388671875, 60.223388671875, 0.036919023006, 0.963080976994, 4.098060793006, 4.255126953125, 0.522519938034], [0.25, 7, 2.223449707031, 60.223449707031, 0.036919999068, 0.963080000932, 4.098061806485, 4.255187988281, 0.522526786867], [0.25, 8, 2.223434448242, 60.223434448242, 0.036919755052, 0.963080244948, 4.098061553115, 4.25520324707, 0.522521327218], [0.25, 9, 2.223438262939, 60.223438262939, 0.036919816056, 0.963080183944, 4.098061616458, 4.255207061768, 0.522521755267], [0.25, 10, 2.223438262939, 60.223438262939, 0.036919816056, 0.963080183944, 4.098061616458, 4.255207061768, 0.522521755267], [0.5, 1, 6.0, 64.0, 0.09375, 0.90625, 4.15888308336, 6.0, 1.0], [0.5, 2, 2.0, 60.0, 0.033333333333, 0.966666666667, 4.094344562222, 10.0, 0.2], [0.5, 3, 3.875, 61.875, 0.062626262626, 0.937373737374, 4.125116220889, 11.875, 0.326315789474], [0.5, 4, 3.625, 61.625, 0.058823529412, 0.941176470588, 4.121067632363, 12.125, 0.298969072165], [0.5, 5, 3.78125, 61.78125, 0.061203844208, 0.938796155792, 4.123599920371, 12.28125, 0.307888040712], [0.5, 6, 3.765625, 61.765625, 0.060966354667, 0.939033645333, 4.123346979937, 12.296875, 0.306226175349], [0.5, 7, 3.7734375, 61.7734375, 0.061085114456, 0.938914885544, 4.123473458151, 12.3046875, 0.306666666667], [0.5, 8, 3.76953125, 61.76953125, 0.061025738317, 0.938974261683, 4.123410221044, 12.30859375, 0.306251983497], [0.5, 9, 3.771484375, 61.771484375, 0.061055427325, 0.938944572675, 4.123441840097, 12.310546875, 0.306362049818], [0.5, 10, 3.771484375, 61.771484375, 0.061055427325, 0.938944572675, 4.123441840097, 12.310546875, 0.306362049818], [1.0, 1, 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 12.0, 1.0], [1.0, 2, -4.0, 54.0, -0.074074074074, 1.074074074074, 3.988984046564, 28.0, 0.142857142857], [1.0, 3, 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 43.0, 0.255813953488], [1.0, 4, 7.0, 65.0, 0.107692307692, 0.892307692308, 4.174387269896, 47.0, 0.148936170213], [1.0, 5, 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 52.0, 0.230769230769], [1.0, 6, 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 53.0, 0.207547169811], [1.0, 7, 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 54.0, 0.222222222222], [1.0, 8, 11.0, 69.0, 0.159420289855, 0.840579710145, 4.234106504597, 55.0, 0.2], [1.0, 9, 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 56.0, 0.214285714286], [1.0, 10, 12.0, 70.0, 0.171428571429, 0.828571428571, 4.248495242049, 56.0, 0.214285714286], [2.0, 1, 24.0, 82.0, 0.292682926829, 0.707317073171, 4.406719247264, 24.0, 1.0], [2.0, 2, -40.0, 18.0, -2.222222222222, 3.222222222222, 2.890371757896, 88.0, 0.454545454545], [2.0, 3, 80.0, 138.0, 0.579710144928, 0.420289855072, 4.927253685157, 208.0, 0.384615384615], [2.0, 4, 16.0, 74.0, 0.216216216216, 0.783783783784, 4.304065093204, 272.0, 0.058823529412], [2.0, 5, 176.0, 234.0, 0.752136752137, 0.247863247863, 5.455321115358, 432.0, 0.407407407407], [2.0, 6, 112.0, 170.0, 0.658823529412, 0.341176470588, 5.13579843705, 496.0, 0.225806451613], [2.0, 7, 240.0, 298.0, 0.805369127517, 0.194630872483, 5.697093486505, 624.0, 0.384615384615], [2.0, 8, -16.0, 42.0, -0.380952380952, 1.380952380952, 3.737669618283, 880.0, 0.018181818182], [2.0, 9, 496.0, 554.0, 0.895306859206, 0.104693140794, 6.317164686747, 1392.0, 0.35632183908], [2.0, 10, 496.0, 554.0, 0.895306859206, 0.104693140794, 6.317164686747, 1392.0, 0.35632183908], [4.0, 1, 48.0, 106.0, 0.452830188679, 0.547169811321, 4.663439094112, 48.0, 1.0], [4.0, 2, -208.0, -150.0, 0.0, 0.0, 0.0, 304.0, 0.684210526316], [4.0, 3, 752.0, 810.0, 0.928395061728, 0.071604938272, 6.697034247666, 1264.0, 0.594936708861], [4.0, 4, -272.0, -214.0, 0.0, 0.0, 0.0, 2288.0, 0.118881118881], [4.0, 5, 4848.0, 4906.0, 0.988177741541, 0.011822258459, 8.498214224818, 7408.0, 0.654427645788], [4.0, 6, 752.0, 810.0, 0.928395061728, 0.071604938272, 6.697034247666, 11504.0, 0.065368567455], [4.0, 7, 17136.0, 17194.0, 0.996626730255, 0.003373269745, 9.752315764734, 27888.0, 0.614457831325], [4.0, 8, -48400.0, -48342.0, 0.0, 0.0, 0.0, 93424.0, 0.518068162357], [4.0, 9, 213744.0, 213802.0, 0.999728720966, 0.000271279034, 12.272805632066, 355568.0, 0.601133960311], [4.0, 10, 213744.0, 213802.0, 0.999728720966, 0.000271279034, 12.272805632066, 355568.0, 0.601133960311]], [1.548046112061, 1.696239755276, 1.548046112061, 1.025705043696, 9.776561737061, 5.397046637191, 9.776561737061, 1.162338153036, 493.776561737061, 223.077927670577, 493.776561737061, 9.199076239739, 213741.77656173706, 96132.19470165271, 213741.77656173706, 3550.146025647466, 8.228515625, 3.181771103055, 8.228515625, 1.133208967022, 492.228515625, 131.513205592957, 492.228515625, 8.968539539001, 213740.228515625, 56673.706887623, 213740.228515625, 3461.17633667436, 484.0, 41.333333333333, 484.0, 7.914285714286, 213732.0, 17812.0, 213732.0, 3054.314285714286, 213248.0, 430.935483870968, 213248.0, 385.924187725632], [0.25, 2, -1.0, 0.666666666667, -1.0, 0.983606557377, 0.25, 3, 0.234375, 1.1171875, 0.234375, 1.00390625, 0.25, 4, -0.015625, 0.993006993007, -0.015625, 0.999740596628, 0.25, 5, 0.0048828125, 1.002200704225, 0.0048828125, 1.000081084587, 0.25, 6, -0.000244140625, 0.999890206412, -0.000244140625, 0.999995946099, 0.25, 7, 6.1035156e-05, 1.000027451411, 6.1035156e-05, 1.000001013479, 0.25, 8, -1.5258789e-05, 0.999993137336, -1.5258789e-05, 0.99999974663, 0.25, 9, 3.814697e-06, 1.000001715678, 3.814697e-06, 1.000000063342, 0.25, 10, 0.0, 1.0, 0.0, 1.0, 0.5, 2, -4.0, 0.333333333333, -4.0, 0.9375, 0.5, 3, 1.875, 1.9375, 1.875, 1.03125, 0.5, 4, -0.25, 0.935483870968, -0.25, 0.99595959596, 0.5, 5, 0.15625, 1.043103448276, 0.15625, 1.002535496957, 0.5, 6, -0.015625, 0.995867768595, -0.015625, 0.999747091553, 0.5, 7, 0.0078125, 1.002074688797, 0.0078125, 1.000126486213, 0.5, 8, -0.00390625, 0.998964803313, -0.00390625, 0.999936764892, 0.5, 9, 0.001953125, 1.000518134715, 0.001953125, 1.000031619554, 0.5, 10, 0.0, 1.0, 0.0, 1.0, 1.0, 2, -16.0, -0.333333333333, -16.0, 0.771428571429, 1.0, 3, 15.0, 0.0, 15.0, 1.277777777778, 1.0, 4, -4.0, 0.636363636364, -4.0, 0.942028985507, 1.0, 5, 5.0, 1.714285714286, 5.0, 1.076923076923, 1.0, 6, -1.0, 0.916666666667, -1.0, 0.985714285714, 1.0, 7, 1.0, 1.090909090909, 1.0, 1.014492753623, 1.0, 8, -1.0, 0.916666666667, -1.0, 0.985714285714, 1.0, 9, 1.0, 1.090909090909, 1.0, 1.014492753623, 1.0, 10, 0.0, 1.0, 0.0, 1.0, 2.0, 2, -64.0, -1.666666666667, -64.0, 0.219512195122, 2.0, 3, 120.0, 0.0, 120.0, 7.666666666667, 2.0, 4, -64.0, 0.2, -64.0, 0.536231884058, 2.0, 5, 160.0, 11.0, 160.0, 3.162162162162, 2.0, 6, -64.0, 0.636363636364, -64.0, 0.726495726496, 2.0, 7, 128.0, 2.142857142857, 128.0, 1.752941176471, 2.0, 8, -256.0, -0.066666666667, -256.0, 0.140939597315, 2.0, 9, 512.0, 0.0, 512.0, 13.190476190476, 2.0, 10, 0.0, 1.0, 0.0, 1.0, 4.0, 2, -256.0, -4.333333333333, -256.0, -1.415094339623, 4.0, 3, 960.0, 0.0, 960.0, 0.0, 4.0, 4, -1024.0, -0.36170212766, -1024.0, -0.264197530864, 4.0, 5, 5120.0, 0.0, 5120.0, 0.0, 4.0, 6, -4096.0, 0.155115511551, -4096.0, 0.165103954342, 4.0, 7, 16384.0, 22.787234042553, 16384.0, 21.227160493827, 4.0, 8, -65536.0, -2.824463118581, -65536.0, -2.811562172851, 4.0, 9, 262144.0, 0.0, 262144.0, 0.0, 4.0, 10, 0.0, 1.0, 0.0, 1.0], [[0.5, 7.54296875, 65.54296875, -4.45703125, 0.936328125, -4.45703125, 0.628580729167], [0.75, 8.239334106445, 66.239334106445, -3.760665893555, 0.946276201521, -3.760665893555, 0.686611175537], [0.9, 10.00762131, 68.00762131, -1.99237869, 0.971537447286, -1.99237869, 0.8339684425]], [[1, 1, 13, 13.0, 71.0, 1.0, 1.083333333333, 1.0, 1.014285714286], [1, -1, 11, 11.0, 69.0, -1.0, 0.916666666667, -1.0, 0.985714285714], [2, 1, 17, 11.0, 69.0, -1.0, 0.916666666667, -1.0, 0.985714285714], [2, -1, 15, 13.0, 71.0, 1.0, 1.083333333333, 1.0, 1.014285714286], [3, 1, 16, 13.0, 71.0, 1.0, 1.083333333333, 1.0, 1.014285714286], [3, -1, 14, 11.0, 69.0, -1.0, 0.916666666667, -1.0, 0.985714285714]], [62.5, 61.882352941176, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 50.935181849482, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [-7.5, -8.117647058824, -7.66902901811, 42.468085106383, 4.964373897707, 0.0, -19.064818150518, -0.059701492537, -3.940696517413, -4.617116558286, -8.31746031746, -59.251985132256, -65.90899542802, -69.71144278607, 0.892857142857, 0.884033613445, 0.890442442598, 1.606686930091, 1.07091962711, 1.0, 0.727645454993, 0.999147121535, 0.943704335466, 0.934041192024, 0.881179138322, 0.153543069539, 0.058442922457, 0.004122245913], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 12.0, 12.0], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, -16.0, -4.0], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 15.0, 11.0], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, -4.0, 7.0], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 5.0, 12.0], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, -1.0, 11.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 1.0, 12.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, -1.0, 11.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 1.0, 12.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 12.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.0, 12.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['L1', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['L2', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['PHIS', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['Rp', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['S', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['ValueError', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['a', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['array', 9, 0.044776119403, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['b', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['base', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['c', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['cos', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['d', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['dt', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['du', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['dz', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['e', 4, 0.019900497512, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['elbows', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['h2', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['i', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['max', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['np', 26, 0.129353233831, 70.0, 0.0, 1.0, 69.0, -1.0, 0.985714285714], ['p', 15, 0.074626865672, 70.0, 0.0, 1.0, 69.0, -1.0, 0.985714285714], ['perp', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['phi', 8, 0.039800995025, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['qs', 6, 0.029850746269, 72.0, 2.0, 1.028571428571, 70.0, 0.0, 1.0], ['r2', 5, 0.024875621891, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['sin', 3, 0.014925373134, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429], ['u', 7, 0.034825870647, 68.0, -2.0, 0.971428571429, 68.0, -2.0, 0.971428571429]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-1.533333333333, -2.0, -2.0, 0.0], [0.978095238096, 0.971428571429, 0.971428571429, 1.0], [-1.066666666667, -2.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'dt', 'du', 'dz', 'elbows', 'h2', 'i', 'max', 'perp', 'r2', 'sin', 'u'], ['np', 'p'], [], ['A', 'L1', 'd', 'e', 'phi', 'qs'], [], []])
        self.assertEqual(self.band_counts, [22, 2, 0, 6, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, -1.0, 0.0], ['p', 15, -1.0, 0.0], ['array', 9, -2.0, -2.0], ['phi', 8, 0.0, 2.0], ['u', 7, -2.0, -2.0], ['qs', 6, 0.0, 2.0], ['ValueError', 5, -2.0, -2.0], ['du', 5, -2.0, -2.0], ['dz', 5, -2.0, -2.0], ['h2', 5, -2.0, -2.0]])
        self.assertEqual(self.bot_elig, [['L2', 3, -2.0, -2.0], ['PHIS', 3, -2.0, -2.0], ['Rp', 3, -2.0, -2.0], ['S', 3, -2.0, -2.0], ['a', 3, -2.0, -2.0], ['b', 3, -2.0, -2.0], ['base', 3, -2.0, -2.0], ['c', 3, -2.0, -2.0], ['cos', 3, -2.0, -2.0], ['dt', 3, -2.0, -2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-good-toulmin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

