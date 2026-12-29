"""Identifier-good-toulmin parity for hw_interface_check.py (Issue #5899, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentGoodToulmin(unittest.TestCase):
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
        self.assertEqual(self.indices, [[1.0, 60.0, 0.016666666667, 0.983333333333, 4.094344562222, 57.0, 0.017543859649], [[0.25, 1, 4.0, 63.0, 0.063492063492, 0.936507936508, 4.143134726392, 4.0, 1.0], [0.25, 2, 3.125, 62.125, 0.050301810865, 0.949698189135, 4.129148484417, 4.875, 0.641025641026], [0.25, 3, 3.265625, 62.265625, 0.052446675031, 0.947553324969, 4.131409507865, 5.015625, 0.651090342679], [0.25, 4, 3.23046875, 62.23046875, 0.051911367774, 0.948088632226, 4.130844731093, 5.05078125, 0.639597834493], [0.25, 5, 3.2314453125, 62.2314453125, 0.051926245587, 0.948073754413, 4.130860423645, 5.0517578125, 0.63966750435], [0.25, 6, 3.230712890625, 62.230712890625, 0.051915087271, 0.948084912729, 4.130848654254, 5.052490234375, 0.639429813965], [0.25, 7, 3.230834960938, 62.230834960938, 0.051916947008, 0.948083052992, 4.130850615829, 5.052612304688, 0.639438525283], [0.25, 8, 3.230804443359, 62.230804443359, 0.051916482074, 0.948083517926, 4.130850125436, 5.052642822266, 0.639428623199], [0.25, 9, 3.230808258057, 62.230808258057, 0.051916540191, 0.948083459809, 4.130850186735, 5.052646636963, 0.639428895427], [0.25, 10, 3.230808258057, 62.230808258057, 0.051916540191, 0.948083459809, 4.130850186735, 5.052646636963, 0.639428895427], [0.5, 1, 8.0, 67.0, 0.119402985075, 0.880597014925, 4.204692619391, 8.0, 1.0], [0.5, 2, 4.5, 63.5, 0.070866141732, 0.929133858268, 4.151039905899, 11.5, 0.391304347826], [0.5, 3, 5.625, 64.625, 0.087040618956, 0.912959381044, 4.168601332829, 12.625, 0.445544554455], [0.5, 4, 5.0625, 64.0625, 0.079024390244, 0.920975609756, 4.159859169333, 13.1875, 0.383886255924], [0.5, 5, 5.09375, 64.09375, 0.079473427596, 0.920526572404, 4.160346855273, 13.21875, 0.385342789598], [0.5, 6, 5.046875, 64.046875, 0.078799707246, 0.921200292754, 4.159615237145, 13.265625, 0.380447585395], [0.5, 7, 5.0625, 64.0625, 0.079024390244, 0.920975609756, 4.159859169333, 13.28125, 0.381176470588], [0.5, 8, 5.0546875, 64.0546875, 0.078912062447, 0.921087937553, 4.159737210677, 13.2890625, 0.380364491476], [0.5, 9, 5.056640625, 64.056640625, 0.078940146965, 0.921059853035, 4.159767701735, 13.291015625, 0.380455547392], [0.5, 10, 5.056640625, 64.056640625, 0.078940146965, 0.921059853035, 4.159767701735, 13.291015625, 0.380455547392], [1.0, 1, 16.0, 75.0, 0.213333333333, 0.786666666667, 4.317488113536, 16.0, 1.0], [1.0, 2, 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 30.0, 0.066666666667], [1.0, 3, 11.0, 70.0, 0.157142857143, 0.842857142857, 4.248495242049, 39.0, 0.282051282051], [1.0, 4, 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 48.0, 0.041666666667], [1.0, 5, 3.0, 62.0, 0.048387096774, 0.951612903226, 4.127134385045, 49.0, 0.061224489796], [1.0, 6, 0.0, 59.0, 0.0, 1.0, 4.077537443906, 52.0, 0.0], [1.0, 7, 2.0, 61.0, 0.032786885246, 0.967213114754, 4.110873864173, 54.0, 0.037037037037], [1.0, 8, 0.0, 59.0, 0.0, 1.0, 4.077537443906, 56.0, 0.0], [1.0, 9, 1.0, 60.0, 0.016666666667, 0.983333333333, 4.094344562222, 57.0, 0.017543859649], [1.0, 10, 1.0, 60.0, 0.016666666667, 0.983333333333, 4.094344562222, 57.0, 0.017543859649], [2.0, 1, 32.0, 91.0, 0.351648351648, 0.648351648352, 4.510859506517, 32.0, 1.0], [2.0, 2, -24.0, 35.0, -0.685714285714, 1.685714285714, 3.555348061489, 88.0, 0.272727272727], [2.0, 3, 48.0, 107.0, 0.448598130841, 0.551401869159, 4.672828834462, 160.0, 0.3], [2.0, 4, -96.0, -37.0, 0.0, 0.0, 0.0, 304.0, 0.315789473684], [2.0, 5, -64.0, -5.0, 0.0, 0.0, 0.0, 336.0, 0.190476190476], [2.0, 6, -256.0, -197.0, 0.0, 0.0, 0.0, 528.0, 0.484848484848], [2.0, 7, 0.0, 59.0, 0.0, 1.0, 4.077537443906, 784.0, 0.0], [2.0, 8, -512.0, -453.0, 0.0, 0.0, 0.0, 1296.0, 0.395061728395], [2.0, 9, 0.0, 59.0, 0.0, 1.0, 4.077537443906, 1808.0, 0.0], [2.0, 10, 0.0, 59.0, 0.0, 1.0, 4.077537443906, 1808.0, 0.0], [4.0, 1, 64.0, 123.0, 0.520325203252, 0.479674796748, 4.812184355372, 64.0, 1.0], [4.0, 2, -160.0, -101.0, 0.0, 0.0, 0.0, 288.0, 0.555555555556], [4.0, 3, 416.0, 475.0, 0.875789473684, 0.124210526316, 6.163314804035, 864.0, 0.481481481481], [4.0, 4, -1888.0, -1829.0, 0.0, 0.0, 0.0, 3168.0, 0.59595959596], [4.0, 5, -864.0, -805.0, 0.0, 0.0, 0.0, 4192.0, 0.206106870229], [4.0, 6, -13152.0, -13093.0, 0.0, 0.0, 0.0, 16480.0, 0.798058252427], [4.0, 7, 19616.0, 19675.0, 0.997001270648, 0.002998729352, 9.887104073286, 49248.0, 0.398310591293], [4.0, 8, -111456.0, -111397.0, 0.0, 0.0, 0.0, 180320.0, 0.618101153505], [4.0, 9, 150688.0, 150747.0, 0.99960861576, 0.00039138424, 11.923358213894, 442464.0, 0.340565560136], [4.0, 10, 150688.0, 150747.0, 0.99960861576, 0.00039138424, 11.923358213894, 442464.0, 0.340565560136]], [1.825832366943, 1.565131763047, 1.825832366943, 1.02933968589, -2.230808258057, 0.30952007056, -2.230808258057, 0.964152670992, -3.230808258057, 0.0, -3.230808258057, 0.948083459809, 150684.76919174194, 46640.96039256757, 150684.76919174194, 2422.385378233999, -4.056640625, 0.1977597528, -4.056640625, 0.936671036985, -5.056640625, 0.0, -5.056640625, 0.921059853035, 150682.943359375, 29800.02162997296, 150682.943359375, 2353.33914687319, -1.0, 0.0, -1.0, 0.983333333333, 150687.0, 150688.0, 150687.0, 2512.45, 150688.0, 0.0, 150688.0, 2555.033898305085], [0.25, 2, -0.875, 0.78125, -0.875, 0.986111111111, 0.25, 3, 0.140625, 1.045, 0.140625, 1.002263581489, 0.25, 4, -0.03515625, 0.989234449761, -0.03515625, 0.999435382685, 0.25, 5, 0.0009765625, 1.000302297461, 0.0009765625, 1.000015692675, 0.25, 6, -0.000732421875, 0.999773345422, -0.000732421875, 0.999988230679, 0.25, 7, 0.000122070312, 1.000037784327, 0.000122070312, 1.000001961577, 0.25, 8, -3.0517578e-05, 0.999990554275, -3.0517578e-05, 0.999999509607, 0.25, 9, 3.814697e-06, 1.000001180727, 3.814697e-06, 1.000000061299, 0.25, 10, 0.0, 1.0, 0.0, 1.0, 0.5, 2, -3.5, 0.5625, -3.5, 0.94776119403, 0.5, 3, 1.125, 1.25, 1.125, 1.017716535433, 0.5, 4, -0.5625, 0.9, -0.5625, 0.991295938104, 0.5, 5, 0.03125, 1.006172839506, 0.03125, 1.000487804878, 0.5, 6, -0.046875, 0.990797546012, -0.046875, 0.999268649439, 0.5, 7, 0.015625, 1.003095975232, 0.015625, 1.000243961942, 0.5, 8, -0.0078125, 0.998456790123, -0.0078125, 0.99987804878, 0.5, 9, 0.001953125, 1.000386398764, 0.001953125, 1.000030491523, 0.5, 10, 0.0, 1.0, 0.0, 1.0, 1.0, 2, -14.0, 0.125, -14.0, 0.813333333333, 1.0, 3, 9.0, 5.5, 9.0, 1.147540983607, 1.0, 4, -9.0, 0.181818181818, -9.0, 0.871428571429, 1.0, 5, 1.0, 1.5, 1.0, 1.016393442623, 1.0, 6, -3.0, 0.0, -3.0, 0.951612903226, 1.0, 7, 2.0, 0.0, 2.0, 1.033898305085, 1.0, 8, -2.0, 0.0, -2.0, 0.967213114754, 1.0, 9, 1.0, 0.0, 1.0, 1.016949152542, 1.0, 10, 0.0, 1.0, 0.0, 1.0, 2.0, 2, -56.0, -0.75, -56.0, 0.384615384615, 2.0, 3, 72.0, 0.0, 72.0, 3.057142857143, 2.0, 4, -144.0, -2.0, -144.0, -0.345794392523, 2.0, 5, 32.0, 0.0, 32.0, 0.0, 2.0, 6, -192.0, 0.0, -192.0, 0.0, 2.0, 7, 256.0, 0.0, 256.0, 0.0, 2.0, 8, -512.0, 0.0, -512.0, -7.677966101695, 2.0, 9, 512.0, 0.0, 512.0, 0.0, 2.0, 10, 0.0, 0.0, 0.0, 1.0, 4.0, 2, -224.0, -2.5, -224.0, -0.821138211382, 4.0, 3, 576.0, 0.0, 576.0, 0.0, 4.0, 4, -2304.0, -4.538461538462, -2304.0, -3.850526315789, 4.0, 5, 1024.0, 0.0, 1024.0, 0.0, 4.0, 6, -12288.0, 0.0, -12288.0, 0.0, 4.0, 7, 32768.0, 0.0, 32768.0, 0.0, 4.0, 8, -131072.0, -5.68189233279, -131072.0, -5.661855146125, 4.0, 9, 262144.0, 0.0, 262144.0, 0.0, 4.0, 10, 0.0, 1.0, 0.0, 1.0], [[0.5, 10.11328125, 69.11328125, 9.11328125, 1.151888020833, 9.11328125, 10.11328125], [0.75, 6.559219360352, 65.559219360352, 5.559219360352, 1.092653656006, 5.559219360352, 6.559219360352], [0.9, 3.55038541, 62.55038541, 2.55038541, 1.0425064235, 2.55038541, 3.55038541]], [[1, 1, 17, 2.0, 61.0, 1.0, 2.0, 1.0, 1.016666666667], [1, -1, 15, 0.0, 59.0, -1.0, 0.0, -1.0, 0.983333333333], [2, 1, 15, 0.0, 59.0, -1.0, 0.0, -1.0, 0.983333333333], [2, -1, 13, 2.0, 61.0, 1.0, 2.0, 1.0, 1.016666666667], [3, 1, 10, 2.0, 61.0, 1.0, 2.0, 1.0, 1.016666666667], [3, -1, 8, 0.0, 59.0, -1.0, 0.0, -1.0, 0.983333333333]], [68.142857142857, 67.0, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 53.452376994984, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [8.142857142857, 7.0, 11.40902847629, 49.283450704225, 15.266455149091, 0.0, -6.547623005016, 14.92, 16.969648241206, 7.358731822249, 4.130434782609, -49.05312838257, -55.828069990999, -59.705, 1.135714285714, 1.116666666667, 1.190150474605, 1.82139084507, 1.254440919152, 1.0, 0.890872949916, 1.248666666667, 1.282827470687, 1.122645530371, 1.06884057971, 0.18244786029, 0.069532166817, 0.004916666667], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 16.0, 16.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, -14.0, 2.0], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 9.0, 11.0], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, -9.0, 2.0], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 1.0, 3.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, -3.0, 0.0], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 2.0, 2.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, -2.0, 0.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 1.0, 1.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 1.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['__file__', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['append', 9, 0.045, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['args', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['argv', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['check', 5, 0.025, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['cols', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['contract', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['errors', 15, 0.075, 60.0, 0.0, 1.0, 59.0, -1.0, 0.983333333333], ['freeze', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['get', 16, 0.08, 60.0, 0.0, 1.0, 59.0, -1.0, 0.983333333333], ['good', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['i', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['isinstance', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['items', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['json', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['key', 8, 0.04, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['limits', 7, 0.035, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['missing', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['parent', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['path', 8, 0.04, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['print', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['resolve', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['suction', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['sys', 3, 0.015, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['v', 7, 0.035, 58.0, -2.0, 0.966666666667, 58.0, -2.0, 0.966666666667], ['walk', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['want', 6, 0.03, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0], ['x', 4, 0.02, 62.0, 2.0, 1.033333333333, 60.0, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.965517241379, -1.0, -2.0, 0.0], [0.983908045977, 0.983333333333, 0.966666666667, 1.0], [0.068965517241, 0.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['__file__', 'append', 'check', 'cols', 'freeze', 'isinstance', 'items', 'json', 'limits', 'missing', 'resolve', 'sys', 'v'], ['errors', 'get'], [], ['Path', 'args', 'argv', 'contract', 'good', 'i', 'key', 'parent', 'path', 'print', 'suction', 'walk', 'want', 'x'], [], []])
        self.assertEqual(self.band_counts, [13, 2, 0, 14, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -1.0, 0.0], ['errors', 15, -1.0, 0.0], ['append', 9, -2.0, -2.0], ['key', 8, 0.0, 2.0], ['path', 8, 0.0, 2.0], ['limits', 7, -2.0, -2.0], ['v', 7, -2.0, -2.0], ['contract', 6, 0.0, 2.0], ['parent', 6, 0.0, 2.0], ['want', 6, 0.0, 2.0]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -2.0, -2.0], ['cols', 3, -2.0, -2.0], ['freeze', 3, -2.0, -2.0], ['isinstance', 3, -2.0, -2.0], ['items', 3, -2.0, -2.0], ['json', 3, -2.0, -2.0], ['missing', 3, -2.0, -2.0], ['resolve', 3, -2.0, -2.0], ['sys', 3, -2.0, -2.0], ['Path', 4, 0.0, 2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-good-toulmin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

