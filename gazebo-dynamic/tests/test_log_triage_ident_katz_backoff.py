"""Identifier-katz-backoff parity for log_triage.py (Issue #6321, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k
(V_1 hapax, V_2 dis), mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std, floats 12dp (0.0 on zero/non-positive denominator
unless fallback stated). Digamma psi via recurrence to x>=10 plus
asymptotic psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6)
(comparators only). Plugin H=-sum p_i ln p_i (nats).
Primary Katz-backoff K0=5, d0=0.75: seen S={i:f_i>K0}, backoff
B={i:f_i<=K0}, lower-order uniform u_i=1/V; i in S q_i=(f_i-d0)/N;
reserved R=1-sum_S q_i; alpha=R/sum_B u_i (0.0 if B empty, then q
renormalized over S to sum 1); i in B q_i=alpha*u_i.
H_katz=-sum q_i ln q_i.
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy,gap lnV-H,
K0,d0,|S|,|B|,type shares S,B,token shares S,B,sum_S q_i,R,alpha,
q min/max/mean overall,within S,within B,H_katz,H_katz/ln2,
H_katz/ln10,exp(H_katz),H_katz/lnV,redundancy,gap lnV-H_katz,
correction H_katz-H,(H_katz-H)/H,(H_katz-H)/(lnV-H),H_katz/H,
entropy contribution shares S,B,L1 sum|q_i-p_i|,
L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,lnV].
grids rows [grid,param,|S|,|B|,R,alpha,H_katz,exp,diff vs primary,
ratio vs primary,successive diff,successive ratio] (first successive
0.0/0.0): K in 0,1,2,3,4,5,7,10,15,20 at d0 (K=5 primary;
K>=max f_i pure-backoff uniform limit), then d in
0,0.1,0.25,0.5,0.75,0.9,1.0 at K0 (d=0.75 primary; d=0/K=0 plugin
limit rows pinned in grids).
variants rows [label,H_variant,H_variant-H_katz,H_variant/H_katz,
alpha,R,weight mean,weight max,weight sum,zero-weight count]
(weights only for lower-order rows, else 0.0/0): lower-order at
K0,d0 u proportional to sqrt(f_i), ln(1+f_i), p_i, distinct
left-neighbour count in identifier occurrence sequence, distinct
right-neighbour count (u normalized, alpha recomputed;
neighbour-count summary in weight fields); d0 scaled by c in 0.5,2
clipped [0,1] (label notes clipped/unclipped and d); N halved/doubled
in q_i=(f_i-d0)/N only, V replaced by V_1 / V-V_1 in u_i=1/V only
(alpha recomputed each time).
sens rows [label,H_katz',delta,ratio,alpha',delta,ratio,R',delta,
ratio]: adding one hapax type / removing one hapax type
(N,V,spectrum rebuilt; no-op removal if V_1==0).
comparators [Jelinek-Mercer H_jm lambda0=0.1 q_i=0.9p_i+0.1/V,
Kneser-Ney H_kn (D=0.75, lambda=D*V/N, q_i=max(f_i-D,0)/N+lambda/V),
modified H_mkn (Chen-Goodman Y=V_1/(V_1+2V_2), D1/D2/D3 clipped
[0,1]/[0,2]/[0,3]), Witten-Bell H_wb (R=V_1/(N+V_1),
q_i=f_i/(N+V_1)), H_full=H_wb+R ln(V_1/R) if V_1>0,R>0 else H_wb,
Perks H_pk (a0=1/V), Laplace H_l (a0=1), Jeffreys H_j (a0=1/2),
Wolpert-Wolf H_ww (beta0=1/sqrt(N)) -- posterior expected entropies
psi(A+1)-sum ((f_i+a)/A)psi(f_i+a+1), A=N+V a --, NSB H_nsb
(alpha grid 10^(-3+0.25j) j=0..16 log-uniform,
L_j=lgamma(Va)-lgamma(N+Va)+sum lgamma(f_i+a)-lgamma(a), w=softmax,
H_nsb=sum w_j E_a[H]), Miller-Madow H+(V-1)/(2N), Panzeri-Treves
H+(V-1)/(2N)+(1/(12N^2))(1-sum 1/p_i), Grassberger H_g=lnN-(1/N)sum
f_i G(f_i) G(k)=psi(k)+0.5(-1)^k(psi((k+1)/2)-psi(k/2)),
Hausser-Strimmer H_hs=-sum q_i ln q_i q_i=lambda/V+(1-lambda)p_i
lambda=clip((1-S2)/((N-1)(S2-1/V)),0,1) S2=sum p_i^2, Chao-Shen
sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i C=1-V_1/N, Basharin sd_b
sqrt(A/N+(V-1)/(2N^2)) A=sum p_i(ln p_i)^2-H^2, Basharin Var_b,
jackknife entropy N*H-(N-1)*mean delete-one-occurrence H, Simpson S2,
Gini-Simpson 1-S2, Renyi-2 -lnS2, Berger-Parker max p_i, richness:
Chao1 classic V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2, Chao1_bc
V+V_1(V_1-1)/(2(V_2+1)), jack1 V+V_1(N-1)/N,
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap V+sum(1-p_i)^N,
Good-Turing V/C (V if C<=0), Zelterman V/q_z q_z=1-exp(-2V_2/V_1)
(V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum k<=10 kV_k
B10=sum k<=10 k(k-1)V_k (unseen 0 if B10<=0), Chao-Lee
V/C+N(1-C)/C*max(gamma2_raw,0) gamma2_raw=(V/C)P/(N(N-1))-1
P=sum f_i(f_i-1) (V if C<=0), Efron-Thisted/Good-Toulmin
S_10(1.0)=V+sum k<=10 (-1)^(k+1)V_k, Margalef (V-1)/lnN,
Menhinick V/sqrtN, TTR].
pairs_vs: entropy comparators [H_jm,H_kn,H_mkn,H_wb,H_full,H_pk,
H_l,H_j,H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,Renyi-2] diffs
then ratios vs H_katz,diffs then ratios vs H,(comp-H_katz)/sd_b,
(comp-H)/sd_b; richness comparators diffs then ratios vs
exp(H_katz).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,plugin entropy term share
V_k(k/N)(-ln(k/N))/H (f_i>10 per type),cumulative,Katz mass share
V_k*(k-d0)/N if k>K0 else V_k*alpha/V (f_i>10 per type),
H_katz contribution share (per type),cumulative,S/B membership],
cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,S/B,-p_i ln p_i,share of H,
loo H_katz,delta,ratio,loo alpha,delta,ratio,loo R,delta,ratio,
lot H_katz,delta,ratio,lot alpha,delta,ratio,lot R,delta,ratio]
loo=remove one occurrence (rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_katz delta,
loo H_katz delta; lot H_katz delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_katz delta.
Zero identifier-katz-backoff anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "log_triage.py"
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
    def psi(x):
        if x<=0: return 0.0
        acc=0.0
        while x<10:
            acc-=1.0/x; x+=1.0
        inv=1.0/x; inv2=inv*inv
        return acc+math.log(x)-0.5*inv-inv2/12.0+inv2*inv2/120.0-inv2*inv2*inv2/252.0
    def G(k):
        return psi(k)+0.5*((-1)**k)*(psi((k+1)/2)-psi(k/2))
    def entropy_p(ps):
        return -sum(p*math.log(p) for p in ps if p>0)
    def entropy(fr):
        N=sum(fr.values())
        if N<=0: return 0.0
        return entropy_p([f/N for f in fr.values()])
    def hs(fr):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return 0.0
        ps=[f/N for f in fr.values()]; t=1.0/V
        S2=sum(p*p for p in ps); D=S2-1.0/V; U=1-S2
        lam_raw=U/((N-1)*D) if N>1 and D>0 else 0.0
        lam=min(1.0,max(0.0,lam_raw))
        return entropy_p([lam*t+(1-lam)*p for p in ps])
    def nsb_H(fr):
        fs=list(fr.values()); N=sum(fs); V=len(fs)
        if N<=0 or V==0: return 0.0
        rows=[]
        for j in range(17):
            a=10**(-3+0.25*j); A=N+V*a
            L=(math.lgamma(V*a)-math.lgamma(N+V*a)
               +sum(math.lgamma(f+a)-math.lgamma(a) for f in fs))
            E=psi(A+1)-sum(((f+a)/A)*psi(f+a+1) for f in fs)
            rows.append((L,E))
        Lmax=max(x[0] for x in rows)
        ex=[math.exp(x[0]-Lmax) for x in rows]; s=sum(ex)
        return sum((e/s)*x[1] for e,x in zip(ex,rows)) if s>0 else 0.0
    def dirichlet_H(fr,beta):
        fs=list(fr.values()); N=sum(fs); V=len(fs)
        if N<=0 or V==0: return 0.0
        A=N+V*beta
        if A<=0: return 0.0
        return psi(A+1)-sum(((f+beta)/A)*psi(f+beta+1) for f in fs)
    def wb(fr):
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr); V1=Vk[1]
        R=div(V1,N+V1)
        qs=[div(f,N+V1) for f in fr.values()] if N+V1>0 else []
        Hwb=entropy_p(qs)
        Hfull=Hwb+(R*math.log(V1/R) if V1>0 and R>0 else 0.0)
        return Hwb,Hfull
    def kn(fr,D=0.75):
        N=sum(fr.values()); V=len(fr)
        lam=div(D*V,N)
        qmap={v:(max(f-D,0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return lam,qmap,entropy_p(list(qmap.values()))
    def mkn(fr):
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr)
        V1,V2,V3,V4=Vk[1],Vk[2],Vk[3],Vk[4]
        Y=div(V1,V1+2*V2)
        D1=1-2*Y*div(V2,V1) if V1>0 else 0.0
        D2=2-3*Y*div(V3,V2) if V2>0 else 0.0
        D3=3-4*Y*div(V4,V3) if V3>0 else 0.0
        c1=min(1.0,max(0.0,D1)); c2=min(2.0,max(0.0,D2)); c3=min(3.0,max(0.0,D3))
        def Df(f): return c1 if f==1 else c2 if f==2 else c3
        lam=div(sum(Df(f) for f in fr.values()),N)
        qmap={v:(max(f-Df(f),0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return Y,D1,D2,D3,c1,c2,c3,lam,qmap,entropy_p(list(qmap.values()))
    def jm(fr,lam=0.1,weights=None):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return {},0.0
        if weights is None:
            u={v:1.0/V for v in fr}
        else:
            tot=sum(weights.values())
            u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(1-lam)*(fr[v]/N)+lam*u[v] for v in fr}
        return qmap,entropy_p(list(qmap.values()))
    def lam_wb(fr):
        N=sum(fr.values()); Vkx=vk_of(fr)
        return div(Vkx[1],N+Vkx[1])
    def katz(fr,K=5,d=0.75,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,0.0,[],[]
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(fr[v]-d)/N for v in S}
        R=1-sum(qmap.values())
        if not B:
            tot=sum(qmap.values())
            if tot>0: qmap={v:q/tot for v,q in qmap.items()}
            return qmap,entropy_p(list(qmap.values())),R,0.0,S,B
        denom=sum(u[v] for v in B)
        alpha=R/denom if denom>0 else 0.0
        for v in B: qmap[v]=alpha*u[v]
        return qmap,entropy_p(list(qmap.values())),R,alpha,S,B
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    lam0=0.1; K0=5; d0=0.75
    qmap,Hkatz,R0,alpha0,Sset,Bset=katz(freq,K0,d0); qv=[qmap[v] for v in freq]
    Hjm=jm(freq,lam0)[1]
    _,_,Hkn=kn(freq,0.75); Hmkn=mkn(freq)[9]
    def kl(aa,bb):
        return sum(a*math.log(a/b) for a,b in zip(aa,bb) if a>0 and b>0)
    def jsd(aa,bb):
        mv=[(a+b)/2 for a,b in zip(aa,bb)]
        return 0.5*kl(aa,mv)+0.5*kl(bb,mv)
    def dists(qx):
        return [r(sum(abs(a-b) for a,b in zip(qx,pv))),
                r(math.sqrt(sum((a-b)**2 for a,b in zip(qx,pv)))),
                r(kl(qx,pv)),r(kl(pv,qx)),r(jsd(pv,qx))]
    def qstats(ids):
        vals=[qmap[v] for v in ids]
        return [r(min(vals)) if vals else 0.0,r(max(vals)) if vals else 0.0,r(mean(vals))]
    def contrib(ids):
        return sum(-qmap[v]*math.log(qmap[v]) for v in ids if qmap[v]>0)
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(K0),r(d0),len(Sset),len(Bset),r(div(len(Sset),n)),r(div(len(Bset),n)),
          r(div(sum(freq[v] for v in Sset),total)),r(div(sum(freq[v] for v in Bset),total)),
          r(sum(qmap[v] for v in Sset)),r(R0),r(alpha0)]+qstats(list(freq))+qstats(Sset)+qstats(Bset)+[
          r(Hkatz),r(div(Hkatz,math.log(2))),r(div(Hkatz,math.log(10))),
          r(math.exp(Hkatz)),r(div(Hkatz,lnV)),
          r(1-div(Hkatz,lnV)) if lnV>0 else 0.0,r(lnV-Hkatz),r(Hkatz-H),
          r(div(Hkatz-H,H)),r(div(Hkatz-H,lnV-H)),r(div(Hkatz,H)),
          r(div(contrib(Sset),Hkatz)),r(div(contrib(Bset),Hkatz))]+dists(qv)+[r(lnV)]
    grids=[]
    for label,params,fn in [("K",[0,1,2,3,4,5,7,10,15,20],lambda x:katz(freq,x,d0)),
                            ("d",[0,0.1,0.25,0.5,0.75,0.9,1.0],lambda x:katz(freq,K0,x))]:
        prev=None
        for x in params:
            _,Hx,Rx,ax,Sx,Bx=fn(x)
            grids.append([label,r(x),len(Sx),len(Bx),r(Rx),r(ax),r(Hx),r(math.exp(Hx)),
                          r(Hx-Hkatz),r(div(Hx,Hkatz)),
                          r(Hx-prev) if prev is not None else 0.0,
                          r(div(Hx,prev)) if prev else 0.0])
            prev=Hx
    left={v:set() for v in freq}; right={v:set() for v in freq}
    for i,v in enumerate(seq):
        if i>0: left[v].add(seq[i-1])
        if i+1<len(seq): right[v].add(seq[i+1])
    def vrow(label,Hx,ax,Rx,weights=None):
        w=list(weights.values()) if weights else []
        return [label,r(Hx),r(Hx-Hkatz),r(div(Hx,Hkatz)),r(ax),r(Rx),
                r(mean(w)),r(max(w)) if w else 0.0,r(sum(w)),
                sum(1 for x in w if x==0)]
    variants=[]
    w_sqrt={v:math.sqrt(f) for v,f in freq.items()}
    variants.append(vrow("lower-sqrt-f",katz(freq,K0,d0,w_sqrt)[1],katz(freq,K0,d0,w_sqrt)[3],katz(freq,K0,d0,w_sqrt)[2],w_sqrt))
    w_log={v:math.log(1+f) for v,f in freq.items()}
    variants.append(vrow("lower-ln(1+f)",katz(freq,K0,d0,w_log)[1],katz(freq,K0,d0,w_log)[3],katz(freq,K0,d0,w_log)[2],w_log))
    variants.append(vrow("lower-p-identity",katz(freq,K0,d0,dict(ps))[1],katz(freq,K0,d0,dict(ps))[3],katz(freq,K0,d0,dict(ps))[2],ps))
    w_left={v:len(left[v]) for v in freq}
    variants.append(vrow("lower-left-neighbour",katz(freq,K0,d0,w_left)[1],katz(freq,K0,d0,w_left)[3],katz(freq,K0,d0,w_left)[2],w_left))
    w_right={v:len(right[v]) for v in freq}
    variants.append(vrow("lower-right-neighbour",katz(freq,K0,d0,w_right)[1],katz(freq,K0,d0,w_right)[3],katz(freq,K0,d0,w_right)[2],w_right))
    for c in [0.5,2.0]:
        dx=min(1.0,max(0.0,c*d0)); clipped="clipped" if dx!=c*d0 else "unclipped"
        _,Hx,Rx,ax,_,_=katz(freq,K0,dx)
        variants.append(vrow(f"d0-x{c}-{clipped}-d={dx}",Hx,ax,Rx))
    for label,Nx,Vx in [("half-N-q-only",total/2,None),("double-N-q-only",2*total,None),
                        ("V=V1-u-only",None,V1),("V=V-V1-u-only",None,n-V1)]:
        _,Hx,Rx,ax,_,_=katz(freq,K0,d0,None,Nx,Vx)
        variants.append(vrow(label,Hx,ax,Rx))
    def srow(label,fr):
        _,Hx,Rx,ax,_,_=katz(fr,K0,d0)
        return [label,r(Hx),r(Hx-Hkatz),r(div(Hx,Hkatz)),
                r(ax),r(ax-alpha0),r(div(ax,alpha0)),
                r(Rx),r(Rx-R0),r(div(Rx,R0))]
    sens=[]
    fr_add=dict(freq); fr_add["\x00a3_hapax"]=1
    sens.append(srow("V1+1-add-hapax",fr_add))
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        fr_rm={x:fx for x,fx in freq.items() if x!=hap}
    else:
        fr_rm=dict(freq)
    sens.append(srow("max(V1-1,0)-remove-hapax",fr_rm))
    def richness(V,V1x,V2x,fr,N):
        Cx=1-div(V1x,N) if N>0 else 0.0
        Sc=V+(V1x*V1x/(2*V2x) if V2x>0 else V1x*(V1x-1)/2)
        Sbc=V+V1x*(V1x-1)/(2*(V2x+1))
        jack1=V+V1x*(N-1)/N if N>0 else float(V)
        jack2=V+V1x*(2*N-3)/N-V2x*(N-2)**2/(N*(N-1)) if N>1 else float(V)
        boot=V+sum((1-div(f,N))**N for f in fr.values()) if N>0 else float(V)
        GT=div(V,Cx) if Cx>0 else float(V)
        lamz=div(2*V2x,V1x); qz=1-math.exp(-lamz) if lamz>0 else 0.0
        Sz=V/qz if qz>0 else float(V)
        Vkx=vk_of(fr)
        A10=sum(k*Vkx[k] for k in range(1,11)); B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
        Scb=V+(A10*A10/B10 if B10>0 else 0.0)
        P=sum(f*(f-1) for f in fr.values())
        if Cx<=0: Scl=float(V)
        else:
            g2raw=(V/Cx)*P/(N*(N-1))-1 if N>1 else 0.0
            Scl=V/Cx+N*(1-Cx)/Cx*max(g2raw,0.0)
        U10=sum(((-1)**(k+1))*Vkx[k] for k in range(1,11)); S10=V+U10
        return [Sc,Sbc,jack1,jack2,boot,GT,Sz,Scb,Scl,S10,S10]
    rich=richness(n,V1,V2,freq,total)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    Hwb,Hfull=wb(freq)
    Hnsb=nsb_H(freq)
    Hmm=H+div(n-1,2*total); B1=div(n-1,2*total)
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    Hg=(math.log(total)-sum(f*G(f) for f in freq.values())/total) if total>0 else 0.0
    Hhs=hs(freq)
    C=1-div(V1,total) if total>0 else 0.0
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>0 and n>0:
        M2=sum(p*(math.log(p)**2) for p in ps.values())
        Acoef=M2-H*H; Var=Acoef/total+(n-1)/(2*total*total)
        sd_b=math.sqrt(Var) if Var>0 else 0.0
    else:
        Var=sd_b=0.0
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(S2) if S2>0 else 0.0
    Hpk=dirichlet_H(freq,div(1,n))
    Hl=dirichlet_H(freq,1.0)
    Hj=dirichlet_H(freq,0.5)
    Hww=dirichlet_H(freq,div(1,math.sqrt(total)) if total>0 else 0.0)
    ent_comp=[Hjm,Hkn,Hmkn,Hwb,Hfull,Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hjm),r(Hkn),r(Hmkn),r(Hwb),r(Hfull),r(Hpk),r(Hl),r(Hj),r(Hww),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hkatz)
    pairs_vs=([r(x-Hkatz) for x in ent_comp]+[r(div(x,Hkatz)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hkatz,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        qq=((k-d0)/total if k>K0 else alpha0/n) if total>0 and n>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hkatz)),r(div(cum[3],Hkatz)),"S" if k>K0 else "B"])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum((f-d0)/total for f in gt) if total>0 else 0.0
    eterm_gt=sum(-((f-d0)/total)*math.log((f-d0)/total) for f in gt if total>0 and (f-d0)/total>0)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hkatz)),
                     r(div(cum[3]+eterm_gt,Hkatz)),"S"])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        _,loo_H,loo_R,loo_a,_,_=katz(loo_fr,K0,d0)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        _,lot_H,lot_R,lot_a,_,_=katz(lot_fr,K0,d0)
        per_id.append([v,f,r(p),r(qmap[v]),"S" if f>K0 else "B",r(term),r(div(term,H)),
                       r(loo_H),r(loo_H-Hkatz),r(div(loo_H,Hkatz)),
                       r(loo_a),r(loo_a-alpha0),r(div(loo_a,alpha0)),
                       r(loo_R),r(loo_R-R0),r(div(loo_R,R0)),
                       r(lot_H),r(lot_H-Hkatz),r(div(lot_H,Hkatz)),
                       r(lot_a),r(lot_a-alpha0),r(div(lot_a,alpha0)),
                       r(lot_R),r(lot_R-R0),r(div(lot_R,R0))])
    agg=[len(per_id),agg4([p[17] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[17]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[17]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[17]<0),
           sorted(p[0] for p in per_id if 0<=p[17]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[17]<0.001),
           sorted(p[0] for p in per_id if p[17]>=0.001)]
    top_elig=[[p[0],p[1],p[17],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[17],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentKatzBackoff(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 1063)
        self.assertEqual(len(self.freq), 207)
        self.assertEqual(max(self.freq.values()), 35)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==35), ['r'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.ttr, 0.194731890875)
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])

    def test_indices(self):
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 5.0, 0.75, 62, 145, 0.299516908213, 0.700483091787, 0.646284101599, 0.353715898401, 0.602539981185, 0.397460018815, 0.567408440653, 0.002741103578, 0.032220131703, 0.004830917874, 0.004938852305, 0.032220131703, 0.009718386793, 0.002741103578, 0.002741103578, 0.002741103578, 5.041565929059, 7.273442164169, 2.189524263142, 154.712093600685, 0.945402546901, 0.054597453099, 0.291152864206, 0.101197782702, 0.020483854584, 0.257926891415, 1.020483854584, 0.53491166215, 0.46508833785, 0.2055989879, 0.016530707377, 0.063506560498, 0.051968286212, 0.013981469289, 5.332718793265], [['K', 0.0, 207, 0, 0.146048918156, 0.0, 4.787554982476, 120.007589003236, -0.254010946583, 0.949616656777, 0.0, 0.0], ['K', 1.0, 169, 38, 0.154985888993, 0.844265237411, 5.001224539506, 148.595008197074, -0.040341389553, 0.991998242189, 0.21366955703, 1.044630204313], ['K', 2.0, 129, 78, 0.202022577611, 0.536136840582, 5.034458897598, 153.616447889979, -0.007107031462, 0.9985903127, 0.033234358092, 1.006645244146], ['K', 3.0, 102, 105, 0.25917215428, 0.510939389867, 5.035400230467, 153.761120183373, -0.006165698592, 0.998777027083, 0.000941332869, 1.000186977963], ['K', 4.0, 79, 128, 0.329492003763, 0.532850349835, 5.036615375811, 153.948075858862, -0.004950553248, 0.999018052463, 0.001215145344, 1.000241320509], ['K', 5.0, 62, 145, 0.397460018815, 0.567408440653, 5.041565929059, 154.712093600685, 0.0, 1.0, 0.004950553248, 1.000982912706], ['K', 7.0, 36, 171, 0.542803386642, 0.657077783829, 5.065950607625, 158.531071312835, 0.024384678565, 1.004836727102, 0.024384678565, 1.004836727102], ['K', 10.0, 21, 186, 0.657337723424, 0.731553272843, 5.096351851466, 163.424621175972, 0.054785922407, 1.010866846368, 0.030401243842, 1.006001093614], ['K', 15.0, 9, 198, 0.797507055503, 0.833757376208, 5.160232681254, 174.204985124076, 0.118666752195, 1.023537677353, 0.063880829788, 1.012534619204], ['K', 20.0, 6, 201, 0.847130761994, 0.872418247427, 5.192171632428, 179.8587161534, 0.150605703369, 1.029872802516, 0.031938951174, 1.006189440118], ['d', 0.0, 62, 145, 0.353715898401, 0.504959937717, 4.987881827301, 146.625516168846, -0.053684101759, 0.989351700937, 0.0, 0.0], ['d', 0.1, 62, 145, 0.359548447789, 0.513286404775, 4.99555783286, 147.755345185428, -0.0460080962, 0.990874244858, 0.007676005559, 1.001538930918], ['d', 0.25, 62, 145, 0.368297271872, 0.525776105362, 5.006771152888, 149.421497246805, -0.034794776171, 0.993098418892, 0.011213320029, 1.002244658235], ['d', 0.5, 62, 145, 0.382878645343, 0.546592273007, 5.024663271024, 152.119024604149, -0.016902658036, 0.996647339681, 0.017892118135, 1.00357358417], ['d', 0.75, 62, 145, 0.397460018815, 0.567408440653, 5.041565929059, 154.712093600685, 0.0, 1.0, 0.016902658036, 1.003363938462], ['d', 0.9, 62, 145, 0.406208842897, 0.57989814124, 5.051234792595, 156.215238863841, 0.009668863535, 1.001917829435, 0.009668863535, 1.001917829435], ['d', 1.0, 62, 145, 0.412041392286, 0.588224608298, 5.057484171503, 157.19454391979, 0.015918242444, 1.003157400432, 0.006249378909, 1.001237198262]], [['lower-sqrt-f', 5.026730839839, -0.01483508922, 0.997057444169, 0.74975187387, 0.397460018815, 2.053551889564, 5.9160797831, 425.085241139805, 0], ['lower-ln(1+f)', 5.021263491663, -0.020302437396, 0.995972989805, 0.733321815489, 0.397460018815, 1.561502341614, 3.583518938456, 323.230984714022, 0], ['lower-p-identity', 4.988176221085, -0.053389707974, 0.989410094259, 1.123670212766, 0.397460018815, 0.004830917874, 0.032925682032, 1.0, 0], ['lower-left-neighbour', 4.988027037415, -0.053538891644, 0.989380503519, 0.956717921395, 0.397460018815, 3.942028985507, 25.0, 816.0, 0], ['lower-right-neighbour', 4.984372079599, -0.05719384946, 0.988655538723, 0.96239577256, 0.397460018815, 3.942028985507, 28.0, 816.0, 0], ['d0-x0.5-unclipped-d=0.375', 5.015841314589, -0.02572461447, 0.994897495177, 0.536184189185, 0.375587958608, 0.0, 0.0, 0.0, 0], ['d0-x2.0-clipped-d=1.0', 5.057484171503, 0.015918242444, 1.003157400432, 0.588224608298, 0.412041392286, 0.0, 0.0, 0.0, 0], ['half-N-q-only', 4.558287043633, -0.483278885426, 0.904141115632, -0.292769325591, -0.205079962371, 0.0, 0.0, 0.0, 0], ['double-N-q-only', 5.285102189476, 0.243536260416, 1.048305678006, 0.997497323775, 0.698730009407, 0.0, 0.0, 0.0, 0], ['V=V1-u-only', 5.041565929059, 0.0, 1.0, 0.104161935965, 0.397460018815, 0.0, 0.0, 0.0, 0], ['V=V-V1-u-only', 5.041565929059, 0.0, 1.0, 0.463246504687, 0.397460018815, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 5.045107076468, 0.003541147409, 1.00070239038, 0.567051189618, -0.000357251035, 0.999370381177, 0.398026315789, 0.000566296975, 1.001424789785], ['max(V1-1,0)-remove-hapax', 5.038010835598, -0.003555093462, 0.999294843405, 0.567776993095, 0.000368552442, 1.000649536411, 0.396892655367, -0.000567363447, 0.998572526995]], [5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.027993893447, -0.101197782702, -0.039953404787, -0.237798540561, 0.00393716988, -0.191046422151, -0.064153485353, -0.119618301988, -0.186797483229, 0.000246123235, -0.00430220415, -0.010813743058, 0.017510683272, 0.021267671195, 0.023976105044, 0.02234401142, -0.451093796414, 0.994447381262, 0.979927311449, 0.992075199383, 0.95283240487, 1.000780941861, 0.962105737614, 0.987275087492, 0.976273581726, 0.962948519199, 1.000048818807, 0.9991466532, 0.997855082486, 1.003473262776, 1.004218465353, 1.004755686106, 1.004431958589, 0.910525062498, 0.073203889254, 0.0, 0.061244377915, -0.136600757859, 0.105134952582, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.983047451384, -3.55371154632, -1.403023585251, -8.350651533343, 0.138259610924, -6.708880947331, -2.252845621201, -4.200575640844, -6.559673100075, 0.008642985643, -0.151078335472, -0.379740766413, 0.614913841661, 0.74684609358, 0.841956800378, 0.784643390953, -15.840833563654, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 70.337906399315, 69.43424786273, 90.252158515966, 88.293515369415, 73.571990881827, 59.962052740779, 81.000966020225, 212.703656055436, 98.521076308268, 80.287906399315, 80.287906399315, -125.151981269932, -148.363117194121, -154.51736170981, 1.454637415617, 1.448796511292, 1.5833555504, 1.570695627695, 1.475541304946, 1.387571852628, 1.52355936847, 2.374835354529, 1.63680268307, 1.518950422884, 1.518950422884, 0.191065298405, 0.041037363394, 0.001258672715], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.104161935965, 0.121885219575, 0.121885219575, 'B'], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.109644143121, 0.128300231131, 0.250185450706, 'B'], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.074009796607, 0.086602656014, 0.336788106719, 'B'], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.063045382295, 0.0737726329, 0.41056073962, 'B'], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.046598760827, 0.054527598231, 0.46508833785, 'B'], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.039510818438, 0.041619416767, 0.506707754617, 'S'], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.105832549389, 0.107820554412, 0.614528309029, 'S'], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.034101599247, 0.033738252561, 0.64826656159, 'S'], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.054327375353, 0.052356154692, 0.700622716282, 'S'], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026105362183, 0.02456573242, 0.725188448702, 'S'], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.342662276576, 0.274811551298, 1.0, 'S']])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['DataError', 16, 0.015051740357, 0.014346190028, 'S', 0.06316104092, 0.012784683054, 5.04228555012, 0.00071962106, 1.000142737608, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.038113908614, -0.003452020445, 0.999315288049, 0.572278760333, 0.004870319681, 1.008583445948, 0.402817574021, 0.005357555206, 1.013479482093], ['Optional', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['Path', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['SeedTriage', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['Sequence', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['Thresholds', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['_parse_finite', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['_runs', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['_write_fixture', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['add_argument', 10, 0.009407337723, 0.008701787394, 'S', 0.043897133446, 0.008885397231, 5.041793513818, 0.000227584759, 1.000045141681, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034826645057, -0.006739284003, 0.998663255802, 0.569017912696, 0.001609472043, 1.002836531726, 0.400522317189, 0.003062298374, 1.007704670229], ['anomalies', 22, 0.020696142992, 0.019990592662, 'S', 0.080255667309, 0.016244875874, 5.042607017122, 0.001041088062, 1.000206500932, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.04380223686, 0.0022363078, 1.000443574047, 0.575577196992, 0.00816875634, 1.014396607019, 0.405139289145, 0.00767927033, 1.019320862393], ['append', 15, 0.014111006585, 0.013405456256, 'S', 0.060124179359, 0.01216997956, 5.04221941721, 0.000653488151, 1.000129620074, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.037374401176, -0.004191527884, 0.999168605956, 0.571732692814, 0.004324252161, 1.007621057163, 0.402433206107, 0.004973187292, 1.012512421519], ['args', 12, 0.011288805268, 0.010583254939, 'S', 0.050618367585, 0.010245869556, 5.041987521367, 0.000421592307, 1.000083623286, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.035591754857, -0.005974174202, 0.998815016151, 0.570100725089, 0.002692284437, 1.004744879074, 0.401284490961, 0.003824472146, 1.0096222814], ['bad', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['beside_script', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['bool', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['breach', 8, 0.007525870179, 0.006820319849, 'S', 0.036797056156, 0.007448241723, 5.041548803415, -1.7125644e-05, 0.99999660311, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034481180285, -0.007084748774, 0.998594732495, 0.567939205753, 0.0005307651, 1.000935419817, 0.399763033175, 0.002303014361, 1.005794329622], ['burst', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['burst_rows', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['c', 13, 0.01222953904, 0.011523988711, 'S', 0.053857679465, 0.010901551842, 5.042071331457, 0.000505402397, 1.000100247107, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036108061099, -0.005457867961, 0.998917426046, 0.570643678161, 0.003235237508, 1.005701778959, 0.401666666667, 0.004206647852, 1.01058382643], ['check', 14, 0.013170272813, 0.012464722484, 'S', 0.057024555675, 0.011542572129, 5.042148283962, 0.000582354903, 1.000115510718, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036704165771, -0.004861763289, 0.999035664046, 0.571187666415, 0.003779225762, 1.006660503248, 0.40204957102, 0.004589552205, 1.01154720472], ['checks', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['clean', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['closure', 14, 0.013170272813, 0.012464722484, 'S', 0.057024555675, 0.011542572129, 5.042148283962, 0.000582354903, 1.000115510718, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036704165771, -0.004861763289, 0.999035664046, 0.571187666415, 0.003779225762, 1.006660503248, 0.40204957102, 0.004589552205, 1.01154720472], ['closure_breach_episodes', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['closure_breach_rows', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['closure_fail_mm', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['closure_max_mm', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['closure_warn_mm', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['closure_warn_rows', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['column', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['cubes', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['current', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['d', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['default', 8, 0.007525870179, 0.006820319849, 'S', 0.036797056156, 0.007448241723, 5.041548803415, -1.7125644e-05, 0.99999660311, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034481180285, -0.007084748774, 0.998594732495, 0.567939205753, 0.0005307651, 1.000935419817, 0.399763033175, 0.002303014361, 1.005794329622], ['deltas', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['detail', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['dict', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['directory', 14, 0.013170272813, 0.012464722484, 'S', 0.057024555675, 0.011542572129, 5.042148283962, 0.000582354903, 1.000115510718, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036704165771, -0.004861763289, 0.999035664046, 0.571187666415, 0.003779225762, 1.006660503248, 0.40204957102, 0.004589552205, 1.01154720472], ['encoding', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['entry', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['events', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['exc', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['failed', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['fieldnames', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['final', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['final_outside_box', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['float', 20, 0.018814675447, 0.018109125118, 'S', 0.074752927654, 0.015131043971, 5.042511561144, 0.000945632085, 1.000187567136, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.04168784909, 0.000121920031, 1.000024182969, 0.574473501504, 0.007065060852, 1.012451455328, 0.404362416107, 0.006902397293, 1.017366268218], ['frozen', 8, 0.007525870179, 0.006820319849, 'S', 0.036797056156, 0.007448241723, 5.041548803415, -1.7125644e-05, 0.99999660311, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034481180285, -0.007084748774, 0.998594732495, 0.567939205753, 0.0005307651, 1.000935419817, 0.399763033175, 0.002303014361, 1.005794329622], ['frozen_rows', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['get', 10, 0.009407337723, 0.008701787394, 'S', 0.043897133446, 0.008885397231, 5.041793513818, 0.000227584759, 1.000045141681, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034826645057, -0.006739284003, 0.998663255802, 0.569017912696, 0.001609472043, 1.002836531726, 0.400522317189, 0.003062298374, 1.007704670229], ['help', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['i', 13, 0.01222953904, 0.011523988711, 'S', 0.053857679465, 0.010901551842, 5.042071331457, 0.000505402397, 1.000100247107, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036108061099, -0.005457867961, 0.998917426046, 0.570643678161, 0.003235237508, 1.005701778959, 0.401666666667, 0.004206647852, 1.01058382643], ['int', 29, 0.027281279398, 0.026575729069, 'S', 0.098255015901, 0.019888197193, 5.042880776321, 0.001314847262, 1.000260801362, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.052634877402, 0.011068948343, 1.002195537755, 0.579473754419, 0.012065313766, 1.021263895462, 0.407882011605, 0.010421992791, 1.026221487187], ['isinstance', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['isolated', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['join', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['json', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['key', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['len', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['lengths', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['lines', 8, 0.007525870179, 0.006820319849, 'S', 0.036797056156, 0.007448241723, 5.041548803415, -1.7125644e-05, 0.99999660311, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034481180285, -0.007084748774, 0.998594732495, 0.567939205753, 0.0005307651, 1.000935419817, 0.399763033175, 0.002303014361, 1.005794329622], ['list', 12, 0.011288805268, 0.010583254939, 'S', 0.050618367585, 0.010245869556, 5.041987521367, 0.000421592307, 1.000083623286, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.035591754857, -0.005974174202, 0.998815016151, 0.570100725089, 0.002692284437, 1.004744879074, 0.401284490961, 0.003824472146, 1.0096222814], ['main', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['max', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['max_saturation_pct', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['missed', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['missed_pick', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['missing', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['missing_events', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['name', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['ok', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['outcome', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['parser', 12, 0.011288805268, 0.010583254939, 'S', 0.050618367585, 0.010245869556, 5.041987521367, 0.000421592307, 1.000083623286, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.035591754857, -0.005974174202, 0.998815016151, 0.570100725089, 0.002692284437, 1.004744879074, 0.401284490961, 0.003824472146, 1.0096222814], ['part', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['path', 19, 0.017873941675, 0.017168391345, 'S', 0.071932094623, 0.01456006769, 5.0424599397, 0.000894010641, 1.000177327968, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.040708512529, -0.00085741653, 0.999829930513, 0.57392323953, 0.006514798877, 1.011481674241, 0.403975095785, 0.006515076971, 1.016391779455], ['payload', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['pose', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['positive', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['previous', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['print', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['r', 35, 0.032925682032, 0.032220131703, 'S', 0.1123918919, 0.022749699733, 5.043065109756, 0.001499180697, 1.000297364096, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.061709766013, 0.020143836953, 1.003995551628, 0.582855896954, 0.015447456302, 1.027224579676, 0.410262645914, 0.0128026271, 1.032211106762], ['range', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['raw', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['reader', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['result', 11, 0.010348071496, 0.009642521167, 'S', 0.047300570236, 0.009574300707, 5.041895509752, 0.000329580693, 1.000065372683, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.035161941395, -0.006403987664, 0.99872976219, 0.569558804248, 0.002150363595, 1.003789798391, 0.400903041825, 0.00344302301, 1.008662564403], ['results', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['results_dir', 8, 0.007525870179, 0.006820319849, 'S', 0.036797056156, 0.007448241723, 5.041548803415, -1.7125644e-05, 0.99999660311, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034481180285, -0.007084748774, 0.998594732495, 0.567939205753, 0.0005307651, 1.000935419817, 0.399763033175, 0.002303014361, 1.005794329622], ['row', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['row_number', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['rows', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['saturated', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['saturated_rows', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['saturation_bursts', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['saturation_max_run', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['saturation_pct', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['saturation_runs', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['seed', 14, 0.013170272813, 0.012464722484, 'S', 0.057024555675, 0.011542572129, 5.042148283962, 0.000582354903, 1.000115510718, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036704165771, -0.004861763289, 0.999035664046, 0.571187666415, 0.003779225762, 1.006660503248, 0.40204957102, 0.004589552205, 1.01154720472], ['seeds', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['self', 14, 0.013170272813, 0.012464722484, 'S', 0.057024555675, 0.011542572129, 5.042148283962, 0.000582354903, 1.000115510718, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.036704165771, -0.004861763289, 0.999035664046, 0.571187666415, 0.003779225762, 1.006660503248, 0.40204957102, 0.004589552205, 1.01154720472], ['self_test', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['stale', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['stale_frozen_rows', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['stale_gap_factor', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['stale_gaps', 5, 0.004703668862, 0.002741103578, 'B', 0.025208901533, 0.005102636238, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.034764082024, -0.006801847035, 0.998650846358, 0.564515070363, -0.002893370289, 0.994900727444, 0.394612476371, -0.002847542444, 0.992835650608], ['stale_nonincreasing_t', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['stale_rows', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['str', 26, 0.024459078081, 0.023753527752, 'S', 0.090761617919, 0.018371428046, 5.042773032191, 0.001207103131, 1.000239430199, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.048596288797, 0.007030359737, 1.001394479381, 0.577797359758, 0.010388919105, 1.01830941939, 0.406702025072, 0.009242006258, 1.023252668999], ['sum', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['taus', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['thresholds', 24, 0.022577610536, 0.021872060207, 'S', 0.085587128083, 0.017324038522, 5.042693679241, 0.001127750182, 1.000223690456, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.046109901047, 0.004543971988, 1.000901301709, 0.576685141549, 0.009276700896, 1.016349247264, 0.405919153032, 0.008459134217, 1.021282981474], ['times', 10, 0.009407337723, 0.008701787394, 'S', 0.043897133446, 0.008885397231, 5.041793513818, 0.000227584759, 1.000045141681, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034826645057, -0.006739284003, 0.998663255802, 0.569017912696, 0.001609472043, 1.002836531726, 0.400522317189, 0.003062298374, 1.007704670229], ['torque_cap', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['triage', 31, 0.029162746943, 0.028457196613, 'S', 0.103086320216, 0.02086612114, 5.042946313349, 0.00138038429, 1.000273800702, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.055518786833, 0.013952857773, 1.002767564279, 0.580596765571, 0.013188324918, 1.023243089057, 0.40867248062, 0.011212461805, 1.028210288519], ['triage_seed', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['tuple', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['type', 6, 0.005644402634, 0.004938852305, 'S', 0.029221585564, 0.005914859925, 5.041467429564, -9.8499495e-05, 0.99998046252, 0.569726607848, 0.002318167195, 1.004085535267, 0.401836158192, 0.004376139377, 1.011010263096, 5.034669412094, -0.006896516966, 0.998632068476, 0.566864580955, -0.000543859698, 0.999041502277, 0.399006622517, 0.001546603702, 1.003891218308], ['unsorted', 3, 0.002822201317, 0.002741103578, 'B', 0.016566993668, 0.003353392536, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.036393239527, -0.005172689533, 0.998973991493, 0.566149109015, -0.001259331638, 0.997780555332, 0.395754716981, -0.001705301834, 0.995709500949], ['v', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648], ['value', 7, 0.006585136406, 0.005879586077, 'S', 0.033076746571, 0.006695198736, 5.041397494795, -0.000168434264, 0.999966590883, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034498852774, -0.007067076285, 0.998598237852, 0.567401384535, -7.056118e-06, 0.999987564306, 0.399384469697, 0.001924450882, 1.004841872871], ['verified', 9, 0.008466603951, 0.007761053622, 'S', 0.04039946586, 0.008177420116, 5.041679096968, 0.000113167908, 1.000022446976, 0.567942723553, 0.000534282901, 1.000941619586, 0.397834274953, 0.000374256138, 1.000941619586, 5.034595656064, -0.006970272995, 0.998617438888, 0.568478047504, 0.001069606851, 1.001885073916, 0.400142314991, 0.002682296176, 1.006748593692], ['warn_only', 4, 0.003762935089, 0.002741103578, 'B', 0.021006795926, 0.00425207096, 5.040757508535, -0.000808420525, 0.999839648923, 0.566598480421, -0.000809960232, 0.998572526995, 0.396892655367, -0.000567363447, 0.998572526995, 5.035580112314, -0.005985816745, 0.99881270684, 0.56533286119, -0.002075579463, 0.99634200108, 0.395184135977, -0.002275882837, 0.994273932648]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005339028238, -0.005985816745, -0.007084748774, 0.020143836953], [-0.000312361581, -0.000808420525, -0.000808420525, 0.001499180697]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['path'], [], [], ['float'], ['anomalies', 'int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [121, 1, 0, 0, 1, 6])
        self.assertEqual(self.top_elig, [['r', 35, 0.020143836953, 0.001499180697], ['triage', 31, 0.013952857773, 0.00138038429], ['int', 29, 0.011068948343, 0.001314847262], ['str', 26, 0.007030359737, 0.001207103131], ['thresholds', 24, 0.004543971988, 0.001127750182], ['anomalies', 22, 0.0022363078, 0.001041088062], ['float', 20, 0.000121920031, 0.000945632085], ['path', 19, -0.00085741653, 0.000894010641], ['DataError', 16, -0.003452020445, 0.00071962106], ['append', 15, -0.004191527884, 0.000653488151]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005172689533, -0.000808420525], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005172689533, -0.000808420525], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005172689533, -0.000808420525], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005172689533, -0.000808420525], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005172689533, -0.000808420525], ['DEFAULT_TORQUE_CAP', 3, -0.005172689533, -0.000808420525], ['TORQUE_COLUMNS', 3, -0.005172689533, -0.000808420525], ['_runs', 3, -0.005172689533, -0.000808420525], ['bad', 3, -0.005172689533, -0.000808420525], ['beside_script', 3, -0.005172689533, -0.000808420525]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-katz-backoff" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

