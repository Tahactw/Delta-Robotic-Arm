"""Identifier-katz-backoff parity for hw_interface_check.py (Issue #6319, static, no sim).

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


class TestHwInterfaceCheckIdentKatzBackoff(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 5.0, 0.75, 10, 49, 0.169491525424, 0.830508474576, 0.44, 0.56, 0.4025, 0.5975, 0.71943877551, 0.012193877551, 0.07625, 0.016949152542, 0.02625, 0.07625, 0.04025, 0.012193877551, 0.012193877551, 0.012193877551, 3.892814642539, 5.616144379892, 1.690627918327, 49.048747108704, 0.954697460438, 0.045302539562, 0.184722801366, 0.117232827893, 0.031050268183, 0.388245213976, 1.031050268183, 0.323606191272, 0.676393808728, 0.291632653061, 0.042653534198, 0.086367547631, 0.075313681746, 0.019731072424, 4.077537443906], [['K', 0.0, 59, 0, 0.22125, 0.0, 3.571699991058, 35.577022392436, -0.321114651481, 0.917510932072, 0.0, 0.0], ['K', 1.0, 43, 16, 0.24125, 0.889609375, 3.854433015366, 47.20184663107, -0.038381627174, 0.990140391799, 0.282733024308, 1.079159230903], ['K', 2.0, 29, 30, 0.32875, 0.646541666667, 3.88229381268, 48.535418641204, -0.01052082986, 0.997297371998, 0.027860797314, 1.007228247891], ['K', 3.0, 20, 39, 0.43, 0.650512820513, 3.882320395157, 48.536708850026, -0.010494247382, 0.997304200599, 2.6582477e-05, 1.000006847106], ['K', 4.0, 11, 48, 0.57625, 0.708307291667, 3.88999760378, 48.910769322611, -0.00281703876, 0.999276349115, 0.007677208622, 1.001977479404], ['K', 5.0, 10, 49, 0.5975, 0.71943877551, 3.892814642539, 49.048747108704, 0.0, 1.0, 0.00281703876, 1.000724174934], ['K', 7.0, 5, 54, 0.73875, 0.807152777778, 3.927025689648, 50.75578947028, 0.034211047108, 1.008788254836, 0.034211047108, 1.008788254836], ['K', 10.0, 2, 57, 0.8525, 0.882412280702, 3.967203615209, 52.836572673872, 0.074388972669, 1.019109302523, 0.040177925561, 1.010231133875], ['K', 15.0, 1, 58, 0.92375, 0.939676724138, 4.020347872041, 55.720486054893, 0.127533229502, 1.032761187267, 0.053144256832, 1.013395898468], ['K', 20.0, 0, 59, 1.0, 1.0, 4.077537443906, 59.0, 0.184722801366, 1.047452246852, 0.057189571865, 1.01422503069], ['d', 0.0, 10, 49, 0.56, 0.674285714286, 3.847764010724, 46.888104633026, -0.045050631815, 0.988427234289, 0.0, 0.0], ['d', 0.1, 10, 49, 0.565, 0.680306122449, 3.85412823759, 47.187462749303, -0.038686404949, 0.990062099406, 0.006364226866, 1.001654006547], ['d', 0.25, 10, 49, 0.5725, 0.689336734694, 3.863470143623, 47.63034907249, -0.029344498917, 0.992461881283, 0.009341906032, 1.002423870057], ['d', 0.5, 10, 49, 0.585, 0.704387755102, 3.878490212551, 48.351159961919, -0.014324429989, 0.996320289738, 0.015020068928, 1.003887714508], ['d', 0.75, 10, 49, 0.5975, 0.71943877551, 3.892814642539, 49.048747108704, 0.0, 1.0, 0.014324429989, 1.003693300538], ['d', 0.9, 10, 49, 0.605, 0.728469387755, 3.901070849948, 49.45538005109, 0.008256207409, 1.002120883774, 0.008256207409, 1.002120883774], ['d', 1.0, 10, 49, 0.61, 0.734489795918, 3.906432349265, 49.72124712364, 0.013617706726, 1.00349816469, 0.005361499317, 1.001374366045]], [['lower-sqrt-f', 3.871857401066, -0.020957241474, 0.994616429654, 0.840841326032, 0.5975, 1.708361433305, 4.0, 100.793324565022, 0], ['lower-ln(1+f)', 3.862613910495, -0.030200732045, 0.992241929088, 0.838769275748, 0.5975, 1.313961469593, 2.833213344056, 77.523726706015, 0], ['lower-p-identity', 3.81579881726, -0.077015825279, 0.980215902284, 1.066964285714, 0.5975, 0.016949152542, 0.08, 1.0, 0], ['lower-left-neighbour', 3.821271088953, -0.071543553587, 0.9816216388, 0.925161290323, 0.5975, 2.440677966102, 11.0, 144.0, 0], ['lower-right-neighbour', 3.822821763133, -0.069992879406, 0.98201998147, 0.905684210526, 0.5975, 2.440677966102, 13.0, 144.0, 0], ['d0-x0.5-unclipped-d=0.375', 3.871066500748, -0.021748141792, 0.994413260381, 0.696862244898, 0.57875, 0.0, 0.0, 0.0, 0], ['d0-x2.0-clipped-d=1.0', 3.906432349265, 0.013617706726, 1.00349816469, 0.734489795918, 0.61, 0.0, 0.0, 0.0, 0], ['half-N-q-only', 3.039176682863, -0.853637959676, 0.780714460342, 0.234795918367, 0.195, 0.0, 0.0, 0.0, 0], ['double-N-q-only', 4.057441727644, 0.164627085105, 1.04228998815, 0.961760204082, 0.79875, 0.0, 0.0, 0.0, 0], ['V=V1-u-only', 3.892814642539, 0.0, 1.0, 0.195102040816, 0.5975, 0.0, 0.0, 0.0, 0], ['V=V-V1-u-only', 3.892814642539, 0.0, 1.0, 0.524336734694, 0.5975, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.907475121387, 0.014660478848, 1.003766035682, 0.719402985075, -3.5790436e-05, 0.999950252284, 0.599502487562, 0.002002487562, 1.003351443619], ['max(V1-1,0)-remove-hapax', 3.877944874561, -0.014869767979, 0.996180201385, 0.719535175879, 9.6400369e-05, 1.000133993847, 0.595477386935, -0.002022613065, 0.996614873531]], [3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.061198710943, -0.117232827893, -0.048968597939, -0.32564533163, 0.07252343931, -0.246939416634, -0.104953170433, -0.164874814513, -0.236201929407, 0.0289208874, 0.027767172107, 0.015383425414, 0.052726486359, 0.056468570003, 0.085976465318, 0.082227937052, -0.401145357713, 0.984279058583, 0.969884816345, 0.987420773287, 0.916347074923, 1.018630077712, 0.936565328866, 0.973039258205, 0.957646374243, 0.939323612579, 1.007429299891, 1.007132929424, 1.003951748754, 1.013544566387, 1.014505846075, 1.022085938636, 1.021123003431, 0.896952361068, 0.05603411695, 0.0, 0.068264229954, -0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.999817947221, -1.915260689715, -0.800011672067, -5.320145505899, 1.18483273746, -4.034308187555, -1.714644994958, -2.693599196021, -3.858887295979, 0.472487440122, 0.45363891801, 0.251322692606, 0.861405192089, 0.922540505711, 1.404618034237, 1.343377433286, -6.553607451913, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 19.094110034153, 17.951252891296, 25.871252891296, 27.920901132502, 18.309984713545, 15.081687673904, 22.360281367586, 60.234703595521, 26.217708040387, 10.951252891296, 10.951252891296, -38.101875491275, -44.876817099704, -48.753747108704, 1.389288435683, 1.365988000703, 1.527460015114, 1.569247998743, 1.373301782265, 1.307483647655, 1.455878746873, 2.228057945334, 1.53452350133, 1.22327283645, 1.22327283645, 0.223183511562, 0.085056810926, 0.006014424779], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.195102040816, 0.220863284483, 0.220863284483, 'B'], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.170714285714, 0.193255373922, 0.414118658405, 'B'], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.109744897959, 0.124235597521, 0.538354255926, 'B'], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.109744897959, 0.124235597521, 0.662589853448, 'B'], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.012193877551, 0.01380395528, 0.676393808728, 'B'], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.07875, 0.073637472602, 0.75003128133, 'S'], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.0625, 0.055643156383, 0.805674437713, 'S'], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.0725, 0.061781878837, 0.86745631655, 'S'], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.04125, 0.033782573519, 0.901238890069, 'S'], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.901238890069, 'S'], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.1475, 0.098761109931, 1.0, 'S']])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['__file__', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['append', 9, 0.045, 0.04125, 'S', 0.139549175515, 0.036960972471, 3.89605082197, 0.003236179431, 1.000831321223, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.879105771818, -0.013708870721, 0.996478416781, 0.735922641308, 0.016483865798, 1.022912117554, 0.621727748691, 0.024227748691, 1.040548533374], ['args', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['argv', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['check', 5, 0.025, 0.012193877551, 'B', 0.092221986353, 0.024425900664, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.867306914815, -0.025507727724, 0.993447484644, 0.709508547009, -0.009930228502, 0.986197257029, 0.587179487179, -0.010320512821, 0.982727175196], ['cols', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['contract', 6, 0.03, 0.02625, 'S', 0.10519673692, 0.027862391039, 3.896278112903, 0.003463470364, 1.000889708522, 0.733793969849, 0.014355194339, 1.019953323101, 0.621859296482, 0.024359296482, 1.040768697042, 3.871061335144, -0.021753307395, 0.994411933423, 0.724542394277, 0.005103618767, 1.007093888932, 0.612113402062, 0.014613402062, 1.024457576673], ['errors', 15, 0.075, 0.07125, 'S', 0.194270037408, 0.051454331265, 3.898934340047, 0.006119697508, 1.00157204955, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.913190985501, 0.020376342961, 1.005234347081, 0.759790402648, 0.040351627137, 1.056087645691, 0.641891891892, 0.044391891892, 1.074296053376], ['freeze', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['get', 16, 0.08, 0.07625, 'S', 0.202058291545, 0.053517127019, 3.899287270449, 0.006472627909, 1.001662711561, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.920726823799, 0.02791218126, 1.007170179889, 0.763919698314, 0.044480922804, 1.061827252461, 0.645380434783, 0.047880434783, 1.080134618883], ['good', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['i', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['isinstance', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['items', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['json', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['key', 8, 0.04, 0.03625, 'S', 0.128755032995, 0.034102037597, 3.895355486529, 0.00254084399, 1.000652700995, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.875609848105, -0.017204794435, 0.995580371527, 0.732089710884, 0.012650935374, 1.017584450275, 0.618489583333, 0.020989583333, 1.035129009763], ['limits', 7, 0.035, 0.03125, 'S', 0.117334252612, 0.031077131518, 3.894548000325, 0.001733357786, 1.000445271081, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.872894089972, -0.019920552568, 0.994882737968, 0.728296499947, 0.008857724437, 1.012311991984, 0.615284974093, 0.017784974093, 1.029765647018], ['missing', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['parent', 6, 0.03, 0.02625, 'S', 0.10519673692, 0.027862391039, 3.896278112903, 0.003463470364, 1.000889708522, 0.733793969849, 0.014355194339, 1.019953323101, 0.621859296482, 0.024359296482, 1.040768697042, 3.871061335144, -0.021753307395, 0.994411933423, 0.724542394277, 0.005103618767, 1.007093888932, 0.612113402062, 0.014613402062, 1.024457576673], ['path', 8, 0.04, 0.03625, 'S', 0.128755032995, 0.034102037597, 3.895355486529, 0.00254084399, 1.000652700995, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.875609848105, -0.017204794435, 0.995580371527, 0.732089710884, 0.012650935374, 1.017584450275, 0.618489583333, 0.020989583333, 1.035129009763], ['print', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['resolve', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['suction', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['sys', 3, 0.015, 0.012193877551, 'B', 0.062995576168, 0.016684998302, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.872715507512, -0.020099135027, 0.994836863074, 0.714572758037, -0.004866017473, 0.993236370295, 0.591370558376, -0.006129441624, 0.989741520294], ['v', 7, 0.035, 0.03125, 'S', 0.117334252612, 0.031077131518, 3.894548000325, 0.001733357786, 1.000445271081, 0.723054045739, 0.003615270229, 1.005025125628, 0.600502512563, 0.003002512563, 1.005025125628, 3.872894089972, -0.019920552568, 0.994882737968, 0.728296499947, 0.008857724437, 1.012311991984, 0.615284974093, 0.017784974093, 1.029765647018], ['walk', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482], ['want', 6, 0.03, 0.02625, 'S', 0.10519673692, 0.027862391039, 3.896278112903, 0.003463470364, 1.000889708522, 0.733793969849, 0.014355194339, 1.019953323101, 0.621859296482, 0.024359296482, 1.040768697042, 3.871061335144, -0.021753307395, 0.994411933423, 0.724542394277, 0.005103618767, 1.007093888932, 0.612113402062, 0.014613402062, 1.024457576673], ['x', 4, 0.02, 0.012193877551, 'B', 0.078240460109, 0.020722755843, 3.890223193825, -0.002591448715, 0.999334299484, 0.717003384268, -0.002435391242, 0.996614873531, 0.595477386935, -0.002022613065, 0.996614873531, 3.87003408016, -0.022780562379, 0.994148048528, 0.712053571429, -0.007385204082, 0.989734770584, 0.589285714286, -0.008214285714, 0.986252241482]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.017805378175, -0.020099135027, -0.025507727724, 0.02791218126], [-0.000498972624, -0.002591448715, -0.002591448715, 0.006472627909]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.02791218126, 0.006472627909], ['errors', 15, 0.020376342961, 0.006119697508], ['append', 9, -0.013708870721, 0.003236179431], ['key', 8, -0.017204794435, 0.00254084399], ['path', 8, -0.017204794435, 0.00254084399], ['limits', 7, -0.019920552568, 0.001733357786], ['v', 7, -0.019920552568, 0.001733357786], ['contract', 6, -0.021753307395, 0.003463470364], ['parent', 6, -0.021753307395, 0.003463470364], ['want', 6, -0.021753307395, 0.003463470364]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.020099135027, -0.002591448715], ['cols', 3, -0.020099135027, -0.002591448715], ['freeze', 3, -0.020099135027, -0.002591448715], ['isinstance', 3, -0.020099135027, -0.002591448715], ['items', 3, -0.020099135027, -0.002591448715], ['json', 3, -0.020099135027, -0.002591448715], ['missing', 3, -0.020099135027, -0.002591448715], ['resolve', 3, -0.020099135027, -0.002591448715], ['sys', 3, -0.020099135027, -0.002591448715], ['Path', 4, -0.022780562379, -0.002591448715]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-katz-backoff" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

