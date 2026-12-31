"""Identifier-katz-backoff parity for kinematics.py (Issue #6320, static, no sim).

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


class TestKinematicsIdentKatzBackoff(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 5.0, 0.75, 6, 52, 0.103448275862, 0.896551724138, 0.353233830846, 0.646766169154, 0.330845771144, 0.669154228856, 0.746364332185, 0.012868350555, 0.125621890547, 0.01724137931, 0.026119402985, 0.125621890547, 0.055140961857, 0.012868350555, 0.012868350555, 0.012868350555, 3.815068081804, 5.503979802272, 1.656863016013, 45.379845819537, 0.93956941937, 0.06043058063, 0.245374928743, 0.104542600362, 0.028174607851, 0.298763541882, 1.028174607851, 0.236496472563, 0.763503527437, 0.282816685802, 0.044153891969, 0.084777939992, 0.075566166074, 0.019533441996, 4.060443010546], [['K', 0.0, 58, 0, 0.216417910448, 0.0, 3.503489435818, 33.231208047164, -0.311578645985, 0.918329466394, 0.0, 0.0], ['K', 1.0, 46, 12, 0.231343283582, 1.11815920398, 3.750045306371, 42.523008519631, -0.065022775433, 0.982956326325, 0.246555870553, 1.070374372485], ['K', 2.0, 30, 28, 0.330845771144, 0.685323383085, 3.799432941963, 44.675843512936, -0.015635139841, 0.995901740282, 0.049387635591, 1.013169877043], ['K', 3.0, 15, 43, 0.498756218905, 0.672740946431, 3.799596686257, 44.683159526382, -0.015471395546, 0.995944660694, 0.000163744295, 1.000043097035], ['K', 4.0, 11, 47, 0.563432835821, 0.695300095268, 3.802497660481, 44.812972421283, -0.012570421323, 0.996705059765, 0.002900974223, 1.000763495303], ['K', 5.0, 6, 52, 0.669154228856, 0.746364332185, 3.815068081804, 45.379845819537, 0.0, 1.0, 0.012570421323, 1.003305832757], ['K', 7.0, 4, 54, 0.726368159204, 0.780173208034, 3.828812062906, 46.007851325125, 0.013743981102, 1.003602551988, 0.013743981102, 1.003602551988], ['K', 10.0, 2, 56, 0.803482587065, 0.832178393746, 3.858330137716, 47.386156909131, 0.043262055912, 1.011339786076, 0.02951807481, 1.007709460356], ['K', 15.0, 1, 57, 0.874378109453, 0.889718076285, 3.91313406289, 50.055583745752, 0.098065981086, 1.025704909843, 0.054803925174, 1.014204052846], ['K', 20.0, 1, 57, 0.874378109453, 0.889718076285, 3.91313406289, 50.055583745752, 0.098065981086, 1.025704909843, 0.0, 1.0], ['d', 0.0, 6, 52, 0.646766169154, 0.721393034826, 3.784740034741, 44.024224302123, -0.030328047063, 0.992050457184, 0.0, 0.0], ['d', 0.1, 6, 52, 0.649751243781, 0.72472254114, 3.788937167718, 44.209388132519, -0.026130914086, 0.993150603469, 0.004197132977, 1.001108962026], ['d', 0.25, 6, 52, 0.654228855721, 0.729716800612, 3.795145556811, 44.484710986971, -0.019922524993, 0.994777937231, 0.006208389093, 1.001638556888], ['d', 0.5, 6, 52, 0.661691542289, 0.738040566399, 3.805256952188, 44.936795237555, -0.009811129615, 0.997428321224, 0.010111395378, 1.00266429712], ['d', 0.75, 6, 52, 0.669154228856, 0.746364332185, 3.815068081804, 45.379845819537, 0.0, 1.0, 0.009811129615, 1.00257830936], ['d', 0.9, 6, 52, 0.673631840796, 0.751358591657, 3.820807867178, 45.641065349707, 0.005739785374, 1.001504504048, 0.005739785374, 1.001504504048], ['d', 1.0, 6, 52, 0.676616915423, 0.754688097972, 3.824572237792, 45.8131990191, 0.009504155988, 1.002491215303, 0.003764370614, 1.000985228974]], [['lower-sqrt-f', 3.79414069666, -0.020927385143, 0.994514544775, 0.836011222547, 0.669154228856, 1.718692931679, 5.099019513593, 99.684190037396, 0], ['lower-ln(1+f)', 3.786204053866, -0.028864027938, 0.99243420371, 0.826440533341, 0.669154228856, 1.322070933576, 3.295836866004, 76.680114147394, 0], ['lower-p-identity', 3.738284563198, -0.076783518606, 0.979873617729, 1.034615384615, 0.669154228856, 0.01724137931, 0.129353233831, 1.0, 0], ['lower-left-neighbour', 3.738104535638, -0.076963546166, 0.979826429171, 0.882591353577, 0.669154228856, 2.637931034483, 11.0, 153.0, 0], ['lower-right-neighbour', 3.730415100528, -0.084652981276, 0.977810885819, 0.939271532247, 0.669154228856, 2.637931034483, 15.0, 153.0, 0], ['d0-x0.5-unclipped-d=0.375', 3.800238391428, -0.014829690376, 0.996112863504, 0.733878683506, 0.657960199005, 0.0, 0.0, 0.0, 0], ['d0-x2.0-clipped-d=1.0', 3.824572237792, 0.009504155988, 1.002491215303, 0.754688097972, 0.676616915423, 0.0, 0.0, 0.0, 0], ['half-N-q-only', 3.049247589583, -0.765820492221, 0.799264265853, 0.377344048986, 0.338308457711, 0.0, 0.0, 0.0, 0], ['double-N-q-only', 4.014321749695, 0.199253667891, 1.052228076569, 0.930874473785, 0.834577114428, 0.0, 0.0, 0.0, 0], ['V=V1-u-only', 3.815068081804, 0.0, 1.0, 0.154420206659, 0.669154228856, 0.0, 0.0, 0.0, 0], ['V=V-V1-u-only', 3.815068081804, 0.0, 1.0, 0.591944125526, 0.669154228856, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.830502348726, 0.015434266922, 1.004045607206, 0.746730805156, 0.000366472971, 1.000491010831, 0.670792079208, 0.001637850352, 1.002447642534], ['max(V1-1,0)-remove-hapax', 3.799410752656, -0.015657329148, 0.995895924054, 0.746029411765, -0.000334920421, 0.999551264167, 0.6675, -0.001654228856, 0.997527881041]], [3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.043480539779, -0.104542600362, -0.007815334686, -0.258865919562, 0.043178709492, -0.231630489856, -0.080527206962, -0.144974135477, -0.220478801399, 0.047125843576, 0.037248444414, 0.025786674928, 0.08899352023, 0.028572671193, 0.115485798458, 0.083613749162, -0.542134661343, 0.988602945256, 0.972597448297, 0.997951456037, 0.932146448239, 1.011317939436, 0.93928535877, 0.978892327677, 0.961999594144, 0.942208422846, 1.01235255638, 1.009763507129, 1.006759165072, 1.023326849829, 1.007489426291, 1.030270966594, 1.021916712197, 0.857896464829, 0.061062060583, 0.0, 0.096727265676, -0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.62815195171, -1.510299522215, -0.112906089973, -3.739768030243, 0.623791488735, -3.346304922097, -1.163355433848, -2.094403303408, -3.185199404434, 0.680814699367, 0.53811850487, 0.372533327926, 1.285666040625, 0.412781885099, 1.668393034326, 1.207945899306, -7.83207723137, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 17.120154180463, 16.50250712164, 24.560452687926, 20.679457663051, 20.003037622177, 16.302693863003, 16.951125162353, 67.088239286846, 29.584528078171, 24.620154180463, 24.620154180463, -34.631830951792, -41.288841247557, -45.091288605606, 1.377263383585, 1.363652780736, 1.541219394742, 1.455696957308, 1.44079122044, 1.359249652981, 1.373538623947, 2.478370807024, 1.651930995884, 1.542534989616, 1.542534989616, 0.236845557177, 0.090150252785, 0.006358708557], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.154420206659, 0.176193121716, 0.176193121716, 'B'], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.205893608879, 0.234924162288, 0.411117284005, 'B'], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.193025258324, 0.220241402145, 0.63135868615, 'B'], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.05147340222, 0.058731040572, 0.690089726722, 'B'], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.064341752775, 0.073413800715, 0.763503527437, 'B'], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.026119402985, 0.024955578415, 0.788459105852, 'S'], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031094527363, 0.028287963097, 0.816747068949, 'S'], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.036069651741, 0.031410796731, 0.848157865679, 'S'], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.041044776119, 0.034353183603, 0.882511049282, 'S'], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.882511049282, 'S'], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.196517412935, 0.117488950718, 1.0, 'S']])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.012868350555, 'B', 0.077950458646, 0.021007929749, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.791181096873, -0.023886984931, 0.993738778858, 0.740370259779, -0.005994072406, 0.991968972595, 0.662436548223, -0.006717680632, 0.989960938237], ['L1', 4, 0.019900497512, 0.012868350555, 'B', 0.077950458646, 0.021007929749, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.791181096873, -0.023886984931, 0.993738778858, 0.740370259779, -0.005994072406, 0.991968972595, 0.662436548223, -0.006717680632, 0.989960938237], ['L2', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['PHIS', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['Rp', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['S', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['ValueError', 5, 0.024875621891, 0.012868350555, 'B', 0.091887238697, 0.024763942239, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.788355719816, -0.026712361987, 0.992998195205, 0.738445378151, -0.007918954034, 0.989389961856, 0.660714285714, -0.008439943141, 0.987387148168], ['a', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['array', 9, 0.044776119403, 0.041044776119, 'S', 0.139078223764, 0.037482082918, 3.817874347429, 0.002806265626, 1.000735574193, 0.750096153846, 0.003731821661, 1.005, 0.6725, 0.003345771144, 1.005, 3.797778196039, -0.017289885765, 0.995468000729, 0.763596754808, 0.017232422622, 1.023088486252, 0.696614583333, 0.027460354478, 1.041037407063], ['b', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['base', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['c', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['cos', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['d', 4, 0.019900497512, 0.012868350555, 'B', 0.077950458646, 0.021007929749, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.791181096873, -0.023886984931, 0.993738778858, 0.740370259779, -0.005994072406, 0.991968972595, 0.662436548223, -0.006717680632, 0.989960938237], ['dt', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['du', 5, 0.024875621891, 0.012868350555, 'B', 0.091887238697, 0.024763942239, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.788355719816, -0.026712361987, 0.992998195205, 0.738445378151, -0.007918954034, 0.989389961856, 0.660714285714, -0.008439943141, 0.987387148168], ['dz', 5, 0.024875621891, 0.012868350555, 'B', 0.091887238697, 0.024763942239, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.788355719816, -0.026712361987, 0.992998195205, 0.738445378151, -0.007918954034, 0.989389961856, 0.660714285714, -0.008439943141, 0.987387148168], ['e', 4, 0.019900497512, 0.012868350555, 'B', 0.077950458646, 0.021007929749, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.791181096873, -0.023886984931, 0.993738778858, 0.740370259779, -0.005994072406, 0.991968972595, 0.662436548223, -0.006717680632, 0.989960938237], ['elbows', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['h2', 5, 0.024875621891, 0.012868350555, 'B', 0.091887238697, 0.024763942239, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.788355719816, -0.026712361987, 0.992998195205, 0.738445378151, -0.007918954034, 0.989389961856, 0.660714285714, -0.008439943141, 0.987387148168], ['i', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['max', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['np', 26, 0.129353233831, 0.125621890547, 'S', 0.264554316522, 0.071298342471, 3.823683143464, 0.00861506166, 1.002258167214, 0.750096153846, 0.003731821661, 1.005, 0.6725, 0.003345771144, 1.005, 3.929659709577, 0.114591627773, 1.030036587897, 0.837774725275, 0.091410393089, 1.122474224916, 0.764285714286, 0.09513148543, 1.142166755178], ['p', 15, 0.074626865672, 0.070895522388, 'S', 0.1936757244, 0.052196306256, 3.820743447916, 0.005675366112, 1.001487618567, 0.750096153846, 0.003731821661, 1.005, 0.6725, 0.003345771144, 1.005, 3.82888554053, 0.013817458727, 1.003621811834, 0.788228908189, 0.041864576003, 1.056091340647, 0.719086021505, 0.04993179265, 1.074619258904], ['perp', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['phi', 8, 0.039800995025, 0.036069651741, 'S', 0.128312969806, 0.034580808149, 3.817182488666, 0.002114406862, 1.000554225198, 0.750096153846, 0.003731821661, 1.005, 0.6725, 0.003345771144, 1.005, 3.794748758628, -0.020319323176, 0.994673929078, 0.759640294938, 0.013275962753, 1.017787509639, 0.693005181347, 0.023850952491, 1.035643430861], ['qs', 6, 0.029850746269, 0.026119402985, 'S', 0.104822251905, 0.028249974951, 3.817605965424, 0.00253788362, 1.000665226299, 0.759198113208, 0.012833781022, 1.017195062075, 0.69375, 0.024595771144, 1.036756505576, 3.791105921177, -0.023962160627, 0.993719073916, 0.751849112426, 0.005484780241, 1.007348663386, 0.685897435897, 0.016743207042, 1.025021446955], ['r2', 5, 0.024875621891, 0.012868350555, 'B', 0.091887238697, 0.024763942239, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.788355719816, -0.026712361987, 0.992998195205, 0.738445378151, -0.007918954034, 0.989389961856, 0.660714285714, -0.008439943141, 0.987387148168], ['sin', 3, 0.014925373134, 0.012868350555, 'B', 0.06275660626, 0.016913131731, 3.812372324966, -0.002695756838, 0.999293392207, 0.744519230769, -0.001845101416, 0.997527881041, 0.6675, -0.001654228856, 0.997527881041, 3.793964870392, -0.021103211412, 0.994468457454, 0.742275698158, -0.004088634027, 0.99452193272, 0.664141414141, -0.005012814714, 0.992508730427], ['u', 7, 0.034825870647, 0.031094527363, 'S', 0.116924195587, 0.031511492421, 3.816379039893, 0.001310958089, 1.000343626394, 0.750096153846, 0.003731821661, 1.005, 0.6725, 0.003345771144, 1.005, 3.792490517083, -0.022577564721, 0.994082002146, 0.755724623315, 0.00936029113, 1.01254118227, 0.689432989691, 0.020278760835, 1.03030506266]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016713258954, -0.021103211412, -0.026712361987, 0.114591627773], [-0.001387940738, -0.002695756838, -0.002695756838, 0.00861506166]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.114591627773, 0.00861506166], ['p', 15, 0.013817458727, 0.005675366112], ['array', 9, -0.017289885765, 0.002806265626], ['phi', 8, -0.020319323176, 0.002114406862], ['u', 7, -0.022577564721, 0.001310958089], ['qs', 6, -0.023962160627, 0.00253788362], ['ValueError', 5, -0.026712361987, -0.002695756838], ['du', 5, -0.026712361987, -0.002695756838], ['dz', 5, -0.026712361987, -0.002695756838], ['h2', 5, -0.026712361987, -0.002695756838]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.021103211412, -0.002695756838], ['PHIS', 3, -0.021103211412, -0.002695756838], ['Rp', 3, -0.021103211412, -0.002695756838], ['S', 3, -0.021103211412, -0.002695756838], ['a', 3, -0.021103211412, -0.002695756838], ['b', 3, -0.021103211412, -0.002695756838], ['base', 3, -0.021103211412, -0.002695756838], ['c', 3, -0.021103211412, -0.002695756838], ['cos', 3, -0.021103211412, -0.002695756838], ['dt', 3, -0.021103211412, -0.002695756838]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-katz-backoff" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

