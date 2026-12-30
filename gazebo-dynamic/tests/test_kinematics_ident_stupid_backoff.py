"""Identifier-stupid-backoff parity for kinematics.py (Issue #6350, static, no sim).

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
Primary stupid-backoff K0=5, alpha0=0.4: seen S={i:f_i>K0}, backoff
B={i:f_i<=K0}, lower-order uniform u_i=1/V; raw r_i=p_i for i in S,
r_i=alpha0*u_i for i in B; normalizer Z=sum r_i, q_i=r_i/Z.
H_sb=-sum q_i ln q_i.
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy,gap lnV-H,
K0,alpha0,|S|,|B|,type shares S,B,token shares S,B,sum_S r_i,
sum_B r_i,Z,1/Z,q min/max/mean overall,within S,within B,
r min/max/mean overall,within S,within B,H_sb,H_sb/ln2,
H_sb/ln10,exp(H_sb),H_sb/lnV,redundancy,gap lnV-H_sb,
correction H_sb-H,(H_sb-H)/H,(H_sb-H)/(lnV-H),H_sb/H,
entropy contribution shares S,B,mass shares sum_S q_i,sum_B q_i,L1 sum|q_i-p_i|,
L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,lnV].
grids rows [grid,param,|S|,|B|,Z,H_sb,exp,diff vs primary,
ratio vs primary,successive diff,successive ratio] (first successive
0.0/0.0): K in 0,1,2,3,4,5,7,10,15,20 at alpha0 (K=5 primary;
K>=max f_i pure-backoff uniform limit; K=0 plugin limit), then alpha in
0,0.1,0.2,0.4,0.6,0.8,1.0 at K0 (alpha=0.4 primary; alpha=0 seen-only
renormalized limit rows pinned in grids).
variants rows [label,H_variant,H_variant-H_sb,H_variant/H_sb,
Z,weight mean,weight max,weight sum,zero-weight count]
(weights only for lower-order rows, else 0.0/0): lower-order at
K0,alpha0 u proportional to sqrt(f_i), ln(1+f_i), p_i, distinct
left-neighbour count in identifier occurrence sequence, distinct
right-neighbour count (u normalized, Z recomputed;
neighbour-count summary in weight fields); alpha0 scaled by c in 0.5,2
clipped [0,1] (label notes clipped/unclipped and alpha); N halved/doubled
in r_i=p_i for S only, V replaced by V_1 / V-V_1 in u_i=1/V only
(Z recomputed each time).
sens rows [label,H_sb',delta,ratio,Z',delta,ratio]: adding one hapax type / removing one hapax type
(N,V,spectrum rebuilt; no-op removal if V_1==0).
comparators [Katz-backoff H_katz (K0=5,d0=0.75,
q_i=(f_i-d0)/N in S, alpha*u_i in B, alpha=R/sum_B u_i),
Jelinek-Mercer H_jm lambda0=0.1 q_i=0.9p_i+0.1/V,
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
pairs_vs: entropy comparators [H_katz,H_jm,H_kn,H_mkn,H_wb,H_full,H_pk,
H_l,H_j,H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,Renyi-2] diffs
then ratios vs H_sb,diffs then ratios vs H,(comp-H_sb)/sd_b,
(comp-H)/sd_b; richness comparators diffs then ratios vs
exp(H_sb).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,plugin entropy term share
V_k(k/N)(-ln(k/N))/H (f_i>10 per type),cumulative,stupid-backoff mass share
V_k*(k/N)/Z if k>K0 else V_k*alpha0/(V*Z) (f_i>10 per type),
H_sb contribution share (per type),cumulative,S/B membership],
cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,S/B,-p_i ln p_i,share of H,
loo H_sb,delta,ratio,loo Z,delta,ratio,
lot H_sb,delta,ratio,lot Z,delta,ratio]
loo=remove one occurrence (rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_sb delta,
loo H_sb delta; lot H_sb delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_sb delta.
Zero identifier-stupid-backoff anchors in repo Markdown (code search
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
    def sb(fr,K=5,alpha=0.4,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,[],[],{}
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        rmap={v:(fr[v]/N if v in S else alpha*u[v]) for v in fr}
        Z=sum(rmap.values())
        qmap={v:(rmap[v]/Z if Z>0 else 0.0) for v in fr}
        return qmap,entropy_p(list(qmap.values())),Z,S,B,rmap
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    lam0=0.1; K0=5; d0=0.75; a0=0.4
    qmap,Hsb,Z0,Sset,Bset,rmap=sb(freq,K0,a0); qv=[qmap[v] for v in freq]
    Hkatz=katz(freq,K0,d0)[1]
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
    def qstats(ids,mp=None):
        mp=qmap if mp is None else mp
        vals=[mp[v] for v in ids]
        return [r(min(vals)) if vals else 0.0,r(max(vals)) if vals else 0.0,r(mean(vals))]
    def contrib(ids):
        return sum(-qmap[v]*math.log(qmap[v]) for v in ids if qmap[v]>0)
    core=([r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(K0),r(a0),len(Sset),len(Bset),r(div(len(Sset),n)),r(div(len(Bset),n)),
          r(div(sum(freq[v] for v in Sset),total)),r(div(sum(freq[v] for v in Bset),total)),
          r(sum(rmap[v] for v in Sset)),r(sum(rmap[v] for v in Bset)),r(Z0),r(div(1,Z0))]
          +qstats(list(freq))+qstats(Sset)+qstats(Bset)
          +qstats(list(freq),rmap)+qstats(Sset,rmap)+qstats(Bset,rmap)+[
          r(Hsb),r(div(Hsb,math.log(2))),r(div(Hsb,math.log(10))),
          r(math.exp(Hsb)),r(div(Hsb,lnV)),
          r(1-div(Hsb,lnV)) if lnV>0 else 0.0,r(lnV-Hsb),r(Hsb-H),
          r(div(Hsb-H,H)),r(div(Hsb-H,lnV-H)),r(div(Hsb,H)),
          r(div(contrib(Sset),Hsb)),r(div(contrib(Bset),Hsb)),
          r(sum(qmap[v] for v in Sset)),r(sum(qmap[v] for v in Bset))]+dists(qv)+[r(lnV)])
    grids=[]
    for label,params,fn in [("K",[0,1,2,3,4,5,7,10,15,20],lambda x:sb(freq,x,a0)),
                            ("alpha",[0,0.1,0.2,0.4,0.6,0.8,1.0],lambda x:sb(freq,K0,x))]:
        prev=None
        for x in params:
            _,Hx,Zx,Sx,Bx,_=fn(x)
            grids.append([label,r(x),len(Sx),len(Bx),r(Zx),r(Hx),r(math.exp(Hx)),
                          r(Hx-Hsb),r(div(Hx,Hsb)),
                          r(Hx-prev) if prev is not None else 0.0,
                          r(div(Hx,prev)) if prev else 0.0])
            prev=Hx
    left={v:set() for v in freq}; right={v:set() for v in freq}
    for i,v in enumerate(seq):
        if i>0: left[v].add(seq[i-1])
        if i+1<len(seq): right[v].add(seq[i+1])
    def vrow(label,Hx,Zx,weights=None):
        w=list(weights.values()) if weights else []
        return [label,r(Hx),r(Hx-Hsb),r(div(Hx,Hsb)),r(Zx),
                r(mean(w)),r(max(w)) if w else 0.0,r(sum(w)),
                sum(1 for x in w if x==0)]
    variants=[]
    w_sqrt={v:math.sqrt(f) for v,f in freq.items()}
    variants.append(vrow("lower-sqrt-f",sb(freq,K0,a0,w_sqrt)[1],sb(freq,K0,a0,w_sqrt)[2],w_sqrt))
    w_log={v:math.log(1+f) for v,f in freq.items()}
    variants.append(vrow("lower-ln(1+f)",sb(freq,K0,a0,w_log)[1],sb(freq,K0,a0,w_log)[2],w_log))
    variants.append(vrow("lower-p-identity",sb(freq,K0,a0,dict(ps))[1],sb(freq,K0,a0,dict(ps))[2],ps))
    w_left={v:len(left[v]) for v in freq}
    variants.append(vrow("lower-left-neighbour",sb(freq,K0,a0,w_left)[1],sb(freq,K0,a0,w_left)[2],w_left))
    w_right={v:len(right[v]) for v in freq}
    variants.append(vrow("lower-right-neighbour",sb(freq,K0,a0,w_right)[1],sb(freq,K0,a0,w_right)[2],w_right))
    for c in [0.5,2.0]:
        ax=min(1.0,max(0.0,c*a0)); clipped="clipped" if ax!=c*a0 else "unclipped"
        _,Hx,Zx,_,_,_=sb(freq,K0,ax)
        variants.append(vrow(f"alpha0-x{c}-{clipped}-alpha={ax}",Hx,Zx))
    for label,Nx,Vx in [("half-N-rS-only",total/2,None),("double-N-rS-only",2*total,None),
                        ("V=V1-u-only",None,V1),("V=V-V1-u-only",None,n-V1)]:
        _,Hx,Zx,_,_,_=sb(freq,K0,a0,None,Nx,Vx)
        variants.append(vrow(label,Hx,Zx))
    def srow(label,fr):
        _,Hx,Zx,_,_,_=sb(fr,K0,a0)
        return [label,r(Hx),r(Hx-Hsb),r(div(Hx,Hsb)),
                r(Zx),r(Zx-Z0),r(div(Zx,Z0))]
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
    ent_comp=[Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull,Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hkatz),r(Hjm),r(Hkn),r(Hmkn),r(Hwb),r(Hfull),r(Hpk),r(Hl),r(Hj),r(Hww),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hsb)
    pairs_vs=([r(x-Hsb) for x in ent_comp]+[r(div(x,Hsb)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hsb,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        qq=((k/total)/Z0 if k>K0 else a0/(n*Z0)) if total>0 and n>0 and Z0>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hsb)),r(div(cum[3],Hsb)),"S" if k>K0 else "B"])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum((f/total)/Z0 for f in gt) if total>0 and Z0>0 else 0.0
    eterm_gt=sum(-((f/total)/Z0)*math.log((f/total)/Z0) for f in gt if total>0 and Z0>0 and (f/total)/Z0>0)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hkatz)),
                     r(div(cum[3]+eterm_gt,Hsb)),"S"])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        _,loo_H,loo_Z,_,_,_=sb(loo_fr,K0,a0)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        _,lot_H,lot_Z,_,_,_=sb(lot_fr,K0,a0)
        per_id.append([v,f,r(p),r(qmap[v]),"S" if f>K0 else "B",r(term),r(div(term,H)),
                       r(loo_H),r(loo_H-Hsb),r(div(loo_H,Hsb)),
                       r(loo_Z),r(loo_Z-Z0),r(div(loo_Z,Z0)),
                       r(lot_H),r(lot_H-Hsb),r(div(lot_H,Hsb)),
                       r(lot_Z),r(lot_Z-Z0),r(div(lot_Z,Z0))])
    agg=[len(per_id),agg4([p[14] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[14]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[14]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[14]<0),
           sorted(p[0] for p in per_id if 0<=p[14]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[14]<0.001),
           sorted(p[0] for p in per_id if p[14]>=0.001)]
    top_elig=[[p[0],p[1],p[14],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[14],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentStupidBackoff(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 5.0, 0.4, 6, 52, 0.103448275862, 0.896551724138, 0.353233830846, 0.646766169154, 0.353233830846, 0.358620689655, 0.711854520501, 1.40478141418, 0.009688147684, 0.18171301875, 0.01724137931, 0.041933773558, 0.18171301875, 0.082702720072, 0.009688147684, 0.009688147684, 0.009688147684, 0.006896551724, 0.129353233831, 0.012273353802, 0.029850746269, 0.129353233831, 0.058872305141, 0.006896551724, 0.006896551724, 0.006896551724, 3.498160035448, 5.046778135377, 1.51923160021, 33.054576722276, 0.861521766556, 0.138478233444, 0.562282975098, -0.212365445994, -0.057233253634, -0.606901421993, 0.942766746366, 0.332228842298, 0.667771157702, 0.496216320432, 0.503783679568, 0.399077538514, 0.082682298829, 0.105620310584, 0.115743504442, 0.027128462041, 4.060443010546], [['K', 0.0, 58, 0, 1.0, 3.710525481442, 40.875280085633, 0.212365445994, 1.060707756032, 0.0, 0.0], ['K', 1.0, 46, 12, 1.023057128152, 3.742800574598, 42.216053972946, 0.24464053915, 1.069934061527, 0.032275093156, 1.008698254012], ['K', 2.0, 30, 28, 0.974197975639, 3.690741603842, 40.074555384237, 0.192581568394, 1.05505224645, -0.052058970755, 0.986090904466], ['K', 3.0, 15, 43, 0.853765654486, 3.583519164913, 36.000008152464, 0.085359129465, 1.024401150491, -0.107222438929, 0.970948267195], ['K', 4.0, 11, 47, 0.801749871333, 3.545742414011, 34.66541187868, 0.047582378563, 1.013602115993, -0.037776750903, 0.989458197609], ['K', 5.0, 6, 52, 0.711854520501, 3.498160035448, 33.054576722276, 0.0, 1.0, -0.047582378563, 0.986580418709], ['K', 7.0, 4, 54, 0.660971007034, 3.487828603334, 32.714833645043, -0.010331432114, 0.997046609644, -0.010331432114, 0.997046609644], ['K', 10.0, 2, 56, 0.590186996054, 3.505776967291, 33.307312493926, 0.007616931843, 1.002177410915, 0.017948363957, 1.005145999416], ['K', 15.0, 1, 57, 0.522456682107, 3.601714361998, 36.661030878535, 0.10355432655, 1.029602512607, 0.095937394707, 1.027365515719], ['K', 20.0, 1, 57, 0.522456682107, 3.601714361998, 36.661030878535, 0.10355432655, 1.029602512607, 0.0, 1.0], ['alpha', 0.0, 6, 52, 0.353233830846, 1.641359533474, 5.162182904139, -1.856800501974, 0.469206530531, 0.0, 0.0], ['alpha', 0.1, 6, 52, 0.44288900326, 2.612711681278, 13.635977187027, -0.88544835417, 0.746881690604, 0.971352147805, 1.591797304609], ['alpha', 0.2, 6, 52, 0.532544175673, 3.057935108347, 21.28356350396, -0.440224927101, 0.874155292314, 0.445223427069, 1.170406643128], ['alpha', 0.4, 6, 52, 0.711854520501, 3.498160035448, 33.054576722276, 0.0, 1.0, 0.440224927101, 1.143961500654], ['alpha', 0.6, 6, 52, 0.891164865329, 3.70718130899, 40.738814409573, 0.209021273542, 1.059751775626, 0.209021273542, 1.059751775626], ['alpha', 0.8, 6, 52, 1.070475210156, 3.82319496873, 45.750145348349, 0.325034933282, 1.092915970107, 0.116013659739, 1.031294304235], ['alpha', 1.0, 6, 52, 1.249785554984, 3.893813626624, 49.097770509154, 0.395653591176, 1.11310334209, 0.070618657894, 1.018471110804]], [['lower-sqrt-f', 3.416657473051, -0.081502562396, 0.97670130538, 0.673399020407, 1.718692931679, 5.099019513593, 99.684190037396, 0], ['lower-ln(1+f)', 3.417795048985, -0.080364986463, 0.977026498031, 0.677106730037, 1.322070933576, 3.295836866004, 76.680114147394, 0], ['lower-p-identity', 3.250553505953, -0.247606529495, 0.929218066931, 0.611940298507, 0.01724137931, 0.129353233831, 1.0, 0], ['lower-left-neighbour', 3.345516743188, -0.15264329226, 0.95636469152, 0.656501804702, 2.637931034483, 11.0, 153.0, 0], ['lower-right-neighbour', 3.303688441333, -0.194471594115, 0.944407462167, 0.638201151107, 2.637931034483, 15.0, 153.0, 0], ['alpha0-x0.5-unclipped-alpha=0.2', 3.057935108347, -0.440224927101, 0.874155292314, 0.532544175673, 0.0, 0.0, 0.0, 0], ['alpha0-x2.0-unclipped-alpha=0.8', 3.82319496873, 0.325034933282, 1.092915970107, 1.070475210156, 0.0, 0.0, 0.0, 0], ['half-N-rS-only', 3.057935108347, -0.440224927101, 0.874155292314, 1.065088351347, 0.0, 0.0, 0.0, 0], ['double-N-rS-only', 3.82319496873, 0.325034933282, 1.092915970107, 0.535237605078, 0.0, 0.0, 0.0, 0], ['V=V1-u-only', 4.014962441811, 0.516802406363, 1.147735495554, 2.086567164179, 0.0, 0.0, 0.0, 0], ['V=V-V1-u-only', 3.623762830271, 0.125602794823, 1.035905388419, 0.805407743889, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.511750750556, 0.013590715108, 1.003885103875, 0.710807182413, -0.001047338088, 0.99852871892], ['max(V1-1,0)-remove-hapax', 3.484381783046, -0.013778252402, 0.996061285858, 0.712894736842, 0.001040216341, 1.001461276583]], [3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.316908046356, 0.273427506577, 0.212365445994, 0.30909271167, 0.058042126794, 0.360086755848, 0.0852775565, 0.236380839394, 0.171933910879, 0.096429244957, 0.364033889932, 0.35415649077, 0.342694721284, 0.405901566586, 0.345480717548, 0.432393844814, 0.400521795518, -0.225226614987, 1.090592781103, 1.078163235474, 1.060707756032, 1.088358653846, 1.01659218738, 1.102936044149, 1.02437783167, 1.067572906042, 1.049149812798, 1.02756570425, 1.10406438992, 1.101240791496, 1.097964277738, 1.116032875132, 1.098760695351, 1.123606078748, 1.114494989211, 0.935615691476, 0.104542600362, 0.061062060583, 0.0, 0.096727265676, -0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, 4.578287409537, 3.950135457827, 3.067987887322, 4.465381319564, 0.838519379294, 5.202078898271, 1.23198248744, 3.414931975689, 2.483884106129, 1.393088005103, 5.259102108904, 5.116405914407, 4.950820737462, 5.863953450162, 4.991069294636, 6.246680443863, 5.786233308843, -3.253789821834, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 29.445423277724, 28.827776218901, 36.885721785187, 33.004726760311, 32.328306719438, 28.627962960264, 29.276394259614, 79.413508384107, 41.909797175431, 36.945423277724, 36.945423277724, -22.306561854532, -28.963572150296, -32.766019508345, 1.890812292807, 1.872126618384, 2.115903618888, 1.998491889266, 1.978028156012, 1.866081668532, 1.885698658482, 3.402496605881, 2.267896955013, 2.117709767943, 2.117709767943, 0.325159658163, 0.123765147754, 0.008729720436], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.116257772208, 0.154101036393, 0.154101036393, 'B'], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.155010362944, 0.205468048524, 0.359569084917, 'B'], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.14532221526, 0.192626295491, 0.552195380408, 'B'], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.038752590736, 0.051367012131, 0.603562392539, 'B'], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.04844073842, 0.064208765164, 0.667771157702, 'B'], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.041933773558, 0.038019938227, 0.705791095929, 'S'], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.048922735817, 0.042200754697, 0.747991850626, 'S'], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.055911698077, 0.04609517855, 0.794087029176, 'S'], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.062900660336, 0.049739210864, 0.84382624004, 'S'], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.84382624004, 'S'], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.286547452644, 0.14320080113, 1.0, 'S']])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.009688147684, 'B', 0.077950458646, 0.021007929749, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.475729638298, -0.022430397149, 0.993587944256, 0.718300828213, 0.006446307712, 1.009055653264], ['L1', 4, 0.019900497512, 0.009688147684, 'B', 0.077950458646, 0.021007929749, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.475729638298, -0.022430397149, 0.993587944256, 0.718300828213, 0.006446307712, 1.009055653264], ['L2', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['PHIS', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['Rp', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['S', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['ValueError', 5, 0.024875621891, 0.009688147684, 'B', 0.091887238697, 0.024763942239, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.472803487455, -0.025356547993, 0.992751461415, 0.720139634801, 0.0082851143, 1.011638774583], ['a', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['array', 9, 0.044776119403, 0.062900660336, 'S', 0.139078223764, 0.037482082918, 3.500075336731, 0.001915301283, 1.00054751677, 0.708620689655, -0.003233830846, 0.995457174531, 3.465562474577, -0.032597560871, 0.990681512412, 0.687828947368, -0.024025573133, 0.966249321398], ['b', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['base', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['c', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['cos', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['d', 4, 0.019900497512, 0.009688147684, 'B', 0.077950458646, 0.021007929749, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.475729638298, -0.022430397149, 0.993587944256, 0.718300828213, 0.006446307712, 1.009055653264], ['dt', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['du', 5, 0.024875621891, 0.009688147684, 'B', 0.091887238697, 0.024763942239, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.472803487455, -0.025356547993, 0.992751461415, 0.720139634801, 0.0082851143, 1.011638774583], ['dz', 5, 0.024875621891, 0.009688147684, 'B', 0.091887238697, 0.024763942239, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.472803487455, -0.025356547993, 0.992751461415, 0.720139634801, 0.0082851143, 1.011638774583], ['e', 4, 0.019900497512, 0.009688147684, 'B', 0.077950458646, 0.021007929749, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.475729638298, -0.022430397149, 0.993587944256, 0.718300828213, 0.006446307712, 1.009055653264], ['elbows', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['h2', 5, 0.024875621891, 0.009688147684, 'B', 0.091887238697, 0.024763942239, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.472803487455, -0.025356547993, 0.992751461415, 0.720139634801, 0.0082851143, 1.011638774583], ['i', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['max', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['np', 26, 0.129353233831, 0.18171301875, 'S', 0.264554316522, 0.071298342471, 3.507830723501, 0.009670688053, 1.002764507042, 0.708620689655, -0.003233830846, 0.995457174531, 3.638036798505, 0.139876763057, 1.039985810151, 0.622055137845, -0.089799382656, 0.87385149624], ['p', 15, 0.074626865672, 0.104834433894, 'S', 0.1936757244, 0.052196306256, 3.503846476546, 0.005686441098, 1.001625552016, 0.708620689655, -0.003233830846, 0.995457174531, 3.498765130812, 0.000605095364, 1.000172975324, 0.665987549519, -0.045866970982, 0.93556693164], ['perp', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['phi', 8, 0.039800995025, 0.055911698077, 'S', 0.128312969806, 0.034580808149, 3.499191030258, 0.00103099481, 1.000294724884, 0.708620689655, -0.003233830846, 0.995457174531, 3.463260502562, -0.034899532886, 0.990023460181, 0.691337151168, -0.020517369333, 0.971177580893], ['qs', 6, 0.029850746269, 0.041933773558, 'S', 0.104822251905, 0.028249974951, 3.487980626792, -0.010179408656, 0.997090067763, 0.690517241379, -0.021337279122, 0.970025786861, 3.461953748225, -0.036206287223, 0.98964990542, 0.698245614035, -0.013608906466, 0.980882461129], ['r2', 5, 0.024875621891, 0.009688147684, 'B', 0.091887238697, 0.024763942239, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.472803487455, -0.025356547993, 0.992751461415, 0.720139634801, 0.0082851143, 1.011638774583], ['sin', 3, 0.014925373134, 0.009688147684, 'B', 0.06275660626, 0.016913131731, 3.495295752704, -0.002864282744, 0.999181203057, 0.713620689655, 0.001766169154, 1.002481081602, 3.478634599335, -0.019525436113, 0.994418369682, 0.716480595428, 0.004626074927, 1.006498624078], ['u', 7, 0.034825870647, 0.048922735817, 'S', 0.116924195587, 0.031511492421, 3.498179578969, 1.9543521e-05, 1.0000055868, 0.708620689655, -0.003233830846, 0.995457174531, 3.462024487529, -0.036135547918, 0.989670127281, 0.694809187918, -0.017045332583, 0.976055033589]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016958098024, -0.019525436113, -0.036206287223, 0.139876763057], [-0.002019974192, -0.002864282744, -0.010179408656, 0.009670688053]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.139876763057, 0.009670688053], ['p', 15, 0.000605095364, 0.005686441098], ['array', 9, -0.032597560871, 0.001915301283], ['phi', 8, -0.034899532886, 0.00103099481], ['u', 7, -0.036135547918, 1.9543521e-05], ['qs', 6, -0.036206287223, -0.010179408656], ['ValueError', 5, -0.025356547993, -0.002864282744], ['du', 5, -0.025356547993, -0.002864282744], ['dz', 5, -0.025356547993, -0.002864282744], ['h2', 5, -0.025356547993, -0.002864282744]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.019525436113, -0.002864282744], ['PHIS', 3, -0.019525436113, -0.002864282744], ['Rp', 3, -0.019525436113, -0.002864282744], ['S', 3, -0.019525436113, -0.002864282744], ['a', 3, -0.019525436113, -0.002864282744], ['b', 3, -0.019525436113, -0.002864282744], ['base', 3, -0.019525436113, -0.002864282744], ['c', 3, -0.019525436113, -0.002864282744], ['cos', 3, -0.019525436113, -0.002864282744], ['dt', 3, -0.019525436113, -0.002864282744]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-stupid-backoff" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

