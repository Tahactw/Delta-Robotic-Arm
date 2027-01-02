"""Identifier-stupid-backoff parity for hw_interface_check.py (Issue #6349, static, no sim).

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


class TestHwInterfaceCheckIdentStupidBackoff(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 5.0, 0.4, 10, 49, 0.169491525424, 0.830508474576, 0.44, 0.56, 0.44, 0.332203389831, 0.772203389831, 1.294995610184, 0.008779631255, 0.103599648815, 0.016949152542, 0.038849868306, 0.103599648815, 0.056979806848, 0.008779631255, 0.008779631255, 0.008779631255, 0.006779661017, 0.08, 0.013088193048, 0.03, 0.08, 0.044, 0.006779661017, 0.006779661017, 0.006779661017, 3.629863264148, 5.236785730291, 1.576429585683, 37.707660275605, 0.89020967044, 0.10979032956, 0.447674179758, -0.145718550498, -0.03859499215, -0.4825826591, 0.96140500785, 0.438782114756, 0.561217885244, 0.569798068481, 0.430201931519, 0.380544337138, 0.062794341326, 0.093821722002, 0.106100944904, 0.024503290075, 4.077537443906], [['K', 0.0, 59, 0, 1.0, 3.775581814646, 43.622881365092, 0.145718550498, 1.040144363546, 0.0, 0.0], ['K', 1.0, 43, 16, 1.028474576271, 3.813702442595, 45.31791561959, 0.183839178447, 1.050646309535, 0.038120627949, 1.010096623466], ['K', 2.0, 29, 30, 0.983389830508, 3.768815682377, 43.328719471175, 0.138952418229, 1.038280345048, -0.044886760219, 0.988230135703], ['K', 3.0, 20, 39, 0.909406779661, 3.710192970984, 40.861690886938, 0.080329706836, 1.02213022943, -0.058622711393, 0.984445322793], ['K', 4.0, 11, 48, 0.790423728814, 3.637393047055, 37.992662426983, 0.007529782907, 1.002074398499, -0.072799923929, 0.980378399588], ['K', 5.0, 10, 49, 0.772203389831, 3.629863264148, 37.707660275605, 0.0, 1.0, -0.007529782907, 0.997929895722], ['K', 7.0, 5, 54, 0.646101694915, 3.620823755914, 37.368337535996, -0.009039508234, 0.99750968354, -0.009039508234, 0.99750968354], ['K', 10.0, 2, 57, 0.541440677966, 3.682695284962, 39.753396538605, 0.052832020814, 1.014554823962, 0.061871529048, 1.017087694187], ['K', 15.0, 1, 58, 0.473220338983, 3.828390822499, 45.988475040466, 0.198527558352, 1.05469284761, 0.145695537538, 1.039562202752], ['K', 20.0, 0, 59, 0.4, 4.077537443906, 59.0, 0.447674179758, 1.12333086598, 0.249146621406, 1.06507868004], ['alpha', 0.0, 10, 49, 0.44, 2.232761008022, 9.325578564186, -1.397102256126, 0.615108847233, 0.0, 0.0], ['alpha', 0.1, 10, 49, 0.523050847458, 2.933833037857, 18.79955196414, -0.696030226291, 0.808248913075, 0.701072029835, 1.313993314697], ['alpha', 0.2, 10, 49, 0.606101694915, 3.274669726537, 26.434493426972, -0.355193537611, 0.902146854643, 0.34083668868, 1.116174534911], ['alpha', 0.4, 10, 49, 0.772203389831, 3.629863264148, 37.707660275605, 0.0, 1.0, 0.355193537611, 1.108466980573], ['alpha', 0.6, 10, 49, 0.938305084746, 3.805051895755, 44.927581603285, 0.175188631607, 1.048263149011, 0.175188631607, 1.048263149011], ['alpha', 0.8, 10, 49, 1.104406779661, 3.903203765129, 49.560976756345, 0.273340500981, 1.075303250037, 0.098151869374, 1.025795146049], ['alpha', 1.0, 10, 49, 1.270508474576, 3.96239565789, 52.583146407109, 0.332532393742, 1.091610170837, 0.059191892761, 1.015164950723]], [['lower-sqrt-f', 3.539957749171, -0.089905514977, 0.975231707523, 0.7242391217, 1.708361433305, 4.0, 100.793324565022, 0], ['lower-ln(1+f)', 3.535089126095, -0.094774138053, 0.973890438522, 0.724941290663, 1.313961469593, 2.833213344056, 77.523726706015, 0], ['lower-p-identity', 3.388222083841, -0.241641180306, 0.933429674144, 0.664, 0.016949152542, 0.08, 1.0, 0], ['lower-left-neighbour', 3.461117173853, -0.168746090295, 0.953511722615, 0.698333333333, 2.440677966102, 11.0, 144.0, 0], ['lower-right-neighbour', 3.472340353866, -0.157522910282, 0.956603624209, 0.703888888889, 2.440677966102, 13.0, 144.0, 0], ['alpha0-x0.5-unclipped-alpha=0.2', 3.274669726537, -0.355193537611, 0.902146854643, 0.606101694915, 0.0, 0.0, 0.0, 0], ['alpha0-x2.0-unclipped-alpha=0.8', 3.903203765129, 0.273340500981, 1.075303250037, 1.104406779661, 0.0, 0.0, 0.0, 0], ['half-N-rS-only', 3.274669726537, -0.355193537611, 0.902146854643, 1.212203389831, 0.0, 0.0, 0.0, 0], ['double-N-rS-only', 3.903203765129, 0.273340500981, 1.075303250037, 0.552203389831, 0.0, 0.0, 0.0, 0], ['V=V1-u-only', 4.030860329276, 0.400997065128, 1.110471672332, 1.665, 0.0, 0.0, 0.0, 0], ['V=V-V1-u-only', 3.769925833886, 0.140062569738, 1.03858618343, 0.895813953488, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.642576503347, 0.012713239199, 1.003502401681, 0.771144278607, -0.001059111224, 0.998628455615], ['max(V1-1,0)-remove-hapax', 3.616969319347, -0.012893944801, 0.996447815286, 0.773245538035, 0.001042148204, 1.00134957735]], [3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [0.262951378391, 0.201752667448, 0.145718550498, 0.213982780452, -0.062693953238, 0.335474817701, 0.016011961758, 0.157998207958, 0.098076563879, 0.026749448984, 0.291872265792, 0.290718550498, 0.278334803805, 0.315677864751, 0.319419948394, 0.348927843709, 0.345179315443, -0.138193979322, 1.072441124984, 1.055581340884, 1.040144363546, 1.058950644936, 0.982728287906, 1.092420786484, 1.00441117491, 1.043527316723, 1.027019354929, 1.007369271798, 1.080408611717, 1.08009077184, 1.076679142863, 1.086966874997, 1.087997790867, 1.096126993861, 1.095094302547, 0.961928599161, 0.117232827893, 0.05603411695, 0.0, 0.068264229954, -0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, 4.295899428429, 3.296081481209, 2.380638738714, 3.495887756363, -1.024246077469, 5.480732165889, 0.261591240874, 2.581254433472, 1.602300232409, 0.437012132451, 4.768386868552, 4.749538346439, 4.547222121036, 5.157304620519, 5.21843993414, 5.700517462667, 5.639276861715, -2.257708023484, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 30.435196867252, 29.292339724395, 37.212339724395, 39.261987965601, 29.651071546644, 26.422774507003, 33.701368200685, 71.57579042862, 37.558794873486, 22.292339724395, 22.292339724395, -26.760788658176, -33.535730266605, -37.412660275605, 1.807135649489, 1.77682729478, 1.98686419291, 2.041220475591, 1.78634079468, 1.700726969371, 1.893753893887, 2.89817638924, 1.996052117765, 1.591188622191, 1.591188622191, 0.290308959437, 0.110638792715, 0.007823344059], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.140474100088, 0.183254819672, 0.183254819672, 'B'], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.122914837577, 0.160347967213, 0.343602786884, 'B'], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.079016681299, 0.103080836065, 0.446683622949, 'B'], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.079016681299, 0.103080836065, 0.549764459015, 'B'], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.008779631255, 0.011453426229, 0.561217885244, 'B'], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.116549604917, 0.104290157975, 0.665508043219, 'S'], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.090649692713, 0.077264914933, 0.742772958152, 'S'], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.103599648815, 0.084491650695, 0.827264608848, 'S'], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.058274802458, 0.04563563294, 0.872900241787, 'S'], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.872900241787, 'S'], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.200724319579, 0.11851443893, 1.0, 'S']])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['__file__', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['append', 9, 0.045, 0.058274802458, 'S', 0.139549175515, 0.036960972471, 3.632261797501, 0.002398533353, 1.00066077788, 0.769389319479, -0.002814070352, 0.996355791248, 3.604478394497, -0.025384869651, 0.993006659534, 0.751543599928, -0.020659789903, 0.973245662769], ['args', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['argv', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['check', 5, 0.025, 0.008779631255, 'B', 0.092221986353, 0.024425900664, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.60734840899, -0.022514855158, 0.993797326918, 0.782316534041, 0.01011314421, 1.013096477357], ['cols', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['contract', 6, 0.03, 0.038849868306, 'S', 0.10519673692, 0.027862391039, 3.622178288556, -0.007684975592, 0.997882847085, 0.751043352355, -0.021160037476, 0.972597844358, 3.599133673634, -0.030729590514, 0.991534229177, 0.760611446854, -0.011591942977, 0.984988484732], ['errors', 15, 0.075, 0.097124670764, 'S', 0.194270037408, 0.051454331265, 3.635752535299, 0.005889271151, 1.001622449862, 0.769389319479, -0.002814070352, 0.996355791248, 3.638909954659, 0.009046690511, 1.002492295123, 0.732525629077, -0.039677760753, 0.948617474003], ['freeze', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['get', 16, 0.08, 0.103599648815, 'S', 0.202058291545, 0.053517127019, 3.636188279549, 0.006325015401, 1.001742494122, 0.769389319479, -0.002814070352, 0.996355791248, 3.64732615708, 0.017462892932, 1.004810895524, 0.729235382309, -0.042968007522, 0.944356618881], ['good', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['i', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['isinstance', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['items', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['json', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['key', 8, 0.04, 0.051799824407, 'S', 0.128755032995, 0.034102037597, 3.631443243382, 0.001579979234, 1.000435272383, 0.769389319479, -0.002814070352, 0.996355791248, 3.601684540271, -0.028178723877, 0.99223697373, 0.754597701149, -0.017605688681, 0.977200710444], ['limits', 7, 0.035, 0.045324846356, 'S', 0.117334252612, 0.031077131518, 3.630506998263, 0.000643734115, 1.000177343902, 0.769389319479, -0.002814070352, 0.996355791248, 3.599871387744, -0.029991876404, 0.99173746386, 0.757620153654, -0.014583236177, 0.981114773169], ['missing', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['parent', 6, 0.03, 0.038849868306, 'S', 0.10519673692, 0.027862391039, 3.622178288556, -0.007684975592, 0.997882847085, 0.751043352355, -0.021160037476, 0.972597844358, 3.599133673634, -0.030729590514, 0.991534229177, 0.760611446854, -0.011591942977, 0.984988484732], ['path', 8, 0.04, 0.051799824407, 'S', 0.128755032995, 0.034102037597, 3.631443243382, 0.001579979234, 1.000435272383, 0.769389319479, -0.002814070352, 0.996355791248, 3.601684540271, -0.028178723877, 0.99223697373, 0.754597701149, -0.017605688681, 0.977200710444], ['print', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['resolve', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['suction', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['sys', 3, 0.015, 0.008779631255, 'B', 0.062995576168, 0.016684998302, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.612192250151, -0.017671013997, 0.995131768689, 0.777734990373, 0.005531600542, 1.00716339842], ['v', 7, 0.035, 0.045324846356, 'S', 0.117334252612, 0.031077131518, 3.630506998263, 0.000643734115, 1.000177343902, 0.769389319479, -0.002814070352, 0.996355791248, 3.599871387744, -0.029991876404, 0.99173746386, 0.757620153654, -0.014583236177, 0.981114773169], ['walk', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483], ['want', 6, 0.03, 0.038849868306, 'S', 0.10519673692, 0.027862391039, 3.622178288556, -0.007684975592, 0.997882847085, 0.751043352355, -0.021160037476, 0.972597844358, 3.599133673634, -0.030729590514, 0.991534229177, 0.760611446854, -0.011591942977, 0.984988484732], ['x', 4, 0.02, 0.008779631255, 'B', 0.078240460109, 0.020722755843, 3.627477210309, -0.002386053839, 0.999342660132, 0.774414445107, 0.002211055276, 1.002863306877, 3.609778753193, -0.020084510955, 0.994466868448, 0.780014074595, 0.007810684765, 1.010114802483]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.019645511656, -0.020084510955, -0.030729590514, 0.017462892932], [-0.001701024245, -0.002386053839, -0.007684975592, 0.006325015401]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.017462892932, 0.006325015401], ['errors', 15, 0.009046690511, 0.005889271151], ['append', 9, -0.025384869651, 0.002398533353], ['key', 8, -0.028178723877, 0.001579979234], ['path', 8, -0.028178723877, 0.001579979234], ['limits', 7, -0.029991876404, 0.000643734115], ['v', 7, -0.029991876404, 0.000643734115], ['contract', 6, -0.030729590514, -0.007684975592], ['parent', 6, -0.030729590514, -0.007684975592], ['want', 6, -0.030729590514, -0.007684975592]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.017671013997, -0.002386053839], ['cols', 3, -0.017671013997, -0.002386053839], ['freeze', 3, -0.017671013997, -0.002386053839], ['isinstance', 3, -0.017671013997, -0.002386053839], ['items', 3, -0.017671013997, -0.002386053839], ['json', 3, -0.017671013997, -0.002386053839], ['missing', 3, -0.017671013997, -0.002386053839], ['resolve', 3, -0.017671013997, -0.002386053839], ['sys', 3, -0.017671013997, -0.002386053839], ['Path', 4, -0.020084510955, -0.002386053839]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-stupid-backoff" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

