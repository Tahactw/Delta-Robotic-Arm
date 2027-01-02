"""Identifier-jelinek-mercer parity for kinematics.py (Issue #6290, static, no sim).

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
Primary Jelinek-Mercer linear interpolation lambda0=0.1, lower-order
uniform u_i=1/V, q_i=(1-lambda0)p_i+lambda0*u_i, H_jm=-sum q_i ln q_i.
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy,gap lnV-H,
lambda0,1-lambda0,interpolation mass lambda0,retained mass 1-lambda0,
q min,q max,q mean,H_jm,H_jm/ln2,H_jm/ln10,exp(H_jm),H_jm/lnV,
redundancy,gap lnV-H_jm,correction H_jm-H,(H_jm-H)/H,
(H_jm-H)/(lnV-H),H_jm/H,L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),
KL(q||p),KL(p||q),JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,
lambda0*sum|u_i-p_i| (L1 identity RHS),L1-RHS (0.0 12dp),lnV].
grids rows [lambda,H_jm(lambda),exp,diff vs primary,ratio vs primary,
successive diff,successive ratio] (first successive 0.0/0.0),
lambda in 0.001,0.005,0.01,0.025,0.05,0.1,0.2,0.3,0.5,0.75,0.9,0.99
(lambda=0.1 primary), plus limit rows lambda=0 plugin H and
lambda=1 uniform lnV (successive 0.0/0.0).
variants rows [label,lambda,H_variant,H_variant-H_jm,H_variant/H_jm,
weight mean,weight max,weight sum,zero-weight count] (weights only
for lower-order rows, else 0.0/0): data-driven lambda_wb=V_1/(N+V_1),
lambda_v=V/(N+V), lambda_sqrt=sqrt(V)/(sqrt(N)+sqrt(V)),
lambda_hapax=V_1/N clipped [0,1], lambda_tt=V/(2N) clipped,
lambda_mu=1/(1+mu); lower-order at lambda0 u proportional to
sqrt(f_i), ln(1+f_i), p_i (identity check H=H_jm), distinct
left-neighbour count in identifier occurrence sequence, distinct
right-neighbour count (u normalized; neighbour-count summary in
weight fields); lambda0 scaled by c in 0.5,2 clipped [0,1];
N halved/doubled in lambda_wb only, V replaced by V_1 / V-V_1 in
lambda_v only.
sens rows [label,H_jm',delta,ratio,lambda_wb',delta,ratio]: adding
one hapax type / removing one hapax type (N,V,spectrum rebuilt;
no-op removal if V_1==0).
comparators [Kneser-Ney H_kn (D=0.75, lambda=D*V/N,
q_i=max(f_i-D,0)/N+lambda/V), modified H_mkn (Chen-Goodman
Y=V_1/(V_1+2V_2), D1/D2/D3 clipped [0,1]/[0,2]/[0,3]),
Witten-Bell H_wb (R=V_1/(N+V_1), q_i=f_i/(N+V_1)),
H_full=H_wb+R ln(V_1/R) if V_1>0,R>0 else H_wb, Perks H_pk (a0=1/V),
Laplace H_l (a0=1), Jeffreys H_j (a0=1/2), Wolpert-Wolf H_ww
(beta0=1/sqrt(N)) -- posterior expected entropies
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
pairs_vs: entropy comparators [H_kn,H_mkn,H_wb,H_full,H_pk,H_l,H_j,
H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,Renyi-2] diffs then ratios
vs H_jm,diffs then ratios vs H,(comp-H_jm)/sd_b,(comp-H)/sd_b;
richness comparators diffs then ratios vs exp(H_jm).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,Jelinek-Mercer mass share
V_k((1-lambda0)k/N+lambda0/V) lambda0=0.1 (f_i>10 per type),
H_jm contribution share (per type),cumulative], cumulative full
totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_jm,delta,ratio,loo lambda_wb,delta,ratio,
lot H_jm,delta,ratio,lot lambda_wb,delta,ratio]
loo=remove one occurrence (rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_jm delta,
loo H_jm delta; lot H_jm delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_jm delta.
Zero identifier-jelinek-mercer anchors in repo Markdown (code search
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
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    lam0=0.1
    qmap,Hjm=jm(freq,lam0); qv=[qmap[v] for v in freq]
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
    l1_rhs=lam0*sum(abs(1.0/n-p) for p in pv) if n>0 else 0.0
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(lam0),r(1-lam0),r(lam0),r(1-lam0),
          r(min(qv)) if qv else 0.0,r(max(qv)) if qv else 0.0,r(mean(qv)),
          r(Hjm),r(div(Hjm,math.log(2))),r(div(Hjm,math.log(10))),
          r(math.exp(Hjm)),r(div(Hjm,lnV)),
          r(1-div(Hjm,lnV)) if lnV>0 else 0.0,r(lnV-Hjm),r(Hjm-H),
          r(div(Hjm-H,H)),r(div(Hjm-H,lnV-H)),r(div(Hjm,H))]+dists(qv)+[
          r(l1_rhs),r(sum(abs(a-b) for a,b in zip(qv,pv))-l1_rhs),r(lnV)]
    grids=[]; prev=None
    for lamx in [0.001,0.005,0.01,0.025,0.05,0.1,0.2,0.3,0.5,0.75,0.9,0.99]:
        _,Hx=jm(freq,lamx)
        grids.append([r(lamx),r(Hx),r(math.exp(Hx)),r(Hx-Hjm),
                      r(div(Hx,Hjm)),r(Hx-prev) if prev is not None else 0.0,
                      r(div(Hx,prev)) if prev else 0.0])
        prev=Hx
    grids.append([0.0,r(H),r(math.exp(H)),r(H-Hjm),r(div(H,Hjm)),0.0,0.0])
    grids.append([1.0,r(lnV),r(math.exp(lnV)),r(lnV-Hjm),r(div(lnV,Hjm)),0.0,0.0])
    left={v:set() for v in freq}; right={v:set() for v in freq}
    for i,v in enumerate(seq):
        if i>0: left[v].add(seq[i-1])
        if i+1<len(seq): right[v].add(seq[i+1])
    def vrow(label,lamx,Hx,weights=None):
        w=list(weights.values()) if weights else []
        return [label,r(lamx),r(Hx),r(Hx-Hjm),r(div(Hx,Hjm)),
                r(mean(w)),r(max(w)) if w else 0.0,r(sum(w)),
                sum(1 for x in w if x==0)]
    variants=[]
    lam_variants=[("lambda_wb",lam_wb(freq)),
                  ("lambda_v",div(n,total+n)),
                  ("lambda_sqrt",div(math.sqrt(n),math.sqrt(total)+math.sqrt(n)) if total>0 else 0.0),
                  ("lambda_hapax",min(1.0,max(0.0,div(V1,total)))),
                  ("lambda_tt",min(1.0,max(0.0,div(n,2*total)))),
                  ("lambda_mu",div(1,1+mu))]
    for label,lamx in lam_variants:
        variants.append(vrow(label,lamx,jm(freq,lamx)[1]))
    w_sqrt={v:math.sqrt(f) for v,f in freq.items()}
    variants.append(vrow("lower-sqrt-f",lam0,jm(freq,lam0,w_sqrt)[1],w_sqrt))
    w_log={v:math.log(1+f) for v,f in freq.items()}
    variants.append(vrow("lower-ln(1+f)",lam0,jm(freq,lam0,w_log)[1],w_log))
    variants.append(vrow("lower-p-identity",lam0,jm(freq,lam0,dict(ps))[1],ps))
    w_left={v:len(left[v]) for v in freq}
    variants.append(vrow("lower-left-neighbour",lam0,jm(freq,lam0,w_left)[1],w_left))
    w_right={v:len(right[v]) for v in freq}
    variants.append(vrow("lower-right-neighbour",lam0,jm(freq,lam0,w_right)[1],w_right))
    for c in [0.5,2.0]:
        lamx=min(1.0,max(0.0,c*lam0))
        variants.append(vrow(f"lambda0-x{c}-clipped",lamx,jm(freq,lamx)[1]))
    for label,lamx in [("half-N-lambda_wb-only",div(V1,total/2+V1)),
                       ("double-N-lambda_wb-only",div(V1,2*total+V1)),
                       ("V=V1-lambda_v-only",div(V1,total+V1)),
                       ("V=V-V1-lambda_v-only",div(n-V1,total+n-V1))]:
        variants.append(vrow(label,lamx,jm(freq,lamx)[1]))
    def srow(label,fr):
        _,Hx=jm(fr,lam0); lamx=lam_wb(fr); lw=lam_wb(freq)
        return [label,r(Hx),r(Hx-Hjm),r(div(Hx,Hjm)),
                r(lamx),r(lamx-lw),r(div(lamx,lw))]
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
    ent_comp=[Hkn,Hmkn,Hwb,Hfull,Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hkn),r(Hmkn),r(Hwb),r(Hfull),r(Hpk),r(Hl),r(Hj),r(Hww),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hjm)
    pairs_vs=([r(x-Hjm) for x in ent_comp]+[r(div(x,Hjm)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hjm,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        qq=((1-lam0)*k/total+lam0/n) if total>0 and n>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hjm)),r(div(cum[3],Hjm))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum((1-lam0)*f/total+lam0/n for f in gt) if total>0 and n>0 else 0.0
    eterm_gt=sum(-((1-lam0)*f/total+lam0/n)*math.log((1-lam0)*f/total+lam0/n) for f in gt if total>0 and n>0 and (1-lam0)*f/total+lam0/n>0)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hjm)),
                     r(div(cum[3]+eterm_gt,Hjm))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo_H=jm(loo_fr,lam0)[1]; loo_lam=lam_wb(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot_H=jm(lot_fr,lam0)[1]; lot_lam=lam_wb(lot_fr); lw=lam_wb(freq)
        per_id.append([v,f,r(p),r(qmap[v]),r(term),r(div(term,H)),
                       r(loo_H),r(loo_H-Hjm),r(div(loo_H,Hjm)),
                       r(loo_lam),r(loo_lam-lw),r(div(loo_lam,lw)),
                       r(lot_H),r(lot_H-Hjm),r(div(lot_H,Hjm)),
                       r(lot_lam),r(lot_lam-lw),r(div(lot_lam,lw))])
    agg=[len(per_id),agg4([p[13] for p in per_id]),agg4([p[7] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[13]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[13]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[13]<0),
           sorted(p[0] for p in per_id if 0<=p[13]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[13]<0.001),
           sorted(p[0] for p in per_id if p[13]>=0.001)]
    top_elig=[[p[0],p[1],p[13],p[7]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[13],p[7]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentJelinekMercer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.1, 0.9, 0.1, 0.9, 0.006201749871, 0.118142048379, 0.01724137931, 3.771587542025, 5.441250643157, 1.637979657516, 43.448987205911, 0.928861095262, 0.071138904738, 0.288855468522, 0.061062060583, 0.01645644556, 0.174504148846, 1.01645644556, 0.059718648139, 0.014371402957, 0.00314279811, 0.003040321005, 0.000771982547, 0.059718648139, 0.0, 4.060443010546], [[0.001, 3.711167204093, 40.901519096929, -0.060420337931, 0.98398013111, 0.0, 0.0], [0.005, 3.713727589402, 41.006376926489, -0.057859952622, 0.984658992539, 0.002560385309, 1.000689913757], [0.01, 3.716913493619, 41.137227643882, -0.054674048406, 0.985503704263, 0.003185904216, 1.000857872351], [0.025, 3.726374941811, 41.528292494618, -0.045212600213, 0.988012315846, 0.009461448192, 1.002545512078], [0.05, 3.74182849428, 42.175036517147, -0.029759047745, 0.992109675988, 0.015453552469, 1.004147073955], [0.1, 3.771587542025, 43.448987205911, 0.0, 1.0, 0.029759047745, 1.007953076361], [0.2, 3.826724091109, 45.911888447867, 0.055136549084, 1.014618923323, 0.055136549084, 1.014618923323], [0.3, 3.876286744568, 48.24473702183, 0.104699202543, 1.02775998207, 0.049562653459, 1.012951718566], [0.5, 3.959207044795, 52.415746127097, 0.18761950277, 1.049745498594, 0.082920300227, 1.021391683766], [0.75, 4.031353575881, 56.337116222624, 0.259766033857, 1.068874454315, 0.072146531086, 1.018222469871], [0.9, 4.055153834388, 57.694037640505, 0.283566292363, 1.075184862927, 0.023800258507, 1.005903788407], [0.99, 4.060383991705, 57.996577008181, 0.28879644968, 1.076571588611, 0.005230157317, 1.001289755588], [0.0, 3.710525481442, 40.875280085633, -0.061062060583, 0.983809984548, 0.0, 0.0], [1.0, 4.060443010546, 58.0, 0.288855468522, 1.076587236887, 0.0, 0.0]], [['lambda_wb', 0.056338028169, 3.745684643571, -0.025902898453, 0.993132096719, 0.0, 0.0, 0.0, 0], ['lambda_v', 0.223938223938, 3.839087070877, 0.067499528853, 1.017896847972, 0.0, 0.0, 0.0, 0], ['lambda_sqrt', 0.349456074469, 3.898795349532, 0.127207807507, 1.033727921224, 0.0, 0.0, 0.0, 0], ['lambda_hapax', 0.059701492537, 3.747721012589, -0.023866529435, 0.993672020291, 0.0, 0.0, 0.0, 0], ['lambda_tt', 0.144278606965, 3.79670630735, 0.025118765325, 1.006659997957, 0.0, 0.0, 0.0, 0], ['lambda_mu', 0.223938223938, 3.839087070877, 0.067499528853, 1.017896847972, 0.0, 0.0, 0.0, 0], ['lower-sqrt-f', 0.1, 3.746131650624, -0.025455891401, 0.993250616321, 1.718692931679, 5.099019513593, 99.684190037396, 0], ['lower-ln(1+f)', 0.1, 3.746656007945, -0.02493153408, 0.993389644599, 1.322070933576, 3.295836866004, 76.680114147394, 0], ['lower-p-identity', 0.1, 3.710525481442, -0.061062060583, 0.983809984548, 0.01724137931, 0.129353233831, 1.0, 0], ['lower-left-neighbour', 0.1, 3.731222781922, -0.040364760102, 0.989297673817, 2.637931034483, 11.0, 153.0, 0], ['lower-right-neighbour', 0.1, 3.723589569691, -0.047997972333, 0.987273801337, 2.637931034483, 15.0, 153.0, 0], ['lambda0-x0.5-clipped', 0.05, 3.74182849428, -0.029759047745, 0.992109675988, 0.0, 0.0, 0.0, 0], ['lambda0-x2.0-clipped', 0.2, 3.826724091109, 0.055136549084, 1.014618923323, 0.0, 0.0, 0.0, 0], ['half-N-lambda_wb-only', 0.106666666667, 3.775442562318, 0.003855020294, 1.001022121388, 0.0, 0.0, 0.0, 0], ['double-N-lambda_wb-only', 0.028985507246, 3.728864795424, -0.0427227466, 0.988672476477, 0.0, 0.0, 0.0, 0], ['V=V1-lambda_v-only', 0.056338028169, 3.745684643571, -0.025902898453, 0.993132096719, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda_v-only', 0.186234817814, 3.819470958666, 0.047883416641, 1.012695825328, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.785208405976, 0.013620863952, 1.003611440488, 0.060465116279, 0.00412708811, 1.073255813953], ['max(V1-1,0)-remove-hapax', 3.757819555013, -0.013767987012, 0.996349551254, 0.052132701422, -0.004205326747, 0.925355450237]], [3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.061062060583, 0.035665205093, -0.215385379783, 0.086659249271, -0.188149950077, -0.037046667183, -0.101493595698, -0.176998261619, 0.090606383355, 0.080728984193, 0.069267214707, 0.132474060009, 0.072053210972, 0.158966338238, 0.127094288941, -0.498654121564, 0.983809984548, 1.009456284574, 0.942892647358, 1.022976862742, 0.950113858427, 0.990177434099, 0.973089953616, 0.953070620887, 1.024023407211, 1.021404510248, 1.018365532799, 1.035124217199, 1.019104212793, 1.042148388833, 1.033697822873, 0.867786677093, 0.0, 0.096727265676, -0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.882147570505, 0.515245861737, -3.111616078533, 1.251943440444, -2.718152970387, -0.535203482138, -1.466251351698, -2.557047452724, 1.308966651077, 1.16627045658, 1.000685279636, 1.913817992335, 1.040933836809, 2.296544986036, 1.836097851016, -7.20392527966, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 19.051012794089, 18.433365735266, 26.491311301552, 22.610316276677, 21.933896235803, 18.233552476629, 18.881983775979, 69.019097900472, 31.515386691797, 26.551012794089, 26.551012794089, -32.700972338166, -39.357982633931, -43.16042999198, 1.438468512599, 1.424253059062, 1.609710674636, 1.520387648382, 1.504819505501, 1.419654257767, 1.434578225874, 2.588508785565, 1.725342262696, 1.61108473411, 1.61108473411, 0.247370895363, 0.094156500187, 0.006641287461], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.074420998456, 0.10029629679, 0.10029629679], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.170869788986, 0.205657040344, 0.305953337134], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.227354606279, 0.252534350576, 0.55848768771], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.078538342769, 0.081846708495, 0.640334396205], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.120560988163, 0.119072987115, 0.75940738332], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028589809573, 0.026945771773, 0.786353155093], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.033067421513, 0.02989024504, 0.816243400133], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.037545033453, 0.03267346697, 0.848916867103], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.042022645394, 0.035314766688, 0.884231633791], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.884231633791], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.187030365414, 0.115768366209, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019634585692, 0.077950458646, 0.021007929749, 3.770064271798, -0.001523270227, 0.999596119615, 0.056603773585, 0.000265745416, 1.004716981132, 3.748431425519, -0.023156116506, 0.993860379416, 0.057416267943, 0.001078239774, 1.019138755981], ['L1', 4, 0.019900497512, 0.019634585692, 0.077950458646, 0.021007929749, 3.770064271798, -0.001523270227, 0.999596119615, 0.056603773585, 0.000265745416, 1.004716981132, 3.748431425519, -0.023156116506, 0.993860379416, 0.057416267943, 0.001078239774, 1.019138755981], ['L2', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['PHIS', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['Rp', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['S', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['ValueError', 5, 0.024875621891, 0.024112197633, 0.091887238697, 0.024763942239, 3.771100029869, -0.000487512156, 0.999870740862, 0.056603773585, 0.000265745416, 1.004716981132, 3.74791415891, -0.023673383114, 0.993723231172, 0.057692307692, 0.001354279523, 1.024038461538], ['a', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['array', 9, 0.044776119403, 0.042022645394, 0.139078223764, 0.037482082918, 3.773798188765, 0.00221064674, 1.000586131626, 0.056603773585, 0.000265745416, 1.004716981132, 3.753577647514, -0.018009894511, 0.995224850462, 0.058823529412, 0.002485501243, 1.044117647059], ['b', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['base', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['c', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['cos', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['d', 4, 0.019900497512, 0.019634585692, 0.077950458646, 0.021007929749, 3.770064271798, -0.001523270227, 0.999596119615, 0.056603773585, 0.000265745416, 1.004716981132, 3.748431425519, -0.023156116506, 0.993860379416, 0.057416267943, 0.001078239774, 1.019138755981], ['dt', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['du', 5, 0.024875621891, 0.024112197633, 0.091887238697, 0.024763942239, 3.771100029869, -0.000487512156, 0.999870740862, 0.056603773585, 0.000265745416, 1.004716981132, 3.74791415891, -0.023673383114, 0.993723231172, 0.057692307692, 0.001354279523, 1.024038461538], ['dz', 5, 0.024875621891, 0.024112197633, 0.091887238697, 0.024763942239, 3.771100029869, -0.000487512156, 0.999870740862, 0.056603773585, 0.000265745416, 1.004716981132, 3.74791415891, -0.023673383114, 0.993723231172, 0.057692307692, 0.001354279523, 1.024038461538], ['e', 4, 0.019900497512, 0.019634585692, 0.077950458646, 0.021007929749, 3.770064271798, -0.001523270227, 0.999596119615, 0.056603773585, 0.000265745416, 1.004716981132, 3.748431425519, -0.023156116506, 0.993860379416, 0.057416267943, 0.001078239774, 1.019138755981], ['elbows', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['h2', 5, 0.024875621891, 0.024112197633, 0.091887238697, 0.024763942239, 3.771100029869, -0.000487512156, 0.999870740862, 0.056603773585, 0.000265745416, 1.004716981132, 3.74791415891, -0.023673383114, 0.993723231172, 0.057692307692, 0.001354279523, 1.024038461538], ['i', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['max', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['np', 26, 0.129353233831, 0.118142048379, 0.264554316522, 0.071298342471, 3.77861275177, 0.007025209746, 1.001862666495, 0.056603773585, 0.000265745416, 1.004716981132, 3.860580980997, 0.088993438973, 1.023595750591, 0.064171122995, 0.007833094826, 1.139037433155], ['p', 15, 0.074626865672, 0.068888317036, 0.1936757244, 0.052196306256, 3.776122052715, 0.00453451069, 1.001202281702, 0.056603773585, 0.000265745416, 1.004716981132, 3.778403164058, 0.006815622034, 1.001807096337, 0.060606060606, 0.004268032437, 1.075757575758], ['perp', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['phi', 8, 0.039800995025, 0.037545033453, 0.128312969806, 0.034580808149, 3.773260116836, 0.001672574812, 1.000443467053, 0.056603773585, 0.000265745416, 1.004716981132, 3.751184812406, -0.020402729618, 0.99459041335, 0.058536585366, 0.002198557197, 1.039024390244], ['qs', 6, 0.029850746269, 0.028589809573, 0.104822251905, 0.028249974951, 3.771940848431, 0.000353306406, 1.00009367578, 0.056603773585, 0.000265745416, 1.004716981132, 3.748276533564, -0.023311008461, 0.993819311311, 0.057971014493, 0.001632986324, 1.028985507246], ['r2', 5, 0.024875621891, 0.024112197633, 0.091887238697, 0.024763942239, 3.771100029869, -0.000487512156, 0.999870740862, 0.056603773585, 0.000265745416, 1.004716981132, 3.74791415891, -0.023673383114, 0.993723231172, 0.057692307692, 0.001354279523, 1.024038461538], ['sin', 3, 0.014925373134, 0.015156973752, 0.06275660626, 0.016913131731, 3.768714068106, -0.002873473919, 0.999238126151, 0.056603773585, 0.000265745416, 1.004716981132, 3.750010617222, -0.021576924803, 0.99427908684, 0.057142857143, 0.000804828974, 1.014285714286], ['u', 7, 0.034825870647, 0.033067421513, 0.116924195587, 0.031511492421, 3.772648742863, 0.001061200839, 1.00028136715, 0.056603773585, 0.000265745416, 1.004716981132, 3.749395966164, -0.022191575861, 0.99411611805, 0.058252427184, 0.001914399015, 1.033980582524]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.017425046703, -0.021576924803, -0.023673383114, 0.088993438973], [-0.001159176708, -0.002198372073, -0.002873473919, 0.007025209746]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.088993438973, 0.007025209746], ['p', 15, 0.006815622034, 0.00453451069], ['array', 9, -0.018009894511, 0.00221064674], ['phi', 8, -0.020402729618, 0.001672574812], ['u', 7, -0.022191575861, 0.001061200839], ['qs', 6, -0.023311008461, 0.000353306406], ['ValueError', 5, -0.023673383114, -0.000487512156], ['du', 5, -0.023673383114, -0.000487512156], ['dz', 5, -0.023673383114, -0.000487512156], ['h2', 5, -0.023673383114, -0.000487512156]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.021576924803, -0.002873473919], ['PHIS', 3, -0.021576924803, -0.002873473919], ['Rp', 3, -0.021576924803, -0.002873473919], ['S', 3, -0.021576924803, -0.002873473919], ['a', 3, -0.021576924803, -0.002873473919], ['b', 3, -0.021576924803, -0.002873473919], ['base', 3, -0.021576924803, -0.002873473919], ['c', 3, -0.021576924803, -0.002873473919], ['cos', 3, -0.021576924803, -0.002873473919], ['dt', 3, -0.021576924803, -0.002873473919]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jelinek-mercer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

