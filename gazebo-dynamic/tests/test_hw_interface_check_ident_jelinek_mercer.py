"""Identifier-jelinek-mercer parity for hw_interface_check.py (Issue #6289, static, no sim).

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


class TestHwInterfaceCheckIdentJelinekMercer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.1, 0.9, 0.1, 0.9, 0.006194915254, 0.073694915254, 0.016949152542, 3.831615931596, 5.527853303105, 1.664049655865, 46.137032317605, 0.939688717592, 0.060311282408, 0.24592151231, 0.05603411695, 0.014841187319, 0.185570698209, 1.014841187319, 0.061203389831, 0.011619314721, 0.003389432176, 0.003257086582, 0.000829774177, 0.061203389831, 0.0, 4.077537443906], [[0.001, 3.776175696358, 43.64879589085, -0.055440235239, 0.985530847499, 0.0, 0.0], [0.005, 3.778544164479, 43.752299196194, -0.053071767117, 0.986148985685, 0.002368468121, 1.000627213433], [0.01, 3.781488942434, 43.881329892496, -0.050126989162, 0.986917532953, 0.002944777955, 1.000779341944], [0.025, 3.790219055256, 44.266095934957, -0.041396876341, 0.989195974471, 0.008730112822, 1.002308644281], [0.05, 3.804428647298, 44.899589281364, -0.027187284298, 0.992904486049, 0.014209592042, 1.003749016042], [0.1, 3.831615931596, 46.137032317605, 0.0, 1.0, 0.027187284298, 1.007146220055], [0.2, 3.881343742055, 48.489328463643, 0.049727810459, 1.012978286798, 0.049727810459, 1.012978286798], [0.3, 3.925261521085, 50.666326639082, 0.093645589489, 1.024440233875, 0.043917779029, 1.01131509651], [0.5, 3.996699824316, 54.418263537815, 0.16508389272, 1.043084666018, 0.071438303231, 1.018199628954], [0.75, 4.055690185259, 57.72499018783, 0.224074253663, 1.058480353371, 0.058990360943, 1.014759767692], [0.9, 4.073791804849, 58.779420658821, 0.242175873253, 1.063204631564, 0.018101619589, 1.004463264885], [0.99, 4.077497890017, 58.997666366696, 0.245881958421, 1.064171869731, 0.003706085168, 1.000909738481], [0.0, 3.775581814646, 43.622881365092, -0.05603411695, 0.985375852395, 0.0, 0.0], [1.0, 4.077537443906, 59.0, 0.24592151231, 1.064182192761, 0.0, 0.0]], [['lambda_wb', 0.074074074074, 3.817720063833, -0.013895867763, 0.996373366222, 0.0, 0.0, 0.0, 0], ['lambda_v', 0.227799227799, 3.894119940846, 0.06250400925, 1.016312702099, 0.0, 0.0, 0.0, 0], ['lambda_sqrt', 0.351970247603, 3.945895268416, 0.11427933682, 1.029825363204, 0.0, 0.0, 0.0, 0], ['lambda_hapax', 0.08, 3.820934065454, -0.010681866142, 0.997212177229, 0.0, 0.0, 0.0, 0], ['lambda_tt', 0.1475, 3.855986843332, 0.024370911736, 1.006360478757, 0.0, 0.0, 0.0, 0], ['lambda_mu', 0.227799227799, 3.894119940846, 0.06250400925, 1.016312702099, 0.0, 0.0, 0.0, 0], ['lower-sqrt-f', 0.1, 3.805225669636, -0.02639026196, 0.993112498113, 1.708361433305, 4.0, 100.793324565022, 0], ['lower-ln(1+f)', 0.1, 3.804031586187, -0.027584345409, 0.992800858463, 1.313961469593, 2.833213344056, 77.523726706015, 0], ['lower-p-identity', 0.1, 3.775581814646, -0.05603411695, 0.985375852395, 0.016949152542, 0.08, 1.0, 0], ['lower-left-neighbour', 0.1, 3.788875173813, -0.042740757783, 0.988845239568, 2.440677966102, 11.0, 144.0, 0], ['lower-right-neighbour', 0.1, 3.791365818642, -0.040250112954, 0.989495264225, 2.440677966102, 13.0, 144.0, 0], ['lambda0-x0.5-clipped', 0.05, 3.804428647298, -0.027187284298, 0.992904486049, 0.0, 0.0, 0.0, 0], ['lambda0-x2.0-clipped', 0.2, 3.881343742055, 0.049727810459, 1.012978286798, 0.0, 0.0, 0.0, 0], ['half-N-lambda_wb-only', 0.137931034483, 3.851188317169, 0.019572385573, 1.005108128247, 0.0, 0.0, 0.0, 0], ['double-N-lambda_wb-only', 0.038461538462, 3.797922636895, -0.033693294701, 0.991206505218, 0.0, 0.0, 0.0, 0], ['V=V1-lambda_v-only', 0.074074074074, 3.817720063833, -0.013895867763, 0.996373366222, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda_v-only', 0.17695473251, 3.870413254321, 0.038797322725, 1.01012557715, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.844931193213, 0.013315261617, 1.003475103417, 0.077981651376, 0.003907577302, 1.052752293578], ['max(V1-1,0)-remove-hapax', 3.818158152241, -0.013457779355, 0.996487701379, 0.070093457944, -0.00398061613, 0.946261682243]], [3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.05603411695, 0.012230113004, -0.264446620686, 0.133722150253, -0.18574070569, -0.04375445949, -0.103676103569, -0.175003218464, 0.090119598344, 0.08896588305, 0.076582136357, 0.113925197303, 0.117667280946, 0.147175176261, 0.143426647995, -0.33994664677, 0.985375852395, 1.003191894287, 0.930983004193, 1.034899674874, 0.951524184833, 0.988580677116, 0.972941937444, 0.954326523955, 1.023519997816, 1.023218893709, 1.019986903104, 1.029732937574, 1.030709570856, 1.038410732936, 1.037432417694, 0.911278517253, 0.0, 0.068264229954, -0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.915442742494, 0.199806275154, -4.320327558678, 2.18465068468, -3.034490240335, -0.714827047737, -1.6937812488, -2.859069348758, 1.472305387343, 1.45345686523, 1.251140639827, 1.86122313931, 1.922358452931, 2.404435981458, 2.343195380507, -5.553789504693, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 22.005824825252, 20.862967682395, 28.782967682395, 30.832615923601, 21.221699504644, 17.993402465004, 25.271996158685, 63.14641838662, 29.129422831486, 13.862967682395, 13.862967682395, -35.190160700175, -41.965102308604, -45.842032317605, 1.476966630055, 1.452195701249, 1.623858237874, 1.668283467202, 1.459971056624, 1.389999130008, 1.547759465427, 2.36867100493, 1.631367501727, 1.300473762312, 1.300473762312, 0.237268655298, 0.090424758582, 0.006393995998], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.099118644068, 0.131516784694, 0.131516784694], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.149728813559, 0.177331810045, 0.308848594739], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.136754237288, 0.149430916135, 0.458279510874], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.177254237288, 0.181685059165, 0.639964570038], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.024194915254, 0.023500295296, 0.663464865335], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.086084745763, 0.079780954031, 0.743245819366], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.066389830508, 0.059004133583, 0.802249952949], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.075389830508, 0.064501561109, 0.866751514058], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.042194915254, 0.034858955424, 0.901610469482], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.901610469482], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.142889830508, 0.098389530518, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['__file__', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['append', 9, 0.045, 0.042194915254, 0.139549175515, 0.036960972471, 3.834151235199, 0.002535303603, 1.000661679993, 0.074418604651, 0.000344530577, 1.004651162791, 3.816482938226, -0.01513299337, 0.99605049315, 0.07729468599, 0.003220611916, 1.04347826087], ['args', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['argv', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['check', 5, 0.025, 0.024194915254, 0.092221986353, 0.024425900664, 3.831435996567, -0.000179935029, 0.999953039388, 0.074418604651, 0.000344530577, 1.004651162791, 3.809452553713, -0.022163377883, 0.994215657759, 0.075829383886, 0.001755309812, 1.023696682464], ['cols', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['contract', 6, 0.03, 0.028694915254, 0.10519673692, 0.027862391039, 3.83228237297, 0.000666441373, 1.000173932196, 0.074418604651, 0.000344530577, 1.004651162791, 3.810144446909, -0.021471484687, 0.994396232537, 0.07619047619, 0.002116402116, 1.028571428571], ['errors', 15, 0.075, 0.069194915254, 0.194270037408, 0.051454331265, 3.836488501112, 0.004872569516, 1.001271674824, 0.074418604651, 0.000344530577, 1.004651162791, 3.843576855288, 0.011960923692, 1.003121639513, 0.07960199005, 0.005527915976, 1.074626865672], ['freeze', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['get', 16, 0.08, 0.073694915254, 0.202058291545, 0.053517127019, 3.836782867065, 0.005166935469, 1.001348500362, 0.074418604651, 0.000344530577, 1.004651162791, 3.849627674879, 0.018011743283, 1.004700821691, 0.08, 0.005925925926, 1.08], ['good', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['i', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['isinstance', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['items', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['json', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['key', 8, 0.04, 0.037694915254, 0.128755032995, 0.034102037597, 3.833609915868, 0.001993984272, 1.00052040296, 0.074418604651, 0.000344530577, 1.004651162791, 3.813736660361, -0.017879271235, 0.995333751724, 0.076923076923, 0.002849002849, 1.038461538462], ['limits', 7, 0.035, 0.033194915254, 0.117334252612, 0.031077131518, 3.832994767375, 0.001378835778, 1.000359857513, 0.074418604651, 0.000344530577, 1.004651162791, 3.811601891562, -0.020014040034, 0.994776605904, 0.076555023923, 0.002480949849, 1.033492822967], ['missing', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['parent', 6, 0.03, 0.028694915254, 0.10519673692, 0.027862391039, 3.83228237297, 0.000666441373, 1.000173932196, 0.074418604651, 0.000344530577, 1.004651162791, 3.810144446909, -0.021471484687, 0.994396232537, 0.07619047619, 0.002116402116, 1.028571428571], ['path', 8, 0.04, 0.037694915254, 0.128755032995, 0.034102037597, 3.833609915868, 0.001993984272, 1.00052040296, 0.074418604651, 0.000344530577, 1.004651162791, 3.813736660361, -0.017879271235, 0.995333751724, 0.076923076923, 0.002849002849, 1.038461538462], ['print', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['resolve', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['suction', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['sys', 3, 0.015, 0.015194915254, 0.062995576168, 0.016684998302, 3.829032543084, -0.002583388512, 0.999325770495, 0.074418604651, 0.000344530577, 1.004651162791, 3.810919689084, -0.020696242512, 0.994598560273, 0.075117370892, 0.001043296818, 1.014084507042], ['v', 7, 0.035, 0.033194915254, 0.117334252612, 0.031077131518, 3.832994767375, 0.001378835778, 1.000359857513, 0.074418604651, 0.000344530577, 1.004651162791, 3.811601891562, -0.020014040034, 0.994776605904, 0.076555023923, 0.002480949849, 1.033492822967], ['walk', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528], ['want', 6, 0.03, 0.028694915254, 0.10519673692, 0.027862391039, 3.83228237297, 0.000666441373, 1.000173932196, 0.074418604651, 0.000344530577, 1.004651162791, 3.810144446909, -0.021471484687, 0.994396232537, 0.07619047619, 0.002116402116, 1.028571428571], ['x', 4, 0.02, 0.019694915254, 0.078240460109, 0.020722755843, 3.830393004481, -0.001222927115, 0.999680832543, 0.074418604651, 0.000344530577, 1.004651162791, 3.809649702304, -0.021966229292, 0.994267110879, 0.075471698113, 0.001397624039, 1.018867924528]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.018327138866, -0.020696242512, -0.022163377883, 0.018011743283], [-0.000452310444, -0.001222927115, -0.002583388512, 0.005166935469]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.018011743283, 0.005166935469], ['errors', 15, 0.011960923692, 0.004872569516], ['append', 9, -0.01513299337, 0.002535303603], ['key', 8, -0.017879271235, 0.001993984272], ['path', 8, -0.017879271235, 0.001993984272], ['limits', 7, -0.020014040034, 0.001378835778], ['v', 7, -0.020014040034, 0.001378835778], ['contract', 6, -0.021471484687, 0.000666441373], ['parent', 6, -0.021471484687, 0.000666441373], ['want', 6, -0.021471484687, 0.000666441373]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.020696242512, -0.002583388512], ['cols', 3, -0.020696242512, -0.002583388512], ['freeze', 3, -0.020696242512, -0.002583388512], ['isinstance', 3, -0.020696242512, -0.002583388512], ['items', 3, -0.020696242512, -0.002583388512], ['json', 3, -0.020696242512, -0.002583388512], ['missing', 3, -0.020696242512, -0.002583388512], ['resolve', 3, -0.020696242512, -0.002583388512], ['sys', 3, -0.020696242512, -0.002583388512], ['Path', 4, -0.021966229292, -0.001222927115]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jelinek-mercer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

