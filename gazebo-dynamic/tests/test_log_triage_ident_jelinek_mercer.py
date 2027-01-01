"""Identifier-jelinek-mercer parity for log_triage.py (Issue #6291, static, no sim).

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


class TestLogTriageIdentJelinekMercer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.1, 0.9, 0.1, 0.9, 0.001329752183, 0.030116205616, 0.004830917874, 5.013572035612, 7.233055512917, 2.177366669691, 150.44115869481, 0.940153087004, 0.059846912996, 0.319146757653, 0.073203889254, 0.014817496811, 0.18657772029, 1.014817496811, 0.069353438677, 0.007291877765, 0.004928361974, 0.004614698575, 0.001189446673, 0.069353438677, 0.0, 5.332718793265], [[0.001, 4.941148939014, 139.930929340641, -0.072423096598, 0.9855545914, 0.0, 0.0], [0.005, 4.944261556908, 140.367159411814, -0.069310478704, 0.986175429771, 0.003112617894, 1.000629938084], [0.01, 4.948128781413, 140.911041710107, -0.065443254199, 0.986946780911, 0.003867224506, 1.000782164224], [0.025, 4.959576451083, 142.533413237618, -0.053995584529, 0.989230116942, 0.01144766967, 1.002313535111], [0.05, 4.978159537657, 145.206887764072, -0.035412497955, 0.992936673154, 0.018583086574, 1.003746909995], [0.1, 5.013572035612, 150.44115869481, 0.0, 1.0, 0.035412497955, 1.007113572333], [0.2, 5.078002099794, 160.453166068826, 0.064430064182, 1.012851129639, 0.064430064182, 1.012851129639], [0.3, 5.134697062315, 169.812869364411, 0.121125026703, 1.02415942682, 0.056694962521, 1.011164816675], [0.5, 5.226904141752, 186.215413698448, 0.21333210614, 1.042550920706, 0.092207079437, 1.017957647417], [0.75, 5.303654892152, 201.070359114274, 0.29008285654, 1.057859517023, 0.0767507504, 1.014683787634], [0.9, 5.327645946672, 205.952579702594, 0.31407391106, 1.062644738887, 0.02399105452, 1.004523494648], [0.99, 5.332664276212, 206.988715277641, 0.3190922406, 1.063645687812, 0.00501832954, 1.000941941261], [0.0, 4.940368146358, 139.821714941096, -0.073203889254, 0.985398855599, 0.0, 0.0], [1.0, 5.332718793265, 207.0, 0.319146757653, 1.063656561706, 0.0, 0.0]], [['lambda_wb', 0.034514078111, 4.966720330999, -0.046851704613, 0.990655025144, 0.0, 0.0, 0.0, 0], ['lambda_v', 0.162992125984, 5.055101799761, 0.041529764149, 1.008283468125, 0.0, 0.0, 0.0, 0], ['lambda_sqrt', 0.306174392632, 5.137958752195, 0.124386716583, 1.024809998879, 0.0, 0.0, 0.0, 0], ['lambda_hapax', 0.035747883349, 4.967640233621, -0.045931801991, 0.990838507622, 0.0, 0.0, 0.0, 0], ['lambda_tt', 0.097365945437, 5.011762335864, -0.001809699748, 0.999639039843, 0.0, 0.0, 0.0, 0], ['lambda_mu', 0.162992125984, 5.055101799761, 0.041529764149, 1.008283468125, 0.0, 0.0, 0.0, 0], ['lower-sqrt-f', 0.1, 4.978619201107, -0.034952834505, 0.993028356976, 2.053551889564, 5.9160797831, 425.085241139805, 0], ['lower-ln(1+f)', 0.1, 4.980623180597, -0.032948855015, 0.993428067896, 1.561502341614, 3.583518938456, 323.230984714022, 0], ['lower-p-identity', 0.1, 4.940368146358, -0.073203889254, 0.985398855599, 0.004830917874, 0.032925682032, 1.0, 0], ['lower-left-neighbour', 0.1, 4.950776257412, -0.0627957782, 0.987474842736, 3.942028985507, 25.0, 816.0, 0], ['lower-right-neighbour', 0.1, 4.949652066541, -0.063919969071, 0.987250613212, 3.942028985507, 28.0, 816.0, 0], ['lambda0-x0.5-clipped', 0.05, 4.978159537657, -0.035412497955, 0.992936673154, 0.0, 0.0, 0.0, 0], ['lambda0-x2.0-clipped', 0.2, 5.078002099794, 0.064430064182, 1.012851129639, 0.0, 0.0, 0.0, 0], ['half-N-lambda_wb-only', 0.066725197542, 4.990258720894, -0.023313314718, 0.99534995916, 0.0, 0.0, 0.0, 0], ['double-N-lambda_wb-only', 0.017560073937, 4.953927054043, -0.059644981569, 0.988103296184, 0.0, 0.0, 0.0, 0], ['V=V1-lambda_v-only', 0.034514078111, 4.966720330999, -0.046851704613, 0.990655025144, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda_v-only', 0.137175324675, 5.038479733616, 0.024907698005, 1.004968054279, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 5.016796894834, 0.003224859222, 1.000643225868, 0.035358114234, 0.000844036123, 1.024454836093], ['max(V1-1,0)-remove-hapax', 5.010337999037, -0.003234036575, 0.999354943631, 0.033666969973, -0.000847108138, 0.975456156314]], [4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.073203889254, -0.011959511339, -0.209804647113, 0.031931063328, -0.163052528703, -0.036159591905, -0.09162440854, -0.158803589782, 0.028240016683, 0.023691689297, 0.01718015039, 0.04550457672, 0.049261564643, 0.051969998491, 0.050337904868, -0.423099902966, 0.985398855599, 0.997614572753, 0.958152661292, 1.006368924811, 0.967477772824, 0.992787658849, 0.981724724829, 0.968325260183, 1.005632713858, 1.004725510899, 1.003426728542, 1.009076278629, 1.009825642136, 1.010365862527, 1.010040327437, 0.915609090692, 0.0, 0.061244377915, -0.136600757859, 0.105134952582, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -2.570664094936, -0.419976133867, -7.367604081959, 1.121307062308, -5.725833495947, -1.269798169818, -3.21752818946, -5.576625648692, 0.991690437027, 0.831969115911, 0.603306684971, 1.597961293044, 1.729893544964, 1.825004251762, 1.767690842336, -14.85778611227, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 74.60884130519, 73.705182768604, 94.523093421841, 92.56445027529, 77.842925787701, 64.232987646653, 85.271900926099, 216.974590961311, 102.792011214142, 84.55884130519, 84.55884130519, -120.881046364057, -144.092182288247, -150.246426803936, 1.495933705593, 1.489926981473, 1.628306071569, 1.615286741197, 1.517431043891, 1.426964191209, 1.566812311643, 2.442255516002, 1.683270536507, 1.562072520837, 1.562072520837, 0.196489528446, 0.042202389703, 0.001294405684], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.050530582937, 0.066749227227, 0.066749227227], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.087056503106, 0.106443688315, 0.173192915542], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.081622970265, 0.094450452177, 0.267643367719], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.089003867461, 0.098607974381, 0.3662513421], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.080178693971, 0.085666282093, 0.451917624194], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044504433265, 0.046084821498, 0.498002445692], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115374861958, 0.116211792434, 0.614214238126], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036281874742, 0.035647234068, 0.649861472194], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.056721247404, 0.054480538802, 0.704342010996], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026849087216, 0.02525623228, 0.729598243276], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.331875877677, 0.270401756724, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['DataError', 16, 0.015051740357, 0.014029658109, 0.06316104092, 0.012784683054, 5.014121257331, 0.000549221719, 1.000109546989, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.009435379786, -0.004136655826, 0.999174908469, 0.035023041475, 0.000508963364, 1.014746543779], ['Optional', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['Path', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['SeedTriage', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['Sequence', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['Thresholds', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['_parse_finite', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['_runs', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['_write_fixture', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['add_argument', 10, 0.009407337723, 0.008949695739, 0.043897133446, 0.008885397231, 5.013724950988, 0.000152915376, 1.000030500285, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006981981894, -0.006590053718, 0.998685557189, 0.034830430797, 0.000316352687, 1.009165902841], ['anomalies', 22, 0.020696142992, 0.01910962048, 0.080255667309, 0.016244875874, 5.014390189584, 0.000818153972, 1.000163187836, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.013869739666, 0.000297704054, 1.00005937963, 0.035217794254, 0.000703716143, 1.020389249305], ['append', 15, 0.014111006585, 0.013182997714, 0.060124179359, 0.01216997956, 5.014066791141, 0.000494755529, 1.000098683239, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00887024156, -0.004701794052, 0.999062186797, 0.034990791897, 0.000476713786, 1.013812154696], ['args', 12, 0.011288805268, 0.010643016529, 0.050618367585, 0.010245869556, 5.01387858368, 0.000306548069, 1.000061143645, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007532268631, -0.006039766981, 0.998795316605, 0.034894398531, 0.00038032042, 1.011019283747], ['bad', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['beside_script', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['bool', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['breach', 8, 0.007525870179, 0.007256374948, 0.036797056156, 0.007448241723, 5.013537124405, -3.4911207e-05, 0.99999303666, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006761817013, -0.006810218599, 0.998641643413, 0.034766697164, 0.000252619053, 1.007319304666], ['burst', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['burst_rows', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['c', 13, 0.01222953904, 0.011489676924, 0.053857679465, 0.010901551842, 5.01394607378, 0.000374038168, 1.000074605125, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007914794804, -0.005657240808, 0.998871614735, 0.034926470588, 0.000412392477, 1.011948529412], ['check', 14, 0.013170272813, 0.012336337319, 0.057024555675, 0.011542572129, 5.014008581023, 0.000436545411, 1.000087072731, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00836217359, -0.005209862022, 0.998960848276, 0.034958601656, 0.000444523545, 1.012879484821], ['checks', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['clean', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['closure', 14, 0.013170272813, 0.012336337319, 0.057024555675, 0.011542572129, 5.014008581023, 0.000436545411, 1.000087072731, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00836217359, -0.005209862022, 0.998960848276, 0.034958601656, 0.000444523545, 1.012879484821], ['closure_breach_episodes', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['closure_breach_rows', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['closure_fail_mm', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['closure_max_mm', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['closure_warn_mm', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['closure_warn_rows', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['column', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['cubes', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['current', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['d', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['default', 8, 0.007525870179, 0.007256374948, 0.036797056156, 0.007448241723, 5.013537124405, -3.4911207e-05, 0.99999303666, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006761817013, -0.006810218599, 0.998641643413, 0.034766697164, 0.000252619053, 1.007319304666], ['deltas', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['detail', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['dict', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['directory', 14, 0.013170272813, 0.012336337319, 0.057024555675, 0.011542572129, 5.014008581023, 0.000436545411, 1.000087072731, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00836217359, -0.005209862022, 0.998960848276, 0.034958601656, 0.000444523545, 1.012879484821], ['encoding', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['entry', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['events', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['exc', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['failed', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['fieldnames', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['final', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['final_outside_box', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['float', 20, 0.018814675447, 0.01741629969, 0.074752927654, 0.015131043971, 5.014309672005, 0.000737636393, 1.000147127914, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.012208346778, -0.001363688834, 0.99972800055, 0.035152636448, 0.000638558337, 1.018501387604], ['frozen', 8, 0.007525870179, 0.007256374948, 0.036797056156, 0.007448241723, 5.013537124405, -3.4911207e-05, 0.99999303666, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006761817013, -0.006810218599, 0.998641643413, 0.034766697164, 0.000252619053, 1.007319304666], ['frozen_rows', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['get', 10, 0.009407337723, 0.008949695739, 0.043897133446, 0.008885397231, 5.013724950988, 0.000152915376, 1.000030500285, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006981981894, -0.006590053718, 0.998685557189, 0.034830430797, 0.000316352687, 1.009165902841], ['help', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['i', 13, 0.01222953904, 0.011489676924, 0.053857679465, 0.010901551842, 5.01394607378, 0.000374038168, 1.000074605125, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007914794804, -0.005657240808, 0.998871614735, 0.034926470588, 0.000412392477, 1.011948529412], ['int', 29, 0.027281279398, 0.025036243246, 0.098255015901, 0.019888197193, 5.014623683832, 0.00105164822, 1.000209760269, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.020901519599, 0.007329483987, 1.001461928528, 0.035447761194, 0.000933683083, 1.027052238806], ['isinstance', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['isolated', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['join', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['json', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['key', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['len', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['lengths', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['lines', 8, 0.007525870179, 0.007256374948, 0.036797056156, 0.007448241723, 5.013537124405, -3.4911207e-05, 0.99999303666, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006761817013, -0.006810218599, 0.998641643413, 0.034766697164, 0.000252619053, 1.007319304666], ['list', 12, 0.011288805268, 0.010643016529, 0.050618367585, 0.010245869556, 5.01387858368, 0.000306548069, 1.000061143645, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007532268631, -0.006039766981, 0.998795316605, 0.034894398531, 0.00038032042, 1.011019283747], ['main', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['max', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['max_saturation_pct', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['missed', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['missed_pick', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['missing', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['missing_events', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['name', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['ok', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['outcome', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['parser', 12, 0.011288805268, 0.010643016529, 0.050618367585, 0.010245869556, 5.01387858368, 0.000306548069, 1.000061143645, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007532268631, -0.006039766981, 0.998795316605, 0.034894398531, 0.00038032042, 1.011019283747], ['part', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['path', 19, 0.017873941675, 0.016569639294, 0.071932094623, 0.01456006769, 5.014266349332, 0.00069431372, 1.000138486834, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.011443263553, -0.002128772059, 0.999575398131, 0.035120147874, 0.000606069763, 1.017560073937], ['payload', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['pose', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['positive', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['previous', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['print', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['r', 35, 0.032925682032, 0.030116205616, 0.1123918919, 0.022749699733, 5.014782713066, 0.001210677454, 1.000241480016, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.028218007608, 0.014645971997, 1.002921264897, 0.03564727955, 0.001133201439, 1.032833020638], ['range', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['raw', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['reader', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['result', 11, 0.010348071496, 0.009796356134, 0.047300570236, 0.009574300707, 5.013805246398, 0.000233210786, 1.000046515894, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007219433987, -0.006352601625, 0.998732919048, 0.034862385321, 0.00034830721, 1.010091743119], ['results', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['results_dir', 8, 0.007525870179, 0.007256374948, 0.036797056156, 0.007448241723, 5.013537124405, -3.4911207e-05, 0.99999303666, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006761817013, -0.006810218599, 0.998641643413, 0.034766697164, 0.000252619053, 1.007319304666], ['row', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['row_number', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['rows', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['saturated', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['saturated_rows', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_bursts', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_max_run', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_pct', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['saturation_runs', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['seed', 14, 0.013170272813, 0.012336337319, 0.057024555675, 0.011542572129, 5.014008581023, 0.000436545411, 1.000087072731, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00836217359, -0.005209862022, 0.998960848276, 0.034958601656, 0.000444523545, 1.012879484821], ['seeds', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['self', 14, 0.013170272813, 0.012336337319, 0.057024555675, 0.011542572129, 5.014008581023, 0.000436545411, 1.000087072731, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00836217359, -0.005209862022, 0.998960848276, 0.034958601656, 0.000444523545, 1.012879484821], ['self_test', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['stale', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['stale_frozen_rows', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['stale_gap_factor', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['stale_gaps', 5, 0.004703668862, 0.004716393763, 0.025208901533, 0.005102636238, 5.013142383491, -0.000429652121, 0.999914302195, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007226367927, -0.006345667684, 0.998734302083, 0.034671532847, 0.000157454736, 1.004562043796], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['stale_rows', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['str', 26, 0.024459078081, 0.02249626206, 0.090761617919, 0.018371428046, 5.014531367478, 0.000959331866, 1.00019134698, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.017671850257, 0.004099814645, 1.000817743241, 0.035348837209, 0.000834759098, 1.024186046512], ['sum', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['taus', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['thresholds', 24, 0.022577610536, 0.02080294127, 0.085587128083, 0.017324038522, 5.014463715413, 0.000891679802, 1.000177853194, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.015694774567, 0.002122738955, 1.000423398515, 0.035283194058, 0.000769115947, 1.022284122563], ['times', 10, 0.009407337723, 0.008949695739, 0.043897133446, 0.008885397231, 5.013724950988, 0.000152915376, 1.000030500285, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006981981894, -0.006590053718, 0.998685557189, 0.034830430797, 0.000316352687, 1.009165902841], ['torque_cap', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['triage', 31, 0.029162746943, 0.026729564036, 0.103086320216, 0.02086612114, 5.014680075397, 0.001108039785, 1.000221008051, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.023218899893, 0.009646864281, 1.00192414993, 0.035514018692, 0.000999940581, 1.028971962617], ['triage_seed', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['tuple', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['type', 6, 0.005644402634, 0.005563054158, 0.029221585564, 0.005914859925, 5.013295357001, -0.000276678611, 0.999944814075, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.00694672567, -0.006625309942, 0.998678525033, 0.034703196347, 0.000189118236, 1.005479452055], ['unsorted', 3, 0.002822201317, 0.003023072973, 0.016566993668, 0.003353392536, 5.012714851483, -0.000857184129, 0.999829027264, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.008279903452, -0.00529213216, 0.998944438791, 0.034608378871, 9.430076e-05, 1.002732240437], ['v', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113], ['value', 7, 0.006585136406, 0.006409714553, 0.033076746571, 0.006695198736, 5.013424847747, -0.000147187865, 0.999970642116, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006797518442, -0.00677451717, 0.99864876437, 0.034734917733, 0.000220839622, 1.006398537477], ['verified', 9, 0.008466603951, 0.008103035343, 0.04039946586, 0.008177420116, 5.013636236013, 6.4200401e-05, 1.000012805321, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.006826699495, -0.006745336117, 0.998654584781, 0.034798534799, 0.000284456688, 1.008241758242], ['warn_only', 4, 0.003762935089, 0.003869733368, 0.021006795926, 0.00425207096, 5.01295543725, -0.000616598362, 0.999877014161, 0.034545454545, 3.1376435e-05, 1.000909090909, 5.007659582847, -0.005912452765, 0.998820710519, 0.034639927074, 0.000125848963, 1.003646308113]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005416719033, -0.005912452765, -0.006810218599, 0.014645971997], [-0.000280309462, -0.000429652121, -0.000857184129, 0.001210677454]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['anomalies'], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 0, 0, 0, 1, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.014645971997, 0.001210677454], ['triage', 31, 0.009646864281, 0.001108039785], ['int', 29, 0.007329483987, 0.00105164822], ['str', 26, 0.004099814645, 0.000959331866], ['thresholds', 24, 0.002122738955, 0.000891679802], ['anomalies', 22, 0.000297704054, 0.000818153972], ['float', 20, -0.001363688834, 0.000737636393], ['path', 19, -0.002128772059, 0.00069431372], ['DataError', 16, -0.004136655826, 0.000549221719], ['append', 15, -0.004701794052, 0.000494755529]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.00529213216, -0.000857184129], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.00529213216, -0.000857184129], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.00529213216, -0.000857184129], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.00529213216, -0.000857184129], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.00529213216, -0.000857184129], ['DEFAULT_TORQUE_CAP', 3, -0.00529213216, -0.000857184129], ['TORQUE_COLUMNS', 3, -0.00529213216, -0.000857184129], ['_runs', 3, -0.00529213216, -0.000857184129], ['bad', 3, -0.00529213216, -0.000857184129], ['beside_script', 3, -0.00529213216, -0.000857184129]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jelinek-mercer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

