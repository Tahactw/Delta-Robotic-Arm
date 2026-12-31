"""Identifier-kneser-ney parity for kinematics.py (Issue #6260, static, no sim).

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
Primary absolute-discounting interpolation D=0.75: lambda=D*V/N,
lower-order uniform u_i=1/V, q_i=max(f_i-D,0)/N+lambda*u_i,
H_kn=-sum q_i ln q_i. Modified Kneser-Ney (Chen-Goodman):
Y=V_1/(V_1+2V_2) (0.0 if denominator 0), D1=1-2Y*V_2/V_1,
D2=2-3Y*V_3/V_2, D3=3-4Y*V_4/V_3 (each 0.0 if its denominator 0;
raw and clipped to [0,1]/[0,2]/[0,3] pinned), D(f)=D1 f==1, D2 f==2,
D3 f>=3 (clipped values used), lambda_mkn=sum D(f_i)/N,
qm_i=max(f_i-D(f_i),0)/N+lambda_mkn/V, H_mkn=-sum qm_i ln qm_i.
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy,gap lnV-H,
D,lambda,1-lambda,discount mass sum min(f_i,D)/N,q min,q max,q mean,
H_kn,H_kn/ln2,H_kn/ln10,exp(H_kn),H_kn/lnV,redundancy,gap lnV-H_kn,
correction H_kn-H,(H_kn-H)/H,(H_kn-H)/(lnV-H),H_kn/H,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,
Y,D1 raw,D2 raw,D3 raw,D1 clipped,D2 clipped,D3 clipped,lambda_mkn,
H_mkn,exp(H_mkn),H_mkn/lnV,lnV-H_mkn,H_mkn-H,H_mkn/H,H_mkn-H_kn,
H_mkn/H_kn,L1/L2/KL(qm||p)/KL(p||qm)/JS for qm,lnV].
grids rows [D,lambda,H_kn(D),exp,diff vs primary,ratio vs primary,
successive diff,successive ratio] (first successive 0.0/0.0),
D in 0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.99,1.0 (D=0.75 primary;
D=1.0 absolute discounting limit).
variants rows [label,H_variant,H_variant-H_kn,H_variant/H_kn,
weight mean,weight max,weight sum,zero-weight count] (weights only
for lower-order rows, else 0.0/0): lower-order u proportional to
sqrt(f_i), ln(1+f_i), p_i (identity check), distinct left-neighbour
count in identifier occurrence sequence, distinct right-neighbour
count (q_i=max(f_i-D,0)/N+lambda*u_i, u normalized; neighbour-count
summary in weight fields); lambda scaled by c in 0.5,2 with q
renormalized; N halved/doubled in lambda only and V replaced by
V_1 / V-V_1 in lambda only (q formula direct, not renormalized).
sens rows [label,H_kn',delta,ratio,H_mkn',delta,ratio,lambda',
delta,ratio]: adding one hapax type / removing one hapax type
(N,V,spectrum rebuilt; no-op removal if V_1==0).
comparators [Witten-Bell H_wb (R=V_1/(N+V_1), q_i=f_i/(N+V_1)),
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
pairs_vs: entropy comparators [H_wb,H_full,H_pk,H_l,H_j,H_ww,H_nsb,
H_mm,H_pt,H_g,H_hs,H_cs,H_jack,Renyi-2] diffs then ratios vs H_kn,
diffs then ratios vs H,(comp-H_kn)/sd_b,(comp-H)/sd_b; richness
comparators diffs then ratios vs exp(H_kn).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,Kneser-Ney mass share V_k(max(k-D,0)/N+lambda/V)
D=0.75 (f_i>10 per type),H_kn contribution share (per type),
cumulative], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,qm_i,-p_i ln p_i,share of H,
loo H_kn,delta,ratio,loo H_mkn,delta,ratio,loo lambda,delta,ratio,
lot H_kn,delta,ratio,lot H_mkn,delta,ratio,lot lambda,delta,ratio]
loo=remove one occurrence (rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_kn delta,
loo H_kn delta; lot H_kn delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_kn delta.
Zero identifier-kneser-ney anchors in repo Markdown (code search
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
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    D=0.75; lam,qmap,Hkn=kn(freq,D); qv=[qmap[v] for v in freq]
    Y,D1,D2,D3,c1,c2,c3,lam_m,qm_map,Hmkn=mkn(freq); qmv=[qm_map[v] for v in freq]
    def kl(aa,bb):
        return sum(a*math.log(a/b) for a,b in zip(aa,bb) if a>0 and b>0)
    def jsd(aa,bb):
        mv=[(a+b)/2 for a,b in zip(aa,bb)]
        return 0.5*kl(aa,mv)+0.5*kl(bb,mv)
    def dists(qx):
        return [r(sum(abs(a-b) for a,b in zip(qx,pv))),
                r(math.sqrt(sum((a-b)**2 for a,b in zip(qx,pv)))),
                r(kl(qx,pv)),r(kl(pv,qx)),r(jsd(pv,qx))]
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(D),r(lam),r(1-lam),r(div(sum(min(f,D) for f in freq.values()),total)),
          r(min(qv)) if qv else 0.0,r(max(qv)) if qv else 0.0,r(mean(qv)),
          r(Hkn),r(div(Hkn,math.log(2))),r(div(Hkn,math.log(10))),
          r(math.exp(Hkn)),r(div(Hkn,lnV)),
          r(1-div(Hkn,lnV)) if lnV>0 else 0.0,r(lnV-Hkn),r(Hkn-H),
          r(div(Hkn-H,H)),r(div(Hkn-H,lnV-H)),r(div(Hkn,H))]+dists(qv)+[
          r(Y),r(D1),r(D2),r(D3),r(c1),r(c2),r(c3),r(lam_m),
          r(Hmkn),r(math.exp(Hmkn)),r(div(Hmkn,lnV)),r(lnV-Hmkn),
          r(Hmkn-H),r(div(Hmkn,H)),r(Hmkn-Hkn),r(div(Hmkn,Hkn))]+dists(qmv)+[r(lnV)]
    grids=[]; prev=None
    for Dx in [0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.99,1.0]:
        lamx,_,Hx=kn(freq,Dx)
        grids.append([r(Dx),r(lamx),r(Hx),r(math.exp(Hx)),r(Hx-Hkn),
                      r(div(Hx,Hkn)),r(Hx-prev) if prev is not None else 0.0,
                      r(div(Hx,prev)) if prev else 0.0])
        prev=Hx
    left={v:set() for v in freq}; right={v:set() for v in freq}
    for i,v in enumerate(seq):
        if i>0: left[v].add(seq[i-1])
        if i+1<len(seq): right[v].add(seq[i+1])
    def vrow(label,Hx,weights=None):
        w=list(weights.values()) if weights else []
        return [label,r(Hx),r(Hx-Hkn),r(div(Hx,Hkn)),
                r(mean(w)),r(max(w)) if w else 0.0,r(sum(w)),
                sum(1 for x in w if x==0)]
    def lower_H(weights):
        s=sum(weights.values())
        if s<=0 or total<=0: return 0.0
        return entropy_p([max(freq[v]-D,0)/total+lam*weights[v]/s for v in freq])
    variants=[]
    w_sqrt={v:math.sqrt(f) for v,f in freq.items()}
    variants.append(vrow("lower-sqrt-f",lower_H(w_sqrt),w_sqrt))
    w_log={v:math.log(1+f) for v,f in freq.items()}
    variants.append(vrow("lower-ln(1+f)",lower_H(w_log),w_log))
    variants.append(vrow("lower-p-identity",lower_H(dict(ps)),ps))
    w_left={v:len(left[v]) for v in freq}
    variants.append(vrow("lower-left-neighbour",lower_H(w_left),w_left))
    w_right={v:len(right[v]) for v in freq}
    variants.append(vrow("lower-right-neighbour",lower_H(w_right),w_right))
    for c in [0.5,2.0]:
        raw=[max(f-D,0)/total+c*lam/n if total>0 and n>0 else 0.0 for f in freq.values()]
        s=sum(raw)
        variants.append(vrow(f"lambda-x{c}-renorm",entropy_p([x/s for x in raw]) if s>0 else 0.0))
    for label,lamx in [("half-N-lambda-only",div(D*n,total/2)),
                       ("double-N-lambda-only",div(D*n,2*total)),
                       ("V=V1-lambda-only",div(D*V1,total)),
                       ("V=V-V1-lambda-only",div(D*(n-V1),total))]:
        variants.append(vrow(label,entropy_p(
            [max(f-D,0)/total+div(lamx,n) if total>0 and n>0 else 0.0 for f in freq.values()])))
    def srow(label,fr):
        lamx,_,Hx=kn(fr,D); Hmx=mkn(fr)[9]
        return [label,r(Hx),r(Hx-Hkn),r(div(Hx,Hkn)),
                r(Hmx),r(Hmx-Hmkn),r(div(Hmx,Hmkn)),
                r(lamx),r(lamx-lam),r(div(lamx,lam))]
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
    ent_comp=[Hwb,Hfull,Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hwb),r(Hfull),r(Hpk),r(Hl),r(Hj),r(Hww),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hkn)
    pairs_vs=([r(x-Hkn) for x in ent_comp]+[r(div(x,Hkn)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hkn,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        qq=(max(k-D,0)/total+div(lam,n)) if total>0 and n>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hkn)),r(div(cum[3],Hkn))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum(max(f-D,0)/total+div(lam,n) for f in gt) if total>0 and n>0 else 0.0
    eterm_gt=sum(-(max(f-D,0)/total+div(lam,n))*math.log(max(f-D,0)/total+div(lam,n))
                 for f in gt if total>0 and n>0 and max(f-D,0)/total+div(lam,n)>0)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hkn)),
                     r(div(cum[3]+eterm_gt,Hkn))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo_lam,_,loo_H=kn(loo_fr,D); loo_Hm=mkn(loo_fr)[9]
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot_lam,_,lot_H=kn(lot_fr,D); lot_Hm=mkn(lot_fr)[9]
        per_id.append([v,f,r(p),r(qmap[v]),r(qm_map[v]),r(term),r(div(term,H)),
                       r(loo_H),r(loo_H-Hkn),r(div(loo_H,Hkn)),
                       r(loo_Hm),r(loo_Hm-Hmkn),r(div(loo_Hm,Hmkn)),
                       r(loo_lam),r(loo_lam-lam),r(div(loo_lam,lam)),
                       r(lot_H),r(lot_H-Hkn),r(div(lot_H,Hkn)),
                       r(lot_Hm),r(lot_Hm-Hmkn),r(div(lot_Hm,Hmkn)),
                       r(lot_lam),r(lot_lam-lam),r(div(lot_lam,lam))])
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


class TestKinematicsIdentKneserNey(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.75, 0.216417910448, 0.783582089552, 0.216417910448, 0.004975124378, 0.129353233831, 0.01724137931, 3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.272727272727, 0.272727272727, 1.232954545455, 2.709090909091, 0.272727272727, 1.232954545455, 2.709090909091, 0.518769787427, 3.807252747118, 45.026569421254, 0.937644670108, 0.253190263429, 0.096727265676, 1.026068346966, 0.096727265676, 1.026068346966, 0.272025452674, 0.03786605754, 0.071827810166, 0.060423293645, 0.016146848558, 4.060443010546], [[0.01, 0.002885572139, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 0.0], [0.05, 0.014427860697, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.1, 0.028855721393, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.25, 0.072139303483, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.5, 0.144278606965, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.75, 0.216417910448, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.9, 0.259701492537, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [0.99, 0.285671641791, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0], [1.0, 0.28855721393, 3.710525481442, 40.875280085633, 0.0, 1.0, 0.0, 1.0]], [['lower-sqrt-f', 3.646068498357, -0.064456983085, 0.982628610582, 1.718692931679, 5.099019513593, 99.684190037396, 0], ['lower-ln(1+f)', 3.646161041692, -0.06436443975, 0.982653551344, 1.322070933576, 3.295836866004, 76.680114147394, 0], ['lower-p-identity', 3.554294804371, -0.156230677071, 0.957895269052, 0.01724137931, 0.129353233831, 1.0, 0], ['lower-left-neighbour', 3.605658182956, -0.104867298486, 0.971737884833, 2.637931034483, 11.0, 153.0, 0], ['lower-right-neighbour', 3.587292340319, -0.123233141123, 0.966788224002, 2.637931034483, 15.0, 153.0, 0], ['lambda-x0.5-renorm', 3.627525829261, -0.082999652181, 0.977631294382, 0.0, 0.0, 0.0, 0], ['lambda-x2.0-renorm', 3.815035261904, 0.104509780462, 1.02816576277, 0.0, 0.0, 0.0, 0], ['half-N-lambda-only', 4.402368301126, 0.691842819684, 1.186454135174, 0.0, 0.0, 0.0, 0], ['double-N-lambda-only', 3.337126017253, -0.373399464189, 0.899367497661, 0.0, 0.0, 0.0, 0], ['V=V1-lambda-only', 3.106402322652, -0.60412315879, 0.837186629815, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda-only', 3.558693798872, -0.15183168257, 0.959080813936, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.72337331745, 0.012847836009, 1.003462538143, 3.823576547853, 0.016323800735, 1.004287553735, 0.219059405941, 0.002641495493, 1.012205530898], ['max(V1-1,0)-remove-hapax', 3.697574042798, -0.012951438644, 0.996509540573, 3.79057346208, -0.016679285038, 0.995619075973, 0.21375, -0.002667910448, 0.987672413793]], [3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.059701492537, 0.085328943293, 0.085328943293], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.1592039801, 0.197803643386, 0.283132586678], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.223880597015, 0.253696975968, 0.536829562646], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.07960199005, 0.084031718996, 0.620861281642], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.124378109453, 0.123819711193, 0.744680992834], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029850746269, 0.028249974951, 0.772930967785], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.034825870647, 0.031511492421, 0.804442460206], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.039800995025, 0.034580808149, 0.839023268356], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.044776119403, 0.037482082918, 0.876505351273], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.876505351273], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.203980099502, 0.123494648727, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019900497512, 0.015366739968, 0.077950458646, 0.021007929749, 3.70882074569, -0.001704735752, 0.999540567566, 3.806378175908, -0.00087457121, 0.999770288114, 0.2175, 0.001082089552, 1.005, 3.686231711958, -0.024293769483, 0.993452741504, 3.785348946844, -0.021903800274, 0.994246822649, 0.217005076142, 0.000587165694, 1.00271311045], ['L1', 4, 0.019900497512, 0.019900497512, 0.015366739968, 0.077950458646, 0.021007929749, 3.70882074569, -0.001704735752, 0.999540567566, 3.806378175908, -0.00087457121, 0.999770288114, 0.2175, 0.001082089552, 1.005, 3.686231711958, -0.024293769483, 0.993452741504, 3.785348946844, -0.021903800274, 0.994246822649, 0.217005076142, 0.000587165694, 1.00271311045], ['L2', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['PHIS', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['Rp', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['S', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['ValueError', 5, 0.024875621891, 0.024875621891, 0.020341864346, 0.091887238697, 0.024763942239, 3.710084103386, -0.000441378056, 0.999881047022, 3.804749678843, -0.002503068274, 0.999342552638, 0.2175, 0.001082089552, 1.005, 3.685760193986, -0.024765287456, 0.99332566571, 3.78286378863, -0.024388958487, 0.993594079483, 0.218112244898, 0.00169433445, 1.007828993666], ['a', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['array', 9, 0.044776119403, 0.044776119403, 0.040242361858, 0.139078223764, 0.037482082918, 3.713271487111, 0.002746005669, 1.000740058432, 3.809914633667, 0.00266188655, 1.000699162027, 0.2175, 0.001082089552, 1.005, 3.69304931185, -0.017476169591, 0.995290109264, 3.789116556146, -0.018136190972, 0.995236410037, 0.22265625, 0.006238339552, 1.028825431034], ['b', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['base', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['c', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['cos', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['d', 4, 0.019900497512, 0.019900497512, 0.015366739968, 0.077950458646, 0.021007929749, 3.70882074569, -0.001704735752, 0.999540567566, 3.806378175908, -0.00087457121, 0.999770288114, 0.2175, 0.001082089552, 1.005, 3.686231711958, -0.024293769483, 0.993452741504, 3.785348946844, -0.021903800274, 0.994246822649, 0.217005076142, 0.000587165694, 1.00271311045], ['dt', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['du', 5, 0.024875621891, 0.024875621891, 0.020341864346, 0.091887238697, 0.024763942239, 3.710084103386, -0.000441378056, 0.999881047022, 3.804749678843, -0.002503068274, 0.999342552638, 0.2175, 0.001082089552, 1.005, 3.685760193986, -0.024765287456, 0.99332566571, 3.78286378863, -0.024388958487, 0.993594079483, 0.218112244898, 0.00169433445, 1.007828993666], ['dz', 5, 0.024875621891, 0.024875621891, 0.020341864346, 0.091887238697, 0.024763942239, 3.710084103386, -0.000441378056, 0.999881047022, 3.804749678843, -0.002503068274, 0.999342552638, 0.2175, 0.001082089552, 1.005, 3.685760193986, -0.024765287456, 0.99332566571, 3.78286378863, -0.024388958487, 0.993594079483, 0.218112244898, 0.00169433445, 1.007828993666], ['e', 4, 0.019900497512, 0.019900497512, 0.015366739968, 0.077950458646, 0.021007929749, 3.70882074569, -0.001704735752, 0.999540567566, 3.806378175908, -0.00087457121, 0.999770288114, 0.2175, 0.001082089552, 1.005, 3.686231711958, -0.024293769483, 0.993452741504, 3.785348946844, -0.021903800274, 0.994246822649, 0.217005076142, 0.000587165694, 1.00271311045], ['elbows', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['h2', 5, 0.024875621891, 0.024875621891, 0.020341864346, 0.091887238697, 0.024763942239, 3.710084103386, -0.000441378056, 0.999881047022, 3.804749678843, -0.002503068274, 0.999342552638, 0.2175, 0.001082089552, 1.005, 3.685760193986, -0.024765287456, 0.99332566571, 3.78286378863, -0.024388958487, 0.993594079483, 0.218112244898, 0.00169433445, 1.007828993666], ['i', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['max', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['np', 26, 0.129353233831, 0.129353233831, 0.124819476286, 0.264554316522, 0.071298342471, 3.718767114632, 0.00824163319, 1.00222114987, 3.815796038117, 0.008543290999, 1.002243951628, 0.2175, 0.001082089552, 1.005, 3.819425089572, 0.10889960813, 1.029348837159, 3.919016114999, 0.111763367881, 1.029355384395, 0.244285714286, 0.027867803838, 1.128768472906], ['p', 15, 0.074626865672, 0.074626865672, 0.070093108127, 0.1936757244, 0.052196306256, 3.715943794807, 0.005418313365, 1.001460254994, 3.812830014348, 0.005577267231, 1.001464905957, 0.2175, 0.001082089552, 1.005, 3.722908438587, 0.012382957145, 1.003337251612, 3.819419232618, 0.0121664855, 1.003195607518, 0.229838709677, 0.01342079923, 1.062013348165], ['perp', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['phi', 8, 0.039800995025, 0.039800995025, 0.03526723748, 0.128312969806, 0.034580808149, 3.712644849248, 0.002119367806, 1.000571177268, 3.809206928898, 0.001954181781, 1.00051327871, 0.2175, 0.001082089552, 1.005, 3.690083285192, -0.02044219625, 0.994490754382, 3.78625206252, -0.021000684598, 0.994484031927, 0.221502590674, 0.005084680226, 1.023494729319], ['qs', 6, 0.029850746269, 0.029850746269, 0.025316988724, 0.104822251905, 0.028249974951, 3.711090879064, 0.000565397622, 1.000152376698, 3.807393015104, 0.000140267986, 1.00003684231, 0.2175, 0.001082089552, 1.005, 3.686342594796, -0.024182886646, 0.993482624829, 3.782994119054, -0.024258628064, 0.993628311626, 0.219230769231, 0.002812858783, 1.01299734748], ['r2', 5, 0.024875621891, 0.024875621891, 0.020341864346, 0.091887238697, 0.024763942239, 3.710084103386, -0.000441378056, 0.999881047022, 3.804749678843, -0.002503068274, 0.999342552638, 0.2175, 0.001082089552, 1.005, 3.685760193986, -0.024765287456, 0.99332566571, 3.78286378863, -0.024388958487, 0.993594079483, 0.218112244898, 0.00169433445, 1.007828993666], ['sin', 3, 0.014925373134, 0.014925373134, 0.01039161559, 0.06275660626, 0.016913131731, 3.707121755322, -0.00340372612, 0.999082683535, 3.804045110915, -0.003207636203, 0.999157493233, 0.2175, 0.001082089552, 1.005, 3.688000223199, -0.022525258243, 0.993929361662, 3.785833840961, -0.021418906156, 0.994374183281, 0.215909090909, -0.000508819539, 0.997648902821], ['u', 7, 0.034825870647, 0.034825870647, 0.030292113102, 0.116924195587, 0.031511492421, 3.711928113938, 0.001402632496, 1.000378014517, 3.808382005276, 0.001129258159, 1.00029660709, 0.2175, 0.001082089552, 1.005, 3.687820562637, -0.022704918805, 0.993880942492, 3.784175060712, -0.023077686405, 0.993938493728, 0.220360824742, 0.003942914295, 1.018218983292]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.017413466496, -0.022525258243, -0.024765287456, 0.10889960813], [-0.001319612498, -0.002554230936, -0.00340372612, 0.00824163319]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.10889960813, 0.00824163319], ['p', 15, 0.012382957145, 0.005418313365], ['array', 9, -0.017476169591, 0.002746005669], ['phi', 8, -0.02044219625, 0.002119367806], ['u', 7, -0.022704918805, 0.001402632496], ['qs', 6, -0.024182886646, 0.000565397622], ['ValueError', 5, -0.024765287456, -0.000441378056], ['du', 5, -0.024765287456, -0.000441378056], ['dz', 5, -0.024765287456, -0.000441378056], ['h2', 5, -0.024765287456, -0.000441378056]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022525258243, -0.00340372612], ['PHIS', 3, -0.022525258243, -0.00340372612], ['Rp', 3, -0.022525258243, -0.00340372612], ['S', 3, -0.022525258243, -0.00340372612], ['a', 3, -0.022525258243, -0.00340372612], ['b', 3, -0.022525258243, -0.00340372612], ['base', 3, -0.022525258243, -0.00340372612], ['c', 3, -0.022525258243, -0.00340372612], ['cos', 3, -0.022525258243, -0.00340372612], ['dt', 3, -0.022525258243, -0.00340372612]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-kneser-ney" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

