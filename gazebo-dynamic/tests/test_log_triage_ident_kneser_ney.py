"""Identifier-kneser-ney parity for log_triage.py (Issue #6261, static, no sim).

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


class TestLogTriageIdentKneserNey(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.75, 0.146048918156, 0.853951081844, 0.146048918156, 0.000940733772, 0.032925682032, 0.004830917874, 4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.322033898305, 0.322033898305, 1.347881355932, 1.902699309479, 0.322033898305, 1.347881355932, 1.902699309479, 0.293133352113, 5.001612524273, 148.652671982261, 0.937910420214, 0.331106268993, 0.061244377915, 1.012396723503, 0.061244377915, 1.012396723503, 0.096448229974, 0.008123507975, 0.020793297449, 0.016598314376, 0.004571914494, 5.332718793265], [[0.01, 0.001947318909, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 0.0], [0.05, 0.009736594544, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0], [0.1, 0.019473189087, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0], [0.25, 0.048682972719, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0], [0.5, 0.097365945437, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0], [0.75, 0.146048918156, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0], [0.9, 0.175258701787, 4.940368146358, 139.821714941095, 0.0, 1.0, 0.0, 1.0], [0.99, 0.192784571966, 4.940368146358, 139.821714941095, 0.0, 1.0, 0.0, 1.0], [1.0, 0.194731890875, 4.940368146358, 139.821714941096, 0.0, 1.0, 0.0, 1.0]], [['lower-sqrt-f', 4.879525192062, -0.060842954296, 0.987684530283, 2.053551889564, 5.9160797831, 425.085241139805, 0], ['lower-ln(1+f)', 4.88209421337, -0.058273932987, 0.98820453633, 1.561502341614, 3.583518938456, 323.230984714022, 0], ['lower-p-identity', 4.81287608972, -0.127492056638, 0.974193814538, 0.004830917874, 0.032925682032, 1.0, 0], ['lower-left-neighbour', 4.830943894365, -0.109424251992, 0.977850992325, 3.942028985507, 25.0, 816.0, 0], ['lower-right-neighbour', 4.829008974908, -0.11135917145, 0.977459337411, 3.942028985507, 28.0, 816.0, 0], ['lambda-x0.5-renorm', 4.875263183882, -0.065104962475, 0.986821839882, 0.0, 0.0, 0.0, 0], ['lambda-x2.0-renorm', 5.032067627599, 0.091699481241, 1.018561264773, 0.0, 0.0, 0.0, 0], ['half-N-lambda-only', 5.610765924485, 0.670397778127, 1.13569793956, 0.0, 0.0, 0.0, 0], ['double-N-lambda-only', 4.589540520068, -0.350827626289, 0.928987553985, 0.0, 0.0, 0.0, 0], ['V=V1-lambda-only', 4.35999585905, -0.580372287307, 0.882524486007, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda-only', 4.813011248161, -0.127356898197, 0.974221172507, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 4.94321490618, 0.002846759823, 1.000576224228, 5.004711295511, 0.003098771239, 1.000619554438, 0.146616541353, 0.000567623197, 1.003886527914], ['max(V1-1,0)-remove-hapax', 4.937516911219, -0.002851235139, 0.999422869905, 4.998482620976, -0.003129903296, 0.999374221157, 0.145480225989, -0.000568692167, 0.996106152824]], [4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.136600757859, 0.105134952582, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.136600757859, 0.105134952582, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.035747883349, 0.050425725983, 0.050425725983], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.075258701787, 0.095600421158, 0.146026147141], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.07619943556, 0.090541598477, 0.236567745617], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.086547507056, 0.097797632074, 0.334365377692], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.079962370649, 0.086744816047, 0.421110193739], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.045155221072, 0.047318879401, 0.468429073139], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.118532455315, 0.120513577256, 0.588942650395], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037629350894, 0.037241208616, 0.626183859011], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.059266227658, 0.057241940811, 0.683425799822], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.02822201317, 0.026656191692, 0.710081991514], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.35747883349, 0.289918008486, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['DataError', 16, 0.015051740357, 0.015051740357, 0.014677910009, 0.06316104092, 0.012784683054, 4.941039196096, 0.000671049738, 1.000135829905, 5.002316778559, 0.000704254286, 1.000140805447, 0.146186440678, 0.000137522522, 1.000941619586, 4.936573233752, -0.003794912606, 0.999231856312, 4.998217406404, -0.003395117868, 0.999321195344, 0.147564469914, 0.001515551758, 1.010377014613], ['Optional', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['Path', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['SeedTriage', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['Sequence', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['Thresholds', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['_parse_finite', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['_runs', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['_write_fixture', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['add_argument', 10, 0.009407337723, 0.009407337723, 0.009033507375, 0.043897133446, 0.008885397231, 4.940577956166, 0.000209809808, 1.000042468456, 5.001839729014, 0.000227204742, 1.000045426298, 0.146186440678, 0.000137522522, 1.000941619586, 4.933519346256, -0.006848800102, 0.99861370653, 4.994993403449, -0.006619120823, 0.998676602637, 0.146723646724, 0.000674728567, 1.004619880626], ['anomalies', 22, 0.020696142992, 0.020696142992, 0.020322312643, 0.080255667309, 0.016244875874, 4.941347384648, 0.00097923829, 1.000198211603, 5.002631861564, 0.001019337292, 1.000203801731, 0.146186440678, 0.000137522522, 1.000941619586, 4.941910480118, 0.00154233376, 1.000312190046, 5.003786472428, 0.002173948155, 1.000434649454, 0.148414985591, 0.002366067435, 1.016200513256], ['append', 15, 0.014111006585, 0.014111006585, 0.013737176236, 0.060124179359, 0.01216997956, 4.940976374874, 0.000608228516, 1.000123114007, 5.002252245136, 0.000639720863, 1.000127902923, 0.146186440678, 0.000137522522, 1.000941619586, 4.935883273676, -0.004484872682, 0.999092198689, 4.997493538656, -0.004118985617, 0.99917646847, 0.147423664122, 0.001374745966, 1.009412914408], ['args', 12, 0.011288805268, 0.011288805268, 0.010914974919, 0.050618367585, 0.010245869556, 4.940757995773, 0.000389849415, 1.000078911005, 5.002026907893, 0.00041438362, 1.000082850005, 0.146186440678, 0.000137522522, 1.000941619586, 4.934226454795, -0.006141691562, 0.998756835244, 4.995746927859, -0.005865596413, 0.998827258932, 0.147002854424, 0.000953936268, 1.006531621598], ['bad', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['beside_script', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['bool', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['breach', 8, 0.007525870179, 0.007525870179, 0.00715203983, 0.036797056156, 0.007448241723, 4.940355104524, -1.3041834e-05, 0.999997360149, 5.001605809564, -6.714709e-06, 0.999998657491, 0.146186440678, 0.000137522522, 1.000941619586, 4.933200235232, -0.007167911126, 0.99854911397, 4.994644160094, -0.006968364178, 0.998606776486, 0.14644549763, 0.000396579474, 1.002715387962], ['burst', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['burst_rows', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['c', 13, 0.01222953904, 0.01222953904, 0.011855708692, 0.053857679465, 0.010901551842, 4.940836555145, 0.000468408787, 1.000094812527, 5.002108164451, 0.000495640179, 1.000099096077, 0.146186440678, 0.000137522522, 1.000941619586, 4.934705185102, -0.005662961256, 0.998853736991, 4.996253311822, -0.005359212451, 0.998928503073, 0.147142857143, 0.001093938987, 1.007490223142], ['check', 14, 0.013170272813, 0.013170272813, 0.012796442464, 0.057024555675, 0.011542572129, 4.940909059022, 0.000540912665, 1.000109488331, 5.002182959241, 0.000570434968, 1.000114050212, 0.146186440678, 0.000137522522, 1.000941619586, 4.935259138439, -0.005109007918, 0.998965864938, 4.996837302459, -0.004775221813, 0.999045263544, 0.147283126787, 0.001234208631, 1.008450652335], ['checks', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['clean', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['closure', 14, 0.013170272813, 0.013170272813, 0.012796442464, 0.057024555675, 0.011542572129, 4.940909059022, 0.000540912665, 1.000109488331, 5.002182959241, 0.000570434968, 1.000114050212, 0.146186440678, 0.000137522522, 1.000941619586, 4.935259138439, -0.005109007918, 0.998965864938, 4.996837302459, -0.004775221813, 0.999045263544, 0.147283126787, 0.001234208631, 1.008450652335], ['closure_breach_episodes', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['closure_breach_rows', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['closure_fail_mm', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['closure_max_mm', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['closure_warn_mm', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['closure_warn_rows', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['column', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['cubes', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['current', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['d', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['default', 8, 0.007525870179, 0.007525870179, 0.00715203983, 0.036797056156, 0.007448241723, 4.940355104524, -1.3041834e-05, 0.999997360149, 5.001605809564, -6.714709e-06, 0.999998657491, 0.146186440678, 0.000137522522, 1.000941619586, 4.933200235232, -0.007167911126, 0.99854911397, 4.994644160094, -0.006968364178, 0.998606776486, 0.14644549763, 0.000396579474, 1.002715387962], ['deltas', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['detail', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['dict', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['directory', 14, 0.013170272813, 0.013170272813, 0.012796442464, 0.057024555675, 0.011542572129, 4.940909059022, 0.000540912665, 1.000109488331, 5.002182959241, 0.000570434968, 1.000114050212, 0.146186440678, 0.000137522522, 1.000941619586, 4.935259138439, -0.005109007918, 0.998965864938, 4.996837302459, -0.004775221813, 0.999045263544, 0.147283126787, 0.001234208631, 1.008450652335], ['encoding', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['entry', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['events', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['exc', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['failed', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['fieldnames', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['final', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['final_outside_box', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['float', 20, 0.018814675447, 0.018814675447, 0.018440845098, 0.074752927654, 0.015131043971, 4.941255428043, 0.000887281685, 1.000179598293, 5.002538083467, 0.000925559195, 1.000185052159, 0.146186440678, 0.000137522522, 1.000941619586, 4.939921683066, -0.000446463292, 0.99990962955, 5.001715866598, 0.000103342325, 1.000020661802, 0.148130393097, 0.002081474941, 1.014251902492], ['frozen', 8, 0.007525870179, 0.007525870179, 0.00715203983, 0.036797056156, 0.007448241723, 4.940355104524, -1.3041834e-05, 0.999997360149, 5.001605809564, -6.714709e-06, 0.999998657491, 0.146186440678, 0.000137522522, 1.000941619586, 4.933200235232, -0.007167911126, 0.99854911397, 4.994644160094, -0.006968364178, 0.998606776486, 0.14644549763, 0.000396579474, 1.002715387962], ['frozen_rows', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['get', 10, 0.009407337723, 0.009407337723, 0.009033507375, 0.043897133446, 0.008885397231, 4.940577956166, 0.000209809808, 1.000042468456, 5.001839729014, 0.000227204742, 1.000045426298, 0.146186440678, 0.000137522522, 1.000941619586, 4.933519346256, -0.006848800102, 0.99861370653, 4.994993403449, -0.006619120823, 0.998676602637, 0.146723646724, 0.000674728567, 1.004619880626], ['help', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['i', 13, 0.01222953904, 0.01222953904, 0.011855708692, 0.053857679465, 0.010901551842, 4.940836555145, 0.000468408787, 1.000094812527, 5.002108164451, 0.000495640179, 1.000099096077, 0.146186440678, 0.000137522522, 1.000941619586, 4.934705185102, -0.005662961256, 0.998853736991, 4.996253311822, -0.005359212451, 0.998928503073, 0.147142857143, 0.001093938987, 1.007490223142], ['int', 29, 0.027281279398, 0.027281279398, 0.026907449049, 0.098255015901, 0.019888197193, 4.941612817796, 0.001244671438, 1.000251939006, 5.002901641643, 0.001289117371, 1.000257740352, 0.146186440678, 0.000137522522, 1.000941619586, 4.950256753782, 0.009888607425, 1.002001593228, 5.012444097037, 0.010831572764, 1.002165616131, 0.149419729207, 0.003370811051, 1.023080013829], ['isinstance', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['isolated', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['join', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['json', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['key', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['len', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['lengths', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['lines', 8, 0.007525870179, 0.007525870179, 0.00715203983, 0.036797056156, 0.007448241723, 4.940355104524, -1.3041834e-05, 0.999997360149, 5.001605809564, -6.714709e-06, 0.999998657491, 0.146186440678, 0.000137522522, 1.000941619586, 4.933200235232, -0.007167911126, 0.99854911397, 4.994644160094, -0.006968364178, 0.998606776486, 0.14644549763, 0.000396579474, 1.002715387962], ['list', 12, 0.011288805268, 0.011288805268, 0.010914974919, 0.050618367585, 0.010245869556, 4.940757995773, 0.000389849415, 1.000078911005, 5.002026907893, 0.00041438362, 1.000082850005, 0.146186440678, 0.000137522522, 1.000941619586, 4.934226454795, -0.006141691562, 0.998756835244, 4.995746927859, -0.005865596413, 0.998827258932, 0.147002854424, 0.000953936268, 1.006531621598], ['main', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['max', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['max_saturation_pct', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['missed', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['missed_pick', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['missing', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['missing_events', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['name', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['ok', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['outcome', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['parser', 12, 0.011288805268, 0.011288805268, 0.010914974919, 0.050618367585, 0.010245869556, 4.940757995773, 0.000389849415, 1.000078911005, 5.002026907893, 0.00041438362, 1.000082850005, 0.146186440678, 0.000137522522, 1.000941619586, 4.934226454795, -0.006141691562, 0.998756835244, 4.995746927859, -0.005865596413, 0.998827258932, 0.147002854424, 0.000953936268, 1.006531621598], ['part', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['path', 19, 0.017873941675, 0.017873941675, 0.017500111326, 0.071932094623, 0.01456006769, 4.941205846211, 0.000837699854, 1.000169562233, 5.002487441478, 0.000874917205, 1.000174927026, 0.146186440678, 0.000137522522, 1.000941619586, 4.939002247374, -0.001365898983, 0.999723522834, 5.00075706356, -0.000855460713, 0.999828963018, 0.147988505747, 0.001939587591, 1.013280396839], ['payload', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['pose', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['positive', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['previous', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['print', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['r', 35, 0.032925682032, 0.032925682032, 0.032551851683, 0.1123918919, 0.022749699733, 4.941792734491, 0.001424588133, 1.000288356675, 5.003083871727, 0.001471347454, 1.000294174618, 0.146186440678, 0.000137522522, 1.000941619586, 4.95887294558, 0.018504799222, 1.003745631636, 5.021349741675, 0.019737217403, 1.003946170821, 0.150291828794, 0.004242910638, 1.029051297957], ['range', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['raw', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['reader', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['result', 11, 0.010348071496, 0.010348071496, 0.009974241147, 0.047300570236, 0.009574300707, 4.940672275692, 0.000304129335, 1.000061560055, 5.001937965654, 0.000325441381, 1.000065067292, 0.146186440678, 0.000137522522, 1.000941619586, 4.9338288452, -0.006539301157, 0.998676353469, 4.99532445368, -0.006288070592, 0.998742791337, 0.146863117871, 0.000814199715, 1.00557484249], ['results', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['results_dir', 8, 0.007525870179, 0.007525870179, 0.00715203983, 0.036797056156, 0.007448241723, 4.940355104524, -1.3041834e-05, 0.999997360149, 5.001605809564, -6.714709e-06, 0.999998657491, 0.146186440678, 0.000137522522, 1.000941619586, 4.933200235232, -0.007167911126, 0.99854911397, 4.994644160094, -0.006968364178, 0.998606776486, 0.14644549763, 0.000396579474, 1.002715387962], ['row', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['row_number', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['rows', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['saturated', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['saturated_rows', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['saturation_bursts', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['saturation_max_run', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['saturation_pct', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['saturation_runs', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['seed', 14, 0.013170272813, 0.013170272813, 0.012796442464, 0.057024555675, 0.011542572129, 4.940909059022, 0.000540912665, 1.000109488331, 5.002182959241, 0.000570434968, 1.000114050212, 0.146186440678, 0.000137522522, 1.000941619586, 4.935259138439, -0.005109007918, 0.998965864938, 4.996837302459, -0.004775221813, 0.999045263544, 0.147283126787, 0.001234208631, 1.008450652335], ['seeds', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['self', 14, 0.013170272813, 0.013170272813, 0.012796442464, 0.057024555675, 0.011542572129, 4.940909059022, 0.000540912665, 1.000109488331, 5.002182959241, 0.000570434968, 1.000114050212, 0.146186440678, 0.000137522522, 1.000941619586, 4.935259138439, -0.005109007918, 0.998965864938, 4.996837302459, -0.004775221813, 0.999045263544, 0.147283126787, 0.001234208631, 1.008450652335], ['self_test', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['stale', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['stale_frozen_rows', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['stale_gap_factor', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['stale_gaps', 5, 0.004703668862, 0.004703668862, 0.004329838513, 0.025208901533, 0.005102636238, 4.939872854832, -0.000495291525, 0.999899746029, 4.999040554037, -0.002571970235, 0.999485771794, 0.146186440678, 0.000137522522, 1.000941619586, 4.933673019756, -0.006695126602, 0.998644812208, 4.995126015734, -0.006486508538, 0.998703116544, 0.146030245747, -1.8672409e-05, 0.999872149621], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['stale_rows', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['str', 26, 0.024459078081, 0.024459078081, 0.024085247732, 0.090761617919, 0.018371428046, 4.941508073523, 0.001139927165, 1.000230737291, 5.002795329062, 0.00118280479, 1.000236484691, 0.146186440678, 0.000137522522, 1.000941619586, 4.946434264535, 0.006066118178, 1.00122786764, 5.008484059801, 0.006871535529, 1.001373864028, 0.148987463838, 0.002938545682, 1.020120283799], ['sum', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['taus', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['thresholds', 24, 0.022577610536, 0.022577610536, 0.022203780187, 0.085587128083, 0.017324038522, 4.941431153179, 0.001063006822, 1.000215167532, 5.002717138719, 0.001104614446, 1.000220851663, 0.146186440678, 0.000137522522, 1.000941619586, 4.944085867258, 0.0037177209, 1.000752519001, 5.006047231922, 0.004434707649, 1.000886655579, 0.148700673725, 0.002651755569, 1.01815662589], ['times', 10, 0.009407337723, 0.009407337723, 0.009033507375, 0.043897133446, 0.008885397231, 4.940577956166, 0.000209809808, 1.000042468456, 5.001839729014, 0.000227204742, 1.000045426298, 0.146186440678, 0.000137522522, 1.000941619586, 4.933519346256, -0.006848800102, 0.99861370653, 4.994993403449, -0.006619120823, 0.998676602637, 0.146723646724, 0.000674728567, 1.004619880626], ['torque_cap', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['triage', 31, 0.029162746943, 0.029162746943, 0.028788916594, 0.103086320216, 0.02086612114, 4.941676687009, 0.001308540651, 1.000264867033, 5.002966383812, 0.00135385954, 1.000270684611, 0.146186440678, 0.000137522522, 1.000941619586, 4.952991340169, 0.012623193812, 1.002555111975, 5.0152732233, 0.013660699028, 1.002731258961, 0.149709302326, 0.003660384169, 1.025062727034], ['triage_seed', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['tuple', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['type', 6, 0.005644402634, 0.005644402634, 0.005270572285, 0.029221585564, 0.005914859925, 4.940062454772, -0.000305691586, 0.999938123723, 5.001293674492, -0.000318849781, 0.999936250603, 0.146186440678, 0.000137522522, 1.000941619586, 4.933364010673, -0.007004135685, 0.998582264423, 4.9948036247, -0.006808899573, 0.998638659125, 0.146168401135, 0.000119482979, 1.000818102459], ['unsorted', 3, 0.002822201317, 0.002822201317, 0.002448370968, 0.016566993668, 0.003353392536, 4.939314973841, -0.001053172517, 0.99978682307, 4.998786173602, -0.00282635067, 0.99943491211, 0.146186440678, 0.000137522522, 1.000941619586, 4.934910247735, -0.005457898623, 0.998895244552, 4.994079331153, -0.00753319312, 0.998493847118, 0.145754716981, -0.000294201175, 0.997985598396], ['v', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286], ['value', 7, 0.006585136406, 0.006585136406, 0.006211306058, 0.033076746571, 0.006695198736, 4.940220126123, -0.000148020235, 0.999970038623, 5.001462646217, -0.000149878055, 0.999970034053, 0.146186440678, 0.000137522522, 1.000941619586, 4.933213879459, -0.007154266898, 0.998551875754, 4.994651509936, -0.006961014336, 0.99860824598, 0.146306818182, 0.000257900026, 1.001765846875], ['verified', 9, 0.008466603951, 0.008466603951, 0.008092773602, 0.04039946586, 0.008177420116, 4.940473115421, 0.000104969063, 1.000021247215, 5.001730023839, 0.000117499567, 1.000023492337, 0.146186440678, 0.000137522522, 1.000941619586, 4.933306371034, -0.007061775324, 0.998570597349, 4.994762884639, -0.006849639634, 0.998630513739, 0.146584440228, 0.000535522072, 1.003666730834], ['warn_only', 4, 0.003762935089, 0.003762935089, 0.003389104741, 0.021006795926, 0.00425207096, 4.939634934362, -0.000733211995, 0.999851587579, 5.004889994745, 0.003277470473, 1.000655282763, 0.146186440678, 0.000137522522, 1.000941619586, 4.934172474822, -0.006195671535, 0.998745908938, 4.997676318574, -0.003936205699, 0.999213012667, 0.145892351275, -0.000156566881, 0.998927983286]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005534060817, -0.006195671535, -0.007167911126, 0.018504799222], [-0.000327527847, -0.000495291525, -0.001053172517, 0.001424588133]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['float'], [], [], [], ['anomalies', 'int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [122, 1, 0, 0, 0, 6])
        self.assertEqual(self.top_elig, [['r', 35, 0.018504799222, 0.001424588133], ['triage', 31, 0.012623193812, 0.001308540651], ['int', 29, 0.009888607425, 0.001244671438], ['str', 26, 0.006066118178, 0.001139927165], ['thresholds', 24, 0.0037177209, 0.001063006822], ['anomalies', 22, 0.00154233376, 0.00097923829], ['float', 20, -0.000446463292, 0.000887281685], ['path', 19, -0.001365898983, 0.000837699854], ['DataError', 16, -0.003794912606, 0.000671049738], ['append', 15, -0.004484872682, 0.000608228516]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005457898623, -0.001053172517], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005457898623, -0.001053172517], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005457898623, -0.001053172517], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005457898623, -0.001053172517], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005457898623, -0.001053172517], ['DEFAULT_TORQUE_CAP', 3, -0.005457898623, -0.001053172517], ['TORQUE_COLUMNS', 3, -0.005457898623, -0.001053172517], ['_runs', 3, -0.005457898623, -0.001053172517], ['bad', 3, -0.005457898623, -0.001053172517], ['beside_script', 3, -0.005457898623, -0.001053172517]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-kneser-ney" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

