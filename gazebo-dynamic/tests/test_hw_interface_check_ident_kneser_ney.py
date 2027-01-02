"""Identifier-kneser-ney parity for hw_interface_check.py (Issue #6259, static, no sim).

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


class TestHwInterfaceCheckIdentKneserNey(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.75, 0.22125, 0.77875, 0.22125, 0.005, 0.08, 0.016949152542, 3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.363636363636, 0.363636363636, 1.298701298701, 1.545454545455, 0.363636363636, 1.298701298701, 1.545454545455, 0.344090909091, 3.8438460446, 46.704758034873, 0.942688104641, 0.233691399306, 0.068264229954, 1.018080453108, 0.068264229954, 1.018080453108, 0.12844375963, 0.01918509204, 0.023586416436, 0.019987991477, 0.005379164598, 4.077537443906], [[0.01, 0.00295, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 0.0], [0.05, 0.01475, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.1, 0.0295, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.25, 0.07375, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.5, 0.1475, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.75, 0.22125, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.9, 0.2655, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [0.99, 0.29205, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0], [1.0, 0.295, 3.775581814646, 43.622881365092, 0.0, 1.0, 0.0, 1.0]], [['lower-sqrt-f', 3.705909811457, -0.069672003189, 0.981546684297, 1.708361433305, 4.0, 100.793324565022, 0], ['lower-ln(1+f)', 3.701621913102, -0.073959901545, 0.980410992219, 1.313961469593, 2.833213344056, 77.523726706015, 0], ['lower-p-identity', 3.624134750923, -0.151447063724, 0.959887754747, 0.016949152542, 0.08, 1.0, 0], ['lower-left-neighbour', 3.660397488474, -0.115184326172, 0.969492297657, 2.440677966102, 11.0, 144.0, 0], ['lower-right-neighbour', 3.666233862238, -0.109347952408, 0.971038118686, 2.440677966102, 13.0, 144.0, 0], ['lambda-x0.5-renorm', 3.695798326893, -0.079783487753, 0.978868558101, 0.0, 0.0, 0.0, 0], ['lambda-x2.0-renorm', 3.872434274512, 0.096852459866, 1.025652327143, 0.0, 0.0, 0.0, 0], ['half-N-lambda-only', 4.485113106355, 0.709531291709, 1.187926345274, 0.0, 0.0, 0.0, 0], ['double-N-lambda-only', 3.39121768031, -0.384364134337, 0.898197376403, 0.0, 0.0, 0.0, 0], ['V=V1-lambda-only', 3.206090292571, -0.569491522075, 0.849164565878, 0.0, 0.0, 0.0, 0], ['V=V-V1-lambda-only', 3.570154636775, -0.205427177872, 0.945590590283, 0.0, 0.0, 0.0, 0]], [['V1+1-add-hapax', 3.788145154923, 0.012563340277, 1.003327524311, 3.855387100243, 0.011541055643, 1.003002476038, 0.223880597015, 0.002630597015, 1.011889704022], ['max(V1-1,0)-remove-hapax', 3.762917335376, -0.01266447927, 0.996645688031, 3.831934549652, -0.011911494948, 0.996901151917, 0.218592964824, -0.002657035176, 0.987990801465]], [3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.08, 0.112264919722, 0.112264919722], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.14, 0.170761450205, 0.283026369927], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.135, 0.150164984722, 0.433191354649], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.18, 0.186504802583, 0.619696157232], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.025, 0.024425900664, 0.644122057896], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.09, 0.083587173117, 0.727709231013], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.07, 0.062154263037, 0.78986349405], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.08, 0.068204075195, 0.858067569245], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.045, 0.036960972471, 0.895028541716], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.895028541716], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.155, 0.104971458284, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['__file__', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['append', 9, 0.045, 0.045, 0.043104776579, 0.139549175515, 0.036960972471, 3.778693661319, 0.003111846672, 1.000824203216, 3.847071412137, 0.003225367537, 1.000839099043, 0.222361809045, 0.001111809045, 1.005025125628, 3.761320081532, -0.014261733114, 0.996222639632, 3.830478826482, -0.013367218118, 0.996522436653, 0.227748691099, 0.006498691099, 1.029372615139], ['args', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['argv', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['check', 5, 0.025, 0.025, 0.023104776579, 0.092221986353, 0.024425900664, 3.77549026059, -9.1554056e-05, 0.999975751007, 3.833113885818, -0.010732158782, 0.997207963416, 0.222361809045, 0.001111809045, 1.005025125628, 3.752487144112, -0.023094670535, 0.993883149229, 3.821424804341, -0.022421240259, 0.994166977554, 0.223076923077, 0.001826923077, 1.008257279444], ['cols', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['contract', 6, 0.03, 0.03, 0.028104776579, 0.10519673692, 0.027862391039, 3.776502095442, 0.000920280796, 1.000243745426, 3.844749463861, 0.000903419261, 1.000235030033, 0.222361809045, 0.001111809045, 1.005025125628, 3.753442934502, -0.022138880145, 0.99413629972, 3.822360166405, -0.021485878195, 0.994410317701, 0.224226804124, 0.002976804124, 1.013454481915], ['errors', 15, 0.075, 0.075, 0.073104776579, 0.194270037408, 0.051454331265, 3.781379397697, 0.005797583051, 1.001535546926, 3.849853500401, 0.006007455801, 1.001562876279, 0.222361809045, 0.001111809045, 1.005025125628, 3.793726866355, 0.018145051709, 1.004805895515, 3.864045649193, 0.020199604593, 1.005255050374, 0.235135135135, 0.013885135135, 1.062757672927], ['freeze', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['get', 16, 0.08, 0.08, 0.078104776579, 0.202058291545, 0.053517127019, 3.781714654669, 0.006132840023, 1.001624343035, 3.850197462248, 0.006351417648, 1.001652360052, 0.222361809045, 0.001111809045, 1.005025125628, 3.800883090084, 0.025301275438, 1.006701291796, 3.871447085155, 0.027601040555, 1.007180579096, 0.236413043478, 0.015163043478, 1.068533529845], ['good', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['i', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['isinstance', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['items', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['json', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['key', 8, 0.04, 0.04, 0.038104776579, 0.128755032995, 0.034102037597, 3.778063874522, 0.002482059876, 1.000657397985, 3.846410124142, 0.002564079542, 1.000667060937, 0.222361809045, 0.001111809045, 1.005025125628, 3.757955903033, -0.017625911613, 0.995331603849, 3.826996527759, -0.016849516841, 0.995616495394, 0.2265625, 0.0053125, 1.024011299435], ['limits', 7, 0.035, 0.035, 0.033104776579, 0.117334252612, 0.031077131518, 3.777343537527, 0.001761722881, 1.000466609642, 3.845648239006, 0.001802194406, 1.00046885187, 0.222361809045, 0.001111809045, 1.005025125628, 3.755302938454, -0.020278876192, 0.994628940071, 3.824259736119, -0.019586308481, 0.994904502352, 0.225388601036, 0.004138601036, 1.018705541407], ['missing', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['parent', 6, 0.03, 0.03, 0.028104776579, 0.10519673692, 0.027862391039, 3.776502095442, 0.000920280796, 1.000243745426, 3.844749463861, 0.000903419261, 1.000235030033, 0.222361809045, 0.001111809045, 1.005025125628, 3.753442934502, -0.022138880145, 0.99413629972, 3.822360166405, -0.021485878195, 0.994410317701, 0.224226804124, 0.002976804124, 1.013454481915], ['path', 8, 0.04, 0.04, 0.038104776579, 0.128755032995, 0.034102037597, 3.778063874522, 0.002482059876, 1.000657397985, 3.846410124142, 0.002564079542, 1.000667060937, 0.222361809045, 0.001111809045, 1.005025125628, 3.757955903033, -0.017625911613, 0.995331603849, 3.826996527759, -0.016849516841, 0.995616495394, 0.2265625, 0.0053125, 1.024011299435], ['print', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['resolve', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['suction', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['sys', 3, 0.015, 0.015, 0.013104776579, 0.062995576168, 0.016684998302, 3.772513026355, -0.003068788291, 0.99918720122, 3.829212121862, -0.014633922738, 0.996192895717, 0.222361809045, 0.001111809045, 1.005025125628, 3.754009446939, -0.021572367707, 0.994286346114, 3.808601860475, -0.035244184125, 0.990831010473, 0.220812182741, -0.000437817259, 0.998021164932], ['v', 7, 0.035, 0.035, 0.033104776579, 0.117334252612, 0.031077131518, 3.777343537527, 0.001761722881, 1.000466609642, 3.845648239006, 0.001802194406, 1.00046885187, 0.222361809045, 0.001111809045, 1.005025125628, 3.755302938454, -0.020278876192, 0.994628940071, 3.824259736119, -0.019586308481, 0.994904502352, 0.225388601036, 0.004138601036, 1.018705541407], ['walk', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651], ['want', 6, 0.03, 0.03, 0.028104776579, 0.10519673692, 0.027862391039, 3.776502095442, 0.000920280796, 1.000243745426, 3.844749463861, 0.000903419261, 1.000235030033, 0.222361809045, 0.001111809045, 1.005025125628, 3.753442934502, -0.022138880145, 0.99413629972, 3.822360166405, -0.021485878195, 0.994410317701, 0.224226804124, 0.002976804124, 1.013454481915], ['x', 4, 0.02, 0.02, 0.018104776579, 0.078240460109, 0.020722755843, 3.774220554363, -0.001361260283, 0.999639456818, 3.861009221775, 0.017163177175, 1.004465105255, 0.222361809045, 0.001111809045, 1.005025125628, 3.752594593231, -0.022987221415, 0.993911608186, 3.831576551576, -0.012269493024, 0.996808016533, 0.22193877551, 0.00068877551, 1.003113109651]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.018523192919, -0.021572367707, -0.023094670535, 0.025301275438], [-0.000471424606, -0.001361260283, -0.003068788291, 0.006132840023]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.025301275438, 0.006132840023], ['errors', 15, 0.018145051709, 0.005797583051], ['append', 9, -0.014261733114, 0.003111846672], ['key', 8, -0.017625911613, 0.002482059876], ['path', 8, -0.017625911613, 0.002482059876], ['limits', 7, -0.020278876192, 0.001761722881], ['v', 7, -0.020278876192, 0.001761722881], ['contract', 6, -0.022138880145, 0.000920280796], ['parent', 6, -0.022138880145, 0.000920280796], ['want', 6, -0.022138880145, 0.000920280796]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.021572367707, -0.003068788291], ['cols', 3, -0.021572367707, -0.003068788291], ['freeze', 3, -0.021572367707, -0.003068788291], ['isinstance', 3, -0.021572367707, -0.003068788291], ['items', 3, -0.021572367707, -0.003068788291], ['json', 3, -0.021572367707, -0.003068788291], ['missing', 3, -0.021572367707, -0.003068788291], ['resolve', 3, -0.021572367707, -0.003068788291], ['sys', 3, -0.021572367707, -0.003068788291], ['Path', 4, -0.022987221415, -0.001361260283]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-kneser-ney" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

