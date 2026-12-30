"""Identifier-witten-bell parity for kinematics.py (Issue #6230, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k
(V_1 hapax), mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Digamma psi via recurrence to x>=10 plus asymptotic
psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6) (comparators only).
Plugin H=-sum p_i ln p_i (nats). Primary Witten-Bell reserve mass for
unseen types R=V_1/(N+V_1), seen mass 1-R=N/(N+V_1), smoothed seen
q_i=f_i/(N+V_1)=(1-R)p_i (seen q renormalized q_i/(1-R)=p_i);
H_wb=-sum q_i ln q_i over seen types. Full-distribution variant splitting
reserve R equally over V_1 hypothetical unseen types (each R/V_1 if
V_1>0): H_full=H_wb+(R ln(V_1/R) if V_1>0 and R>0 else 0.0); variants
splitting R over 1, V, and max(V_1,1) unseen types likewise
H_split(U)=H_wb+R ln(U/R) if U>0 and R>0 else H_wb.
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,R,1-R,H_wb,H_wb/ln2,H_wb/ln10,exp(H_wb),H_wb/lnV,
redundancy,gap lnV-H_wb,correction H_wb-H,(H_wb-H)/H,
(H_wb-H)/(lnV-H),H_wb/H,H_full,exp(H_full),H_full/lnV,lnV-H_full,
H_full-H,H_full/H,H_full-H_wb,H_full/H_wb,H_split(1),H_split(V),
H_split(max(V_1,1)),q min,q max,q mean,L1 sum|q_i-p_i|,
L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,discount d_i=p_i-q_i=R p_i
mean,max,sum,Good-Turing coverage C=1-V_1/N,1-C=V_1/N,
R-(1-C),R/(1-C),lnV].
grids rows [grid,input,R,H(R),H_full(R) splitting over max(V_1,1),
exp(H(R)),H(R)-H_wb,H(R)/H_wb,successive diff,successive ratio]
(first row of each grid successive 0.0/0.0), H(R)=-sum (1-R)p_i
ln((1-R)p_i), H_full(R)=H(R)+R ln(max(V_1,1)/R) if R>0:
reserve grid R_c=c V_1/(N+c V_1) c in 0.01,0.03,0.1,0.3,1,3,10,30,100
(c=1 primary) plus fixed R in 0.001,0.01,0.05,0.1,0.25,0.5.
variants rows [label,H_variant,H_variant-H_wb,H_variant/H_wb]:
split-1/V/max(V_1,1)/V_1 unseen, V_1+1 and max(V_1-1,0) in R only
(R'=(V_1+1)/(N+V_1+1) resp max(V_1-1,0)/(N+max(V_1-1,0)), H(R')),
N halved/doubled in R only (R=V_1/(N/2+V_1) resp V_1/(2N+V_1)),
R=V_1/N capped at 0.999999, R=V_2/(N+V_2), R=(V_1+V_2)/(N+V_1+V_2),
absolute-discounting q_i=max(f_i-0.5,0)/N renormalized entropy,
Jelinek-Mercer q_i=(1-R)p_i+R/V entropy.
sens rows [label,H_wb',delta,ratio,H_full',delta,ratio,R',delta,ratio]:
V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax type
(N,V,spectrum rebuilt; no-op removal if V_1==0).
comparators [Perks H_pk (a0=1/V), Laplace H_l (a0=1), Jeffreys H_j
(a0=1/2), Wolpert-Wolf H_ww (beta0=1/sqrt(N)) -- all posterior expected
entropies psi(A+1)-sum ((f_i+a)/A)psi(f_i+a+1), A=N+V a --, NSB H_nsb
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
pairs_vs: entropy comparators [H_pk,H_l,H_j,H_ww,H_nsb,H_mm,H_pt,H_g,
H_hs,H_cs,H_jack,Renyi-2] diffs then ratios vs H_wb, diffs then ratios
vs H,(comp-H_wb)/sd_b,(comp-H)/sd_b; richness comparators diffs then
ratios vs exp(H_wb).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,Witten-Bell seen mass share V_k k/(N+V_1)
(f_i>10 sum f_i/(N+V_1)),H_wb contribution share
V_k(-(k/(N+V_1))ln(k/(N+V_1)))/H_wb (f_i>10 per type),cumulative],
cumulative full totals at f_i>10, plus final unseen row
["unseen",V_1,0,0,cumulative type,token,0,cumulative plugin,R,0,
cumulative H_wb share] carrying reserve R as its mass share.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_wb,delta,ratio,loo H_full,delta,ratio,loo R,delta,ratio,
lot H_wb,delta,ratio,lot H_full,delta,ratio,lot R,delta,ratio]
loo=remove one occurrence (rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_wb delta,
loo H_wb delta; lot H_wb delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_wb delta.
Zero identifier-witten-bell anchors in repo Markdown (code search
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
        N=sum(fr.values()); V=len(fr)
        Vk=vk_of(fr); V1=Vk[1]
        R=div(V1,N+V1)
        qs=[div(f,N+V1) for f in fr.values()] if N+V1>0 else []
        Hwb=entropy_p(qs)
        Hfull=Hwb+(R*math.log(V1/R) if V1>0 and R>0 else 0.0)
        return {"N":N,"V":V,"V1":V1,"R":R,"Hwb":Hwb,"Hfull":Hfull}
    def H_of_R(R,ps):
        return entropy_p([(1-R)*p for p in ps])
    def Hfull_of_R(R,ps,unseen):
        base=H_of_R(R,ps)
        return base+(R*math.log(unseen/R) if unseen>0 and R>0 else 0.0)
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    prim=wb(freq); R=prim["R"]; Hwb=prim["Hwb"]; Hfull=prim["Hfull"]
    qmap={v:div(f,total+V1) for v,f in freq.items()}
    qv=[qmap[v] for v in freq]; qs=qv
    def kl(aa,bb):
        return sum(a*math.log(a/b) for a,b in zip(aa,bb) if a>0 and b>0)
    mv=[(a+b)/2 for a,b in zip(pv,qv)]
    js=0.5*kl(pv,mv)+0.5*kl(qv,mv)
    discounts=[p-qq for p,qq in zip(pv,qv)]
    C=1-div(V1,total) if total>0 else 0.0
    split1=Hfull_of_R(R,pv,1); splitV=Hfull_of_R(R,pv,n)
    splitMax=Hfull_of_R(R,pv,max(V1,1))
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(R),r(1-R),r(Hwb),r(div(Hwb,math.log(2))),r(div(Hwb,math.log(10))),
          r(math.exp(Hwb)),r(div(Hwb,lnV)),
          r(1-div(Hwb,lnV)) if lnV>0 else 0.0,r(lnV-Hwb),r(Hwb-H),
          r(div(Hwb-H,H)),r(div(Hwb-H,lnV-H)),r(div(Hwb,H)),
          r(Hfull),r(math.exp(Hfull)),r(div(Hfull,lnV)),r(lnV-Hfull),
          r(Hfull-H),r(div(Hfull,H)),r(Hfull-Hwb),r(div(Hfull,Hwb)),
          r(split1),r(splitV),r(splitMax),
          r(min(qs)) if qs else 0.0,r(max(qs)) if qs else 0.0,r(mean(qs)),
          r(sum(abs(a-b) for a,b in zip(qv,pv))),
          r(math.sqrt(sum((a-b)**2 for a,b in zip(qv,pv)))),
          r(kl(qv,pv)),r(kl(pv,qv)),r(js),
          r(mean(discounts)),r(max(discounts)) if discounts else 0.0,
          r(sum(discounts)),r(C),r(1-C),r(R-(1-C)),r(div(R,1-C)),r(lnV)]
    def grid_rows(label,inputs,Rs):
        rows=[]; prev=None
        for inp,Rx in zip(inputs,Rs):
            Hx=H_of_R(Rx,pv); Hfx=Hfull_of_R(Rx,pv,max(V1,1))
            rows.append([label,r(inp),r(Rx),r(Hx),r(Hfx),r(math.exp(Hx)),
                         r(Hx-Hwb),r(div(Hx,Hwb)),
                         r(Hx-prev) if prev is not None else 0.0,
                         r(div(Hx,prev)) if prev else 0.0])
            prev=Hx
        return rows
    cs=[0.01,0.03,0.1,0.3,1,3,10,30,100]
    fixed=[0.001,0.01,0.05,0.1,0.25,0.5]
    grids=(grid_rows("c",cs,[div(c*V1,total+c*V1) for c in cs])
           +grid_rows("fixed-R",fixed,fixed))
    def vrow(label,Hx):
        return [label,r(Hx),r(Hx-Hwb),r(div(Hx,Hwb))]
    variants=[]
    variants.append(vrow("split-1-unseen",split1))
    variants.append(vrow("split-V-unseen",splitV))
    variants.append(vrow("split-max(V1,1)-unseen",splitMax))
    variants.append(vrow("split-V1-unseen-full",Hfull))
    variants.append(vrow("V1+1-R-only",H_of_R(div(V1+1,total+V1+1),pv)))
    variants.append(vrow("max(V1-1,0)-R-only",H_of_R(div(max(V1-1,0),total+max(V1-1,0)),pv)))
    variants.append(vrow("half-N-R-only",H_of_R(div(V1,total/2+V1),pv)))
    variants.append(vrow("double-N-R-only",H_of_R(div(V1,2*total+V1),pv)))
    variants.append(vrow("R=V1/N-capped",H_of_R(min(div(V1,total),0.999999),pv)))
    variants.append(vrow("R=V2/(N+V2)",H_of_R(div(V2,total+V2),pv)))
    variants.append(vrow("R=(V1+V2)/(N+V1+V2)",H_of_R(div(V1+V2,total+V1+V2),pv)))
    ad=[max(f-0.5,0)/total if total>0 else 0.0 for f in freq.values()]
    sad=sum(ad)
    variants.append(vrow("absolute-discount-0.5-renorm",
                         entropy_p([x/sad for x in ad]) if sad>0 else 0.0))
    variants.append(vrow("jelinek-mercer",
                         entropy_p([(1-R)*p+div(R,n) for p in pv])))
    def srow(label,fr):
        w=wb(fr)
        return [label,r(w["Hwb"]),r(w["Hwb"]-Hwb),r(div(w["Hwb"],Hwb)),
                r(w["Hfull"]),r(w["Hfull"]-Hfull),r(div(w["Hfull"],Hfull)),
                r(w["R"]),r(w["R"]-R),r(div(w["R"],R))]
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
    Hnsb=nsb_H(freq)
    Hmm=H+div(n-1,2*total); B1=div(n-1,2*total)
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    Hg=(math.log(total)-sum(f*G(f) for f in freq.values())/total) if total>0 else 0.0
    Hhs=hs(freq)
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>0 and n>0:
        M2=sum(p*(math.log(p)**2) for p in ps.values())
        Acoef=M2-H*H; Var=Acoef/total+(n-1)/(2*total*total)
        sd_b=math.sqrt(Var) if Var>0 else 0.0
    else:
        M2=Acoef=Var=sd_b=0.0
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
    ent_comp=[Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hpk),r(Hl),r(Hj),r(Hww),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hwb)
    pairs_vs=([r(x-Hwb) for x in ent_comp]+[r(div(x,Hwb)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hwb,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    denom=total+V1
    for k in range(1,11):
        v=Vk[k]; p=div(k,total); qq=div(k,denom)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hwb)),r(div(cum[3],Hwb))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum(div(f,denom) for f in gt) if denom>0 else 0.0
    eterm_gt=sum(-div(f,denom)*math.log(div(f,denom)) for f in gt if denom>0 and f>0)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hwb)),
                     r(div(cum[3]+eterm_gt,Hwb))])
    spectrum.append(["unseen",V1,0.0,0.0,
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     0.0,r(div(cum[2]+term_gt,H)),r(R),0.0,
                     r(div(cum[3]+eterm_gt,Hwb))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=wb(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=wb(lot_fr)
        per_id.append([v,f,r(p),r(qmap[v]),r(term),r(div(term,H)),
                       r(loo["Hwb"]),r(loo["Hwb"]-Hwb),r(div(loo["Hwb"],Hwb)),
                       r(loo["Hfull"]),r(loo["Hfull"]-Hfull),r(div(loo["Hfull"],Hfull)),
                       r(loo["R"]),r(loo["R"]-R),r(div(loo["R"],R)),
                       r(lot["Hwb"]),r(lot["Hwb"]-Hwb),r(div(lot["Hwb"],Hwb)),
                       r(lot["Hfull"]),r(lot["Hfull"]-Hfull),r(div(lot["Hfull"],Hfull)),
                       r(lot["R"]),r(lot["R"]-R),r(div(lot["R"],R))])
    agg=[len(per_id),agg4([p[16] for p in per_id]),agg4([p[7] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[16]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[16]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[16]<0),
           sorted(p[0] for p in per_id if 0<=p[16]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[16]<0.001),
           sorted(p[0] for p in per_id if p[16]>=0.001)]
    top_elig=[[p[0],p[1],p[16],p[7]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[16],p[7]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentWittenBell(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.056338028169, 0.943661971831, 3.556202162242, 5.130515223865, 1.544438975594, 35.029906296015, 0.875816297139, 0.124183702861, 0.504240848305, -0.1543233192, -0.041590691122, -0.441027688995, 0.958409308878, 3.858246791296, 47.382207607174, 0.950203409154, 0.20219621925, 0.147721309854, 1.039811425792, 0.302044629054, 1.084934605873, 3.718252050463, 3.94700940317, 3.858246791296, 0.004694835681, 0.1220657277, 0.016270033997, 0.056338028169, 0.010967134775, -0.054720369895, 0.05798725765, 0.000408303766, 0.000971345313, 0.007287506131, 0.056338028169, 0.940298507463, 0.059701492537, -0.003363464368, 0.943661971831, 4.060443010546], [['c', 0.01, 0.000596658711, 3.708908044765, 3.714820378853, 40.809220346576, 0.152705882523, 1.042940720341, 0.0, 0.0], ['c', 0.03, 0.00178784267, 3.705677889184, 3.721431737065, 40.677612886446, 0.149475726942, 1.042032404268, -0.003230155581, 0.999129081783], ['c', 0.1, 0.005934718101, 3.694421631423, 3.739595770293, 40.222302543416, 0.138219469181, 1.038867157399, -0.011256257761, 0.996962429521], ['c', 0.3, 0.017595307918, 3.662677237571, 3.777487143574, 38.965523314185, 0.106475075329, 1.029940669982, -0.031744393853, 0.991407479433], ['c', 1.0, 0.056338028169, 3.556202162242, 3.858246791296, 35.029906296015, 0.0, 1.0, -0.106475075329, 0.970929713862], ['c', 3.0, 0.151898734177, 3.286630479401, 3.950344077244, 26.752568285368, -0.269571682841, 0.924196749638, -0.269571682841, 0.924196749638], ['c', 10.0, 0.373831775701, 2.616545174452, 3.913313783849, 13.688350935554, -0.93965698779, 0.735769524644, -0.670085304949, 0.796117844963], ['c', 30.0, 0.641711229947, 1.697192936292, 3.576459368716, 5.458603218777, -1.85900922595, 0.477248721772, -0.91935223816, 0.64863888186], ['c', 100.0, 0.856531049251, 0.810909768782, 3.071955901843, 2.249953993743, -2.74529239346, 0.228026903923, -0.88628316751, 0.477794687594], ['fixed-R', 0.001, 0.001, 3.707814455794, 3.717207117722, 40.764616227001, 0.151612293552, 1.042633204367, 0.0, 0.0], ['fixed-R', 0.01, 0.01, 3.683370059122, 3.75427082748, 39.780230155675, 0.12716789688, 1.035759467848, -0.024444396671, 0.993407330123], ['fixed-R', 0.05, 0.05, 3.573727837038, 3.847759783205, 35.649240312926, 0.017525674796, 1.004928199803, -0.109642222084, 0.970233177681], ['fixed-R', 0.1, 0.1, 3.43429739739, 3.913046571668, 31.0096174716, -0.121904764852, 0.965720518888, -0.139430439648, 0.960984594797], ['fixed-R', 0.25, 0.25, 2.99865566542, 3.966455918147, 20.058553382865, -0.557546496822, 0.843218559749, -0.435641731969, 0.873149677631], ['fixed-R', 0.5, 0.5, 2.201836331001, 3.790863246175, 9.041601637501, -1.354365831241, 0.619153869929, -0.796819334419, 0.734274480525]], [['split-1-unseen', 3.718252050463, 0.162049888221, 1.045568244106], ['split-V-unseen', 3.94700940317, 0.390807240928, 1.109894551293], ['split-max(V1,1)-unseen', 3.858246791296, 0.302044629054, 1.084934605873], ['split-V1-unseen-full', 3.858246791296, 0.302044629054, 1.084934605873], ['V1+1-R-only', 3.543983711539, -0.012218450703, 0.996564185571], ['max(V1-1,0)-R-only', 3.568514983297, 0.012312821055, 1.003462351265], ['half-N-R-only', 3.415500071525, -0.140702090717, 0.960434732251], ['double-N-R-only', 3.631535327035, 0.075333164793, 1.021183600188], ['R=V1/N-capped', 3.546884367012, -0.00931779523, 0.997379846588], ['R=V2/(N+V2)', 3.507883425399, -0.048318736843, 0.986412826201], ['R=(V1+V2)/(N+V1+V2)', 3.3713076767, -0.184894485542, 0.948007881131], ['absolute-discount-0.5-renorm', 3.592144333844, 0.035942171602, 1.010106897742], ['jelinek-mercer', 3.745684643571, 0.18948248133, 1.053282258062]], [['V1+1-add-hapax', 3.556838218287, 0.000636056045, 1.000178858236, 3.881574471151, 0.023327679855, 1.00604618655, 0.060465116279, 0.00412708811, 1.073255813953], ['max(V1-1,0)-remove-hapax', 3.555559061351, -0.000643100891, 0.999819160762, 3.834565883476, -0.02368090782, 0.993862262032, 0.052132701422, -0.004205326747, 0.925355450237]], [3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.027235429706, 0.1783387126, 0.113891784085, 0.038387118163, 0.305991763138, 0.296114363976, 0.28465259449, 0.347859439792, 0.287438590754, 0.37435171802, 0.342479668724, -0.283268741781, 1.007658571831, 1.05014864298, 1.032026240042, 1.010794413931, 1.086044535484, 1.083267022083, 1.080043985551, 1.097817678501, 1.080827404529, 1.105267276983, 1.096304893001, 0.920345152256, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, 0.393463108146, 2.576412596395, 1.645364726835, 0.554568625809, 4.42058272961, 4.277886535113, 4.112301358168, 5.025434070868, 4.152549915342, 5.408161064569, 4.947713929548, -4.092309201128, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 27.470093703985, 26.852446645162, 34.910392211448, 31.029397186572, 30.352977145699, 26.652633386525, 27.301064685875, 77.438178810368, 39.934467601693, 34.970093703985, 34.970093703985, -24.28189142827, -30.938901724035, -34.741349082084, 1.784189756942, 1.76655776405, 1.996588227112, 1.88579732199, 1.866487534657, 1.76085368774, 1.779364479459, 3.210630486876, 2.140010688702, 1.998292527775, 1.998292527775, 0.306823968552, 0.116786055247, 0.008237453206], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.056338028169, 0.084934605873, 0.084934605873], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.150234741784, 0.197209698566, 0.282144304438], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.211267605634, 0.253238182229, 0.535382486668], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.075117370892, 0.083963557402, 0.61934604407], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.117370892019, 0.123828303438, 0.743174347507], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028169014085, 0.028274606509, 0.771448954016], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.032863849765, 0.031562491772, 0.803011445788], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.037558685446, 0.034661132761, 0.837672578549], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.042253521127, 0.037594318487, 0.875266897036], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.875266897036], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.192488262911, 0.124733102964, 1.0], ['unseen', 12, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.056338028169, 0.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.018779342723, 0.077950458646, 0.021007929749, 3.553858163976, -0.002343998266, 0.999340870356, 3.857061160655, -0.001185630641, 0.999692702228, 0.056603773585, 0.000265745416, 1.004716981132, 3.530317513548, -0.025884648694, 0.992721266252, 3.837054408397, -0.021192382899, 0.994507250561, 0.057416267943, 0.001078239774, 1.019138755981], ['L1', 4, 0.019900497512, 0.018779342723, 0.077950458646, 0.021007929749, 3.553858163976, -0.002343998266, 0.999340870356, 3.857061160655, -0.001185630641, 0.999692702228, 0.056603773585, 0.000265745416, 1.004716981132, 3.530317513548, -0.025884648694, 0.992721266252, 3.837054408397, -0.021192382899, 0.994507250561, 0.057416267943, 0.001078239774, 1.019138755981], ['L2', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['PHIS', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['Rp', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['S', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['ValueError', 5, 0.024875621891, 0.023474178404, 0.091887238697, 0.024763942239, 3.555050010859, -0.001152151383, 0.999676016343, 3.858253007538, 6.216242e-06, 1.000001611157, 0.056603773585, 0.000265745416, 1.004716981132, 3.529115329008, -0.027086833234, 0.992383213327, 3.837050218221, -0.021196573075, 0.99450616453, 0.057692307692, 0.001354279523, 1.024038461538], ['a', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['array', 9, 0.044776119403, 0.042253521127, 0.139078223764, 0.037482082918, 3.558056976636, 0.001854814395, 1.000521571696, 3.861259973316, 0.00301318202, 1.00078097182, 0.056603773585, 0.000265745416, 1.004716981132, 3.532869584628, -0.023332577614, 0.993438905734, 3.845700172501, -0.012546618795, 0.996748103614, 0.058823529412, 0.002485501243, 1.044117647059], ['b', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['base', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['c', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['cos', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['d', 4, 0.019900497512, 0.018779342723, 0.077950458646, 0.021007929749, 3.553858163976, -0.002343998266, 0.999340870356, 3.857061160655, -0.001185630641, 0.999692702228, 0.056603773585, 0.000265745416, 1.004716981132, 3.530317513548, -0.025884648694, 0.992721266252, 3.837054408397, -0.021192382899, 0.994507250561, 0.057416267943, 0.001078239774, 1.019138755981], ['dt', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['du', 5, 0.024875621891, 0.023474178404, 0.091887238697, 0.024763942239, 3.555050010859, -0.001152151383, 0.999676016343, 3.858253007538, 6.216242e-06, 1.000001611157, 0.056603773585, 0.000265745416, 1.004716981132, 3.529115329008, -0.027086833234, 0.992383213327, 3.837050218221, -0.021196573075, 0.99450616453, 0.057692307692, 0.001354279523, 1.024038461538], ['dz', 5, 0.024875621891, 0.023474178404, 0.091887238697, 0.024763942239, 3.555050010859, -0.001152151383, 0.999676016343, 3.858253007538, 6.216242e-06, 1.000001611157, 0.056603773585, 0.000265745416, 1.004716981132, 3.529115329008, -0.027086833234, 0.992383213327, 3.837050218221, -0.021196573075, 0.99450616453, 0.057692307692, 0.001354279523, 1.024038461538], ['e', 4, 0.019900497512, 0.018779342723, 0.077950458646, 0.021007929749, 3.553858163976, -0.002343998266, 0.999340870356, 3.857061160655, -0.001185630641, 0.999692702228, 0.056603773585, 0.000265745416, 1.004716981132, 3.530317513548, -0.025884648694, 0.992721266252, 3.837054408397, -0.021192382899, 0.994507250561, 0.057416267943, 0.001078239774, 1.019138755981], ['elbows', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['h2', 5, 0.024875621891, 0.023474178404, 0.091887238697, 0.024763942239, 3.555050010859, -0.001152151383, 0.999676016343, 3.858253007538, 6.216242e-06, 1.000001611157, 0.056603773585, 0.000265745416, 1.004716981132, 3.529115329008, -0.027086833234, 0.992383213327, 3.837050218221, -0.021196573075, 0.99450616453, 0.057692307692, 0.001354279523, 1.024038461538], ['i', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['max', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['np', 26, 0.129353233831, 0.1220657277, 0.264554316522, 0.071298342471, 3.563241530902, 0.00703936866, 1.001979462454, 3.866444527581, 0.008197736285, 1.002124730928, 0.056603773585, 0.000265745416, 1.004716981132, 3.636394936834, 0.080192774593, 1.022550116932, 3.972081051285, 0.113834259989, 1.029504141686, 0.064171122995, 0.007833094826, 1.139037433155], ['p', 15, 0.074626865672, 0.070422535211, 0.1936757244, 0.052196306256, 3.560578021633, 0.004375859391, 1.00123048668, 3.863781018313, 0.005534227017, 1.001434389067, 0.056603773585, 0.000265745416, 1.004716981132, 3.556008868564, -0.000193293678, 0.999945646038, 3.876509900727, 0.018263109431, 1.004733525464, 0.060606060606, 0.004268032437, 1.075757575758], ['perp', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['phi', 8, 0.039800995025, 0.037558685446, 0.128312969806, 0.034580808149, 3.557465808841, 0.0012636466, 1.000355335985, 3.860668805521, 0.002422014225, 1.000627749949, 0.056603773585, 0.000265745416, 1.004716981132, 3.530867285644, -0.025334876598, 0.992875861539, 3.842458113691, -0.015788677605, 0.995907810345, 0.058536585366, 0.002198557197, 1.039024390244], ['qs', 6, 0.029850746269, 0.028169014085, 0.104822251905, 0.028249974951, 3.555999799234, -0.000202363008, 0.999943095752, 3.859202795913, 0.000956004617, 1.000247782132, 0.056603773585, 0.000265745416, 1.004716981132, 3.528898824889, -0.027303337353, 0.992322332616, 3.838041943339, -0.020204847957, 0.994763204883, 0.057971014493, 0.001632986324, 1.028985507246], ['r2', 5, 0.024875621891, 0.023474178404, 0.091887238697, 0.024763942239, 3.555050010859, -0.001152151383, 0.999676016343, 3.858253007538, 6.216242e-06, 1.000001611157, 0.056603773585, 0.000265745416, 1.004716981132, 3.529115329008, -0.027086833234, 0.992383213327, 3.837050218221, -0.021196573075, 0.99450616453, 0.057692307692, 0.001354279523, 1.024038461538], ['sin', 3, 0.014925373134, 0.014084507042, 0.06275660626, 0.016913131731, 3.552255342874, -0.003946819368, 0.998890158886, 3.855458339553, -0.002788451743, 0.999277274914, 0.056603773585, 0.000265745416, 1.004716981132, 3.532735539038, -0.023466623204, 0.993401212267, 3.838284540793, -0.019962250503, 0.994826082523, 0.057142857143, 0.000804828974, 1.014285714286], ['u', 7, 0.034825870647, 0.032863849765, 0.116924195587, 0.031511492421, 3.556789643455, 0.000587481213, 1.000165199048, 3.859992640134, 0.001745848838, 1.000452497969, 0.056603773585, 0.000265745416, 1.004716981132, 3.529517878828, -0.026684283414, 0.992496409879, 3.839879597398, -0.018367193898, 0.995239497396, 0.058252427184, 0.001914399015, 1.033980582524]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.020454256769, -0.023466623204, -0.027303337353, 0.080192774593], [-0.001980674442, -0.003145408817, -0.003946819368, 0.00703936866]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], ['p'], [], [], [], ['np']])
        self.assertEqual(self.band_counts, [28, 1, 0, 0, 0, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.080192774593, 0.00703936866], ['p', 15, -0.000193293678, 0.004375859391], ['array', 9, -0.023332577614, 0.001854814395], ['phi', 8, -0.025334876598, 0.0012636466], ['u', 7, -0.026684283414, 0.000587481213], ['qs', 6, -0.027303337353, -0.000202363008], ['ValueError', 5, -0.027086833234, -0.001152151383], ['du', 5, -0.027086833234, -0.001152151383], ['dz', 5, -0.027086833234, -0.001152151383], ['h2', 5, -0.027086833234, -0.001152151383]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.023466623204, -0.003946819368], ['PHIS', 3, -0.023466623204, -0.003946819368], ['Rp', 3, -0.023466623204, -0.003946819368], ['S', 3, -0.023466623204, -0.003946819368], ['a', 3, -0.023466623204, -0.003946819368], ['b', 3, -0.023466623204, -0.003946819368], ['base', 3, -0.023466623204, -0.003946819368], ['c', 3, -0.023466623204, -0.003946819368], ['cos', 3, -0.023466623204, -0.003946819368], ['dt', 3, -0.023466623204, -0.003946819368]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-witten-bell" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

