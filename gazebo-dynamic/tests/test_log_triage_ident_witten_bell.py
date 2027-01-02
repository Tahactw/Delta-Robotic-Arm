"""Identifier-witten-bell parity for log_triage.py (Issue #6231, static, no sim).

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


class TestLogTriageIdentWittenBell(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.034514078111, 0.965485921889, 4.803767388499, 6.930371388971, 2.086249669172, 121.969057863859, 0.900810182334, 0.099189817666, 0.528951404767, -0.136600757859, -0.027649914705, -0.348159889465, 0.972350085295, 5.045503098939, 155.322422090764, 0.946140851325, 0.287215694326, 0.105134952582, 1.021280793145, 0.241735710441, 1.050322109896, 4.919955166088, 5.104009039062, 5.045503098939, 0.000908265213, 0.03178928247, 0.004664183198, 0.034514078111, 0.00347686573, -0.03391149424, 0.035123758381, 0.000151525229, 0.000166734677, 0.001136399562, 0.034514078111, 0.964252116651, 0.035747883349, -0.001233805238, 0.965485921889, 5.332718793265], [['c', 0.01, 0.000357351088, 4.938959987656, 4.94309610422, 139.624962338445, 0.135192599157, 1.028143036126, 0.0, 0.0], ['c', 0.03, 0.001071287613, 4.93614630474, 4.947369628134, 139.23265414156, 0.132378916241, 1.027557311904, -0.002813682916, 0.999430308623], ['c', 0.1, 0.003562054743, 4.926325987649, 4.959364059231, 137.872037108466, 0.12255859915, 1.025513017022, -0.009820317091, 0.998010529574], ['c', 0.3, 0.010610573343, 4.898502088848, 4.985333614466, 134.088776106624, 0.094734700349, 1.019720917498, -0.027823898801, 0.994351998047], ['c', 1.0, 0.034514078111, 4.803767388499, 5.045503098939, 121.969057863859, 0.0, 1.0, -0.094734700349, 0.980660475666], ['c', 3.0, 0.096856414613, 4.553868405623, 5.132305744042, 94.999193835558, -0.249898982875, 0.947978542118, -0.249898982875, 0.947978542118], ['c', 10.0, 0.26334026334, 3.86451500927, 5.173815007189, 47.68014239717, -0.939252379228, 0.804475882517, -0.689353396353, 0.848622460082], ['c', 30.0, 0.517476168861, 2.735472528848, 4.958745738226, 15.417026704881, -2.068294859651, 0.569443169833, -1.129042480423, 0.707843680846], ['c', 100.0, 0.781410651861, 1.412290166329, 4.447477164639, 4.105346572789, -3.391477222169, 0.29399636829, -1.323182362518, 0.516287460918], ['fixed-R', 0.001, 0.001, 4.936427278045, 4.946972619483, 139.271780296934, 0.132659889546, 1.027615802102, 0.0, 0.0], ['fixed-R', 0.01, 0.01, 4.900914297389, 4.983341860846, 134.412616626061, 0.09714690889, 1.020223066821, -0.035512980656, 0.992805934605], ['fixed-R', 0.05, 0.05, 4.742078368708, 5.073744290372, 114.672285471292, -0.061689019791, 0.987158200054, -0.158835928681, 0.967590551672], ['fixed-R', 0.1, 0.1, 4.541155795814, 5.135172921086, 93.799150157251, -0.262611592685, 0.945332158815, -0.200922572894, 0.957629849768], ['fixed-R', 0.25, 0.25, 3.921037664107, 5.177007794319, 50.452770654237, -0.882729724391, 0.816242200548, -0.620118131707, 0.863444867433], ['fixed-R', 0.5, 0.5, 2.816757663459, 4.982124333602, 16.722542566314, -1.98700972504, 0.586364291952, -1.104280000648, 0.71837046842]], [['split-1-unseen', 4.919955166088, 0.116187777589, 1.024186803438], ['split-V-unseen', 5.104009039062, 0.300241650563, 1.062501288318], ['split-max(V1,1)-unseen', 5.045503098939, 0.241735710441, 1.050322109896], ['split-V1-unseen-full', 5.045503098939, 0.241735710441, 1.050322109896], ['V1+1-R-only', 4.800283976829, -0.00348341167, 0.999274858379], ['max(V1-1,0)-R-only', 4.807256336446, 0.003488947948, 1.000726294107], ['half-N-R-only', 4.675168943411, -0.128598445088, 0.973229668573], ['double-N-R-only', 4.871019901802, 0.067252513303, 1.013999952093], ['R=V1/N-capped', 4.798861617079, -0.004905771419, 0.998978765826], ['R=V2/(N+V2)', 4.796806087822, -0.006961300677, 0.998550866411], ['R=(V1+V2)/(N+V1+V2)', 4.668608535762, -0.135158852737, 0.971863988864], ['absolute-discount-0.5-renorm', 4.849182887575, 0.045415499076, 1.009454142011], ['jelinek-mercer', 4.966720330999, 0.1629529425, 1.033921905313]], [['V1+1-add-hapax', 4.803157664448, -0.00060972405, 0.999873073777, 5.05086915289, 0.00536605395, 1.00106353199, 0.035358114234, 0.000844036123, 1.024454836093], ['max(V1-1,0)-remove-hapax', 4.804379445839, 0.000612057341, 1.000127411944, 5.0401208201, -0.005382278839, 0.998933252297, 0.033666969973, -0.000847108138, 0.975456156314]], [4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [0.04675211841, 0.173645055208, 0.118180238573, 0.051001057331, 0.238044663796, 0.23349633641, 0.226984797503, 0.255309223833, 0.259066211756, 0.261774645604, 0.260142551981, -0.213295255853, 1.009732385986, 1.036147681843, 1.024601573935, 1.010616887373, 1.049553744914, 1.048606919846, 1.04725141314, 1.053147707452, 1.053929799427, 1.054493613956, 1.054153861114, 0.955598338012, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, 1.641770586012, 6.097805912141, 4.150075892499, 1.790978433267, 8.359294518986, 8.19957319787, 7.97091076693, 8.965565375003, 9.097497626923, 9.192608333721, 9.135294924295, -7.490182030311, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 103.080942136141, 102.177283599555, 122.995194252792, 121.036551106241, 106.315026618652, 92.705088477604, 113.74400175705, 245.446691792262, 131.264112045093, 113.030942136141, 113.030942136141, -92.408945533106, -115.620081457296, -121.774325972984, 1.845140103084, 1.83773118682, 2.008413087769, 1.99235456292, 1.871655717283, 1.76007054659, 1.932564404031, 3.012368514531, 2.076208296957, 1.926718170295, 1.926718170295, 0.242357470398, 0.052053992363, 0.001596567968], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.034514078111, 0.050322109896, 0.050322109896], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.072661217075, 0.095456821761, 0.145778931658], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.073569482289, 0.090440352072, 0.23621928373], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.083560399637, 0.09771821346, 0.33393749719], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.077202543143, 0.086696936364, 0.420634433554], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.043596730245, 0.047303605371, 0.467938038925], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.114441416894, 0.120499591815, 0.58843763074], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036330608538, 0.03724394865, 0.62568157939], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057220708447, 0.057256230968, 0.682937810358], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027247956403, 0.02666724538, 0.709605055738], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.345140781108, 0.290394944262, 1.0], ['unseen', 38, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.034514078111, 0.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['DataError', 16, 0.015051740357, 0.014532243415, 0.06316104092, 0.012784683054, 4.804290519247, 0.000523130748, 1.0001089001, 5.046214598732, 0.000711499792, 1.00014101662, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798081871366, -0.005685517133, 0.998816446203, 5.042869650266, -0.002633448673, 0.999478060241, 0.035023041475, 0.000508963364, 1.014746543779], ['Optional', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['Path', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['SeedTriage', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['Sequence', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['Thresholds', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['_parse_finite', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['_runs', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['_write_fixture', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['add_argument', 10, 0.009407337723, 0.009082652134, 0.043897133446, 0.008885397231, 4.80384521306, 7.7824561e-05, 1.000016200735, 5.045769292545, 0.000266193606, 1.000052758585, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795899425676, -0.007867962822, 0.998362126601, 5.039533064046, -0.005970034893, 0.998816761228, 0.034830430797, 0.000316352687, 1.009165902841], ['anomalies', 22, 0.020696142992, 0.019981834696, 0.080255667309, 0.016244875874, 4.804588061285, 0.000820672787, 1.00017083941, 5.04651214077, 0.001009041831, 1.000199988348, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.802457530313, -0.001309858185, 0.999727326892, 5.048411208423, 0.002908109483, 1.000576376513, 0.035217794254, 0.000703716143, 1.020389249305], ['append', 15, 0.014111006585, 0.013623978202, 0.060124179359, 0.01216997956, 4.804229868213, 0.000462479714, 1.000096274377, 5.046153947698, 0.000650848758, 1.00012899581, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797544155557, -0.006223232942, 0.998704509932, 5.042138766071, -0.003364332868, 0.999333201704, 0.034990791897, 0.000476713786, 1.013812154696], ['args', 12, 0.011288805268, 0.010899182561, 0.050618367585, 0.010245869556, 4.804019033117, 0.000251644618, 1.000052384847, 5.045943112602, 0.000440013663, 1.000087209076, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796327971901, -0.007439416597, 0.998451337045, 5.040345028533, -0.005158070407, 0.998977689577, 0.034894398531, 0.00038032042, 1.011019283747], ['bad', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['beside_script', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['bool', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['breach', 8, 0.007525870179, 0.007266121708, 0.036797056156, 0.007448241723, 4.803630059929, -0.000137328569, 0.999971412319, 5.045554139414, 5.1040475e-05, 1.000010116033, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795844363916, -0.007923024582, 0.998350664397, 5.039095870367, -0.006407228573, 0.998730111062, 0.034766697164, 0.000252619053, 1.007319304666], ['burst', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['burst_rows', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['c', 13, 0.01222953904, 0.011807447775, 0.053857679465, 0.010901551842, 4.804094878619, 0.000327490121, 1.000068173601, 5.046018958105, 0.000515859165, 1.000102241373, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796662663451, -0.007104725048, 0.998521009767, 5.040871913673, -0.004631185267, 0.999082116258, 0.034926470588, 0.000412392477, 1.011948529412], ['check', 14, 0.013170272813, 0.012715712988, 0.057024555675, 0.011542572129, 4.804164877818, 0.000397489319, 1.00008274533, 5.046088957303, 0.000585858364, 1.000116114955, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.79706968225, -0.006697706249, 0.998605738849, 5.041471450153, -0.004031648787, 0.999200942164, 0.034958601656, 0.000444523545, 1.012879484821], ['checks', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['clean', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['closure', 14, 0.013170272813, 0.012715712988, 0.057024555675, 0.011542572129, 4.804164877818, 0.000397489319, 1.00008274533, 5.046088957303, 0.000585858364, 1.000116114955, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.79706968225, -0.006697706249, 0.998605738849, 5.041471450153, -0.004031648787, 0.999200942164, 0.034958601656, 0.000444523545, 1.012879484821], ['closure_breach_episodes', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['closure_breach_rows', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['closure_fail_mm', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['closure_max_mm', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['closure_warn_mm', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['closure_warn_rows', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['column', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['cubes', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['current', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['d', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['default', 8, 0.007525870179, 0.007266121708, 0.036797056156, 0.007448241723, 4.803630059929, -0.000137328569, 0.999971412319, 5.045554139414, 5.1040475e-05, 1.000010116033, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795844363916, -0.007923024582, 0.998350664397, 5.039095870367, -0.006407228573, 0.998730111062, 0.034766697164, 0.000252619053, 1.007319304666], ['deltas', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['detail', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['dict', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['directory', 14, 0.013170272813, 0.012715712988, 0.057024555675, 0.011542572129, 4.804164877818, 0.000397489319, 1.00008274533, 5.046088957303, 0.000585858364, 1.000116114955, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.79706968225, -0.006697706249, 0.998605738849, 5.041471450153, -0.004031648787, 0.999200942164, 0.034958601656, 0.000444523545, 1.012879484821], ['encoding', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['entry', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['events', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['exc', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['failed', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['fieldnames', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['final', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['final_outside_box', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['float', 20, 0.018814675447, 0.018165304269, 0.074752927654, 0.015131043971, 4.804499281363, 0.000731892864, 1.000152358098, 5.046423360848, 0.000920261908, 1.000182392497, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.800797824856, -0.002969563642, 0.999381826096, 5.046361552026, 0.000858453086, 1.000170142218, 0.035152636448, 0.000638558337, 1.018501387604], ['frozen', 8, 0.007525870179, 0.007266121708, 0.036797056156, 0.007448241723, 4.803630059929, -0.000137328569, 0.999971412319, 5.045554139414, 5.1040475e-05, 1.000010116033, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795844363916, -0.007923024582, 0.998350664397, 5.039095870367, -0.006407228573, 0.998730111062, 0.034766697164, 0.000252619053, 1.007319304666], ['frozen_rows', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['get', 10, 0.009407337723, 0.009082652134, 0.043897133446, 0.008885397231, 4.80384521306, 7.7824561e-05, 1.000016200735, 5.045769292545, 0.000266193606, 1.000052758585, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795899425676, -0.007867962822, 0.998362126601, 5.039533064046, -0.005970034893, 0.998816761228, 0.034830430797, 0.000316352687, 1.009165902841], ['help', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['i', 13, 0.01222953904, 0.011807447775, 0.053857679465, 0.010901551842, 4.804094878619, 0.000327490121, 1.000068173601, 5.046018958105, 0.000515859165, 1.000102241373, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796662663451, -0.007104725048, 0.998521009767, 5.040871913673, -0.004631185267, 0.999082116258, 0.034926470588, 0.000412392477, 1.011948529412], ['int', 29, 0.027281279398, 0.02633969119, 0.098255015901, 0.019888197193, 4.804844324924, 0.001076936426, 1.000224185798, 5.04676840441, 0.00126530547, 1.000250778851, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.80959316578, 0.005825777282, 1.001212751745, 5.056922168562, 0.011419069623, 1.002263217245, 0.035447761194, 0.000933683083, 1.027052238806], ['isinstance', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['isolated', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['join', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['json', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['key', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['len', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['lengths', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['lines', 8, 0.007525870179, 0.007266121708, 0.036797056156, 0.007448241723, 4.803630059929, -0.000137328569, 0.999971412319, 5.045554139414, 5.1040475e-05, 1.000010116033, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795844363916, -0.007923024582, 0.998350664397, 5.039095870367, -0.006407228573, 0.998730111062, 0.034766697164, 0.000252619053, 1.007319304666], ['list', 12, 0.011288805268, 0.010899182561, 0.050618367585, 0.010245869556, 4.804019033117, 0.000251644618, 1.000052384847, 5.045943112602, 0.000440013663, 1.000087209076, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796327971901, -0.007439416597, 0.998451337045, 5.040345028533, -0.005158070407, 0.998977689577, 0.034894398531, 0.00038032042, 1.011019283747], ['main', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['max', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['max_saturation_pct', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['missed', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['missed_pick', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['missing', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['missing_events', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['name', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['ok', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['outcome', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['parser', 12, 0.011288805268, 0.010899182561, 0.050618367585, 0.010245869556, 4.804019033117, 0.000251644618, 1.000052384847, 5.045943112602, 0.000440013663, 1.000087209076, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796327971901, -0.007439416597, 0.998451337045, 5.040345028533, -0.005158070407, 0.998977689577, 0.034894398531, 0.00038032042, 1.011019283747], ['part', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['path', 19, 0.017873941675, 0.017257039055, 0.071932094623, 0.01456006769, 4.804451412358, 0.00068402386, 1.00014239321, 5.046375491843, 0.000872392904, 1.000172905038, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.800039844386, -0.003727544113, 0.999224037342, 5.045409091574, -9.4007366e-05, 0.999981368089, 0.035120147874, 0.000606069763, 1.017560073937], ['payload', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['pose', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['positive', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['previous', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['print', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['r', 35, 0.032925682032, 0.03178928247, 0.1123918919, 0.022749699733, 4.805018026316, 0.001250637817, 1.000260345207, 5.046942105801, 0.001439006861, 1.000285205823, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.817106843537, 0.013339455039, 1.002776873641, 5.065627863218, 0.020124764279, 1.003988653636, 0.03564727955, 0.001133201439, 1.032833020638], ['range', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['raw', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['reader', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['result', 11, 0.010348071496, 0.009990917348, 0.047300570236, 0.009574300707, 4.803936274275, 0.000168885777, 1.000035156943, 5.045860353761, 0.000357254821, 1.00007080658, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796071307648, -0.007696080851, 0.998397907261, 5.03989649394, -0.005606604999, 0.998888791685, 0.034862385321, 0.00034830721, 1.010091743119], ['results', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['results_dir', 8, 0.007525870179, 0.007266121708, 0.036797056156, 0.007448241723, 4.803630059929, -0.000137328569, 0.999971412319, 5.045554139414, 5.1040475e-05, 1.000010116033, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795844363916, -0.007923024582, 0.998350664397, 5.039095870367, -0.006407228573, 0.998730111062, 0.034766697164, 0.000252619053, 1.007319304666], ['row', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['row_number', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['rows', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['saturated', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['saturated_rows', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_bursts', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_max_run', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['saturation_pct', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['saturation_runs', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['seed', 14, 0.013170272813, 0.012715712988, 0.057024555675, 0.011542572129, 4.804164877818, 0.000397489319, 1.00008274533, 5.046088957303, 0.000585858364, 1.000116114955, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.79706968225, -0.006697706249, 0.998605738849, 5.041471450153, -0.004031648787, 0.999200942164, 0.034958601656, 0.000444523545, 1.012879484821], ['seeds', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['self', 14, 0.013170272813, 0.012715712988, 0.057024555675, 0.011542572129, 4.804164877818, 0.000397489319, 1.00008274533, 5.046088957303, 0.000585858364, 1.000116114955, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.79706968225, -0.006697706249, 0.998605738849, 5.041471450153, -0.004031648787, 0.999200942164, 0.034958601656, 0.000444523545, 1.012879484821], ['self_test', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['stale', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['stale_frozen_rows', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['stale_gap_factor', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['stale_gaps', 5, 0.004703668862, 0.004541326067, 0.025208901533, 0.005102636238, 4.803164469772, -0.000602918726, 0.999874490441, 5.045088549258, -0.000414549682, 0.999917837791, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796678419331, -0.007088969168, 0.998524289668, 5.039359125321, -0.006143973619, 0.998782287217, 0.034671532847, 0.000157454736, 1.004562043796], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['stale_rows', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['str', 26, 0.024459078081, 0.02361489555, 0.090761617919, 0.018371428046, 4.80474319909, 0.000975810591, 1.000203134439, 5.046667278575, 0.001164179636, 1.000230736086, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.806300137443, 0.002532748945, 1.000527242212, 5.053037705575, 0.007534606636, 1.001493331089, 0.035348837209, 0.000834759098, 1.024186046512], ['sum', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['taus', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['thresholds', 24, 0.022577610536, 0.021798365123, 0.085587128083, 0.017324038522, 4.804668935994, 0.000901547496, 1.000187675094, 5.04659301548, 0.00108991654, 1.000216017416, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.804296015687, 0.000528627188, 1.000110044293, 5.050640971798, 0.005137872859, 1.001018307344, 0.035283194058, 0.000769115947, 1.022284122563], ['times', 10, 0.009407337723, 0.009082652134, 0.043897133446, 0.008885397231, 4.80384521306, 7.7824561e-05, 1.000016200735, 5.045769292545, 0.000266193606, 1.000052758585, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795899425676, -0.007867962822, 0.998362126601, 5.039533064046, -0.005970034893, 0.998816761228, 0.034830430797, 0.000316352687, 1.009165902841], ['torque_cap', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['triage', 31, 0.029162746943, 0.028156221617, 0.103086320216, 0.02086612114, 4.804905987746, 0.001138599248, 1.000237022144, 5.046830067232, 0.001326968292, 1.000263000194, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.811966508294, 0.008199119795, 1.001706810329, 5.059691488895, 0.014188389955, 1.002812086263, 0.035514018692, 0.000999940581, 1.028971962617], ['triage_seed', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['tuple', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['type', 6, 0.005644402634, 0.005449591281, 0.029221585564, 0.005914859925, 4.803347519896, -0.000419868603, 0.999912595975, 5.045271599381, -0.000231499559, 0.999954117646, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.796254462169, -0.00751292633, 0.998436034528, 5.03912511642, -0.006377982519, 0.998735907521, 0.034703196347, 0.000189118236, 1.005479452055], ['unsorted', 3, 0.002822201317, 0.00272479564, 0.016566993668, 0.003353392536, 4.802625861033, -0.001141527465, 0.999762368289, 5.044549940519, -0.000953158421, 0.999811087536, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.798123482386, -0.005643906112, 0.998825108367, 5.040425243442, -0.005077855498, 0.998993587875, 0.034608378871, 9.430076e-05, 1.002732240437], ['v', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113], ['value', 7, 0.006585136406, 0.006357856494, 0.033076746571, 0.006695198736, 4.803499744418, -0.00026764408, 0.999944284546, 5.045423823903, -7.9275036e-05, 0.999984287982, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795983653083, -0.007783735415, 0.998379660215, 5.039044573881, -0.006458525058, 0.998719944289, 0.034734917733, 0.000220839622, 1.006398537477], ['verified', 9, 0.008466603951, 0.008174386921, 0.04039946586, 0.008177420116, 4.803743994086, -2.3394413e-05, 0.999995129986, 5.045668073571, 0.000164974632, 1.00003269736, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.795820455441, -0.007946933057, 0.998345687371, 5.039262867474, -0.006240231465, 0.998763209269, 0.034798534799, 0.000284456688, 1.008241758242], ['warn_only', 4, 0.003762935089, 0.003633060854, 0.021006795926, 0.00425207096, 4.802934768373, -0.000832620125, 0.999826673513, 5.044858847858, -0.000644251081, 0.999872311825, 0.034545454545, 3.1376435e-05, 1.000909090909, 4.797286014837, -0.006481373661, 0.998650772792, 5.039777090034, -0.005726008906, 0.998865126273, 0.034639927074, 0.000125848963, 1.003646308113]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.006265349037, -0.006697706249, -0.007946933057, 0.013339455039], [-0.00044095052, -0.000602918726, -0.001141527465, 0.001250637817]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['thresholds'], ['int', 'r', 'str', 'triage']])
        self.assertEqual(self.band_counts, [124, 0, 0, 0, 1, 4])
        self.assertEqual(self.top_elig, [['r', 35, 0.013339455039, 0.001250637817], ['triage', 31, 0.008199119795, 0.001138599248], ['int', 29, 0.005825777282, 0.001076936426], ['str', 26, 0.002532748945, 0.000975810591], ['thresholds', 24, 0.000528627188, 0.000901547496], ['anomalies', 22, -0.001309858185, 0.000820672787], ['float', 20, -0.002969563642, 0.000731892864], ['path', 19, -0.003727544113, 0.00068402386], ['DataError', 16, -0.005685517133, 0.000523130748], ['append', 15, -0.006223232942, 0.000462479714]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005643906112, -0.001141527465], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005643906112, -0.001141527465], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005643906112, -0.001141527465], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005643906112, -0.001141527465], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005643906112, -0.001141527465], ['DEFAULT_TORQUE_CAP', 3, -0.005643906112, -0.001141527465], ['TORQUE_COLUMNS', 3, -0.005643906112, -0.001141527465], ['_runs', 3, -0.005643906112, -0.001141527465], ['bad', 3, -0.005643906112, -0.001141527465], ['beside_script', 3, -0.005643906112, -0.001141527465]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-witten-bell" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

