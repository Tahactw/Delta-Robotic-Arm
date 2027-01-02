"""Identifier-witten-bell parity for hw_interface_check.py (Issue #6229, static, no sim).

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


class TestHwInterfaceCheckIdentWittenBell(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.074074074074, 0.925925925926, 3.56716931091, 5.146337474861, 1.549201947743, 35.41619887839, 0.874834225309, 0.125165774691, 0.510368132996, -0.208412503737, -0.055200102651, -0.690209035837, 0.944799897349, 3.965338081849, 52.738096169097, 0.972483548318, 0.112199362057, 0.189756267203, 1.050258814805, 0.39816877094, 1.111620373533, 3.759961139461, 4.062000950121, 3.965338081849, 0.00462962963, 0.074074074074, 0.015693659761, 0.074074074074, 0.012925872864, -0.071260223274, 0.076961041136, 0.00071242642, 0.001255492781, 0.005925925926, 0.074074074074, 0.92, 0.08, -0.005925925926, 0.925925925926, 4.077537443906], [['c', 0.01, 0.000799360512, 3.773362804573, 3.781279900682, 43.526189072187, 0.206193493664, 1.057803113812, 0.0, 0.0], ['c', 0.03, 0.002394253791, 3.768933498849, 3.790020344152, 43.333824608773, 0.201764187939, 1.056561427382, -0.004429305724, 0.998826164895], ['c', 0.1, 0.007936507937, 3.753521809817, 3.813909671953, 42.671097171472, 0.186352498907, 1.052241001944, -0.015411689032, 0.995910862042], ['c', 0.3, 0.0234375, 3.71025228639, 3.863205568363, 40.864114686615, 0.143082975481, 1.040111069313, -0.043269523427, 0.988472286663], ['c', 1.0, 0.074074074074, 3.56716931091, 3.965338081849, 35.41619887839, 0.0, 1.0, -0.143082975481, 0.961435782681], ['c', 3.0, 0.193548387097, 3.218300963115, 4.072781567792, 24.985632586216, -0.348868347794, 0.902200227299, -0.348868347794, 0.902200227299], ['c', 10.0, 0.444444444444, 2.424093599749, 4.016768683507, 11.291989717034, -1.143075711161, 0.679556642387, -0.794207363366, 0.753221537554], ['c', 30.0, 0.705882352941, 1.470399190079, 3.673384189967, 4.350971659159, -2.096770120831, 0.412203364046, -0.95369440967, 0.606576903726], ['c', 100.0, 0.888888888889, 0.663645154665, 3.232864495017, 1.941857821278, -2.903524156245, 0.186042516299, -0.806754035414, 0.451336724845], ['fixed-R', 0.001, 0.001, 3.772805732665, 3.782486076666, 43.501948607448, 0.205636421755, 1.057646947434, 0.0, 0.0], ['fixed-R', 0.01, 0.01, 3.747775828995, 3.821553418077, 42.426612938984, 0.180606518085, 1.050630206291, -0.02502990367, 0.993365705673], ['fixed-R', 0.05, 0.05, 3.635531353582, 3.923947403372, 37.921997533936, 0.068362042673, 1.01916422707, -0.112244475413, 0.970050376401], ['fixed-R', 0.1, 0.1, 3.492848097274, 4.000365478797, 32.879458375039, -0.074321213636, 0.979165212762, -0.142683256308, 0.960753121777], ['fixed-R', 0.25, 0.25, 3.047447915324, 4.087168686163, 21.061524980699, -0.519721395586, 0.854304253516, -0.44540018195, 0.872482235257], ['fixed-R', 0.5, 0.5, 2.234364497603, 3.967232449003, 9.340544027528, -1.332804813307, 0.626369062654, -0.81308341772, 0.73319202155]], [['split-1-unseen', 3.759961139461, 0.192791828551, 1.054046167072], ['split-V-unseen', 4.062000950121, 0.494831639211, 1.138718293437], ['split-max(V1,1)-unseen', 3.965338081849, 0.39816877094, 1.111620373533], ['split-V1-unseen-full', 3.965338081849, 0.39816877094, 1.111620373533], ['V1+1-R-only', 3.554987835612, -0.012181475298, 0.996585114348], ['max(V1-1,0)-R-only', 3.579444163931, 0.012274853021, 1.003441062633], ['half-N-R-only', 3.382760189452, -0.184409121457, 0.948303793461], ['double-N-R-only', 3.668079353653, 0.100910042744, 1.028288548692], ['R=V1/N-capped', 3.550246349698, -0.016922961211, 0.995255913096], ['R=V2/(N+V2)', 3.591813516935, 0.024644206025, 1.006908616855], ['R=(V1+V2)/(N+V1+V2)', 3.404646745236, -0.162522565674, 0.954439346297], ['absolute-discount-0.5-renorm', 3.661019353069, 0.093850042159, 1.026309388195], ['jelinek-mercer', 3.817720063833, 0.250550752924, 1.070237976134]], [['V1+1-add-hapax', 3.567598152478, 0.000428841569, 1.000120219012, 3.987489969301, 0.022151887452, 1.005586380529, 0.077981651376, 0.003907577302, 1.052752293578], ['max(V1-1,0)-remove-hapax', 3.566738862659, -0.000430448251, 0.99987933058, 3.942858676796, -0.022479405053, 0.994331024344, 0.070093457944, -0.00398061613, 0.946261682243]], [3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [0.078705914996, 0.220692161197, 0.160770517117, 0.089443402222, 0.35456621903, 0.353412503737, 0.341028757044, 0.378371817989, 0.382113901632, 0.411621796947, 0.407873268682, -0.075500026083, 1.022063969533, 1.061867587984, 1.045069494354, 1.025074055764, 1.099397081587, 1.099073655589, 1.095602066322, 1.106070608096, 1.107119642587, 1.115391718495, 1.114340877355, 0.97883475117, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, 1.285837318343, 3.605500510941, 2.626546309878, 1.46125820992, 5.792632946021, 5.773784423908, 5.571468198505, 6.181550697988, 6.242686011609, 6.724763540136, 6.663522939185, -1.233461946015, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 32.726658264467, 31.58380112161, 39.50380112161, 41.553449362816, 31.942532943859, 28.714235904219, 35.9928295979, 73.867251825835, 39.850256270701, 24.58380112161, 24.58380112161, -24.46932726096, -31.244268869389, -35.12119887839, 1.924059026686, 1.891789692905, 2.115416176006, 2.173289361332, 1.901918725201, 1.810765604824, 2.016281553012, 3.085691129064, 2.125198568247, 1.694140023497, 1.694140023497, 0.309092222319, 0.117797226725, 0.008329521782], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.074074074074, 0.111620373533, 0.111620373533], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.12962962963, 0.170146938356, 0.281767311889], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.125, 0.149862038576, 0.431629350465], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.166666666667, 0.186374858181, 0.618004208646], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.023148148148, 0.024437369266, 0.642441577912], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.083333333333, 0.08371528015, 0.726156858062], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.064814814815, 0.062310994865, 0.788467852927], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.074074074074, 0.068439718687, 0.856907571614], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.041666666667, 0.037121565605, 0.894029137219], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.894029137219], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.143518518519, 0.105970862781, 1.0], ['unseen', 16, 0.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.074074074074, 0.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['__file__', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['append', 9, 0.045, 0.041666666667, 0.139549175515, 0.036960972471, 3.569066725952, 0.001897415042, 1.000531910565, 3.968742114092, 0.003404032242, 1.000858446915, 0.074418604651, 0.000344530577, 1.004651162791, 3.544817392895, -0.022351918014, 0.993733990157, 3.957008217496, -0.008329864354, 0.997899330604, 0.07729468599, 0.003220611916, 1.04347826087], ['args', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['argv', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['check', 5, 0.025, 0.023148148148, 0.092221986353, 0.024425900664, 3.566101717836, -0.001067593074, 0.999700717017, 3.965777105976, 0.000439024127, 1.000110715434, 0.074418604651, 0.000344530577, 1.004651162791, 3.540817133695, -0.026352177215, 0.992612580195, 3.946645238603, -0.018692843246, 0.995285939595, 0.075829383886, 0.001755309812, 1.023696682464], ['cols', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['contract', 6, 0.03, 0.027777777778, 0.10519673692, 0.027862391039, 3.56703825335, -0.00013105756, 0.999963260068, 3.96671364149, 0.001375559641, 1.00034689593, 0.074418604651, 0.000344530577, 1.004651162791, 3.540677654258, -0.026491656652, 0.992573479321, 3.948076323265, -0.017261758584, 0.995646838119, 0.07619047619, 0.002116402116, 1.028571428571], ['errors', 15, 0.075, 0.069444444444, 0.194270037408, 0.051454331265, 3.571552593577, 0.004383282667, 1.001228784587, 3.971227981716, 0.005889899867, 1.001485346204, 0.074418604651, 0.000344530577, 1.004651162791, 3.568084828991, 0.000915518081, 1.000256651143, 3.990238453513, 0.024900371664, 1.006279507863, 0.07960199005, 0.005527915976, 1.074626865672], ['freeze', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['get', 16, 0.08, 0.074074074074, 0.202058291545, 0.053517127019, 3.571862901192, 0.004693590283, 1.001315774463, 3.971538289332, 0.006200207483, 1.001563601225, 0.074418604651, 0.000344530577, 1.004651162791, 3.573523523102, 0.006354212192, 1.001781303784, 3.997388912425, 0.032050830576, 1.008082748536, 0.08, 0.005925925926, 1.08], ['good', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['i', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['isinstance', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['items', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['json', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['key', 8, 0.04, 0.037037037037, 0.128755032995, 0.034102037597, 3.56848380701, 0.0013144961, 1.000368498377, 3.96815919515, 0.0028211133, 1.000711443323, 0.074418604651, 0.000344530577, 1.004651162791, 3.542767948345, -0.024401362565, 0.993159460503, 3.95334780063, -0.01199028122, 0.996976227254, 0.076923076923, 0.002849002849, 1.038461538462], ['limits', 7, 0.035, 0.032407407407, 0.117334252612, 0.031077131518, 3.567817076489, 0.000647765579, 1.000181590926, 3.967492464628, 0.002154382779, 1.000543303682, 0.074418604651, 0.000344530577, 1.004651162791, 3.541362542068, -0.025806768841, 0.992765476883, 3.950345068534, -0.014993013315, 0.99621898234, 0.076555023923, 0.002480949849, 1.033492822967], ['missing', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['parent', 6, 0.03, 0.027777777778, 0.10519673692, 0.027862391039, 3.56703825335, -0.00013105756, 0.999963260068, 3.96671364149, 0.001375559641, 1.00034689593, 0.074418604651, 0.000344530577, 1.004651162791, 3.540677654258, -0.026491656652, 0.992573479321, 3.948076323265, -0.017261758584, 0.995646838119, 0.07619047619, 0.002116402116, 1.028571428571], ['path', 8, 0.04, 0.037037037037, 0.128755032995, 0.034102037597, 3.56848380701, 0.0013144961, 1.000368498377, 3.96815919515, 0.0028211133, 1.000711443323, 0.074418604651, 0.000344530577, 1.004651162791, 3.542767948345, -0.024401362565, 0.993159460503, 3.95334780063, -0.01199028122, 0.996976227254, 0.076923076923, 0.002849002849, 1.038461538462], ['print', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['resolve', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['suction', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['sys', 3, 0.015, 0.013888888889, 0.062995576168, 0.016684998302, 3.563346045218, -0.003823265691, 0.998928207394, 3.963021433358, -0.002316648491, 0.99941577529, 0.074418604651, 0.000344530577, 1.004651162791, 3.54424076587, -0.022928545039, 0.993572341809, 3.946966937943, -0.018371143907, 0.995367067441, 0.075117370892, 0.001043296818, 1.014084507042], ['v', 7, 0.035, 0.032407407407, 0.117334252612, 0.031077131518, 3.567817076489, 0.000647765579, 1.000181590926, 3.967492464628, 0.002154382779, 1.000543303682, 0.074418604651, 0.000344530577, 1.004651162791, 3.541362542068, -0.025806768841, 0.992765476883, 3.950345068534, -0.014993013315, 0.99621898234, 0.076555023923, 0.002480949849, 1.033492822967], ['walk', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528], ['want', 6, 0.03, 0.027777777778, 0.10519673692, 0.027862391039, 3.56703825335, -0.00013105756, 0.999963260068, 3.96671364149, 0.001375559641, 1.00034689593, 0.074418604651, 0.000344530577, 1.004651162791, 3.540677654258, -0.026491656652, 0.992573479321, 3.948076323265, -0.017261758584, 0.995646838119, 0.07619047619, 0.002116402116, 1.028571428571], ['x', 4, 0.02, 0.018518518519, 0.078240460109, 0.020722755843, 3.564926501375, -0.002242809535, 0.999371263503, 3.964601889514, -0.000736192335, 0.99981434311, 0.074418604651, 0.000344530577, 1.004651162791, 3.54192913632, -0.02524017459, 0.9929243127, 3.946199798559, -0.01913828329, 0.99517360616, 0.075471698113, 0.001397624039, 1.018867924528]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.022580830151, -0.02524017459, -0.026491656652, 0.006354212192], [-0.001419194188, -0.002242809535, -0.003823265691, 0.004693590283]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], ['errors'], ['get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['get', 16, 0.006354212192, 0.004693590283], ['errors', 15, 0.000915518081, 0.004383282667], ['append', 9, -0.022351918014, 0.001897415042], ['key', 8, -0.024401362565, 0.0013144961], ['path', 8, -0.024401362565, 0.0013144961], ['limits', 7, -0.025806768841, 0.000647765579], ['v', 7, -0.025806768841, 0.000647765579], ['contract', 6, -0.026491656652, -0.00013105756], ['parent', 6, -0.026491656652, -0.00013105756], ['want', 6, -0.026491656652, -0.00013105756]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.022928545039, -0.003823265691], ['cols', 3, -0.022928545039, -0.003823265691], ['freeze', 3, -0.022928545039, -0.003823265691], ['isinstance', 3, -0.022928545039, -0.003823265691], ['items', 3, -0.022928545039, -0.003823265691], ['json', 3, -0.022928545039, -0.003823265691], ['missing', 3, -0.022928545039, -0.003823265691], ['resolve', 3, -0.022928545039, -0.003823265691], ['sys', 3, -0.022928545039, -0.003823265691], ['Path', 4, -0.02524017459, -0.002242809535]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-witten-bell" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

