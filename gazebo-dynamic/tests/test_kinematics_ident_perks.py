"""Identifier-perks parity for kinematics.py (Issue #6200, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Digamma psi via recurrence to x>=10 plus asymptotic
psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6); trigamma psi1 via
recurrence to x>=10 plus psi1(x)=1/x+1/(2x^2)+1/(6x^3)-1/(30x^5)+1/(42x^7).
Plugin H=-sum p_i ln p_i (nats). Primary Perks prior a0=1/V per type (total concentration V*a0=1); A0=N+V*a0=N+1; q_i=(f_i+a0)/A0;
H_pk=psi(A0+1)-sum q_i psi(f_i+a0+1) (posterior expected entropy under
symmetric Dirichlet(1/V)); Hq=-sum q_i ln q_i.
Var_pk=max(0,sum q_i(psi(f_i+a0+1)-psi(A0+1))^2-psi1(A0+1)
+sum q_i psi1(f_i+a0+1)-(sum q_i psi1(f_i+a0+1))^2
/(1+sum q_i psi1(f_i+a0+1))) pinned exactly as written; sd_pk=sqrt(Var_pk).
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,a0,A0,H_pk,H_pk/ln2,H_pk/ln10,exp(H_pk),H_pk/lnV,
redundancy,gap lnV-H_pk,correction H_pk-H,(H_pk-H)/H,
(H_pk-H)/(lnV-H),H_pk/H,lnV,Hq,Jensen gap Hq-H_pk,q min,q max,q mean,
prior mass share V*a0/A0,data mass share N/A0,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,Var_pk,sd_pk,CV sd_pk/H_pk,
H_pk-sd,H_pk+sd,H_pk-2sd,H_pk+2sd,H_pk-3sd,H_pk+3sd,(lnV-H_pk)/sd_pk].
grids rows [grid,a,A,H(a),Hq(a),Jensen gap,exp(H(a)),prior mass
share V*a/A,H(a)-H_pk,H(a)/H_pk,successive diff,successive ratio]
(first row of each grid successive 0.0/0.0): fixed a
0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10 (a=0.5 Jeffreys,
a=1 Laplace) plus a=c/V c in 0.01,0.03,0.1,0.3,1,3,10,30,100
(c=1 Perks primary a=1/V) plus a=m/sqrt(N) m in 0.01,0.03,0.1,0.3,1,3,10,30,100
(m=1 Wolpert-Wolf a=1/sqrt(N)).
variants/sens rows [label,H_variant,H_variant-H_pk,H_variant/H_pk]:
V+1 and max(V-1,1) in a0=1/V and A0 only (a0'=1/(V+1) resp
1/max(V-1,1), A0'=N+V*a0', q_i=(f_i+a0')/A0'), N halved/doubled in
A0 only, a0=1, a0=1/2, a0=1/sqrt(N), a0=1/N, a0=1/(2V), a0=2/V,
uniform-target shrinkage q_i'=(1-lambda)p_i+lambda/V
lambda=V*a0/A0=1/(N+1) entropy.
sens: V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax
type (N,V,spectrum,a0=1/V rebuilt; no-op removal if V_1==0), delta/ratio.
comparators [Laplace H_l (a0=1 in same Dirichlet
expected-entropy form), Jeffreys H_j (a0=1/2 in same Dirichlet
expected-entropy form), Wolpert-Wolf H_ww (beta0=1/sqrt(N) in same
Dirichlet expected-entropy form), NSB H_nsb (alpha grid 10^(-3+0.25j) j=0..16 log-uniform,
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
pairs_vs: entropy comparators [H_l,H_j,H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,
Renyi-2] diffs then ratios vs H_pk, diffs then ratios vs H,
(comp-H_pk)/sd_pk,(comp-H_pk)/sd_b,(comp-H)/sd_pk,(comp-H)/sd_b;
richness comparators diffs then ratios vs exp(H_pk).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,posterior-mean mass share V_k(k+a0)/A0
(f_i>10 sum q_i),expected-entropy contribution share
V_k((k+a0)/A0)(psi(A0+1)-psi(k+a0+1))/H_pk (f_i>10 per type),
cumulative], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_pk,delta,ratio,loo sd_pk,delta,ratio,lot H_pk,delta,ratio,
lot sd_pk,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_pk delta,
loo H_pk delta; lot H_pk delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_pk delta.
Zero identifier-perks anchors in repo Markdown (code search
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
    def psi1(x):
        if x<=0: return 0.0
        acc=0.0
        while x<10:
            acc+=1.0/(x*x); x+=1.0
        inv=1.0/x; inv2=inv*inv
        return acc+inv+0.5*inv2+inv2*inv/6.0-inv2*inv2*inv/30.0+inv2*inv2*inv2*inv/42.0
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
        ps=[f/N for f in fr.values()]; H=entropy_p(ps); t=1.0/V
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
    def ww(fr,beta=None,A_override=None):
        fs=list(fr.values()); N=sum(fs); V=len(fs)
        if N<=0 or V==0:
            return {"beta":0.0,"A":0.0,"H":0.0,"Hq":0.0,"sd":0.0,"var":0.0,"qs":[]}
        b=(1.0/V if V>0 else 0.0) if beta is None else beta
        A=N+V*b if A_override is None else A_override
        if A<=0:
            return {"beta":b,"A":A,"H":0.0,"Hq":0.0,"sd":0.0,"var":0.0,"qs":[]}
        qs=[(f+b)/A for f in fs]
        H=psi(A+1)-sum(qi*psi(f+b+1) for qi,f in zip(qs,fs))
        Hq=entropy_p(qs)
        t1=sum(qi*psi1(f+b+1) for qi,f in zip(qs,fs))
        var=max(0.0,sum(qi*(psi(f+b+1)-psi(A+1))**2 for qi,f in zip(qs,fs))
                -psi1(A+1)+t1-(t1*t1)/(1+t1))
        return {"beta":b,"A":A,"H":H,"Hq":Hq,"sd":math.sqrt(var),"var":var,"qs":qs}
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    prim=ww(freq); a0=prim["beta"]; A0=prim["A"]; Hww=prim["H"]; sd_pk=prim["sd"]
    qmap={v:(f+a0)/A0 if A0>0 else 0.0 for v,f in freq.items()}
    qs=list(qmap.values())
    def kl(aa,bb):
        return sum(a*math.log(a/b) for a,b in zip(aa,bb) if a>0 and b>0)
    pv=[ps[v] for v in freq]; qv=[qmap[v] for v in freq]
    mv=[(a+b)/2 for a,b in zip(pv,qv)]
    js=0.5*kl(pv,mv)+0.5*kl(qv,mv)
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(a0),r(A0),r(Hww),r(div(Hww,math.log(2))),r(div(Hww,math.log(10))),
          r(math.exp(Hww)),r(div(Hww,lnV)),
          r(1-div(Hww,lnV)) if lnV>0 else 0.0,r(lnV-Hww),r(Hww-H),
          r(div(Hww-H,H)),r(div(Hww-H,lnV-H)),r(div(Hww,H)),r(lnV),
          r(prim["Hq"]),r(prim["Hq"]-Hww),
          r(min(qs)) if qs else 0.0,r(max(qs)) if qs else 0.0,r(mean(qs)),
          r(div(n*a0,A0)),r(div(total,A0)),
          r(sum(abs(a-b) for a,b in zip(qv,pv))),
          r(math.sqrt(sum((a-b)**2 for a,b in zip(qv,pv)))),
          r(kl(qv,pv)),r(kl(pv,qv)),r(js),
          r(prim["var"]),r(sd_pk),r(div(sd_pk,Hww)),
          r(Hww-sd_pk),r(Hww+sd_pk),r(Hww-2*sd_pk),r(Hww+2*sd_pk),
          r(Hww-3*sd_pk),r(Hww+3*sd_pk),r(div(lnV-Hww,sd_pk))]
    def grid_rows(label,betas):
        rows=[]; prev=None
        for b in betas:
            res=ww(freq,beta=b)
            rows.append([label,r(b),r(res["A"]),r(res["H"]),r(res["Hq"]),
                         r(res["Hq"]-res["H"]),r(math.exp(res["H"])),r(div(n*b,res["A"])),
                         r(res["H"]-Hww),r(div(res["H"],Hww)),
                         r(res["H"]-prev) if prev is not None else 0.0,
                         r(div(res["H"],prev)) if prev else 0.0])
            prev=res["H"]
        return rows
    grids=(grid_rows("fixed-a",[0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10])
           +grid_rows("c/V",[div(c,n) for c in [0.01,0.03,0.1,0.3,1,3,10,30,100]])
           +grid_rows("m/sqrt(N)",[m/math.sqrt(total) if total>0 else 0.0 for m in [0.01,0.03,0.1,0.3,1,3,10,30,100]]))
    def vrow(label,Hx):
        return [label,r(Hx),r(Hx-Hww),r(div(Hx,Hww))]
    variants=[]
    variants.append(vrow("V+1-a0-A0-only",ww(freq,beta=div(1,n+1),A_override=total+n*div(1,n+1))["H"]))
    variants.append(vrow("max(V-1,1)-a0-A0-only",ww(freq,beta=div(1,max(n-1,1)),A_override=total+n*div(1,max(n-1,1)))["H"]))
    variants.append(vrow("half-N-A-only",ww(freq,beta=a0,A_override=total/2+n*a0)["H"]))
    variants.append(vrow("double-N-A-only",ww(freq,beta=a0,A_override=2*total+n*a0)["H"]))
    variants.append(vrow("a0=1",ww(freq,beta=1.0)["H"]))
    variants.append(vrow("a0=1/2",ww(freq,beta=0.5)["H"]))
    variants.append(vrow("a0=1/sqrt(N)",ww(freq,beta=div(1,math.sqrt(total)) if total>0 else 0.0)["H"]))
    variants.append(vrow("a0=1/N",ww(freq,beta=div(1,total))["H"]))
    variants.append(vrow("a0=1/(2V)",ww(freq,beta=div(1,2*n))["H"]))
    variants.append(vrow("a0=2/V",ww(freq,beta=div(2,n))["H"]))
    lam=div(n*a0,A0)
    variants.append(vrow("uniform-shrinkage",entropy_p([(1-lam)*p+lam/n if n>0 else 0.0 for p in pv])))
    sens=[]
    fr_add=dict(freq); fr_add["\x00a3_hapax"]=1
    sens.append(vrow("V1+1-add-hapax",ww(fr_add)["H"]))
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        fr_rm={x:fx for x,fx in freq.items() if x!=hap}
    else:
        fr_rm=dict(freq)
    sens.append(vrow("max(V1-1,0)-remove-hapax",ww(fr_rm)["H"]))
    def richness(V,V1x,V2x,fr,N):
        C=1-div(V1x,N) if N>0 else 0.0
        Sc=V+(V1x*V1x/(2*V2x) if V2x>0 else V1x*(V1x-1)/2)
        Sbc=V+V1x*(V1x-1)/(2*(V2x+1))
        jack1=V+V1x*(N-1)/N if N>0 else float(V)
        jack2=V+V1x*(2*N-3)/N-V2x*(N-2)**2/(N*(N-1)) if N>1 else float(V)
        boot=V+sum((1-div(f,N))**N for f in fr.values()) if N>0 else float(V)
        GT=div(V,C) if C>0 else float(V)
        lamz=div(2*V2x,V1x); qz=1-math.exp(-lamz) if lamz>0 else 0.0
        Sz=V/qz if qz>0 else float(V)
        Vkx=vk_of(fr)
        A10=sum(k*Vkx[k] for k in range(1,11)); B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
        Scb=V+(A10*A10/B10 if B10>0 else 0.0)
        P=sum(f*(f-1) for f in fr.values())
        if C<=0: Scl=float(V)
        else:
            g2raw=(V/C)*P/(N*(N-1))-1 if N>1 else 0.0
            Scl=V/C+N*(1-C)/C*max(g2raw,0.0)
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
        M2=Acoef=Var=sd_b=0.0
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(S2) if S2>0 else 0.0
    Hl_comp=ww(freq,beta=1.0)["H"]
    Hj_comp=ww(freq,beta=0.5)["H"]
    Hww_comp=ww(freq,beta=div(1,math.sqrt(total)) if total>0 else 0.0)["H"]
    ent_comp=[Hl_comp,Hj_comp,Hww_comp,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hl_comp),r(Hj_comp),r(Hww_comp),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hww)
    pairs_vs=([r(x-Hww) for x in ent_comp]+[r(div(x,Hww)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hww,sd_pk)) for x in ent_comp]
              +[r(div(x-Hww,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_pk)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*div(k+a0,A0)
        eterm=v*div(k+a0,A0)*(psi(A0+1)-psi(k+a0+1)) if A0>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hww)),r(div(cum[3],Hww))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum(div(f+a0,A0) for f in gt) if A0>0 else 0.0
    eterm_gt=sum(div(f+a0,A0)*(psi(A0+1)-psi(f+a0+1)) for f in gt) if A0>0 else 0.0
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hww)),
                     r(div(cum[3]+eterm_gt,Hww))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=ww(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=ww(lot_fr)
        per_id.append([v,f,r(p),r(qmap[v]),r(term),r(div(term,H)),
                       r(loo["H"]),r(loo["H"]-Hww),r(div(loo["H"],Hww)),
                       r(loo["sd"]),r(loo["sd"]-sd_pk),r(div(loo["sd"],sd_pk)),
                       r(lot["H"]),r(lot["H"]-Hww),r(div(lot["H"],Hww)),
                       r(lot["sd"]),r(lot["sd"]-sd_pk),r(div(lot["sd"],sd_pk))])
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


class TestKinematicsIdentPerks(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.01724137931, 202.0, 3.583437591948, 5.169807643238, 1.556267172428, 35.997071644806, 0.882523799162, 0.117476200838, 0.477005418599, -0.127087889494, -0.034250644587, -0.363193835471, 0.965749355413, 4.060443010546, 3.713695964948, 0.130258373, 0.005035848412, 0.12879822465, 0.01724137931, 0.00495049505, 0.99504950495, 0.00295636872, 0.000711455592, 7.974845e-06, 7.958662e-06, 1.991681e-06, 13.689160589647, 3.69988656443, 1.032496442172, -0.116448972482, 7.283324156377, -3.816335536912, 10.983210720807, -7.516222101341, 14.683097285237, 0.128924336001], [['fixed-a', 0.001, 201.058, 3.5799459696, 3.710710668617, 0.130764699017, 35.871602637665, 0.000288473973, -0.003491622348, 0.999025622113, 0.0, 0.0], ['fixed-a', 0.01, 201.58, 3.581886312881, 3.712370132079, 0.130483819198, 35.941273431597, 0.00287726957, -0.001551279067, 0.999567097507, 0.001940343281, 1.00054200351], ['fixed-a', 0.05, 203.9, 3.590346819909, 3.71959154154, 0.12924472163, 36.246644804851, 0.014222658166, 0.006909227962, 1.001928100542, 0.008460507028, 1.002362025561], ['fixed-a', 0.1, 206.8, 3.60056127508, 3.728279026861, 0.127717751781, 36.618781886502, 0.028046421663, 0.017123683133, 1.004778563235, 0.010214455171, 1.002844977291], ['fixed-a', 0.25, 215.5, 3.628997656105, 3.752287252783, 0.123289596678, 37.675034344269, 0.067285382831, 0.045560064157, 1.012714066588, 0.028436381025, 1.007897763391], ['fixed-a', 0.5, 230.0, 3.670093946326, 3.78652409231, 0.116430145984, 39.25559360589, 0.126086956522, 0.086656354379, 1.024182465065, 0.041096290221, 1.011324419059], ['fixed-a', 1.0, 259.0, 3.734540874842, 3.839087070877, 0.104546196035, 41.868798130984, 0.223938223938, 0.151103282894, 1.042167131146, 0.064446928516, 1.017560021476], ['fixed-a', 2.0, 317.0, 3.819465442118, 3.906001417383, 0.086535975265, 45.57983674642, 0.365930599369, 0.23602785017, 1.065866320848, 0.084924567276, 1.022740296631], ['fixed-a', 5.0, 491.0, 3.93281563544, 3.98958860074, 0.0567729653, 51.050515139427, 0.590631364562, 0.349378043492, 1.0974980126, 0.113350193322, 1.029676978373], ['fixed-a', 10.0, 781.0, 3.993761039239, 4.029773601732, 0.036012562493, 54.258574717495, 0.742637644046, 0.410323447291, 1.114505537424, 0.060945403799, 1.015496633824], ['c/V', 0.000172413793, 201.01, 3.579766856996, 3.710557421762, 0.130790564765, 35.865178156885, 4.9748769e-05, -0.003670734951, 0.998975638655, 0.0, 0.0], ['c/V', 0.000517241379, 201.03, 3.579841501426, 3.710621288027, 0.130779786601, 35.86785539259, 0.000149231458, -0.003596090521, 0.998996469053, 7.464443e-05, 1.000020851757], ['c/V', 0.001724137931, 201.1, 3.580102597467, 3.710844669148, 0.130742071681, 35.877221570295, 0.000497265042, -0.003334994481, 0.999069330944, 0.00026109604, 1.000072935084], ['c/V', 0.005172413793, 201.3, 3.580847221907, 3.711481611009, 0.130634389102, 35.903946575139, 0.001490312966, -0.002590370041, 0.999277127067, 0.00074462444, 1.000207989693], ['c/V', 0.01724137931, 202.0, 3.583437591948, 3.713695964948, 0.130258373, 35.997071644806, 0.00495049505, 0.0, 1.0, 0.002590370041, 1.000723395856], ['c/V', 0.051724137931, 204.0, 3.590705618968, 3.719897276733, 0.129191657765, 36.259652400303, 0.014705882353, 0.00726802702, 1.002028227598, 0.00726802702, 1.002028227598], ['c/V', 0.172413793103, 211.0, 3.614684426887, 3.740235396784, 0.125550969897, 37.139623809445, 0.047393364929, 0.031246834939, 1.008719793254, 0.023978807919, 1.006678021109], ['c/V', 0.51724137931, 231.0, 3.672676541878, 3.788657316706, 0.115980774828, 39.35710595355, 0.12987012987, 0.08923894993, 1.024903168435, 0.057992114991, 1.016043479359], ['c/V', 1.724137931034, 301.0, 3.800224477958, 3.891102823028, 0.09087834507, 44.711220050267, 0.332225913621, 0.216786886011, 1.06049690568, 0.12754793608, 1.034728878143], ['m/sqrt(N)', 0.000705345616, 201.04091004572, 3.579882211594, 3.710656119145, 0.130773907551, 35.869315608733, 0.000203491149, -0.003555380353, 0.999007829699, 0.0, 0.0], ['m/sqrt(N)', 0.002116036848, 201.122730137159, 3.580187326281, 3.710917154212, 0.130729827932, 35.880261533499, 0.000610225095, -0.003250265667, 0.999092975506, 0.000305114686, 1.00008523037], ['m/sqrt(N)', 0.007053456159, 201.409100457198, 3.581252566385, 3.711828260936, 0.130575694552, 35.918502991584, 0.002031191521, -0.002185025563, 0.999390243165, 0.001065240104, 1.000297537533], ['m/sqrt(N)', 0.021160368476, 202.227301371594, 3.584273474696, 3.714410043351, 0.130136568655, 36.027173555056, 0.006068920286, 0.000835882748, 1.000233262817, 0.003020908311, 1.000843534002], ['m/sqrt(N)', 0.070534561586, 205.09100457198, 3.594589280405, 3.723203896868, 0.128614616463, 36.400746417408, 0.019947264779, 0.011151688457, 1.003112008559, 0.010315805709, 1.002878074394], ['m/sqrt(N)', 0.211603684758, 213.27301371594, 3.622015937243, 3.746416806387, 0.124400869144, 37.412913936594, 0.057546022828, 0.038578345295, 1.010765736616, 0.027426656838, 1.007629983483], ['m/sqrt(N)', 0.705345615859, 241.910045719799, 3.699032223971, 3.810300942254, 0.111268718284, 40.408179363626, 0.169112636881, 0.115594632023, 1.032258028515, 0.077016286728, 1.021263375993], ['m/sqrt(N)', 2.116036847576, 323.730137159396, 3.826834638177, 3.911662321399, 0.084827683222, 45.916964153064, 0.379112486209, 0.243397046229, 1.067922780845, 0.127802414206, 1.034550230024], ['m/sqrt(N)', 7.053456158586, 610.100457197987, 3.966556592798, 4.012468448299, 0.045911855501, 52.802397284568, 0.670546059049, 0.383119000851, 1.106913819767, 0.139721954622, 1.036511103257]], [['V+1-a0-A0-only', 3.583375160081, -6.2431866e-05, 0.99998257766], ['max(V-1,1)-a0-A0-only', 3.583502199373, 6.4607425e-05, 1.000018029455], ['half-N-A-only', 1.187387963295, -2.396049628653, 0.331354441881], ['double-N-A-only', 5.134382032062, 1.550944440114, 1.432809111452], ['a0=1', 3.734540874842, 0.151103282894, 1.042167131146], ['a0=1/2', 3.670093946326, 0.086656354379, 1.024182465065], ['a0=1/sqrt(N)', 3.594589280405, 0.011151688457, 1.003112008559], ['a0=1/N', 3.580804673434, -0.002632918514, 0.99926525342], ['a0=1/(2V)', 3.581589831458, -0.001847760489, 0.999484360913], ['a0=2/V', 3.587095969306, 0.003658377358, 1.001020912815], ['uniform-shrinkage', 3.713695964948, 0.130258373, 1.036350116238]], [['V1+1-add-hapax', 3.59486551368, 0.011427921732, 1.003189094672], ['max(V1-1,0)-remove-hapax', 3.571917920751, -0.011519671196, 0.996785301571]], [3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.151103282894, 0.086656354379, 0.011151688457, 0.278756333432, 0.26887893427, 0.257417164784, 0.320624010086, 0.260203161049, 0.347116288314, 0.315244239018, -0.310504171487, 1.042167131146, 1.024182465065, 1.003112008559, 1.077790201805, 1.075033798516, 1.071835258234, 1.089473864651, 1.072612722943, 1.096866843473, 1.08797257687, 0.913350194186, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, 0.040839977189, 0.023421354377, 0.003014062259, 0.075341859427, 0.072672210239, 0.069574339727, 0.086657794639, 0.070327334776, 0.093818089358, 0.08520375788, -0.08392261927, 2.182949488249, 1.251901618689, 0.161105517663, 4.027119621464, 3.884423426967, 3.718838250023, 4.631970962722, 3.759086807196, 5.014697956423, 4.554250821403, -4.485772309273, 0.006490845863, -0.01092777695, -0.031335069067, 0.0409927281, 0.038323078913, 0.0352252084, 0.052308663312, 0.035978203449, 0.059468958031, 0.050854626553, -0.118271750596, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 26.502928355194, 25.88528129637, 33.943226862656, 30.062231837781, 29.385811796907, 25.685468037733, 26.333899337084, 76.471013461577, 38.967302252901, 34.002928355194, 34.002928355194, -25.249056777062, -31.906067072827, -35.708514430876, 1.736252343432, 1.71909408498, 1.942944114943, 1.835129927634, 1.816338953537, 1.713543265163, 1.731556710972, 3.124367621237, 2.082513117661, 1.944602624644, 1.944602624644, 0.298580256022, 0.113648260401, 0.008016130222], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.060430180949, 0.082242745995, 0.082242745995], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.159781495391, 0.195351503278, 0.277594249273], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.224052577672, 0.253207993612, 0.530802242886], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.079549334244, 0.084374922028, 0.615177164913], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.124189143052, 0.124815185343, 0.739992350256], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.02978832366, 0.028556994449, 0.768549344705], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.034738818709, 0.031921362683, 0.800470707388], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.039689313759, 0.035088859636, 0.835559567024], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.044639808808, 0.038084041294, 0.873643608318], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.873643608318], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.203141003756, 0.126356391682, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019887333561, 0.077950458646, 0.021007929749, 3.581142300871, -0.002295291076, 0.99935947229, 3.698507868738, -0.001378695691, 0.999627368119, 3.55905501363, -0.024382578318, 0.993195757512, 3.67797398462, -0.02191257981, 0.994077499559], ['L1', 4, 0.019900497512, 0.019887333561, 0.077950458646, 0.021007929749, 3.581142300871, -0.002295291076, 0.99935947229, 3.698507868738, -0.001378695691, 0.999627368119, 3.55905501363, -0.024382578318, 0.993195757512, 3.67797398462, -0.02191257981, 0.994077499559], ['L2', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['PHIS', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['Rp', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['S', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['ValueError', 5, 0.024875621891, 0.02483782861, 0.091887238697, 0.024763942239, 3.58238074385, -0.001056848098, 0.999705074228, 3.699524426437, -0.000362137993, 0.999902121866, 3.557955056265, -0.025482535682, 0.992888801597, 3.677601768776, -0.022284795654, 0.993976897598], ['a', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['array', 9, 0.044776119403, 0.044639808808, 0.139078223764, 0.037482082918, 3.585528699829, 0.002091107881, 1.000583548012, 3.701699595088, 0.001813030659, 1.000490023309, 3.562542243083, -0.020895348864, 0.99416890951, 3.682517112146, -0.017369452284, 0.995305409509], ['b', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['base', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['c', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['cos', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['d', 4, 0.019900497512, 0.019887333561, 0.077950458646, 0.021007929749, 3.581142300871, -0.002295291076, 0.99935947229, 3.698507868738, -0.001378695691, 0.999627368119, 3.55905501363, -0.024382578318, 0.993195757512, 3.67797398462, -0.02191257981, 0.994077499559], ['dt', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['du', 5, 0.024875621891, 0.02483782861, 0.091887238697, 0.024763942239, 3.58238074385, -0.001056848098, 0.999705074228, 3.699524426437, -0.000362137993, 0.999902121866, 3.557955056265, -0.025482535682, 0.992888801597, 3.677601768776, -0.022284795654, 0.993976897598], ['dz', 5, 0.024875621891, 0.02483782861, 0.091887238697, 0.024763942239, 3.58238074385, -0.001056848098, 0.999705074228, 3.699524426437, -0.000362137993, 0.999902121866, 3.557955056265, -0.025482535682, 0.992888801597, 3.677601768776, -0.022284795654, 0.993976897598], ['e', 4, 0.019900497512, 0.019887333561, 0.077950458646, 0.021007929749, 3.581142300871, -0.002295291076, 0.99935947229, 3.698507868738, -0.001378695691, 0.999627368119, 3.55905501363, -0.024382578318, 0.993195757512, 3.67797398462, -0.02191257981, 0.994077499559], ['elbows', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['h2', 5, 0.024875621891, 0.02483782861, 0.091887238697, 0.024763942239, 3.58238074385, -0.001056848098, 0.999705074228, 3.699524426437, -0.000362137993, 0.999902121866, 3.557955056265, -0.025482535682, 0.992888801597, 3.677601768776, -0.022284795654, 0.993976897598], ['i', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['max', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['np', 26, 0.129353233831, 0.12879822465, 0.264554316522, 0.071298342471, 3.590985181573, 0.007547589626, 1.0021062428, 3.704130193052, 0.004243628622, 1.001146961818, 3.675208549664, 0.091770957716, 1.025609754701, 3.750103282254, 0.050216717825, 1.013572502008], ['p', 15, 0.074626865672, 0.074342779105, 0.1936757244, 0.052196306256, 3.588179789613, 0.004742197665, 1.001323365496, 3.703089299106, 0.003202734676, 1.000865630505, 3.587952481989, 0.004514890041, 1.001259932656, 3.700521186538, 0.000634622108, 1.000171524747], ['perp', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['phi', 8, 0.039800995025, 0.039689313759, 0.128312969806, 0.034580808149, 3.584908146681, 0.001470554733, 1.000410375427, 3.7013164367, 0.00142987227, 1.000386463813, 3.560274384371, -0.023163207577, 0.99353603712, 3.680565192577, -0.019321371852, 0.994777847505], ['qs', 6, 0.029850746269, 0.02978832366, 0.104822251905, 0.028249974951, 3.583372349396, -6.5242552e-05, 0.999981793306, 3.70027222022, 0.00038565579, 1.00010423449, 3.557886613833, -0.025550978115, 0.992869701939, 3.678011117576, -0.021875446854, 0.994087535801], ['r2', 5, 0.024875621891, 0.02483782861, 0.091887238697, 0.024763942239, 3.58238074385, -0.001056848098, 0.999705074228, 3.699524426437, -0.000362137993, 0.999902121866, 3.557955056265, -0.025482535682, 0.992888801597, 3.677601768776, -0.022284795654, 0.993976897598], ['sin', 3, 0.014925373134, 0.014936838511, 0.06275660626, 0.016913131731, 3.579493402506, -0.003944189442, 0.998899327994, 3.69700865716, -0.00287790727, 0.999222163377, 3.561420091031, -0.022017500916, 0.993855759909, 3.679391879881, -0.020494684549, 0.994460726243], ['u', 7, 0.034825870647, 0.034738818709, 0.116924195587, 0.031511492421, 3.584199160897, 0.000761568949, 1.000212524686, 3.700851456545, 0.000964892116, 1.000260789648, 3.558695842754, -0.024741749194, 0.993095526695, 3.67903636824, -0.020850196189, 0.99436463907]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.018442364714, -0.022017500916, -0.025550978115, 0.091770957716], [-0.001902682337, -0.003119740259, -0.003944189442, 0.007547589626]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.091770957716, 0.007547589626], ['p', 15, 0.004514890041, 0.004742197665], ['array', 9, -0.020895348864, 0.002091107881], ['phi', 8, -0.023163207577, 0.001470554733], ['u', 7, -0.024741749194, 0.000761568949], ['qs', 6, -0.025550978115, -6.5242552e-05], ['ValueError', 5, -0.025482535682, -0.001056848098], ['du', 5, -0.025482535682, -0.001056848098], ['dz', 5, -0.025482535682, -0.001056848098], ['h2', 5, -0.025482535682, -0.001056848098]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022017500916, -0.003944189442], ['PHIS', 3, -0.022017500916, -0.003944189442], ['Rp', 3, -0.022017500916, -0.003944189442], ['S', 3, -0.022017500916, -0.003944189442], ['a', 3, -0.022017500916, -0.003944189442], ['b', 3, -0.022017500916, -0.003944189442], ['base', 3, -0.022017500916, -0.003944189442], ['c', 3, -0.022017500916, -0.003944189442], ['cos', 3, -0.022017500916, -0.003944189442], ['dt', 3, -0.022017500916, -0.003944189442]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-perks" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

