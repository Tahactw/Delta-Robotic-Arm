"""Identifier-perks parity for log_triage.py (Issue #6201, static, no sim).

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


class TestLogTriageIdentPerks(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.004830917874, 1064.0, 4.850519506909, 6.997820438352, 2.106553856215, 127.806769101825, 0.909577214729, 0.090422785271, 0.482199286357, -0.089848639449, -0.018186628362, -0.229000869903, 0.981813371638, 5.332718793265, 4.941102003972, 0.090582497063, 0.00094438996, 0.032899277178, 0.004830917874, 0.000939849624, 0.999060150376, 0.000651818033, 6.8532686e-05, 4.68055e-07, 4.67683e-07, 1.16967e-07, 24.304052271783, 4.929914022758, 1.016368249986, -0.079394515849, 9.780433529666, -5.009308538607, 14.710347552424, -9.939222561364, 19.640261575182, 0.097810891657], [['fixed-a', 0.001, 1063.207, 4.84988397312, 4.940520245047, 0.090636271927, 127.725569387001, 0.000194693978, -0.000635533788, 0.99986897614, 0.0, 0.0], ['fixed-a', 0.01, 1065.07, 4.851374723427, 4.941884673556, 0.090509950129, 127.916118313919, 0.001943534228, 0.000855216519, 1.000176314417, 0.001490750307, 1.000307378551], ['fixed-a', 0.05, 1073.35, 4.857904126921, 4.947853297194, 0.089949170273, 128.754066938998, 0.009642707411, 0.007384620012, 1.001522438989, 0.006529403493, 1.001345887272], ['fixed-a', 0.1, 1083.7, 4.865851508942, 4.955101894627, 0.089250385685, 129.781401599051, 0.019101227277, 0.015332002034, 1.003160898954, 0.007947382022, 1.001635969302], ['fixed-a', 0.25, 1114.75, 4.8883601505, 4.975537705305, 0.087177554805, 132.735728864873, 0.04642296479, 0.037840643592, 1.007801358914, 0.022508641558, 1.004625838153], ['fixed-a', 0.5, 1166.5, 4.921947627072, 5.005784330039, 0.083836702967, 137.269703196257, 0.088726960994, 0.071428120163, 1.014725870097, 0.033587476571, 1.006870908758], ['fixed-a', 1.0, 1270.0, 4.977412443707, 5.055101799761, 0.077689356054, 145.098445090092, 0.162992125984, 0.126892936798, 1.026160689925, 0.055464816635, 1.011268875827], ['fixed-a', 2.0, 1477.0, 5.056606631371, 5.124106791402, 0.067500160031, 157.056659907123, 0.280297901151, 0.206087124462, 1.042487639555, 0.079194187664, 1.015910714364], ['fixed-a', 5.0, 2098.0, 5.176123615349, 5.224267615846, 0.048144000497, 176.9953773116, 0.493326978074, 0.32560410844, 1.06712767735, 0.119516983978, 1.0236358081], ['fixed-a', 10.0, 3133.0, 5.248767119817, 5.281250008572, 0.032482888755, 190.331467852982, 0.66070858602, 0.398247612908, 1.08210411531, 0.072643504468, 1.014034344978], ['c/V', 4.8309179e-05, 1063.01, 4.849725864452, 4.940375496406, 0.090649631954, 127.705376463721, 9.407249e-06, -0.000793642456, 0.999836379906, 0.0, 0.0], ['c/V', 0.000144927536, 1063.03, 4.84974192022, 4.940390195807, 0.090648275587, 127.70742688804, 2.8221217e-05, -0.000777586689, 0.999839690019, 1.6055768e-05, 1.000003310655], ['c/V', 0.000483091787, 1063.1, 4.849798108062, 4.940441636399, 0.090643528337, 127.714602694417, 9.4064528e-05, -0.000721398846, 0.999851273901, 5.6187842e-05, 1.000011585739], ['c/V', 0.001449275362, 1063.3, 4.849958581829, 4.940588546883, 0.090629965054, 127.735099182268, 0.000282140506, -0.00056092508, 0.999884357731, 0.000160473766, 1.000033088752], ['c/V', 0.004830917874, 1064.0, 4.850519506909, 4.941102003972, 0.090582497063, 127.806769101825, 0.000939849624, 0.0, 1.0, 0.00056092508, 1.000115655643], ['c/V', 0.014492753623, 1066.0, 4.852115892721, 4.942562800119, 0.090446907398, 128.010960955898, 0.002814258912, 0.001596385813, 1.000329116461, 0.001596385813, 1.000329116461], ['c/V', 0.048309178744, 1073.0, 4.85763125858, 4.947604106787, 0.089972848207, 128.718938823259, 0.009319664492, 0.007111751671, 1.001466183501, 0.005515365858, 1.001136692936], ['c/V', 0.144927536232, 1093.0, 4.872797352286, 4.961422703981, 0.088625351695, 130.685980779399, 0.027447392498, 0.022277845378, 1.004592878216, 0.015166093707, 1.003122117118], ['c/V', 0.48309178744, 1163.0, 4.919815430321, 5.003872836243, 0.084057405922, 136.977328991564, 0.085984522786, 0.069295923412, 1.014286288987, 0.047018078035, 1.009649093659], ['m/sqrt(N)', 0.000306713836, 1063.063489764066, 4.849768803325, 4.940414807702, 0.090646004377, 127.710860106373, 5.9723398e-05, -0.000750703584, 0.999845232334, 0.0, 0.0], ['m/sqrt(N)', 0.000920141508, 1063.190469292197, 4.849870709347, 4.940508102328, 0.09063739298, 127.723875275255, 0.000179148796, -0.000648797561, 0.999866241634, 0.000101906022, 1.000021012553], ['m/sqrt(N)', 0.003067138361, 1063.634897640656, 4.850227084694, 4.940834339173, 0.090607254478, 127.76940102728, 0.000596913134, -0.000292422214, 0.999939713218, 0.000356375347, 1.000073481412], ['m/sqrt(N)', 0.009201415082, 1064.904692921969, 4.851242771931, 4.941763929085, 0.090521157154, 127.899240704171, 0.001788604121, 0.000723265022, 1.000149110837, 0.001015687236, 1.000209410244], ['m/sqrt(N)', 0.030671383607, 1069.348976406563, 4.85476844583, 4.944988441179, 0.090219995349, 128.350967571764, 0.005937235221, 0.004248938921, 1.000875976051, 0.003525673899, 1.000726756847], ['m/sqrt(N)', 0.09201415082, 1082.046929219691, 4.864597777206, 4.953959567973, 0.089361790768, 129.61879249242, 0.017602683123, 0.014078270297, 1.002902425251, 0.009829331376, 1.002024675633], ['m/sqrt(N)', 0.306713836066, 1126.489764065635, 4.896385939111, 4.982791764383, 0.086405825272, 133.805324197518, 0.056360711025, 0.045866432202, 1.009455983454, 0.031788161905, 1.006534592038], ['m/sqrt(N)', 0.920141508198, 1253.469292196907, 4.969439625854, 5.048060987764, 0.07862136191, 143.946201036272, 0.151953696339, 0.118920118945, 1.024516986021, 0.073053686743, 1.014919920049], ['m/sqrt(N)', 3.067138360659, 1697.897640656355, 5.112893769066, 5.171988826369, 0.059095057303, 166.150460944816, 0.373931634896, 0.262374262157, 1.054091991957, 0.143454143212, 1.028867267542]], [['V+1-a0-A0-only', 4.850515658285, -3.848623e-06, 0.999999206554], ['max(V-1,1)-a0-A0-only', 4.850523392843, 3.885934e-06, 1.000000801138], ['half-N-A-only', 2.043020276742, -2.807499230167, 0.421196177818], ['double-N-A-only', 6.602334068946, 1.751814562037, 1.361160193159], ['a0=1', 4.977412443707, 0.126892936798, 1.026160689925], ['a0=1/2', 4.921947627072, 0.071428120163, 1.014725870097], ['a0=1/sqrt(N)', 4.85476844583, 0.004248938921, 1.000875976051], ['a0=1/N', 4.849874129597, -0.000645377312, 0.999866946765], ['a0=1/(2V)', 4.850118962435, -0.000400544474, 0.999917422356], ['a0=2/V', 4.851318855705, 0.000799348796, 1.000164796533], ['uniform-shrinkage', 4.941102003972, 0.090582497063, 1.01867480317]], [['V1+1-add-hapax', 4.85305726725, 0.002537760341, 1.000523193513], ['max(V1-1,0)-remove-hapax', 4.847977803466, -0.002541703443, 0.999475993563]], [4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [0.126892936798, 0.071428120163, 0.004248938921, 0.191292545386, 0.186744218, 0.180232679093, 0.208557105423, 0.212314093346, 0.215022527194, 0.213390433571, -0.260047374263, 1.026160689925, 1.014725870097, 1.000875976051, 1.03943753759, 1.038499838571, 1.037157397024, 1.042996859435, 1.043771413153, 1.044329793311, 1.043993315204, 0.946387727357, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, 0.025739381298, 0.014488715185, 0.000861868767, 0.038802410043, 0.037879812333, 0.036558990331, 0.042304410272, 0.043066490078, 0.043615877722, 0.043284818475, -0.052748866017, 4.45603532613, 2.508305306487, 0.149207847255, 6.717523932974, 6.557802611858, 6.329140180918, 7.323794788991, 7.455727040911, 7.550837747709, 7.493524338284, -9.131952616323, 0.007514187302, -0.003736478811, -0.017363325229, 0.020577216047, 0.019654618337, 0.018333796335, 0.024079216276, 0.024841296082, 0.025390683725, 0.025059624479, -0.070974060013, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 97.243230898175, 96.33957236159, 117.157483014826, 115.198839868276, 100.477315380687, 86.867377239639, 107.906290519085, 239.608980554296, 125.426400807128, 107.193230898175, 107.193230898175, -98.246656771072, -121.457792695261, -127.61203721095, 1.760861350158, 1.753790844089, 1.916676666175, 1.901351631669, 1.786165835243, 1.679677436885, 1.844292452406, 2.874775352183, 1.98137525648, 1.838713251665, 1.838713251665, 0.231287533035, 0.049676370439, 0.001523643014], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.035886818496, 0.048418823641, 0.048418823641], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.075369583379, 0.093938824115, 0.142357647756], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.07625040863, 0.08980507122, 0.232162718976], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.08657059315, 0.097503283044, 0.32966600202], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.079964403763, 0.086768856242, 0.416434858262], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.045149104646, 0.047440899439, 0.463875757701], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.118502778686, 0.121030320499, 0.5849060782], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037616686644, 0.037450198335, 0.622356276535], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.05924230867, 0.057623768457, 0.679980044992], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.028209109731, 0.026857129626, 0.706837174617], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.357238204206, 0.293162825383, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['DataError', 16, 0.015051740357, 0.015042134321, 0.06316104092, 0.012784683054, 4.851105135958, 0.000585629049, 1.000120735325, 4.930400626641, 0.000486603884, 1.000098704335, 4.845821119683, -0.004698387225, 0.999031364121, 4.925658266973, -0.004255755784, 0.999136748478], ['Optional', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['Path', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['SeedTriage', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['Sequence', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['Thresholds', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['_parse_finite', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['_runs', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['_write_fixture', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['add_argument', 10, 0.009407337723, 0.009403036577, 0.043897133446, 0.008885397231, 4.850645056622, 0.000125549714, 1.000025883766, 4.93007277938, 0.000158756622, 1.000032202716, 4.843287043567, -0.007232463341, 0.998508930161, 4.923407110137, -0.006506912621, 0.99868011641], ['anomalies', 22, 0.020696142992, 0.020681232066, 0.080255667309, 0.016244875874, 4.851412796188, 0.000893289279, 1.00018416363, 4.930593539959, 0.000679517201, 1.000137835507, 4.850628010362, 0.000108503454, 1.00002236945, 4.929409498714, -0.000504524044, 0.999897660681], ['append', 15, 0.014111006585, 0.014102284697, 0.060124179359, 0.01216997956, 4.851042440565, 0.000522933656, 1.000107809824, 4.930358738441, 0.000444715683, 1.000090207594, 4.845218611021, -0.005300895888, 0.998907148836, 4.925158897151, -0.004755125607, 0.999035454658], ['args', 12, 0.011288805268, 0.011282735825, 0.050618367585, 0.010245869556, 4.850824568285, 0.000305061376, 1.000062892516, 4.930206348712, 0.000292325955, 1.00005929636, 4.84382228607, -0.006697220839, 0.99861927762, 4.923939207191, -0.005974815567, 0.998788048729], ['bad', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['beside_script', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['bool', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['breach', 8, 0.007525870179, 0.007523337329, 0.036797056156, 0.007448241723, 4.850423065969, -9.644094e-05, 0.9999801174, 4.92989750055, -1.6522208e-05, 0.999996648581, 4.843137936671, -0.007381570238, 0.998478189764, 4.923166679166, -0.006747343592, 0.998631346599], ['burst', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['burst_rows', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['c', 13, 0.01222953904, 0.012222585449, 0.053857679465, 0.010901551842, 4.850902931219, 0.00038342431, 1.000079048092, 4.930262382748, 0.00034835999, 1.000070662488, 4.844214514742, -0.006304992167, 0.998700140849, 4.924295098223, -0.005618924535, 0.998860238838], ['check', 14, 0.013170272813, 0.013162435073, 0.057024555675, 0.011542572129, 4.850975268474, 0.000455761566, 1.000093961392, 4.930312887092, 0.000398864334, 1.000080906955, 4.84468162941, -0.005837877499, 0.998796442837, 4.924703198705, -0.005210824052, 0.998943019284], ['checks', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['clean', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['closure', 14, 0.013170272813, 0.013162435073, 0.057024555675, 0.011542572129, 4.850975268474, 0.000455761566, 1.000093961392, 4.930312887092, 0.000398864334, 1.000080906955, 4.84468162941, -0.005837877499, 0.998796442837, 4.924703198705, -0.005210824052, 0.998943019284], ['closure_breach_episodes', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['closure_breach_rows', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['closure_fail_mm', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['closure_max_mm', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['closure_warn_mm', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['closure_warn_rows', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['column', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['cubes', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['current', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['d', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['default', 8, 0.007525870179, 0.007523337329, 0.036797056156, 0.007448241723, 4.850423065969, -9.644094e-05, 0.9999801174, 4.92989750055, -1.6522208e-05, 0.999996648581, 4.843137936671, -0.007381570238, 0.998478189764, 4.923166679166, -0.006747343592, 0.998631346599], ['deltas', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['detail', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['dict', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['directory', 14, 0.013170272813, 0.013162435073, 0.057024555675, 0.011542572129, 4.850975268474, 0.000455761566, 1.000093961392, 4.930312887092, 0.000398864334, 1.000080906955, 4.84468162941, -0.005837877499, 0.998796442837, 4.924703198705, -0.005210824052, 0.998943019284], ['encoding', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['entry', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['events', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['exc', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['failed', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['fieldnames', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['final', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['final_outside_box', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['float', 20, 0.018814675447, 0.018801532818, 0.074752927654, 0.015131043971, 4.851320984314, 0.000801477406, 1.000165235374, 4.930538163686, 0.000624140929, 1.000126602802, 4.84881702115, -0.001702485759, 0.999649009605, 4.928031092373, -0.001882930384, 0.999618060198], ['frozen', 8, 0.007525870179, 0.007523337329, 0.036797056156, 0.007448241723, 4.850423065969, -9.644094e-05, 0.9999801174, 4.92989750055, -1.6522208e-05, 0.999996648581, 4.843137936671, -0.007381570238, 0.998478189764, 4.923166679166, -0.006747343592, 0.998631346599], ['frozen_rows', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['get', 10, 0.009407337723, 0.009403036577, 0.043897133446, 0.008885397231, 4.850645056622, 0.000125549714, 1.000025883766, 4.93007277938, 0.000158756622, 1.000032202716, 4.843287043567, -0.007232463341, 0.998508930161, 4.923407110137, -0.006506912621, 0.99868011641], ['help', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['i', 13, 0.01222953904, 0.012222585449, 0.053857679465, 0.010901551842, 4.850902931219, 0.00038342431, 1.000079048092, 4.930262382748, 0.00034835999, 1.000070662488, 4.844214514742, -0.006304992167, 0.998700140849, 4.924295098223, -0.005618924535, 0.998860238838], ['int', 29, 0.027281279398, 0.027260179434, 0.098255015901, 0.019888197193, 4.851677854683, 0.001158347774, 1.000238809013, 4.930742991369, 0.000828968612, 1.000168150724, 4.858344512588, 0.007825005679, 1.001613230432, 4.935020653547, 0.005106630789, 1.001035845811], ['isinstance', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['isolated', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['join', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['json', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['key', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['len', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['lengths', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['lines', 8, 0.007525870179, 0.007523337329, 0.036797056156, 0.007448241723, 4.850423065969, -9.644094e-05, 0.9999801174, 4.92989750055, -1.6522208e-05, 0.999996648581, 4.843137936671, -0.007381570238, 0.998478189764, 4.923166679166, -0.006747343592, 0.998631346599], ['list', 12, 0.011288805268, 0.011282735825, 0.050618367585, 0.010245869556, 4.850824568285, 0.000305061376, 1.000062892516, 4.930206348712, 0.000292325955, 1.00005929636, 4.84382228607, -0.006697220839, 0.99861927762, 4.923939207191, -0.005974815567, 0.998788048729], ['main', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['max', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['max_saturation_pct', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['missed', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['missed_pick', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['missing', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['missing_events', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['name', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['ok', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['outcome', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['parser', 12, 0.011288805268, 0.011282735825, 0.050618367585, 0.010245869556, 4.850824568285, 0.000305061376, 1.000062892516, 4.930206348712, 0.000292325955, 1.00005929636, 4.84382228607, -0.006697220839, 0.99861927762, 4.923939207191, -0.005974815567, 0.998788048729], ['part', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['path', 19, 0.017873941675, 0.017861683193, 0.071932094623, 0.01456006769, 4.851271484596, 0.000751977688, 1.00015503034, 4.930507535105, 0.000593512347, 1.00012039, 4.847986115647, -0.002533391262, 0.999477707231, 4.927386759547, -0.002527263211, 0.999487361605], ['payload', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['pose', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['positive', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['previous', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['print', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['r', 35, 0.032925682032, 0.032899277178, 0.1123918919, 0.022749699733, 4.851857543755, 0.001338036847, 1.000275854338, 4.93083553743, 0.000921514673, 1.000186923072, 4.866412111792, 0.015892604883, 1.00327647479, 4.940602031847, 0.010688009089, 1.002167990971], ['range', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['raw', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['reader', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['result', 11, 0.010348071496, 0.010342886201, 0.047300570236, 0.009574300707, 4.850739084575, 0.000219577667, 1.000045268897, 4.930143649239, 0.000229626481, 1.000046578192, 4.843510812065, -0.007008694844, 0.998555063054, 4.923641007731, -0.006273015027, 0.998727560968], ['results', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['results_dir', 8, 0.007525870179, 0.007523337329, 0.036797056156, 0.007448241723, 4.850423065969, -9.644094e-05, 0.9999801174, 4.92989750055, -1.6522208e-05, 0.999996648581, 4.843137936671, -0.007381570238, 0.998478189764, 4.923166679166, -0.006747343592, 0.998631346599], ['row', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['row_number', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['rows', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['saturated', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['saturated_rows', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['saturation_bursts', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['saturation_max_run', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['saturation_pct', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['saturation_runs', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['seed', 14, 0.013170272813, 0.013162435073, 0.057024555675, 0.011542572129, 4.850975268474, 0.000455761566, 1.000093961392, 4.930312887092, 0.000398864334, 1.000080906955, 4.84468162941, -0.005837877499, 0.998796442837, 4.924703198705, -0.005210824052, 0.998943019284], ['seeds', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['self', 14, 0.013170272813, 0.013162435073, 0.057024555675, 0.011542572129, 4.850975268474, 0.000455761566, 1.000093961392, 4.930312887092, 0.000398864334, 1.000080906955, 4.84468162941, -0.005837877499, 0.998796442837, 4.924703198705, -0.005210824052, 0.998943019284], ['self_test', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['stale', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['stale_frozen_rows', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['stale_gap_factor', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['stale_gaps', 5, 0.004703668862, 0.004703788457, 0.025208901533, 0.005102636238, 4.849944140143, -0.000575366766, 0.999881380383, 4.929480655767, -0.000433366991, 0.999912094412, 4.843860089325, -0.006659417583, 0.998627071271, 4.923578502432, -0.006335520326, 0.998714882187], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['stale_rows', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['str', 26, 0.024459078081, 0.024440630562, 0.090761617919, 0.018371428046, 4.851573251738, 0.00105374483, 1.000217243705, 4.930685856991, 0.000771834233, 1.000156561398, 4.854793308349, 0.00427380144, 1.000881101794, 4.932480928073, 0.002566905316, 1.00052067953], ['sum', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['taus', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['thresholds', 24, 0.022577610536, 0.022560931314, 0.085587128083, 0.017324038522, 4.851496440305, 0.000976933396, 1.000201407993, 4.930642371283, 0.000728348525, 1.000147740614, 4.852624623513, 0.002105116604, 1.000433998173, 4.930896483203, 0.000982460446, 1.000199285513], ['times', 10, 0.009407337723, 0.009403036577, 0.043897133446, 0.008885397231, 4.850645056622, 0.000125549714, 1.000025883766, 4.93007277938, 0.000158756622, 1.000032202716, 4.843287043567, -0.007232463341, 0.998508930161, 4.923407110137, -0.006506912621, 0.99868011641], ['torque_cap', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['triage', 31, 0.029162746943, 0.029139878682, 0.103086320216, 0.02086612114, 4.851741641119, 0.00122213421, 1.000251959447, 4.930776653312, 0.000862630554, 1.000174978823, 4.860897118907, 0.010377611999, 1.002139484644, 4.936811718154, 0.006897695397, 1.001399151256], ['triage_seed', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['tuple', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['type', 6, 0.005644402634, 0.005643638081, 0.029221585564, 0.005914859925, 4.850132105289, -0.00038740162, 0.999920131932, 4.929650632063, -0.000263390695, 0.999946572964, 4.843469020755, -0.007050486154, 0.998546447212, 4.923312672075, -0.006601350682, 0.998660960282], ['unsorted', 3, 0.002822201317, 0.002824089209, 0.016566993668, 0.003353392536, 4.849396166616, -0.001123340293, 0.999768408252, 4.928936709546, -0.000977313212, 0.999801758569, 4.845254662429, -0.00526484448, 0.99891458132, 4.924676730484, -0.005237292274, 0.998937650383], ['v', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053], ['value', 7, 0.006585136406, 0.006583487705, 0.033076746571, 0.006695198736, 4.850288768113, -0.000230738796, 0.999952430086, 4.92978598707, -0.000128035687, 0.999974028819, 4.843235657931, -0.007283848978, 0.998498336319, 4.923183294441, -0.006730728317, 0.998634716897], ['verified', 9, 0.008466603951, 0.008463186953, 0.04039946586, 0.008177420116, 4.850540586724, 2.1079815e-05, 1.000004345888, 4.929991690446, 7.7667688e-05, 1.00001575437, 4.843159339319, -0.007360167589, 0.998482602208, 4.923245620024, -0.006668402733, 0.998647359223], ['warn_only', 4, 0.003762935089, 0.003763938833, 0.021006795926, 0.00425207096, 4.849709240395, -0.000810266514, 0.999832952633, 4.929256432609, -0.000657590148, 0.999866612248, 4.844439807107, -0.006079699802, 0.998746587908, 4.924015203415, -0.005898819343, 0.998803464053]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005700665316, -0.006079699802, -0.007381570238, 0.015892604883], [-0.000406768516, -0.000575366766, -0.001123340293, 0.001338036847]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['anomalies'], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 0, 0, 0, 1, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.015892604883, 0.001338036847], ['triage', 31, 0.010377611999, 0.00122213421], ['int', 29, 0.007825005679, 0.001158347774], ['str', 26, 0.00427380144, 0.00105374483], ['thresholds', 24, 0.002105116604, 0.000976933396], ['anomalies', 22, 0.000108503454, 0.000893289279], ['float', 20, -0.001702485759, 0.000801477406], ['path', 19, -0.002533391262, 0.000751977688], ['DataError', 16, -0.004698387225, 0.000585629049], ['append', 15, -0.005300895888, 0.000522933656]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.00526484448, -0.001123340293], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.00526484448, -0.001123340293], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.00526484448, -0.001123340293], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.00526484448, -0.001123340293], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.00526484448, -0.001123340293], ['DEFAULT_TORQUE_CAP', 3, -0.00526484448, -0.001123340293], ['TORQUE_COLUMNS', 3, -0.00526484448, -0.001123340293], ['_runs', 3, -0.00526484448, -0.001123340293], ['bad', 3, -0.00526484448, -0.001123340293], ['beside_script', 3, -0.00526484448, -0.001123340293]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-perks" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

