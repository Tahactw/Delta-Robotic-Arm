"""Identifier-wolpert-wolf parity for kinematics.py (Issue #6110, static, no sim).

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
Plugin H=-sum p_i ln p_i (nats). Primary beta0=1/sqrt(N) per type
(0 if N==0); A0=N+V*beta0; q_i=(f_i+beta0)/A0;
H_ww=psi(A0+1)-sum q_i psi(f_i+beta0+1); Hq=-sum q_i ln q_i.
Var_ww=max(0,sum q_i(psi(f_i+beta0+1)-psi(A0+1))^2-psi1(A0+1)
+sum q_i psi1(f_i+beta0+1)-(sum q_i psi1(f_i+beta0+1))^2
/(1+sum q_i psi1(f_i+beta0+1))); sd_ww=sqrt(Var_ww).
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,beta0,A0,H_ww,H_ww/ln2,H_ww/ln10,exp(H_ww),H_ww/lnV,
redundancy,gap lnV-H_ww,correction H_ww-H,(H_ww-H)/H,
(H_ww-H)/(lnV-H),H_ww/H,lnV,Hq,Jensen gap Hq-H_ww,q min,q max,q mean,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,Var_ww,sd_ww,CV sd_ww/H_ww,
H_ww-sd,H_ww+sd,H_ww-2sd,H_ww+2sd,H_ww-3sd,H_ww+3sd,(lnV-H_ww)/sd_ww].
grids rows [grid,beta,A,H(beta),Hq(beta),Jensen gap,exp(H(beta)),
H(beta)-H_ww,H(beta)/H_ww,successive diff,successive ratio] (first row
of each grid successive 0.0/0.0): beta=beta0*m m in
0.01,0.03,0.1,0.3,1,3,10,30,100 plus fixed beta
0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10.
variants/sens rows [label,H_variant,H_variant-H_ww,H_variant/H_ww]:
beta0 with N halved/doubled in A only, V+1 and max(V-1,1) in A only,
beta0=1/V, beta0=1/N, beta0=sqrt(V)/N, uniform-target shrinkage
q_i'=(1-lambda)p_i+lambda/V lambda=V*beta0/A0 entropy.
sens: V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax
type (N,V,spectrum rebuilt; no-op removal if V_1==0), delta/ratio.
comparators [NSB H_nsb (alpha grid 10^(-3+0.25j) j=0..16 log-uniform,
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
pairs_vs: entropy comparators [H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,
Renyi-2] diffs then ratios vs H_ww, diffs then ratios vs H,
(comp-H_ww)/sd_ww,(comp-H_ww)/sd_b,(comp-H)/sd_ww,(comp-H)/sd_b;
richness comparators diffs then ratios vs exp(H_ww).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,posterior-mean mass share V_k(k+beta0)/A0
(f_i>10 sum q_i),expected-entropy contribution share
V_k((k+beta0)/A0)(psi(A0+1)-psi(k+beta0+1))/H_ww (f_i>10 per type),
cumulative], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_ww,delta,ratio,loo sd_ww,delta,ratio,lot H_ww,delta,ratio,
lot sd_ww,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_ww delta,
loo H_ww delta; lot H_ww delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_ww delta.
Zero identifier-wolpert-wolf anchors in repo Markdown (code search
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
        b=1.0/math.sqrt(N) if beta is None else beta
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
    prim=ww(freq); beta0=prim["beta"]; A0=prim["A"]; Hww=prim["H"]; sd_ww=prim["sd"]
    qmap={v:(f+beta0)/A0 if A0>0 else 0.0 for v,f in freq.items()}
    qs=list(qmap.values())
    def kl(aa,bb):
        return sum(a*math.log(a/b) for a,b in zip(aa,bb) if a>0 and b>0)
    pv=[ps[v] for v in freq]; qv=[qmap[v] for v in freq]
    mv=[(a+b)/2 for a,b in zip(pv,qv)]
    js=0.5*kl(pv,mv)+0.5*kl(qv,mv)
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(beta0),r(A0),r(Hww),r(div(Hww,math.log(2))),r(div(Hww,math.log(10))),
          r(math.exp(Hww)),r(div(Hww,lnV)),
          r(1-div(Hww,lnV)) if lnV>0 else 0.0,r(lnV-Hww),r(Hww-H),
          r(div(Hww-H,H)),r(div(Hww-H,lnV-H)),r(div(Hww,H)),r(lnV),
          r(prim["Hq"]),r(prim["Hq"]-Hww),
          r(min(qs)) if qs else 0.0,r(max(qs)) if qs else 0.0,r(mean(qs)),
          r(sum(abs(a-b) for a,b in zip(qv,pv))),
          r(math.sqrt(sum((a-b)**2 for a,b in zip(qv,pv)))),
          r(kl(qv,pv)),r(kl(pv,qv)),r(js),
          r(prim["var"]),r(sd_ww),r(div(sd_ww,Hww)),
          r(Hww-sd_ww),r(Hww+sd_ww),r(Hww-2*sd_ww),r(Hww+2*sd_ww),
          r(Hww-3*sd_ww),r(Hww+3*sd_ww),r(div(lnV-Hww,sd_ww))]
    def grid_rows(label,betas):
        rows=[]; prev=None
        for b in betas:
            res=ww(freq,beta=b)
            rows.append([label,r(b),r(res["A"]),r(res["H"]),r(res["Hq"]),
                         r(res["Hq"]-res["H"]),r(math.exp(res["H"])),
                         r(res["H"]-Hww),r(div(res["H"],Hww)),
                         r(res["H"]-prev) if prev is not None else 0.0,
                         r(div(res["H"],prev)) if prev else 0.0])
            prev=res["H"]
        return rows
    grids=(grid_rows("beta0*m",[beta0*m for m in [0.01,0.03,0.1,0.3,1,3,10,30,100]])
           +grid_rows("fixed-beta",[0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10]))
    def vrow(label,Hx):
        return [label,r(Hx),r(Hx-Hww),r(div(Hx,Hww))]
    variants=[]
    variants.append(vrow("half-N-A-only",ww(freq,beta=beta0,A_override=total/2+n*beta0)["H"]))
    variants.append(vrow("double-N-A-only",ww(freq,beta=beta0,A_override=2*total+n*beta0)["H"]))
    variants.append(vrow("V+1-A-only",ww(freq,beta=beta0,A_override=total+(n+1)*beta0)["H"]))
    variants.append(vrow("max(V-1,1)-A-only",ww(freq,beta=beta0,A_override=total+max(n-1,1)*beta0)["H"]))
    variants.append(vrow("beta0=1/V",ww(freq,beta=div(1,n))["H"]))
    variants.append(vrow("beta0=1/N",ww(freq,beta=div(1,total))["H"]))
    variants.append(vrow("beta0=sqrt(V)/N",ww(freq,beta=div(math.sqrt(n),total))["H"]))
    lam=div(n*beta0,A0)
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
    ent_comp=[Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hww)
    pairs_vs=([r(x-Hww) for x in ent_comp]+[r(div(x,Hww)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hww,sd_ww)) for x in ent_comp]
              +[r(div(x-Hww,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_ww)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grids,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*div(k+beta0,A0)
        eterm=v*div(k+beta0,A0)*(psi(A0+1)-psi(k+beta0+1)) if A0>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hww)),r(div(cum[3],Hww))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum(div(f+beta0,A0) for f in gt) if A0>0 else 0.0
    eterm_gt=sum(div(f+beta0,A0)*(psi(A0+1)-psi(f+beta0+1)) for f in gt) if A0>0 else 0.0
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
                       r(loo["sd"]),r(loo["sd"]-sd_ww),r(div(loo["sd"],sd_ww)),
                       r(lot["H"]),r(lot["H"]-Hww),r(div(lot["H"],Hww)),
                       r(lot["sd"]),r(lot["sd"]-sd_ww),r(div(lot["sd"],sd_ww))])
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


class TestKinematicsIdentWolpertWolf(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.070534561586, 205.09100457198, 3.594589280405, 5.185896128873, 1.561110289189, 36.400746417408, 0.885270220779, 0.114729779221, 0.465853730141, -0.115936201037, -0.031245224326, -0.331324359009, 0.968754775674, 4.060443010546, 3.723203896868, 0.128614616463, 0.005219802613, 0.127116908984, 0.01724137931, 0.011912236867, 0.0028667018, 0.000128697738, 0.00012768372, 3.2045857e-05, 13.755452893077, 3.708834438618, 1.03178253461, -0.114245158213, 7.303423719023, -3.82307959683, 11.012258157641, -7.531914035448, 14.721092596258, 0.125606504645], [['beta0*m', 0.000705345616, 201.04091004572, 3.579882211594, 3.710656119145, 0.130773907551, 35.869315608733, -0.014707068811, 0.995908553756, 0.0, 0.0], ['beta0*m', 0.002116036848, 201.122730137159, 3.580187326281, 3.710917154212, 0.130729827932, 35.880261533499, -0.014401954125, 0.99599343541, 0.000305114686, 1.00008523037], ['beta0*m', 0.007053456159, 201.409100457198, 3.581252566385, 3.711828260936, 0.130575694552, 35.918502991584, -0.013336714021, 0.99628978084, 0.001065240104, 1.000297537533], ['beta0*m', 0.021160368476, 202.227301371594, 3.584273474696, 3.714410043351, 0.130136568655, 36.027173555056, -0.010315805709, 0.997130185146, 0.003020908311, 1.000843534002], ['beta0*m', 0.070534561586, 205.09100457198, 3.594589280405, 3.723203896868, 0.128614616463, 36.400746417408, 0.0, 1.0, 0.010315805709, 1.002878074394], ['beta0*m', 0.211603684758, 213.27301371594, 3.622015937243, 3.746416806387, 0.124400869144, 37.412913936594, 0.027426656838, 1.007629983483, 0.027426656838, 1.007629983483], ['beta0*m', 0.705345615859, 241.910045719799, 3.699032223971, 3.810300942254, 0.111268718284, 40.408179363626, 0.104442943565, 1.029055598684, 0.077016286728, 1.021263375993], ['beta0*m', 2.116036847576, 323.730137159396, 3.826834638177, 3.911662321399, 0.084827683222, 45.916964153064, 0.232245357771, 1.064609706326, 0.127802414206, 1.034550230024], ['beta0*m', 7.053456158586, 610.100457197987, 3.966556592798, 4.012468448299, 0.045911855501, 52.802397284568, 0.371967312393, 1.103479781243, 0.139721954622, 1.036511103257], ['fixed-beta', 0.001, 201.058, 3.5799459696, 3.710710668617, 0.130764699017, 35.871602637665, -0.014643310805, 0.995926290972, 0.0, 0.0], ['fixed-beta', 0.01, 201.58, 3.581886312881, 3.712370132079, 0.130483819198, 35.941273431597, -0.012702967524, 0.996466086517, 0.001940343281, 1.00054200351], ['fixed-beta', 0.05, 203.9, 3.590346819909, 3.71959154154, 0.12924472163, 36.246644804851, -0.004242460496, 0.998819764884, 0.008460507028, 1.002362025561], ['fixed-beta', 0.1, 206.8, 3.60056127508, 3.728279026861, 0.127717751781, 36.618781886502, 0.005971994675, 1.001661384433, 0.010214455171, 1.002844977291], ['fixed-beta', 0.25, 215.5, 3.628997656105, 3.752287252783, 0.123289596678, 37.675034344269, 0.0344083757, 1.009572269045, 0.028436381025, 1.007897763391], ['fixed-beta', 0.5, 230.0, 3.670093946326, 3.78652409231, 0.116430145984, 39.25559360589, 0.075504665921, 1.02100508849, 0.041096290221, 1.011324419059], ['fixed-beta', 1.0, 259.0, 3.734540874842, 3.839087070877, 0.104546196035, 41.868798130984, 0.139951594437, 1.038933959771, 0.064446928516, 1.017560021476], ['fixed-beta', 2.0, 317.0, 3.819465442118, 3.906001417383, 0.086535975265, 45.57983674642, 0.224876161713, 1.062559626197, 0.084924567276, 1.022740296631], ['fixed-beta', 5.0, 491.0, 3.93281563544, 3.98958860074, 0.0567729653, 51.050515139427, 0.338226355035, 1.094093185243, 0.113350193322, 1.029676978373], ['fixed-beta', 10.0, 781.0, 3.993761039239, 4.029773601732, 0.036012562493, 54.258574717495, 0.399171758834, 1.111047946704, 0.060945403799, 1.015496633824]], [['half-N-A-only', 1.25994810307, -2.334641177335, 0.35051239649], ['double-N-A-only', 5.133437132605, 1.5388478522, 1.428101163209], ['V+1-A-only', 3.595527524148, 0.000938243742, 1.000261015562], ['max(V-1,1)-A-only', 3.593650509402, -0.000938771003, 0.999738837756], ['beta0=1/V', 3.583437591948, -0.011151688457, 0.996897645993], ['beta0=1/N', 3.580804673434, -0.013784606971, 0.996165178857], ['beta0=sqrt(V)/N', 3.587813019369, -0.006776261036, 0.998114871962], ['uniform-shrinkage', 3.723203896868, 0.128614616463, 1.03578005898]], [['V1+1-add-hapax', 3.606309778694, 0.011720498289, 1.00326059457], ['max(V1-1,0)-remove-hapax', 3.582771341093, -0.011817939312, 0.996712297737]], [3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.267604644974, 0.257727245813, 0.246265476326, 0.309472321629, 0.249051472591, 0.335964599857, 0.304092550561, -0.321655859945, 1.074446515053, 1.071698663104, 1.068510045826, 1.086093931041, 1.069285098564, 1.093463974226, 1.084597300787, 0.910516658552, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, 0.07215330029, 0.069490091855, 0.066399695215, 0.083441934859, 0.0671508736, 0.090584954766, 0.081991406085, -0.086726939492, 3.866014103801, 3.723317909304, 3.557732732359, 4.470865445059, 3.597981289533, 4.85359243876, 4.39314530374, -4.646877826937, 0.040893829705, 0.03823062127, 0.03514022463, 0.052182464274, 0.035891403016, 0.059325484182, 0.050731935501, -0.117986410077, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 26.099253582592, 25.481606523768, 33.539552090055, 29.658557065179, 28.982137024306, 25.281793265132, 25.930224564482, 76.067338688975, 38.563627480299, 33.599253582592, 33.599253582592, -25.652731549664, -32.309741845428, -36.112189203478, 1.716997758324, 1.700029780477, 1.921397372061, 1.814778815936, 1.796196228835, 1.694540517802, 1.712354199201, 3.08971920017, 2.059418590984, 1.923037489323, 1.923037489323, 0.29526907895, 0.11238793087, 0.007927233431], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.062637631357, 0.084663560962, 0.084663560962], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.161530989887, 0.196628615914, 0.281292176877], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.224573566841, 0.253022386202, 0.534314563079], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.07938982151, 0.084021063472, 0.618335626551], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.123616698162, 0.124045680389, 0.74238130694], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029599223887, 0.028345489916, 0.770726796856], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.034475108142, 0.031658395391, 0.802385192247], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.039350992397, 0.034779455257, 0.837164647505], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.044226876652, 0.03773244063, 0.874897088135], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.874897088135], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.200599091165, 0.125102911865, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019847455378, 0.077950458646, 0.021007929749, 3.592418388953, -0.002170891452, 0.999396066899, 3.707539720881, -0.001294717737, 0.999650909805, 3.570494046396, -0.024095234009, 0.993296804689, 3.68713785328, -0.021696585338, 0.994150025919], ['L1', 4, 0.019900497512, 0.019847455378, 0.077950458646, 0.021007929749, 3.592418388953, -0.002170891452, 0.999396066899, 3.707539720881, -0.001294717737, 0.999650909805, 3.570494046396, -0.024095234009, 0.993296804689, 3.68713785328, -0.021696585338, 0.994150025919], ['L2', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['PHIS', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['Rp', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['S', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['ValueError', 5, 0.024875621891, 0.024723339632, 0.091887238697, 0.024763942239, 3.593621994455, -0.00096728595, 0.999730905015, 3.708525456306, -0.000308982312, 0.999916690185, 3.569488101522, -0.025101178883, 0.99301695495, 3.686821167209, -0.022013271409, 0.994064638966], ['a', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['array', 9, 0.044776119403, 0.044226876652, 0.139078223764, 0.037482082918, 3.596695321023, 0.002106040617, 1.000585891865, 3.710648590531, 0.001814151913, 1.000489143407, 3.574234836089, -0.020354444316, 0.994337477044, 3.691798908866, -0.017035529752, 0.995406769961], ['b', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['base', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['c', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['cos', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['d', 4, 0.019900497512, 0.019847455378, 0.077950458646, 0.021007929749, 3.592418388953, -0.002170891452, 0.999396066899, 3.707539720881, -0.001294717737, 0.999650909805, 3.570494046396, -0.024095234009, 0.993296804689, 3.68713785328, -0.021696585338, 0.994150025919], ['dt', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['du', 5, 0.024875621891, 0.024723339632, 0.091887238697, 0.024763942239, 3.593621994455, -0.00096728595, 0.999730905015, 3.708525456306, -0.000308982312, 0.999916690185, 3.569488101522, -0.025101178883, 0.99301695495, 3.686821167209, -0.022013271409, 0.994064638966], ['dz', 5, 0.024875621891, 0.024723339632, 0.091887238697, 0.024763942239, 3.593621994455, -0.00096728595, 0.999730905015, 3.708525456306, -0.000308982312, 0.999916690185, 3.569488101522, -0.025101178883, 0.99301695495, 3.686821167209, -0.022013271409, 0.994064638966], ['e', 4, 0.019900497512, 0.019847455378, 0.077950458646, 0.021007929749, 3.592418388953, -0.002170891452, 0.999396066899, 3.707539720881, -0.001294717737, 0.999650909805, 3.570494046396, -0.024095234009, 0.993296804689, 3.68713785328, -0.021696585338, 0.994150025919], ['elbows', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['h2', 5, 0.024875621891, 0.024723339632, 0.091887238697, 0.024763942239, 3.593621994455, -0.00096728595, 0.999730905015, 3.708525456306, -0.000308982312, 0.999916690185, 3.569488101522, -0.025101178883, 0.99301695495, 3.686821167209, -0.022013271409, 0.994064638966], ['i', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['max', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['np', 26, 0.129353233831, 0.127116908984, 0.264554316522, 0.071298342471, 3.602048521531, 0.007459241126, 1.002075130298, 3.713043242819, 0.004208804201, 1.001134805091, 3.68537061732, 0.090781336915, 1.025254995726, 3.758687602035, 0.049853163417, 1.013441733311], ['p', 15, 0.074626865672, 0.073482182181, 0.1936757244, 0.052196306256, 3.599293507138, 0.004704226732, 1.00130869659, 3.712014355569, 0.003179916951, 1.000857389836, 3.599464019783, 0.004874739378, 1.001356132508, 3.709671510715, 0.000837072098, 1.000225696809], ['perp', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['phi', 8, 0.039800995025, 0.039350992397, 0.128312969806, 0.034580808149, 3.59608824564, 0.001498965235, 1.000417005983, 3.710273309877, 0.001438871259, 1.000387957803, 3.571952762054, -0.022636518351, 0.993702613404, 3.68984772062, -0.018986717998, 0.994880677929], ['qs', 6, 0.029850746269, 0.029599223887, 0.104822251905, 0.028249974951, 3.594588235695, -1.044711e-06, 0.999999709366, 3.709253320133, 0.000418881515, 1.000112941551, 3.56948785846, -0.025101421945, 0.993016887331, 3.687265346222, -0.021569092395, 0.994184401393], ['r2', 5, 0.024875621891, 0.024723339632, 0.091887238697, 0.024763942239, 3.593621994455, -0.00096728595, 0.999730905015, 3.708525456306, -0.000308982312, 0.999916690185, 3.569488101522, -0.025101178883, 0.99301695495, 3.686821167209, -0.022013271409, 0.994064638966], ['sin', 3, 0.014925373134, 0.014971571123, 0.06275660626, 0.016913131731, 3.590822820278, -0.003766460127, 0.998952186235, 3.706094679338, -0.002739759279, 0.999261288331, 3.572730632508, -0.021858647898, 0.993919013775, 3.688469040257, -0.020365398361, 0.994508949187], ['u', 7, 0.034825870647, 0.034475108142, 0.116924195587, 0.031511492421, 3.595395312498, 0.000806032093, 1.000224234823, 3.709818613932, 0.000984175314, 1.000265359732, 3.570344477717, -0.024244802688, 0.993255195296, 3.688310472862, -0.020523965756, 0.994466195217]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.018214921998, -0.021858647898, -0.025101421945, 0.090781336915], [-0.001781447879, -0.002968675789, -0.003766460127, 0.007459241126]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.090781336915, 0.007459241126], ['p', 15, 0.004874739378, 0.004704226732], ['array', 9, -0.020354444316, 0.002106040617], ['phi', 8, -0.022636518351, 0.001498965235], ['u', 7, -0.024244802688, 0.000806032093], ['qs', 6, -0.025101421945, -1.044711e-06], ['ValueError', 5, -0.025101178883, -0.00096728595], ['du', 5, -0.025101178883, -0.00096728595], ['dz', 5, -0.025101178883, -0.00096728595], ['h2', 5, -0.025101178883, -0.00096728595]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.021858647898, -0.003766460127], ['PHIS', 3, -0.021858647898, -0.003766460127], ['Rp', 3, -0.021858647898, -0.003766460127], ['S', 3, -0.021858647898, -0.003766460127], ['a', 3, -0.021858647898, -0.003766460127], ['b', 3, -0.021858647898, -0.003766460127], ['base', 3, -0.021858647898, -0.003766460127], ['c', 3, -0.021858647898, -0.003766460127], ['cos', 3, -0.021858647898, -0.003766460127], ['dt', 3, -0.021858647898, -0.003766460127]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-wolpert-wolf" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

