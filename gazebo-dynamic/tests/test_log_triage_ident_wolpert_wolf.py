"""Identifier-wolpert-wolf parity for log_triage.py (Issue #6111, static, no sim).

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


class TestLogTriageIdentWolpertWolf(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.030671383607, 1069.348976406563, 4.85476844583, 7.003950361463, 2.108399146942, 128.350967571764, 0.910373982585, 0.089626017415, 0.477950347435, -0.085599700528, -0.017326583362, -0.218171427019, 0.982673416638, 5.332718793265, 4.944988441179, 0.090219995349, 0.00096383071, 0.032758876809, 0.004830917874, 0.004117676788, 0.000432935935, 1.8600717e-05, 1.8508904e-05, 4.638634e-06, 24.341818700416, 4.933742869305, 1.016267392432, -0.078974423475, 9.788511315135, -5.01271729278, 14.72225418444, -9.946460162084, 19.655997053744, 0.096873785298], [['beta0*m', 0.000306713836, 1063.063489764066, 4.849768803325, 4.940414807702, 0.090646004377, 127.710860106373, -0.004999642505, 0.9989701584, 0.0, 0.0], ['beta0*m', 0.000920141508, 1063.190469292197, 4.849870709347, 4.940508102328, 0.09063739298, 127.723875275255, -0.004897736483, 0.998991149313, 0.000101906022, 1.000021012553], ['beta0*m', 0.003067138361, 1063.634897640656, 4.850227084694, 4.940834339173, 0.090607254478, 127.76940102728, -0.004541361136, 0.999064556593, 0.000356375347, 1.000073481412], ['beta0*m', 0.009201415082, 1064.904692921969, 4.851242771931, 4.941763929085, 0.090521157154, 127.899240704171, -0.003525673899, 0.999273770945, 0.001015687236, 1.000209410244], ['beta0*m', 0.030671383607, 1069.348976406563, 4.85476844583, 4.944988441179, 0.090219995349, 128.350967571764, 0.0, 1.0, 0.003525673899, 1.000726756847], ['beta0*m', 0.09201415082, 1082.046929219691, 4.864597777206, 4.953959567973, 0.089361790768, 129.61879249242, 0.009829331376, 1.002024675633, 0.009829331376, 1.002024675633], ['beta0*m', 0.306713836066, 1126.489764065635, 4.896385939111, 4.982791764383, 0.086405825272, 133.805324197518, 0.041617493281, 1.008572498101, 0.031788161905, 1.006534592038], ['beta0*m', 0.920141508198, 1253.469292196907, 4.969439625854, 5.048060987764, 0.07862136191, 143.946201036272, 0.114671180024, 1.023620319136, 0.073053686743, 1.014919920049], ['beta0*m', 3.067138360659, 1697.897640656355, 5.112893769066, 5.171988826369, 0.059095057303, 166.150460944816, 0.258125323236, 1.05316944075, 0.143454143212, 1.028867267542], ['fixed-beta', 0.001, 1063.207, 4.84988397312, 4.940520245047, 0.090636271927, 127.725569387001, -0.00488447271, 0.998993881425, 0.0, 0.0], ['fixed-beta', 0.01, 1065.07, 4.851374723427, 4.941884673556, 0.090509950129, 127.916118313919, -0.003393722403, 0.999300950717, 0.001490750307, 1.000307378551], ['fixed-beta', 0.05, 1073.35, 4.857904126921, 4.947853297194, 0.089949170273, 128.754066938998, 0.003135681091, 1.000645897147, 0.006529403493, 1.001345887272], ['fixed-beta', 0.1, 1083.7, 4.865851508942, 4.955101894627, 0.089250385685, 129.781401599051, 0.011083063113, 1.002282923117, 0.007947382022, 1.001635969302], ['fixed-beta', 0.25, 1114.75, 4.8883601505, 4.975537705305, 0.087177554805, 132.735728864873, 0.03359170467, 1.006919321703, 0.022508641558, 1.004625838153], ['fixed-beta', 0.5, 1166.5, 4.921947627072, 5.005784330039, 0.083836702967, 137.269703196257, 0.067179181242, 1.013837772489, 0.033587476571, 1.006870908758], ['fixed-beta', 1.0, 1270.0, 4.977412443707, 5.055101799761, 0.077689356054, 145.098445090092, 0.122643997877, 1.025262584456, 0.055464816635, 1.011268875827], ['fixed-beta', 2.0, 1477.0, 5.056606631371, 5.124106791402, 0.067500160031, 157.056659907123, 0.201838185541, 1.041575244585, 0.079194187664, 1.015910714364], ['fixed-beta', 5.0, 2098.0, 5.176123615349, 5.224267615846, 0.048144000497, 176.9953773116, 0.321355169519, 1.066193717189, 0.119516983978, 1.0236358081], ['fixed-beta', 10.0, 3133.0, 5.248767119817, 5.281250008572, 0.032482888755, 190.331467852982, 0.393998673987, 1.081157047629, 0.072643504468, 1.014034344978]], [['half-N-A-only', 2.07252966961, -2.78223877622, 0.426905977646], ['double-N-A-only', 6.601804884696, 1.747036438866, 1.359859889995], ['V+1-A-only', 4.854857933497, 8.9487667e-05, 1.000018432942], ['max(V-1,1)-A-only', 4.854678953852, -8.9491978e-05, 0.99998156617], ['beta0=1/V', 4.850519506909, -0.004248938921, 0.999124790612], ['beta0=1/N', 4.849874129597, -0.004894316233, 0.998991853826], ['beta0=sqrt(V)/N', 4.851958026764, -0.002810419066, 0.999421101316], ['uniform-shrinkage', 4.944988441179, 0.090219995349, 1.018583789599]], [['V1+1-add-hapax', 4.857344862158, 0.002576416328, 1.000530698087], ['max(V1-1,0)-remove-hapax', 4.852187945758, -0.002580500072, 0.999468460731]], [5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [0.187043606465, 0.182495279079, 0.175983740172, 0.204308166502, 0.208065154425, 0.210773588273, 0.20914149465, -0.264296313184, 1.038527812099, 1.037590933762, 1.036249667134, 1.042084018791, 1.042857894614, 1.043415786072, 1.043079602453, 0.945559439933, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, 0.0379110974, 0.036989215675, 0.035669418702, 0.041410379891, 0.042171868283, 0.042720829572, 0.042390027245, -0.053569130006, 6.568316085719, 6.408594764603, 6.179932333663, 7.174586941736, 7.306519193656, 7.401629900453, 7.344316491028, -9.281160463578, 0.020561247034, 0.019639365309, 0.018319568336, 0.024060529525, 0.024822017916, 0.025370979206, 0.025040176879, -0.070918980373, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 96.699032428236, 95.795373891651, 116.613284544887, 114.654641398337, 99.933116910748, 86.3231787697, 107.362092049146, 239.064782084357, 124.882202337189, 106.649032428236, 106.649032428236, -98.79085524101, -122.0019911652, -128.156235680889, 1.753395430184, 1.74635490253, 1.908550100954, 1.893290043445, 1.778592626151, 1.67255573061, 1.83647279082, 2.862586520438, 1.972974374092, 1.830917245471, 1.830917245471, 0.230306891253, 0.049465746357, 0.001517182882], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.036625566996, 0.049285767852, 0.049285767852], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.075959165003, 0.094510651229, 0.143796419081], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.076521443572, 0.09000938749, 0.233805806571], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.086693346951, 0.097543858446, 0.331349665017], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.079975214274, 0.086710266191, 0.418059931207], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.04511658227, 0.047375043209, 0.465434974417], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.11834498157, 0.120801889205, 0.586236863622], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037549348065, 0.037365769812, 0.623602633434], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.059115126194, 0.057477740101, 0.681080373534], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.028140499327, 0.026783182319, 0.707863555853], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.35595872578, 0.292136444147, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['DataError', 16, 0.015051740357, 0.01499105693, 0.06316104092, 0.012784683054, 4.855354336415, 0.000585890585, 1.000120683528, 4.934229521462, 0.000486652158, 1.000098637519, 4.850132452416, -0.004635993414, 0.999045063948, 4.92953671748, -0.004206151825, 0.999147472429], ['Optional', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['Path', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['SeedTriage', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['Sequence', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['Thresholds', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['_parse_finite', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['_runs', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['_write_fixture', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['add_argument', 10, 0.009407337723, 0.009380166442, 0.043897133446, 0.008885397231, 4.854897543222, 0.000129097392, 1.000026591874, 4.933904014589, 0.000161145284, 1.000032661873, 4.847589612712, -0.007178833118, 0.998521282076, 4.927280453963, -0.006462415342, 0.998690159679], ['anomalies', 22, 0.020696142992, 0.020601947418, 0.080255667309, 0.016244875874, 4.855660020876, 0.000891575046, 1.000183649345, 4.93442126703, 0.000678397725, 1.000137501638, 4.854932508528, 0.000164062699, 1.000033794135, 4.933283081119, -0.000459788186, 0.999906807428], ['append', 15, 0.014111006585, 0.014055908516, 0.060124179359, 0.01216997956, 4.855292062402, 0.000523616572, 1.000107856137, 4.934187906159, 0.000445036854, 1.000090202685, 4.849529748539, -0.005238697291, 0.998920917166, 4.929037356498, -0.004705512807, 0.99904625901], ['args', 12, 0.011288805268, 0.011250463272, 0.050618367585, 0.010245869556, 4.855075715099, 0.000307269269, 1.000063292261, 4.934036571857, 0.000293702552, 1.000059529359, 4.848129986262, -0.006638459568, 0.998632589867, 4.927815805469, -0.005927063835, 0.998798667869], ['bad', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['beside_script', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['bool', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['breach', 8, 0.007525870179, 0.007509869613, 0.036797056156, 0.007448241723, 4.854677338706, -9.1107124e-05, 0.999981233477, 4.93373020178, -1.2667525e-05, 0.999997432472, 4.847432439842, -0.007336005988, 0.998488907129, 4.92703449796, -0.006708371345, 0.998640307871], ['burst', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['burst_rows', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['c', 13, 0.01222953904, 0.012185611686, 0.053857679465, 0.010901551842, 4.855153517906, 0.000385072076, 1.00007931832, 4.934092206047, 0.000349336743, 1.000070805624, 4.848523875618, -0.006244570211, 0.998713724397, 4.928172668538, -0.005570200767, 0.998870998973], ['check', 14, 0.013170272813, 0.013120760101, 0.057024555675, 0.011542572129, 4.855225349974, 0.000456904144, 1.000094114508, 4.934142361844, 0.000399492539, 1.000080971496, 4.848992121673, -0.005776324156, 0.998810175146, 4.928581375804, -0.0051614935, 0.998953838164], ['checks', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['clean', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['closure', 14, 0.013170272813, 0.013120760101, 0.057024555675, 0.011542572129, 4.855225349974, 0.000456904144, 1.000094114508, 4.934142361844, 0.000399492539, 1.000080971496, 4.848992121673, -0.005776324156, 0.998810175146, 4.928581375804, -0.0051614935, 0.998953838164], ['closure_breach_episodes', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['closure_breach_rows', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['closure_fail_mm', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['closure_max_mm', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['closure_warn_mm', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['closure_warn_rows', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['column', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['cubes', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['current', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['d', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['default', 8, 0.007525870179, 0.007509869613, 0.036797056156, 0.007448241723, 4.854677338706, -9.1107124e-05, 0.999981233477, 4.93373020178, -1.2667525e-05, 0.999997432472, 4.847432439842, -0.007336005988, 0.998488907129, 4.92703449796, -0.006708371345, 0.998640307871], ['deltas', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['detail', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['dict', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['directory', 14, 0.013170272813, 0.013120760101, 0.057024555675, 0.011542572129, 4.855225349974, 0.000456904144, 1.000094114508, 4.934142361844, 0.000399492539, 1.000080971496, 4.848992121673, -0.005776324156, 0.998810175146, 4.928581375804, -0.0051614935, 0.998953838164], ['encoding', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['entry', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['events', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['exc', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['failed', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['fieldnames', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['final', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['final_outside_box', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['float', 20, 0.018814675447, 0.018731650589, 0.074752927654, 0.015131043971, 4.855568784118, 0.000800338288, 1.00016485612, 4.934366211406, 0.000623342101, 1.00012634264, 4.853125184272, -0.001643261558, 0.999661515976, 4.931907093169, -0.001835776136, 0.999627914104], ['frozen', 8, 0.007525870179, 0.007509869613, 0.036797056156, 0.007448241723, 4.854677338706, -9.1107124e-05, 0.999981233477, 4.93373020178, -1.2667525e-05, 0.999997432472, 4.847432439842, -0.007336005988, 0.998488907129, 4.92703449796, -0.006708371345, 0.998640307871], ['frozen_rows', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['get', 10, 0.009407337723, 0.009380166442, 0.043897133446, 0.008885397231, 4.854897543222, 0.000129097392, 1.000026591874, 4.933904014589, 0.000161145284, 1.000032661873, 4.847589612712, -0.007178833118, 0.998521282076, 4.927280453963, -0.006462415342, 0.998690159679], ['help', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['i', 13, 0.01222953904, 0.012185611686, 0.053857679465, 0.010901551842, 4.855153517906, 0.000385072076, 1.00007931832, 4.934092206047, 0.000349336743, 1.000070805624, 4.848523875618, -0.006244570211, 0.998713724397, 4.928172668538, -0.005570200767, 0.998870998973], ['int', 29, 0.027281279398, 0.027147986321, 0.098255015901, 0.019888197193, 4.855923475595, 0.001155029766, 1.000237916551, 4.934569909585, 0.000827040281, 1.000167629385, 4.862627126804, 0.007858680974, 1.001618755057, 4.938881086238, 0.005138216934, 1.001041444005], ['isinstance', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['isolated', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['join', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['json', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['key', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['len', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['lengths', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['lines', 8, 0.007525870179, 0.007509869613, 0.036797056156, 0.007448241723, 4.854677338706, -9.1107124e-05, 0.999981233477, 4.93373020178, -1.2667525e-05, 0.999997432472, 4.847432439842, -0.007336005988, 0.998488907129, 4.92703449796, -0.006708371345, 0.998640307871], ['list', 12, 0.011288805268, 0.011250463272, 0.050618367585, 0.010245869556, 4.855075715099, 0.000307269269, 1.000063292261, 4.934036571857, 0.000293702552, 1.000059529359, 4.848129986262, -0.006638459568, 0.998632589867, 4.927815805469, -0.005927063835, 0.998798667869], ['main', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['max', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['max_saturation_pct', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['missed', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['missed_pick', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['missing', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['missing_events', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['name', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['ok', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['outcome', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['parser', 12, 0.011288805268, 0.011250463272, 0.050618367585, 0.010245869556, 4.855075715099, 0.000307269269, 1.000063292261, 4.934036571857, 0.000293702552, 1.000059529359, 4.848129986262, -0.006638459568, 0.998632589867, 4.927815805469, -0.005927063835, 0.998798667869], ['part', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['path', 19, 0.017873941675, 0.017796502174, 0.071932094623, 0.01456006769, 4.855519599285, 0.000751153455, 1.000154724878, 4.934335765135, 0.00059289583, 1.000120171611, 4.852295618172, -0.002472827658, 0.999490639423, 4.931263694527, -0.002479174778, 0.999497506286], ['payload', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['pose', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['positive', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['previous', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['print', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['r', 35, 0.032925682032, 0.032758876809, 0.1123918919, 0.022749699733, 4.856102117034, 0.001333671204, 1.000274713659, 4.934661996027, 0.000919126722, 1.000186294006, 4.870666384473, 0.015897938644, 1.003274705853, 4.944446722934, 0.010703853629, 1.002169519959], ['range', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['raw', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['reader', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['result', 11, 0.010348071496, 0.010315314857, 0.047300570236, 0.009574300707, 4.854990858987, 0.000222413157, 1.00004581334, 4.933974336823, 0.000231467518, 1.000046915197, 4.847816269897, -0.006952175933, 0.998567969614, 4.927516218346, -0.006226650958, 0.99873794579], ['results', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['results_dir', 8, 0.007525870179, 0.007509869613, 0.036797056156, 0.007448241723, 4.854677338706, -9.1107124e-05, 0.999981233477, 4.93373020178, -1.2667525e-05, 0.999997432472, 4.847432439842, -0.007336005988, 0.998488907129, 4.92703449796, -0.006708371345, 0.998640307871], ['row', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['row_number', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['rows', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['saturated', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['saturated_rows', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['saturation_bursts', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['saturation_max_run', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['saturation_pct', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['saturation_runs', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['seed', 14, 0.013170272813, 0.013120760101, 0.057024555675, 0.011542572129, 4.855225349974, 0.000456904144, 1.000094114508, 4.934142361844, 0.000399492539, 1.000080971496, 4.848992121673, -0.005776324156, 0.998810175146, 4.928581375804, -0.0051614935, 0.998953838164], ['seeds', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['self', 14, 0.013170272813, 0.013120760101, 0.057024555675, 0.011542572129, 4.855225349974, 0.000456904144, 1.000094114508, 4.934142361844, 0.000399492539, 1.000080971496, 4.848992121673, -0.005776324156, 0.998810175146, 4.928581375804, -0.0051614935, 0.998953838164], ['self_test', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['stale', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['stale_frozen_rows', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['stale_gap_factor', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['stale_gaps', 5, 0.004703668862, 0.004704424369, 0.025208901533, 0.005102636238, 4.854202932962, -0.000565512868, 0.999883513936, 4.933317603427, -0.000425265878, 0.999913804613, 4.848134539163, -0.006633906667, 0.998633527687, 4.927431163362, -0.006311705943, 0.998720706346], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['stale_rows', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['str', 26, 0.024459078081, 0.024342541077, 0.090761617919, 0.018371428046, 4.855819496399, 0.001051050569, 1.000216498599, 4.934513074756, 0.000770205451, 1.000156109767, 4.85908690424, 0.00431845841, 1.000889529224, 4.936347787784, 0.002604918479, 1.000527980186], ['sum', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['taus', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['thresholds', 24, 0.022577610536, 0.022472244247, 0.085587128083, 0.017324038522, 4.855743150376, 0.000974704546, 1.000200772613, 4.934469825052, 0.000726955748, 1.000147343663, 4.856924235228, 0.002155789398, 1.00044405607, 4.934766992978, 0.001024123674, 1.000207575405], ['times', 10, 0.009407337723, 0.009380166442, 0.043897133446, 0.008885397231, 4.854897543222, 0.000129097392, 1.000026591874, 4.933904014589, 0.000161145284, 1.000032661873, 4.847589612712, -0.007178833118, 0.998521282076, 4.927280453963, -0.006462415342, 0.998690159679], ['torque_cap', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['triage', 31, 0.029162746943, 0.02901828315, 0.103086320216, 0.02086612114, 4.855986886891, 0.001218441062, 1.000250978203, 4.934603400659, 0.000860531354, 1.000174417552, 4.86517119243, 0.0104027466, 1.002142789448, 4.940667300775, 0.00692443147, 1.001403484465], ['triage_seed', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['tuple', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['type', 6, 0.005644402634, 0.005639572784, 0.029221585564, 0.005914859925, 4.85438899529, -0.00037945054, 0.999921839621, 4.933485704432, -0.000257164873, 0.999947876312, 4.847751511147, -0.007016934683, 0.998554630409, 4.927171629891, -0.006571239414, 0.998668102577], ['unsorted', 3, 0.002822201317, 0.00283412754, 0.016566993668, 0.003353392536, 4.853661861222, -0.001106584608, 0.99977206233, 4.932781357481, -0.000961511824, 0.999805115133, 4.849506590093, -0.005261855737, 0.998916146919, 4.928510231247, -0.005232638058, 0.998939418167], ['v', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469], ['value', 7, 0.006585136406, 0.006574721198, 0.033076746571, 0.006695198736, 4.85454420502, -0.00022424081, 0.999953810195, 4.933619711658, -0.000123157647, 0.999975037684, 4.847524738407, -0.007243707423, 0.998507919069, 4.927047197951, -0.006695671354, 0.99864288198], ['verified', 9, 0.008466603951, 0.008445018028, 0.04039946586, 0.008177420116, 4.85479389427, 2.5448441e-05, 1.000005241947, 4.933823583354, 8.0714049e-05, 1.000016359598, 4.847458291986, -0.007310153844, 0.998494232233, 4.927116536063, -0.006626333242, 0.998656935836], ['warn_only', 4, 0.003762935089, 0.003769275954, 0.021006795926, 0.00425207096, 4.853970709177, -0.000797736653, 0.999835679773, 4.933096210285, -0.00064665902, 0.999868931349, 4.848704323665, -0.006064122165, 0.998750893635, 4.927859694073, -0.005883175232, 0.998807563469]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005671802824, -0.006064122165, -0.007336005988, 0.015897938644], [-0.000397807229, -0.000565512868, -0.001106584608, 0.001333671204]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['anomalies'], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 0, 0, 0, 1, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.015897938644, 0.001333671204], ['triage', 31, 0.0104027466, 0.001218441062], ['int', 29, 0.007858680974, 0.001155029766], ['str', 26, 0.00431845841, 0.001051050569], ['thresholds', 24, 0.002155789398, 0.000974704546], ['anomalies', 22, 0.000164062699, 0.000891575046], ['float', 20, -0.001643261558, 0.000800338288], ['path', 19, -0.002472827658, 0.000751153455], ['DataError', 16, -0.004635993414, 0.000585890585], ['append', 15, -0.005238697291, 0.000523616572]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005261855737, -0.001106584608], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005261855737, -0.001106584608], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005261855737, -0.001106584608], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005261855737, -0.001106584608], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005261855737, -0.001106584608], ['DEFAULT_TORQUE_CAP', 3, -0.005261855737, -0.001106584608], ['TORQUE_COLUMNS', 3, -0.005261855737, -0.001106584608], ['_runs', 3, -0.005261855737, -0.001106584608], ['bad', 3, -0.005261855737, -0.001106584608], ['beside_script', 3, -0.005261855737, -0.001106584608]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-wolpert-wolf" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

