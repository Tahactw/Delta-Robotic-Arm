"""Identifier-jeffreys parity for log_triage.py (Issue #6141, static, no sim).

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
Plugin H=-sum p_i ln p_i (nats). Primary Jeffreys prior a0=1/2 per type; A0=N+V*a0; q_i=(f_i+a0)/A0;
H_j=psi(A0+1)-sum q_i psi(f_i+a0+1) (posterior expected entropy under
symmetric Dirichlet(1/2)); Hq=-sum q_i ln q_i.
Var_j=max(0,sum q_i(psi(f_i+a0+1)-psi(A0+1))^2-psi1(A0+1)
+sum q_i psi1(f_i+a0+1)-(sum q_i psi1(f_i+a0+1))^2
/(1+sum q_i psi1(f_i+a0+1))) pinned exactly as written; sd_j=sqrt(Var_j).
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,a0,A0,H_j,H_j/ln2,H_j/ln10,exp(H_j),H_j/lnV,
redundancy,gap lnV-H_j,correction H_j-H,(H_j-H)/H,
(H_j-H)/(lnV-H),H_j/H,lnV,Hq,Jensen gap Hq-H_j,q min,q max,q mean,
prior mass share V*a0/A0,data mass share N/A0,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,Var_j,sd_j,CV sd_j/H_j,
H_j-sd,H_j+sd,H_j-2sd,H_j+2sd,H_j-3sd,H_j+3sd,(lnV-H_j)/sd_j].
grids rows [grid,a,A,H(a),Hq(a),Jensen gap,exp(H(a)),prior mass
share V*a/A,H(a)-H_j,H(a)/H_j,successive diff,successive ratio]
(first row of each grid successive 0.0/0.0): fixed a
0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10 (a=0.5 Jeffreys primary,
a=1 Laplace) plus a=m/sqrt(N) m in 0.01,0.03,0.1,0.3,1,3,10,30,100
(m=1 Wolpert-Wolf a=1/sqrt(N)).
variants/sens rows [label,H_variant,H_variant-H_j,H_variant/H_j]:
a0 with N halved/doubled in A only, V+1 and max(V-1,1) in A only,
a0=1/V, a0=1/N, uniform-target shrinkage
q_i'=(1-lambda)p_i+lambda/V lambda=V*a0/A0 entropy.
sens: V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax
type (N,V,spectrum rebuilt; no-op removal if V_1==0), delta/ratio.
comparators [Wolpert-Wolf H_ww (beta0=1/sqrt(N) in same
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
pairs_vs: entropy comparators [H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,
Renyi-2] diffs then ratios vs H_j, diffs then ratios vs H,
(comp-H_j)/sd_j,(comp-H_j)/sd_b,(comp-H)/sd_j,(comp-H)/sd_b;
richness comparators diffs then ratios vs exp(H_j).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,posterior-mean mass share V_k(k+a0)/A0
(f_i>10 sum q_i),expected-entropy contribution share
V_k((k+a0)/A0)(psi(A0+1)-psi(k+a0+1))/H_j (f_i>10 per type),
cumulative], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_j,delta,ratio,loo sd_j,delta,ratio,lot H_j,delta,ratio,
lot sd_j,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_j delta,
loo H_j delta; lot H_j delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_j delta.
Zero identifier-jeffreys anchors in repo Markdown (code search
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
        b=0.5 if beta is None else beta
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
    prim=ww(freq); a0=prim["beta"]; A0=prim["A"]; Hww=prim["H"]; sd_j=prim["sd"]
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
          r(prim["var"]),r(sd_j),r(div(sd_j,Hww)),
          r(Hww-sd_j),r(Hww+sd_j),r(Hww-2*sd_j),r(Hww+2*sd_j),
          r(Hww-3*sd_j),r(Hww+3*sd_j),r(div(lnV-Hww,sd_j))]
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
           +grid_rows("m/sqrt(N)",[m/math.sqrt(total) if total>0 else 0.0 for m in [0.01,0.03,0.1,0.3,1,3,10,30,100]]))
    def vrow(label,Hx):
        return [label,r(Hx),r(Hx-Hww),r(div(Hx,Hww))]
    variants=[]
    variants.append(vrow("half-N-A-only",ww(freq,beta=a0,A_override=total/2+n*a0)["H"]))
    variants.append(vrow("double-N-A-only",ww(freq,beta=a0,A_override=2*total+n*a0)["H"]))
    variants.append(vrow("V+1-A-only",ww(freq,beta=a0,A_override=total+(n+1)*a0)["H"]))
    variants.append(vrow("max(V-1,1)-A-only",ww(freq,beta=a0,A_override=total+max(n-1,1)*a0)["H"]))
    variants.append(vrow("a0=1/V",ww(freq,beta=div(1,n))["H"]))
    variants.append(vrow("a0=1/N",ww(freq,beta=div(1,total))["H"]))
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
    Hww_comp=ww(freq,beta=div(1,math.sqrt(total)) if total>0 else 0.0)["H"]
    ent_comp=[Hww_comp,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hww_comp),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hww)
    pairs_vs=([r(x-Hww) for x in ent_comp]+[r(div(x,Hww)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hww,sd_j)) for x in ent_comp]
              +[r(div(x-Hww,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_j)) for x in ent_comp]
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
                       r(loo["sd"]),r(loo["sd"]-sd_j),r(div(loo["sd"],sd_j)),
                       r(lot["H"]),r(lot["H"]-Hww),r(div(lot["H"],Hww)),
                       r(lot["sd"]),r(lot["sd"]-sd_j),r(div(lot["sd"],sd_j))])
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


class TestLogTriageIdentJeffreys(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.5, 1166.5, 4.921947627072, 7.100869433092, 2.137574694654, 137.269703196257, 0.922971530636, 0.077028469364, 0.410771166194, -0.018420519286, -0.003728572191, -0.046949124287, 0.996271427809, 5.332718793265, 5.005784330039, 0.083836702967, 0.001285897985, 0.030432918988, 0.004830917874, 0.088726960994, 0.911273039006, 0.061535198484, 0.006469861541, 0.00390818839, 0.003680956769, 0.00094640193, 24.93344108273, 4.993339672276, 1.014504836421, -0.071392045205, 9.915287299348, -5.064731717481, 14.908626971625, -10.058071389757, 19.901966643901, 0.082263814031], [['fixed-a', 0.001, 1063.207, 4.84988397312, 4.940520245047, 0.090636271927, 127.725569387001, 0.000194693978, -0.072063653951, 0.985358711752, 0.0, 0.0], ['fixed-a', 0.01, 1065.07, 4.851374723427, 4.941884673556, 0.090509950129, 127.916118313919, 0.001943534228, -0.070572903644, 0.985661589884, 0.001490750307, 1.000307378551], ['fixed-a', 0.05, 1073.35, 4.857904126921, 4.947853297194, 0.089949170273, 128.754066938998, 0.009642707411, -0.064043500151, 0.986988179273, 0.006529403493, 1.001345887272], ['fixed-a', 0.1, 1083.7, 4.865851508942, 4.955101894627, 0.089250385685, 129.781401599051, 0.019101227277, -0.056096118129, 0.988602861635, 0.007947382022, 1.001635969302], ['fixed-a', 0.25, 1114.75, 4.8883601505, 4.975537705305, 0.087177554805, 132.735728864873, 0.04642296479, -0.033587476571, 0.993175978471, 0.022508641558, 1.004625838153], ['fixed-a', 0.5, 1166.5, 4.921947627072, 5.005784330039, 0.083836702967, 137.269703196257, 0.088726960994, 0.0, 1.0, 0.033587476571, 1.006870908758], ['fixed-a', 1.0, 1270.0, 4.977412443707, 5.055101799761, 0.077689356054, 145.098445090092, 0.162992125984, 0.055464816635, 1.011268875827, 0.055464816635, 1.011268875827], ['fixed-a', 2.0, 1477.0, 5.056606631371, 5.124106791402, 0.067500160031, 157.056659907123, 0.280297901151, 0.134659004299, 1.027358886055, 0.079194187664, 1.015910714364], ['fixed-a', 5.0, 2098.0, 5.176123615349, 5.224267615846, 0.048144000497, 176.9953773116, 0.493326978074, 0.254175988277, 1.051641343536, 0.119516983978, 1.0236358081], ['fixed-a', 10.0, 3133.0, 5.248767119817, 5.281250008572, 0.032482888755, 190.331467852982, 0.66070858602, 0.326819492745, 1.066400440945, 0.072643504468, 1.014034344978], ['m/sqrt(N)', 0.000306713836, 1063.063489764066, 4.849768803325, 4.940414807702, 0.090646004377, 127.710860106373, 5.9723398e-05, -0.072178823747, 0.985335312519, 0.0, 0.0], ['m/sqrt(N)', 0.000920141508, 1063.190469292197, 4.849870709347, 4.940508102328, 0.09063739298, 127.723875275255, 0.000179148796, -0.072076917725, 0.98535601693, 0.000101906022, 1.000021012553], ['m/sqrt(N)', 0.003067138361, 1063.634897640656, 4.850227084694, 4.940834339173, 0.090607254478, 127.76940102728, 0.000596913134, -0.071720542377, 0.985428422281, 0.000356375347, 1.000073481412], ['m/sqrt(N)', 0.009201415082, 1064.904692921969, 4.851242771931, 4.941763929085, 0.090521157154, 127.899240704171, 0.001788604121, -0.070704855141, 0.985634781087, 0.001015687236, 1.000209410244], ['m/sqrt(N)', 0.030671383607, 1069.348976406563, 4.85476844583, 4.944988441179, 0.090219995349, 128.350967571764, 0.005937235221, -0.067179181242, 0.986351097912, 0.003525673899, 1.000726756847], ['m/sqrt(N)', 0.09201415082, 1082.046929219691, 4.864597777206, 4.953959567973, 0.089361790768, 129.61879249242, 0.017602683123, -0.057349849866, 0.988348138946, 0.009829331376, 1.002024675633], ['m/sqrt(N)', 0.306713836066, 1126.489764065635, 4.896385939111, 4.982791764383, 0.086405825272, 133.805324197518, 0.056360711025, -0.025561687961, 0.994806590826, 0.031788161905, 1.006534592038], ['m/sqrt(N)', 0.920141508198, 1253.469292196907, 4.969439625854, 5.048060987764, 0.07862136191, 143.946201036272, 0.151953696339, 0.047491998782, 1.009649025626, 0.073053686743, 1.014919920049], ['m/sqrt(N)', 3.067138360659, 1697.897640656355, 5.112893769066, 5.171988826369, 0.059095057303, 166.150460944816, 0.373931634896, 0.190946141994, 1.038794834172, 0.143454143212, 1.028867267542]], [['half-N-A-only', 2.522767047703, -2.399180579369, 0.512554630575], ['double-N-A-only', 6.58995661817, 1.668008991098, 1.338892064175], ['V+1-A-only', 4.92329296975, 0.001345342678, 1.000273335431], ['max(V-1,1)-A-only', 4.920601314388, -0.001346312684, 0.999726467491], ['a0=1/V', 4.850519506909, -0.071428120163, 0.985487834172], ['a0=1/N', 4.849874129597, -0.072073497475, 0.985356711827], ['uniform-shrinkage', 5.005784330039, 0.083836702967, 1.017033237515]], [['V1+1-add-hapax', 4.925077723251, 0.00313009618, 1.000635946665], ['max(V1-1,0)-remove-hapax', 4.918811126222, -0.00313650085, 0.999362752088]], [4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.067179181242, 0.119864425223, 0.115316097837, 0.10880455893, 0.13712898526, 0.140885973183, 0.143594407031, 0.141962313408, -0.331475494426, 0.986351097912, 1.024353047676, 1.023428956701, 1.022105996889, 1.027860716052, 1.028624029319, 1.029174306171, 1.02884271109, 0.93265359172, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.013453757535, 0.024004861093, 0.023093982265, 0.021789937411, 0.02746237874, 0.028214778571, 0.028757187865, 0.02843033375, -0.066383526093, -2.359097459232, 4.209218626487, 4.049497305371, 3.820834874431, 4.815489482504, 4.947421734424, 5.042532441222, 4.985219031797, -11.64025792281, -0.017142775406, 0.020315843222, 0.019404964395, 0.01810091954, 0.02377336087, 0.0245257607, 0.025068169995, 0.024741315879, -0.070072543964, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 87.780296803743, 86.876638267158, 107.694548920394, 105.735905773843, 91.014381286255, 77.404443145207, 98.443356424653, 230.146046459864, 115.963466712696, 97.730296803743, 97.730296803743, -107.709590865504, -130.920726789693, -137.074971305382, 1.639473203189, 1.632890115184, 1.784547109907, 1.770278534242, 1.663033278043, 1.56388584912, 1.717152832216, 2.676597538284, 1.844785586423, 1.711958243721, 1.711958243721, 0.215343310596, 0.046251840419, 0.00141860794], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.048864123446, 0.063131243132, 0.063131243132], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.085726532362, 0.103789688023, 0.166920931155], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.081011573082, 0.093378611942, 0.260299543097], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.088726960994, 0.098265857726, 0.358565400823], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.080154307758, 0.085810648434, 0.444376049257], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044577796828, 0.046330193408, 0.490706242664], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115730818688, 0.117145214315, 0.607851456979], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036433776254, 0.036008189092, 0.64385964607], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057008144021, 0.055123021481, 0.698982667552], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027003857694, 0.025588388997, 0.724571056548], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.334762108873, 0.275428943452, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['DataError', 16, 0.015051740357, 0.01414487784, 0.06316104092, 0.012784683054, 4.922491054443, 0.000543427371, 1.000110409011, 4.993786047624, 0.000446375347, 1.000089394148, 4.917652575615, -0.004295051457, 0.999127367501, 4.989334033006, -0.00400563927, 0.999197803568], ['Optional', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['Path', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['SeedTriage', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['Sequence', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['Thresholds', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['_parse_finite', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['_runs', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['_write_fixture', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['add_argument', 10, 0.009407337723, 0.009001285898, 0.043897133446, 0.008885397231, 4.922088008251, 0.000140381179, 1.000028521469, 4.993498506567, 0.000158834291, 1.00003180923, 4.915252858056, -0.006694769015, 0.998639813033, 4.987245866624, -0.006093805652, 0.998779613234], ['anomalies', 22, 0.020696142992, 0.019288469781, 0.080255667309, 0.016244875874, 4.922764222301, 0.000816595229, 1.000165908964, 4.993958671978, 0.000618999702, 1.00012396507, 4.922055097524, 0.000107470453, 1.000021834944, 4.992750594539, -0.000589077737, 0.999882027305], ['append', 15, 0.014111006585, 0.013287612516, 0.060124179359, 0.01216997956, 4.922435699549, 0.000488072477, 1.000099162469, 4.993748884603, 0.000409212326, 1.00008195163, 4.91709440706, -0.004853220011, 0.9990139635, 4.988876639092, -0.004463033184, 0.999106202767], ['args', 12, 0.011288805268, 0.010715816545, 0.050618367585, 0.010245869556, 4.922244331388, 0.000296704316, 1.000060281892, 4.993614708296, 0.000275036019, 1.000055080575, 4.91578165301, -0.006165974062, 0.998747249152, 4.987750356236, -0.005589316041, 0.998880645739], ['bad', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['beside_script', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['bool', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['breach', 8, 0.007525870179, 0.007286755251, 0.036797056156, 0.007448241723, 4.921896751093, -5.0875978e-05, 0.999989663446, 4.993348199381, 8.527104e-06, 1.000001707696, 4.9150593578, -0.006888269272, 0.998600499275, 4.986994094086, -0.00634557819, 0.998729191562], ['burst', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['burst_rows', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['c', 13, 0.01222953904, 0.011573081869, 0.053857679465, 0.010901551842, 4.922312971457, 0.000365344385, 1.000074227605, 4.993663853963, 0.000324181687, 1.000064922819, 4.91615495847, -0.005792668602, 0.998823094222, 4.988081170055, -0.005258502222, 0.998946896753], ['check', 14, 0.013170272813, 0.012430347192, 0.057024555675, 0.011542572129, 4.922376527076, 0.000428900004, 1.000087140302, 4.993708341905, 0.000368669628, 1.000073832275, 4.916593965308, -0.005353661764, 0.998912287946, 4.988457901511, -0.004881770766, 0.999022343544], ['checks', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['clean', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['closure', 14, 0.013170272813, 0.012430347192, 0.057024555675, 0.011542572129, 4.922376527076, 0.000428900004, 1.000087140302, 4.993708341905, 0.000368669628, 1.000073832275, 4.916593965308, -0.005353661764, 0.998912287946, 4.988457901511, -0.004881770766, 0.999022343544], ['closure_breach_episodes', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['closure_breach_rows', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['closure_fail_mm', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['closure_max_mm', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['closure_warn_mm', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['closure_warn_rows', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['column', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['cubes', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['current', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['d', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['default', 8, 0.007525870179, 0.007286755251, 0.036797056156, 0.007448241723, 4.921896751093, -5.0875978e-05, 0.999989663446, 4.993348199381, 8.527104e-06, 1.000001707696, 4.9150593578, -0.006888269272, 0.998600499275, 4.986994094086, -0.00634557819, 0.998729191562], ['deltas', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['detail', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['dict', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['directory', 14, 0.013170272813, 0.012430347192, 0.057024555675, 0.011542572129, 4.922376527076, 0.000428900004, 1.000087140302, 4.993708341905, 0.000368669628, 1.000073832275, 4.916593965308, -0.005353661764, 0.998912287946, 4.988457901511, -0.004881770766, 0.999022343544], ['encoding', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['entry', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['events', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['exc', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['failed', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['fieldnames', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['final', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['final_outside_box', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['float', 20, 0.018814675447, 0.017573939134, 0.074752927654, 0.015131043971, 4.922682461584, 0.000734834512, 1.000149297507, 4.993908877861, 0.000569205585, 1.000113992963, 4.920402797452, -0.00154482962, 0.999686134486, 4.991497405769, -0.001842266508, 0.99963105524], ['frozen', 8, 0.007525870179, 0.007286755251, 0.036797056156, 0.007448241723, 4.921896751093, -5.0875978e-05, 0.999989663446, 4.993348199381, 8.527104e-06, 1.000001707696, 4.9150593578, -0.006888269272, 0.998600499275, 4.986994094086, -0.00634557819, 0.998729191562], ['frozen_rows', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['get', 10, 0.009407337723, 0.009001285898, 0.043897133446, 0.008885397231, 4.922088008251, 0.000140381179, 1.000028521469, 4.993498506567, 0.000158834291, 1.00003180923, 4.915252858056, -0.006694769015, 0.998639813033, 4.987245866624, -0.006093805652, 0.998779613234], ['help', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['i', 13, 0.01222953904, 0.011573081869, 0.053857679465, 0.010901551842, 4.922312971457, 0.000365344385, 1.000074227605, 4.993663853963, 0.000324181687, 1.000064922819, 4.91615495847, -0.005792668602, 0.998823094222, 4.988081170055, -0.005258502222, 0.998946896753], ['int', 29, 0.027281279398, 0.025289327047, 0.098255015901, 0.019888197193, 4.923001216599, 0.001053589527, 1.000214059475, 4.99409400385, 0.000754331574, 1.000151067547, 4.929061376046, 0.007113748975, 1.001445311798, 4.997843586779, 0.004503914503, 1.000901984403], ['isinstance', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['isolated', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['join', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['json', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['key', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['len', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['lengths', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['lines', 8, 0.007525870179, 0.007286755251, 0.036797056156, 0.007448241723, 4.921896751093, -5.0875978e-05, 0.999989663446, 4.993348199381, 8.527104e-06, 1.000001707696, 4.9150593578, -0.006888269272, 0.998600499275, 4.986994094086, -0.00634557819, 0.998729191562], ['list', 12, 0.011288805268, 0.010715816545, 0.050618367585, 0.010245869556, 4.922244331388, 0.000296704316, 1.000060281892, 4.993614708296, 0.000275036019, 1.000055080575, 4.91578165301, -0.006165974062, 0.998747249152, 4.987750356236, -0.005589316041, 0.998880645739], ['main', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['max', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['max_saturation_pct', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['missed', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['missed_pick', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['missing', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['missing_events', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['name', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['ok', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['outcome', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['parser', 12, 0.011288805268, 0.010715816545, 0.050618367585, 0.010245869556, 4.922244331388, 0.000296704316, 1.000060281892, 4.993614708296, 0.000275036019, 1.000055080575, 4.91578165301, -0.006165974062, 0.998747249152, 4.987750356236, -0.005589316041, 0.998880645739], ['part', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['path', 19, 0.017873941675, 0.016716673811, 0.071932094623, 0.01456006769, 4.92263846154, 0.000690834468, 1.000140357948, 4.993881419385, 0.000541747109, 1.000108493943, 4.919642753809, -0.002304873263, 0.999531715199, 4.990910966561, -0.002428705716, 0.999513610955], ['payload', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['pose', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['positive', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['previous', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['print', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['r', 35, 0.032925682032, 0.030432918988, 0.1123918919, 0.022749699733, 4.923162552254, 0.001214925182, 1.000246838299, 4.994178499744, 0.000838827467, 1.000167989266, 4.936358202942, 0.014410575871, 1.002927819831, 5.002905382966, 0.009565710689, 1.001915693968], ['range', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['raw', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['reader', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['result', 11, 0.010348071496, 0.009858551222, 0.047300570236, 0.009574300707, 4.922169722618, 0.000222095546, 1.000045123509, 4.993559991244, 0.000220318968, 1.000044122568, 4.915479008296, -0.006468618776, 0.99868576034, 4.987470079365, -0.005869592912, 0.998824515595], ['results', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['results_dir', 8, 0.007525870179, 0.007286755251, 0.036797056156, 0.007448241723, 4.921896751093, -5.0875978e-05, 0.999989663446, 4.993348199381, 8.527104e-06, 1.000001707696, 4.9150593578, -0.006888269272, 0.998600499275, 4.986994094086, -0.00634557819, 0.998729191562], ['row', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['row_number', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['rows', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['saturated', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['saturated_rows', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['saturation_bursts', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['saturation_max_run', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['saturation_pct', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['saturation_runs', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['seed', 14, 0.013170272813, 0.012430347192, 0.057024555675, 0.011542572129, 4.922376527076, 0.000428900004, 1.000087140302, 4.993708341905, 0.000368669628, 1.000073832275, 4.916593965308, -0.005353661764, 0.998912287946, 4.988457901511, -0.004881770766, 0.999022343544], ['seeds', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['self', 14, 0.013170272813, 0.012430347192, 0.057024555675, 0.011542572129, 4.922376527076, 0.000428900004, 1.000087140302, 4.993708341905, 0.000368669628, 1.000073832275, 4.916593965308, -0.005353661764, 0.998912287946, 4.988457901511, -0.004881770766, 0.999022343544], ['self_test', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['stale', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['stale_frozen_rows', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['stale_gap_factor', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['stale_gaps', 5, 0.004703668862, 0.00471495928, 0.025208901533, 0.005102636238, 4.921494350691, -0.000453276381, 0.99990790711, 4.99300227233, -0.000337399947, 0.999932430003, 4.915578129646, -0.006369497426, 0.998705898984, 4.98727222856, -0.006067443717, 0.998784892654], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['stale_rows', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['str', 26, 0.024459078081, 0.022717531076, 0.090761617919, 0.018371428046, 4.922907533883, 0.000959906811, 1.000195025808, 4.994042105066, 0.00070243279, 1.000140673945, 4.925841831166, 0.003894204094, 1.000791191697, 4.995539372696, 0.00219970042, 1.000440526895], ['sum', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['taus', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['thresholds', 24, 0.022577610536, 0.021003000429, 0.085587128083, 0.017324038522, 4.922838866348, 0.000891239276, 1.000181074514, 4.994002738749, 0.000663066473, 1.00013279018, 4.92387207309, 0.001924446018, 1.000390992787, 4.994101173128, 0.000761500852, 1.000152503315], ['times', 10, 0.009407337723, 0.009001285898, 0.043897133446, 0.008885397231, 4.922088008251, 0.000140381179, 1.000028521469, 4.993498506567, 0.000158834291, 1.00003180923, 4.915252858056, -0.006694769015, 0.998639813033, 4.987245866624, -0.006093805652, 0.998779613234], ['torque_cap', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['triage', 31, 0.029162746943, 0.027003857694, 0.103086320216, 0.02086612114, 4.923058432549, 0.001110805477, 1.000225684132, 4.99412467556, 0.000785003283, 1.000157210071, 4.931372265831, 0.009424638759, 1.001914818985, 4.999468106404, 0.006128434128, 1.001227321699], ['triage_seed', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['tuple', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['type', 6, 0.005644402634, 0.005572224604, 0.029221585564, 0.005914859925, 4.921650350847, -0.000297276225, 0.999939601912, 4.993141203791, -0.000198468485, 0.999960253358, 4.91527802896, -0.006669598112, 0.998644927046, 4.987071931494, -0.006267740782, 0.998744779808], ['unsorted', 3, 0.002822201317, 0.003000428633, 0.016566993668, 0.003353392536, 4.921058540731, -0.000889086341, 0.999819362901, 4.992580975217, -0.00075869706, 0.999848058192, 4.916682751673, -0.005264875399, 0.998930326814, 4.98813114715, -0.005208525127, 0.998956905504], ['v', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017], ['value', 7, 0.006585136406, 0.006429489927, 0.033076746571, 0.006695198736, 4.921782350979, -0.000165276093, 0.999966420591, 4.993253976238, -8.5696039e-05, 0.999982837931, 4.915110894642, -0.00683673243, 0.998610970098, 4.986985365287, -0.006354306989, 0.998727443473], ['verified', 9, 0.008466603951, 0.008144020574, 0.04039946586, 0.008177420116, 4.921997692371, 5.0065299e-05, 1.000010171847, 4.993428648978, 8.8976702e-05, 1.000017819077, 4.915110161099, -0.006837465973, 0.998610821063, 4.987084434165, -0.006255238111, 0.998747283677], ['warn_only', 4, 0.003762935089, 0.003857693956, 0.021006795926, 0.00425207096, 4.921303683834, -0.000643943238, 0.999869169019, 4.992824034839, -0.000515637438, 0.999896734957, 4.916034925089, -0.005912701982, 0.998798706847, 4.987612266817, -0.005727405459, 0.998852991017]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005462590687, -0.005912701982, -0.006888269272, 0.014410575871], [-0.00030128725, -0.000453276381, -0.000889086341, 0.001214925182]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['anomalies'], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 0, 0, 0, 1, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.014410575871, 0.001214925182], ['triage', 31, 0.009424638759, 0.001110805477], ['int', 29, 0.007113748975, 0.001053589527], ['str', 26, 0.003894204094, 0.000959906811], ['thresholds', 24, 0.001924446018, 0.000891239276], ['anomalies', 22, 0.000107470453, 0.000816595229], ['float', 20, -0.00154482962, 0.000734834512], ['path', 19, -0.002304873263, 0.000690834468], ['DataError', 16, -0.004295051457, 0.000543427371], ['append', 15, -0.004853220011, 0.000488072477]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005264875399, -0.000889086341], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005264875399, -0.000889086341], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005264875399, -0.000889086341], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005264875399, -0.000889086341], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005264875399, -0.000889086341], ['DEFAULT_TORQUE_CAP', 3, -0.005264875399, -0.000889086341], ['TORQUE_COLUMNS', 3, -0.005264875399, -0.000889086341], ['_runs', 3, -0.005264875399, -0.000889086341], ['bad', 3, -0.005264875399, -0.000889086341], ['beside_script', 3, -0.005264875399, -0.000889086341]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jeffreys" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

