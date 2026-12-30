"""Identifier-jeffreys parity for kinematics.py (Issue #6140, static, no sim).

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


class TestKinematicsIdentJeffreys(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.5, 230.0, 3.670093946326, 5.294826335962, 1.593901548956, 39.25559360589, 0.903865400104, 0.096134599896, 0.39034906422, -0.040431535115, -0.010896444538, -0.115545897969, 0.989103555462, 4.060443010546, 3.78652409231, 0.116430145984, 0.00652173913, 0.115217391304, 0.01724137931, 0.126086956522, 0.873913043478, 0.075297425914, 0.018120464598, 0.004955341396, 0.004763717674, 0.001212743359, 14.200924899842, 3.768411455752, 1.026788826352, -0.098317509425, 7.438505402078, -3.866728965177, 11.20691685783, -7.635140420929, 14.975328313582, 0.10358451268], [['fixed-a', 0.001, 201.058, 3.5799459696, 3.710710668617, 0.130764699017, 35.871602637665, 0.000288473973, -0.090147976726, 0.975437147374, 0.0, 0.0], ['fixed-a', 0.01, 201.58, 3.581886312881, 3.712370132079, 0.130483819198, 35.941273431597, 0.00287726957, -0.088207633445, 0.975965837732, 0.001940343281, 1.00054200351], ['fixed-a', 0.05, 203.9, 3.590346819909, 3.71959154154, 0.12924472163, 36.246644804851, 0.014222658166, -0.079747126417, 0.978271093987, 0.008460507028, 1.002362025561], ['fixed-a', 0.1, 206.8, 3.60056127508, 3.728279026861, 0.127717751781, 36.618781886502, 0.028046421663, -0.069532671246, 0.981054253035, 0.010214455171, 1.002844977291], ['fixed-a', 0.25, 215.5, 3.628997656105, 3.752287252783, 0.123289596678, 37.675034344269, 0.067285382831, -0.041096290221, 0.988802387399, 0.028436381025, 1.007897763391], ['fixed-a', 0.5, 230.0, 3.670093946326, 3.78652409231, 0.116430145984, 39.25559360589, 0.126086956522, 0.0, 1.0, 0.041096290221, 1.011324419059], ['fixed-a', 1.0, 259.0, 3.734540874842, 3.839087070877, 0.104546196035, 41.868798130984, 0.223938223938, 0.064446928516, 1.017560021476, 0.064446928516, 1.017560021476], ['fixed-a', 2.0, 317.0, 3.819465442118, 3.906001417383, 0.086535975265, 45.57983674642, 0.365930599369, 0.149371495791, 1.040699638204, 0.084924567276, 1.022740296631], ['fixed-a', 5.0, 491.0, 3.93281563544, 3.98958860074, 0.0567729653, 51.050515139427, 0.590631364562, 0.262721689113, 1.07158445886, 0.113350193322, 1.029676978373], ['fixed-a', 10.0, 781.0, 3.993761039239, 4.029773601732, 0.036012562493, 54.258574717495, 0.742637644046, 0.323667092913, 1.08819041083, 0.060945403799, 1.015496633824], ['m/sqrt(N)', 0.000705345616, 201.04091004572, 3.579882211594, 3.710656119145, 0.130773907551, 35.869315608733, 0.000203491149, -0.090211734732, 0.975419775065, 0.0, 0.0], ['m/sqrt(N)', 0.002116036848, 201.122730137159, 3.580187326281, 3.710917154212, 0.130729827932, 35.880261533499, 0.000610225095, -0.089906620046, 0.975502910454, 0.000305114686, 1.00008523037], ['m/sqrt(N)', 0.007053456159, 201.409100457198, 3.581252566385, 3.711828260936, 0.130575694552, 35.918502991584, 0.002031191521, -0.088841379942, 0.975793159183, 0.001065240104, 1.000297537533], ['m/sqrt(N)', 0.021160368476, 202.227301371594, 3.584273474696, 3.714410043351, 0.130136568655, 36.027173555056, 0.006068920286, -0.085820471631, 0.976616273892, 0.003020908311, 1.000843534002], ['m/sqrt(N)', 0.070534561586, 205.09100457198, 3.594589280405, 3.723203896868, 0.128614616463, 36.400746417408, 0.019947264779, -0.075504665921, 0.979427048183, 0.010315805709, 1.002878074394], ['m/sqrt(N)', 0.211603684758, 213.27301371594, 3.622015937243, 3.746416806387, 0.124400869144, 37.412913936594, 0.057546022828, -0.048078009083, 0.986900060384, 0.027426656838, 1.007629983483], ['m/sqrt(N)', 0.705345615859, 241.910045719799, 3.699032223971, 3.810300942254, 0.111268718284, 40.408179363626, 0.169112636881, 0.028938277644, 1.007884887435, 0.077016286728, 1.021263375993], ['m/sqrt(N)', 2.116036847576, 323.730137159396, 3.826834638177, 3.911662321399, 0.084827683222, 45.916964153064, 0.379112486209, 0.15674069185, 1.042707542134, 0.127802414206, 1.034550230024], ['m/sqrt(N)', 7.053456158586, 610.100457197987, 3.966556592798, 4.012468448299, 0.045911855501, 52.802397284568, 0.670546059049, 0.296462646472, 1.080777944872, 0.139721954622, 1.036511103257]], [['half-N-A-only', 1.723627486731, -1.946466459595, 0.469641244049], ['double-N-A-only', 5.122636014865, 1.452542068539, 1.395777898272], ['V+1-A-only', 3.676100612496, 0.00600666617, 1.001636651883], ['max(V-1,1)-A-only', 3.664065843502, -0.006028102824, 0.998357507216], ['a0=1/V', 3.583437591948, -0.086656354379, 0.976388518756], ['a0=1/N', 3.580804673434, -0.089289272893, 0.975671120631], ['uniform-shrinkage', 3.78652409231, 0.116430145984, 1.031724023332]], [['V1+1-add-hapax', 3.683494059226, 0.013400112899, 1.003651163457], ['max(V1-1,0)-remove-hapax', 3.656560714427, -0.013533231899, 0.996312565265]], [3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.075504665921, 0.192099979053, 0.182222579891, 0.170760810405, 0.233967655708, 0.17354680667, 0.260459933936, 0.228587884639, -0.397160525866, 0.979427048183, 1.052341978669, 1.049650658146, 1.046527640137, 1.063749772929, 1.047286747753, 1.070968192571, 1.062283932777, 0.891784643207, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.02003620539, 0.050976381244, 0.048355277026, 0.045313738271, 0.062086547198, 0.046053040839, 0.069116638932, 0.060658950681, -0.105392028055, -1.090796101026, 2.775218002775, 2.632521808278, 2.466936631333, 3.380069344033, 2.507185188507, 3.762796337734, 3.302349202713, -5.737673927963, -0.030765271361, 0.040247315273, 0.037626211055, 0.0345846723, 0.051357481226, 0.035323974868, 0.058387572961, 0.04992988471, -0.116121094026, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 23.24440639411, 22.626759335287, 30.684704901573, 26.803709876697, 26.127289835824, 22.42694607665, 23.075377376, 73.212491500493, 35.708780291817, 30.74440639411, 30.74440639411, -28.507578738146, -35.16458903391, -38.96703639196, 1.592129789896, 1.576395801384, 1.781664524288, 1.682799759591, 1.66556858363, 1.571305743121, 1.587823931735, 2.865020619367, 1.909648205815, 1.783185364684, 1.783185364684, 0.273795754451, 0.104214563994, 0.007350728582], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.078260869565, 0.101013538021, 0.101013538021], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.173913043478, 0.205519914037, 0.306533452058], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.228260869565, 0.251974935707, 0.558508387765], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.078260869565, 0.081652752804, 0.640161140568], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.119565217391, 0.118823944072, 0.758985084641], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028260869565, 0.026900996077, 0.785886080718], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.032608695652, 0.029854947427, 0.815741028144], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.036956521739, 0.032650943653, 0.848391971797], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.041304347826, 0.03530756771, 0.883699539507], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.883699539507], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.182608695652, 0.116300460493, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019565217391, 0.077950458646, 0.021007929749, 3.66844792472, -0.001646021607, 0.999551504231, 3.767431888529, -0.000979567223, 0.999740058315, 3.647203877528, -0.022890068798, 0.993763083689, 3.747558136881, -0.020853318871, 0.994466283972], ['L1', 4, 0.019900497512, 0.019565217391, 0.077950458646, 0.021007929749, 3.66844792472, -0.001646021607, 0.999551504231, 3.767431888529, -0.000979567223, 0.999740058315, 3.647203877528, -0.022890068798, 0.993763083689, 3.747558136881, -0.020853318871, 0.994466283972], ['L2', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['PHIS', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['Rp', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['S', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['ValueError', 5, 0.024875621891, 0.023913043478, 0.091887238697, 0.024763942239, 3.669418327437, -0.00067561889, 0.999815912372, 3.768214980599, -0.000196475153, 0.999947862606, 3.646500963501, -0.023592982826, 0.993571558884, 3.747356939792, -0.02105451596, 0.994412893548], ['a', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['array', 9, 0.044776119403, 0.041304347826, 0.139078223764, 0.037482082918, 3.671980094807, 0.001886148481, 1.00051392376, 3.769984556524, 0.001573100772, 1.000417444005, 3.650962823315, -0.019131123012, 0.994787293379, 3.75171264039, -0.016698815361, 0.995568738829], ['b', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['base', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['c', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['cos', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['d', 4, 0.019900497512, 0.019565217391, 0.077950458646, 0.021007929749, 3.66844792472, -0.001646021607, 0.999551504231, 3.767431888529, -0.000979567223, 0.999740058315, 3.647203877528, -0.022890068798, 0.993763083689, 3.747558136881, -0.020853318871, 0.994466283972], ['dt', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['du', 5, 0.024875621891, 0.023913043478, 0.091887238697, 0.024763942239, 3.669418327437, -0.00067561889, 0.999815912372, 3.768214980599, -0.000196475153, 0.999947862606, 3.646500963501, -0.023592982826, 0.993571558884, 3.747356939792, -0.02105451596, 0.994412893548], ['dz', 5, 0.024875621891, 0.023913043478, 0.091887238697, 0.024763942239, 3.669418327437, -0.00067561889, 0.999815912372, 3.768214980599, -0.000196475153, 0.999947862606, 3.646500963501, -0.023592982826, 0.993571558884, 3.747356939792, -0.02105451596, 0.994412893548], ['e', 4, 0.019900497512, 0.019565217391, 0.077950458646, 0.021007929749, 3.66844792472, -0.001646021607, 0.999551504231, 3.767431888529, -0.000979567223, 0.999740058315, 3.647203877528, -0.022890068798, 0.993763083689, 3.747558136881, -0.020853318871, 0.994466283972], ['elbows', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['h2', 5, 0.024875621891, 0.023913043478, 0.091887238697, 0.024763942239, 3.669418327437, -0.00067561889, 0.999815912372, 3.768214980599, -0.000196475153, 0.999947862606, 3.646500963501, -0.023592982826, 0.993571558884, 3.747356939792, -0.02105451596, 0.994412893548], ['i', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['max', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['np', 26, 0.129353233831, 0.115217391304, 0.264554316522, 0.071298342471, 3.676610751064, 0.006516804738, 1.00177565066, 3.772122904482, 0.00371144873, 1.000984884154, 3.746646401144, 0.076552454818, 1.02085844557, 3.809690234636, 0.041278778884, 1.010953893801], ['p', 15, 0.074626865672, 0.067391304348, 0.1936757244, 0.052196306256, 3.674209340948, 0.004115394622, 1.001121332228, 3.771181911137, 0.002770455385, 1.000735178581, 3.672929722897, 0.002835776571, 1.000772671385, 3.7671407938, -0.001270661952, 0.99966281231], ['perp', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['phi', 8, 0.039800995025, 0.036956521739, 0.128312969806, 0.034580808149, 3.671466352192, 0.001372405866, 1.00037394298, 3.769663783046, 0.001252327294, 1.000332322335, 3.648928795572, -0.021165150755, 0.994233076574, 3.750028066741, -0.018383389011, 0.995121713956], ['qs', 6, 0.029850746269, 0.028260869565, 0.104822251905, 0.028249974951, 3.670212293296, 0.00011834697, 1.000032246305, 3.768809177019, 0.000397721267, 1.000105540828, 3.64662519353, -0.023468752796, 0.993605408161, 3.747776541843, -0.020634913909, 0.994524240744], ['r2', 5, 0.024875621891, 0.023913043478, 0.091887238697, 0.024763942239, 3.669418327437, -0.00067561889, 0.999815912372, 3.768214980599, -0.000196475153, 0.999947862606, 3.646500963501, -0.023592982826, 0.993571558884, 3.747356939792, -0.02105451596, 0.994412893548], ['sin', 3, 0.014925373134, 0.015217391304, 0.06275660626, 0.016913131731, 3.667200264084, -0.002893682243, 0.999211550907, 3.766331397649, -0.002080058103, 0.999448027869, 3.648901277136, -0.021192669191, 0.994225578555, 3.748565983746, -0.019845472006, 0.994733730051], ['u', 7, 0.034825870647, 0.032608695652, 0.116924195587, 0.031511492421, 3.670884110562, 0.000790164236, 1.000215298095, 3.769279692718, 0.000868236966, 1.000230398664, 3.647462092714, -0.022631853612, 0.993833440249, 3.74869526278, -0.019716192972, 0.994768036027]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.017814129199, -0.021192669191, -0.023592982826, 0.076552454818], [-0.001285604987, -0.002269851925, -0.002893682243, 0.006516804738]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.076552454818, 0.006516804738], ['p', 15, 0.002835776571, 0.004115394622], ['array', 9, -0.019131123012, 0.001886148481], ['phi', 8, -0.021165150755, 0.001372405866], ['u', 7, -0.022631853612, 0.000790164236], ['qs', 6, -0.023468752796, 0.00011834697], ['ValueError', 5, -0.023592982826, -0.00067561889], ['du', 5, -0.023592982826, -0.00067561889], ['dz', 5, -0.023592982826, -0.00067561889], ['h2', 5, -0.023592982826, -0.00067561889]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.021192669191, -0.002893682243], ['PHIS', 3, -0.021192669191, -0.002893682243], ['Rp', 3, -0.021192669191, -0.002893682243], ['S', 3, -0.021192669191, -0.002893682243], ['a', 3, -0.021192669191, -0.002893682243], ['b', 3, -0.021192669191, -0.002893682243], ['base', 3, -0.021192669191, -0.002893682243], ['c', 3, -0.021192669191, -0.002893682243], ['cos', 3, -0.021192669191, -0.002893682243], ['dt', 3, -0.021192669191, -0.002893682243]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jeffreys" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

