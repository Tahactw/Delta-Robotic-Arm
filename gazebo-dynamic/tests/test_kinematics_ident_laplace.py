"""Identifier-laplace parity for kinematics.py (Issue #6170, static, no sim).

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
Plugin H=-sum p_i ln p_i (nats). Primary Laplace prior a0=1 per type; A0=N+V*a0; q_i=(f_i+a0)/A0;
H_l=psi(A0+1)-sum q_i psi(f_i+a0+1) (posterior expected entropy under
symmetric Dirichlet(1)); Hq=-sum q_i ln q_i.
Var_l=max(0,sum q_i(psi(f_i+a0+1)-psi(A0+1))^2-psi1(A0+1)
+sum q_i psi1(f_i+a0+1)-(sum q_i psi1(f_i+a0+1))^2
/(1+sum q_i psi1(f_i+a0+1))) pinned exactly as written; sd_l=sqrt(Var_l).
Indices [core,grids,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,a0,A0,H_l,H_l/ln2,H_l/ln10,exp(H_l),H_l/lnV,
redundancy,gap lnV-H_l,correction H_l-H,(H_l-H)/H,
(H_l-H)/(lnV-H),H_l/H,lnV,Hq,Jensen gap Hq-H_l,q min,q max,q mean,
prior mass share V*a0/A0,data mass share N/A0,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),KL(q||p),KL(p||q),
JS 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,Var_l,sd_l,CV sd_l/H_l,
H_l-sd,H_l+sd,H_l-2sd,H_l+2sd,H_l-3sd,H_l+3sd,(lnV-H_l)/sd_l].
grids rows [grid,a,A,H(a),Hq(a),Jensen gap,exp(H(a)),prior mass
share V*a/A,H(a)-H_l,H(a)/H_l,successive diff,successive ratio]
(first row of each grid successive 0.0/0.0): fixed a
0.001,0.01,0.05,0.1,0.25,0.5,1,2,5,10 (a=0.5 Jeffreys,
a=1 Laplace primary) plus a=m/sqrt(N) m in 0.01,0.03,0.1,0.3,1,3,10,30,100
(m=1 Wolpert-Wolf a=1/sqrt(N)).
variants/sens rows [label,H_variant,H_variant-H_l,H_variant/H_l]:
a0 with N halved/doubled in A only, V+1 and max(V-1,1) in A only,
a0=1/V, a0=1/N, uniform-target shrinkage
q_i'=(1-lambda)p_i+lambda/V lambda=V*a0/A0 entropy.
sens: V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax
type (N,V,spectrum rebuilt; no-op removal if V_1==0), delta/ratio.
comparators [Jeffreys H_j (a0=1/2 in same Dirichlet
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
pairs_vs: entropy comparators [H_j,H_ww,H_nsb,H_mm,H_pt,H_g,H_hs,H_cs,H_jack,
Renyi-2] diffs then ratios vs H_l, diffs then ratios vs H,
(comp-H_l)/sd_l,(comp-H_l)/sd_b,(comp-H)/sd_l,(comp-H)/sd_b;
richness comparators diffs then ratios vs exp(H_l).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,posterior-mean mass share V_k(k+a0)/A0
(f_i>10 sum q_i),expected-entropy contribution share
V_k((k+a0)/A0)(psi(A0+1)-psi(k+a0+1))/H_l (f_i>10 per type),
cumulative], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
loo H_l,delta,ratio,loo sd_l,delta,ratio,lot H_l,delta,ratio,
lot sd_l,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_l delta,
loo H_l delta; lot H_l delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_l delta.
Zero identifier-laplace anchors in repo Markdown (code search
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
        b=1.0 if beta is None else beta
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
    prim=ww(freq); a0=prim["beta"]; A0=prim["A"]; Hww=prim["H"]; sd_l=prim["sd"]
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
          r(prim["var"]),r(sd_l),r(div(sd_l,Hww)),
          r(Hww-sd_l),r(Hww+sd_l),r(Hww-2*sd_l),r(Hww+2*sd_l),
          r(Hww-3*sd_l),r(Hww+3*sd_l),r(div(lnV-Hww,sd_l))]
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
    Hj_comp=ww(freq,beta=0.5)["H"]
    Hww_comp=ww(freq,beta=div(1,math.sqrt(total)) if total>0 else 0.0)["H"]
    ent_comp=[Hj_comp,Hww_comp,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hj_comp),r(Hww_comp),r(Hnsb),r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hww)
    pairs_vs=([r(x-Hww) for x in ent_comp]+[r(div(x,Hww)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hww,sd_l)) for x in ent_comp]
              +[r(div(x-Hww,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_l)) for x in ent_comp]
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
                       r(loo["sd"]),r(loo["sd"]-sd_l),r(div(loo["sd"],sd_l)),
                       r(lot["H"]),r(lot["H"]-Hww),r(div(lot["H"],Hww)),
                       r(lot["sd"]),r(lot["sd"]-sd_l),r(div(lot["sd"],sd_l))])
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


class TestKinematicsIdentLaplace(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1.0, 259.0, 3.734540874842, 5.387803600132, 1.621890494386, 41.868798130984, 0.919737295941, 0.080262704059, 0.325902135704, 0.0240153934, 0.006472235138, 0.068631581452, 1.006472235138, 4.060443010546, 3.839087070877, 0.104546196035, 0.007722007722, 0.104247104247, 0.01724137931, 0.223938223938, 0.776061776062, 0.133732880002, 0.032183064538, 0.015217630803, 0.014388140081, 0.003683797543, 14.577434429806, 3.818040653242, 1.022358780155, -0.0834997784, 7.552581528084, -3.901540431641, 11.370622181325, -7.719581084883, 15.188662834567, 0.08535847711], [['fixed-a', 0.001, 201.058, 3.5799459696, 3.710710668617, 0.130764699017, 35.871602637665, 0.000288473973, -0.154594905242, 0.958604039848, 0.0, 0.0], ['fixed-a', 0.01, 201.58, 3.581886312881, 3.712370132079, 0.130483819198, 35.941273431597, 0.00287726957, -0.152654561961, 0.959123606602, 0.001940343281, 1.00054200351], ['fixed-a', 0.05, 203.9, 3.590346819909, 3.71959154154, 0.12924472163, 36.246644804851, 0.014222658166, -0.144194054933, 0.961389081077, 0.008460507028, 1.002362025561], ['fixed-a', 0.1, 206.8, 3.60056127508, 3.728279026861, 0.127717751781, 36.618781886502, 0.028046421663, -0.133979599762, 0.964124211181, 0.010214455171, 1.002844977291], ['fixed-a', 0.25, 215.5, 3.628997656105, 3.752287252783, 0.123289596678, 37.675034344269, 0.067285382831, -0.105543218737, 0.97173863608, 0.028436381025, 1.007897763391], ['fixed-a', 0.5, 230.0, 3.670093946326, 3.78652409231, 0.116430145984, 39.25559360589, 0.126086956522, -0.064446928516, 0.982743011611, 0.041096290221, 1.011324419059], ['fixed-a', 1.0, 259.0, 3.734540874842, 3.839087070877, 0.104546196035, 41.868798130984, 0.223938223938, 0.0, 1.0, 0.064446928516, 1.017560021476], ['fixed-a', 2.0, 317.0, 3.819465442118, 3.906001417383, 0.086535975265, 45.57983674642, 0.365930599369, 0.084924567276, 1.022740296631, 0.084924567276, 1.022740296631], ['fixed-a', 5.0, 491.0, 3.93281563544, 3.98958860074, 0.0567729653, 51.050515139427, 0.590631364562, 0.198274760598, 1.053092138296, 0.113350193322, 1.029676978373], ['fixed-a', 10.0, 781.0, 3.993761039239, 4.029773601732, 0.036012562493, 54.258574717495, 0.742637644046, 0.259220164397, 1.069411521546, 0.060945403799, 1.015496633824], ['m/sqrt(N)', 0.000705345616, 201.04091004572, 3.579882211594, 3.710656119145, 0.130773907551, 35.869315608733, 0.000203491149, -0.154658663248, 0.958586967333, 0.0, 0.0], ['m/sqrt(N)', 0.002116036848, 201.122730137159, 3.580187326281, 3.710917154212, 0.130729827932, 35.880261533499, 0.000610225095, -0.154353548561, 0.958668668055, 0.000305114686, 1.00008523037], ['m/sqrt(N)', 0.007053456159, 201.409100457198, 3.581252566385, 3.711828260936, 0.130575694552, 35.918502991584, 0.002031191521, -0.153288308457, 0.958953907965, 0.001065240104, 1.000297537533], ['m/sqrt(N)', 0.021160368476, 202.227301371594, 3.584273474696, 3.714410043351, 0.130136568655, 36.027173555056, 0.006068920286, -0.150267400146, 0.959762818193, 0.003020908311, 1.000843534002], ['m/sqrt(N)', 0.070534561586, 205.09100457198, 3.594589280405, 3.723203896868, 0.128614616463, 36.400746417408, 0.019947264779, -0.139951594437, 0.962525086985, 0.010315805709, 1.002878074394], ['m/sqrt(N)', 0.211603684758, 213.27301371594, 3.622015937243, 3.746416806387, 0.124400869144, 37.412913936594, 0.057546022828, -0.112524937599, 0.9698691375, 0.027426656838, 1.007629983483], ['m/sqrt(N)', 0.705345615859, 241.910045719799, 3.699032223971, 3.810300942254, 0.111268718284, 40.408179363626, 0.169112636881, -0.035508650871, 0.990491829635, 0.077016286728, 1.021263375993], ['m/sqrt(N)', 2.116036847576, 323.730137159396, 3.826834638177, 3.911662321399, 0.084827683222, 45.916964153064, 0.379112486209, 0.092293763335, 1.024713550187, 0.127802414206, 1.034550230024], ['m/sqrt(N)', 7.053456158586, 610.100457197987, 3.966556592798, 4.012468448299, 0.045911855501, 52.802397284568, 0.670546059049, 0.232015717956, 1.062126972426, 0.139721954622, 1.036511103257]], [['half-N-A-only', 2.08800957498, -1.646531299862, 0.559107436485], ['double-N-A-only', 5.105199879036, 1.370659004194, 1.367022091906], ['V+1-A-only', 3.74540324579, 0.010862370948, 1.002908622857], ['max(V-1,1)-A-only', 3.723609264599, -0.010931610243, 0.9970728369], ['a0=1/V', 3.583437591948, -0.151103282894, 0.959538993424], ['a0=1/N', 3.580804673434, -0.153736201408, 0.958833975431], ['uniform-shrinkage', 3.839087070877, 0.104546196035, 1.02799439062]], [['V1+1-add-hapax', 3.749125972071, 0.014585097229, 1.003905459257], ['max(V1-1,0)-remove-hapax', 3.719788866102, -0.01475200874, 0.996049846759]], [3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.064446928516, -0.139951594437, 0.127653050538, 0.117775651376, 0.106313881889, 0.169520727192, 0.109099878154, 0.19601300542, 0.164140956124, -0.461607454382, 0.982743011611, 0.962525086985, 1.034181725362, 1.031536848925, 1.028467724803, 1.045392655449, 1.029213732507, 1.052486506907, 1.043952111283, 0.876395125974, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.016879581536, -0.036655344232, 0.033434177928, 0.030847144405, 0.027845141408, 0.044399927237, 0.028574834074, 0.051338637595, 0.042990887482, -0.120901660382, -0.93104786956, -2.021843970586, 1.844170133215, 1.701473938718, 1.535888761774, 2.449021474473, 1.576137318947, 2.831748468174, 2.371301333154, -6.668721797522, -0.010589603094, -0.03036536579, 0.03972415637, 0.037137122847, 0.03413511985, 0.050689905679, 0.034864812516, 0.057628616037, 0.049280865924, -0.114611681939, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 20.631201869016, 20.013554810192, 28.071500376478, 24.190505351603, 23.51408531073, 19.813741551555, 20.462172850906, 70.599286975399, 33.095575766723, 28.131201869016, 28.131201869016, -31.12078326324, -37.777793559004, -41.580240917054, 1.492758397422, 1.478006432083, 1.670463486644, 1.577769280024, 1.561613572885, 1.473234065367, 1.488721285643, 2.686202855753, 1.790459178293, 1.671889405113, 1.671889405113, 0.256707031191, 0.097710102859, 0.006891939268], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.092664092664, 0.115031069357, 0.115031069357], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.185328185328, 0.213520329735, 0.328551399092], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.23166023166, 0.251392466251, 0.579943865342], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.07722007722, 0.079662036505, 0.659605901848], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.11583011583, 0.114323739452, 0.7739296413], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.027027027027, 0.025641676144, 0.799571317445], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.030888030888, 0.028270909675, 0.82784222712], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.034749034749, 0.030770910323, 0.858613137443], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.03861003861, 0.033156037298, 0.891769174741], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.891769174741], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.166023166023, 0.108230825259, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019305019305, 0.077950458646, 0.021007929749, 3.733322898973, -0.001217975869, 0.999673861953, 3.817317617402, -0.00072303584, 0.999810626469, 3.712760253681, -0.021780621161, 0.994167791466, 3.797938707121, -0.020101946121, 0.994735009931], ['L1', 4, 0.019900497512, 0.019305019305, 0.077950458646, 0.021007929749, 3.733322898973, -0.001217975869, 0.999673861953, 3.817317617402, -0.00072303584, 0.999810626469, 3.712760253681, -0.021780621161, 0.994167791466, 3.797938707121, -0.020101946121, 0.994735009931], ['L2', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['PHIS', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['Rp', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['S', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['ValueError', 5, 0.024875621891, 0.023166023166, 0.091887238697, 0.024763942239, 3.734098092771, -0.000442782071, 0.999881436009, 3.817935677148, -0.000104976094, 0.999972505245, 3.712299832537, -0.022241042305, 0.994044504251, 3.797831812103, -0.020208841138, 0.994707012582], ['a', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['array', 9, 0.044776119403, 0.03861003861, 0.139078223764, 0.037482082918, 3.736212956806, 0.001672081964, 1.000447734278, 3.81939950821, 0.001358854968, 1.000355903745, 3.716429328484, -0.018111546358, 0.995150261581, 3.801635923535, -0.016404729707, 0.995703364318], ['b', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['base', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['c', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['cos', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['d', 4, 0.019900497512, 0.019305019305, 0.077950458646, 0.021007929749, 3.733322898973, -0.001217975869, 0.999673861953, 3.817317617402, -0.00072303584, 0.999810626469, 3.712760253681, -0.021780621161, 0.994167791466, 3.797938707121, -0.020101946121, 0.994735009931], ['dt', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['du', 5, 0.024875621891, 0.023166023166, 0.091887238697, 0.024763942239, 3.734098092771, -0.000442782071, 0.999881436009, 3.817935677148, -0.000104976094, 0.999972505245, 3.712299832537, -0.022241042305, 0.994044504251, 3.797831812103, -0.020208841138, 0.994707012582], ['dz', 5, 0.024875621891, 0.023166023166, 0.091887238697, 0.024763942239, 3.734098092771, -0.000442782071, 0.999881436009, 3.817935677148, -0.000104976094, 0.999972505245, 3.712299832537, -0.022241042305, 0.994044504251, 3.797831812103, -0.020208841138, 0.994707012582], ['e', 4, 0.019900497512, 0.019305019305, 0.077950458646, 0.021007929749, 3.733322898973, -0.001217975869, 0.999673861953, 3.817317617402, -0.00072303584, 0.999810626469, 3.712760253681, -0.021780621161, 0.994167791466, 3.797938707121, -0.020101946121, 0.994735009931], ['elbows', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['h2', 5, 0.024875621891, 0.023166023166, 0.091887238697, 0.024763942239, 3.734098092771, -0.000442782071, 0.999881436009, 3.817935677148, -0.000104976094, 0.999972505245, 3.712299832537, -0.022241042305, 0.994044504251, 3.797831812103, -0.020208841138, 0.994707012582], ['i', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['max', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['np', 26, 0.129353233831, 0.104247104247, 0.264554316522, 0.071298342471, 3.740187574876, 0.005646700034, 1.001512019877, 3.821295753727, 0.003255100486, 1.000852557838, 3.79808258953, 0.063541714688, 1.0170145988, 3.851592989091, 0.03355233585, 1.008787841434], ['p', 15, 0.074626865672, 0.061776061776, 0.1936757244, 0.052196306256, 3.738109316259, 0.003568441417, 1.00095552346, 3.820441587625, 0.002400934384, 1.000628839397, 3.735381651867, 0.000840777025, 1.000225135312, 3.814885390777, -0.003155262465, 0.999173591182], ['perp', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['phi', 8, 0.039800995025, 0.034749034749, 0.128312969806, 0.034580808149, 3.735782293583, 0.001241418741, 1.000332415358, 3.819127462715, 0.001086809473, 1.0002846511, 3.714634439151, -0.019906435691, 0.994669643108, 3.800186914653, -0.017853738588, 0.99532384796], ['qs', 6, 0.029850746269, 0.027027027027, 0.104822251905, 0.028249974951, 3.734744087603, 0.000203212761, 1.000054414389, 3.818417056372, 0.00037640313, 1.000098585417, 3.712512817717, -0.022028057125, 0.994101535406, 3.798227521964, -0.019813131278, 0.994810654711], ['r2', 5, 0.024875621891, 0.023166023166, 0.091887238697, 0.024763942239, 3.734098092771, -0.000442782071, 0.999881436009, 3.817935677148, -0.000104976094, 0.999972505245, 3.712299832537, -0.022241042305, 0.994044504251, 3.797831812103, -0.020208841138, 0.994707012582], ['sin', 3, 0.014925373134, 0.015444015444, 0.06275660626, 0.016913131731, 3.732353906725, -0.002186968117, 0.999414394382, 3.816482062277, -0.001558590964, 0.999591782512, 3.71401681665, -0.020524058192, 0.994504262002, 3.798682783663, -0.019357869578, 0.994929894326], ['u', 7, 0.034825870647, 0.030888030888, 0.116924195587, 0.031511492421, 3.735297797459, 0.000756922617, 1.000202681573, 3.818805582338, 0.000764929096, 1.00020034598, 3.71331246173, -0.021228413112, 0.99431565651, 3.799034425902, -0.019006227339, 0.995021994508]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.017436017654, -0.020524058192, -0.022241042305, 0.063541714688], [-0.000893385268, -0.001702471993, -0.002186968117, 0.005646700034]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.063541714688, 0.005646700034], ['p', 15, 0.000840777025, 0.003568441417], ['array', 9, -0.018111546358, 0.001672081964], ['phi', 8, -0.019906435691, 0.001241418741], ['u', 7, -0.021228413112, 0.000756922617], ['qs', 6, -0.022028057125, 0.000203212761], ['ValueError', 5, -0.022241042305, -0.000442782071], ['du', 5, -0.022241042305, -0.000442782071], ['dz', 5, -0.022241042305, -0.000442782071], ['h2', 5, -0.022241042305, -0.000442782071]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.020524058192, -0.002186968117], ['PHIS', 3, -0.020524058192, -0.002186968117], ['Rp', 3, -0.020524058192, -0.002186968117], ['S', 3, -0.020524058192, -0.002186968117], ['a', 3, -0.020524058192, -0.002186968117], ['b', 3, -0.020524058192, -0.002186968117], ['base', 3, -0.020524058192, -0.002186968117], ['c', 3, -0.020524058192, -0.002186968117], ['cos', 3, -0.020524058192, -0.002186968117], ['dt', 3, -0.020524058192, -0.002186968117]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-laplace" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

