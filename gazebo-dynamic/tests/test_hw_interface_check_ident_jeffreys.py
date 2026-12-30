"""Identifier-jeffreys parity for hw_interface_check.py (Issue #6139, static, no sim).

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


class TestHwInterfaceCheckIdentJeffreys(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.5, 229.5, 3.727939828027, 5.378280302627, 1.619023696179, 41.593330422305, 0.914262561488, 0.085737438512, 0.349597615879, -0.04764198662, -0.012618449012, -0.157778103811, 0.987381550988, 4.077537443906, 3.846425155539, 0.118485327512, 0.006535947712, 0.071895424837, 0.016949152542, 0.128540305011, 0.871459694989, 0.078671023965, 0.014935502582, 0.005539870402, 0.005277005628, 0.001349482565, 14.461967806958, 3.802889402409, 1.020104824069, -0.074949574383, 7.530829230436, -3.877838976792, 11.333718632846, -7.680728379202, 15.136608035255, 0.091929472274], [['fixed-a', 0.001, 200.059, 3.642596977006, 3.775757031638, 0.133160054632, 38.190888911935, 0.000294913001, -0.085342851021, 0.977107234838, 0.0, 0.0], ['fixed-a', 0.01, 200.59, 3.644452219131, 3.777326595378, 0.132874376248, 38.261808023549, 0.002941323097, -0.083487608896, 0.977604893655, 0.001855242125, 1.000509318526], ['fixed-a', 0.05, 202.95, 3.652532321646, 3.784145112629, 0.131612790983, 38.572219745219, 0.014535599901, -0.075407506381, 0.979772338112, 0.008080102515, 1.00221709657], ['fixed-a', 0.1, 205.9, 3.662267229514, 3.792322676143, 0.130055446628, 38.949550410445, 0.028654686741, -0.065672598512, 0.982383675289, 0.009734907869, 1.002665248932], ['fixed-a', 0.25, 214.75, 3.689251126701, 3.814777300935, 0.125526174234, 40.014869666634, 0.06868451688, -0.038688701326, 0.989621961965, 0.026983897187, 1.007368085259], ['fixed-a', 0.5, 229.5, 3.727939828027, 3.846425155539, 0.118485327512, 41.593330422305, 0.128540305011, 0.0, 1.0, 0.038688701326, 1.010486871183], ['fixed-a', 1.0, 259.0, 3.787861472106, 3.894119940846, 0.10625846874, 44.161857856345, 0.227799227799, 0.059921644079, 1.01607366182, 0.059921644079, 1.01607366182], ['fixed-a', 2.0, 318.0, 3.865369931721, 3.95310965239, 0.087739720669, 47.720922650838, 0.37106918239, 0.137430103694, 1.036864893221, 0.077508459615, 1.020462326879], ['fixed-a', 5.0, 495.0, 3.966081147595, 4.023381313038, 0.057300165443, 52.777298605049, 0.59595959596, 0.238141319568, 1.063880140387, 0.100711215874, 1.026054741888], ['fixed-a', 10.0, 790.0, 4.018934131468, 4.055161327218, 0.03622719575, 55.641767399989, 0.746835443038, 0.290994303441, 1.078057671761, 0.052852983873, 1.013326248734], ['m/sqrt(N)', 0.000707106781, 200.04171930009, 3.642536366303, 3.775705728846, 0.133169362542, 38.18857420548, 0.000208552997, -0.085403461723, 0.97709097634, 0.0, 0.0], ['m/sqrt(N)', 0.002121320344, 200.12515790027, 3.642828883736, 3.775953310017, 0.133124426281, 38.19974666317, 0.000625398134, -0.08511094429, 0.977169442583, 0.000292517433, 1.000080305975], ['m/sqrt(N)', 0.007071067812, 200.4171930009, 3.643849981483, 3.776817256612, 0.132967275129, 38.23877225948, 0.002081622812, -0.084089846544, 0.977443346614, 0.001021097746, 1.000280303517], ['m/sqrt(N)', 0.021213203436, 201.2515790027, 3.646744337595, 3.779263703008, 0.132519365412, 38.349609207139, 0.006218977306, -0.081195490431, 0.978219742223, 0.002894356113, 1.000794312644], ['m/sqrt(N)', 0.070710678119, 204.171930009001, 3.656612713132, 3.787577705655, 0.130964992523, 38.72993104538, 0.020433416135, -0.071327114895, 0.980866881392, 0.009868375537, 1.00270607825], ['m/sqrt(N)', 0.212132034356, 212.515790027002, 3.682734366514, 3.809382959391, 0.126648592878, 39.754950193392, 0.058893459283, -0.045205461513, 0.98787387576, 0.026121653382, 1.007143675153], ['m/sqrt(N)', 0.707106781187, 241.719300090006, 3.755176663034, 3.8683099169, 0.113133253866, 42.741770034377, 0.172593996733, 0.027236835007, 1.007306135899, 0.07244229652, 1.019670790589], ['m/sqrt(N)', 2.12132034356, 325.157900270019, 3.872308590181, 3.958216555263, 0.085907965082, 48.053193257539, 0.384914222186, 0.144368762154, 1.03872615139, 0.117131927147, 1.031192121612], ['m/sqrt(N)', 7.071067811865, 617.193000900063, 3.995630118193, 4.041812051992, 0.046181933799, 54.360083111618, 0.675952255278, 0.267690290166, 1.071806494341, 0.123321528012, 1.031847030044]], [['half-N-A-only', 1.836825011429, -1.891114816598, 0.492718524484], ['double-N-A-only', 5.149985220692, 1.422045392665, 1.381456101296], ['V+1-A-only', 3.733829074363, 0.005889246336, 1.001579758957], ['max(V-1,1)-A-only', 3.722029621322, -0.005910206704, 0.998414618535], ['a0=1/V', 3.645875225906, -0.082064602121, 0.977986607642], ['a0=1/N', 3.643423247551, -0.084516580475, 0.97732887751], ['uniform-shrinkage', 3.846425155539, 0.118485327512, 1.03178305793]], [['V1+1-add-hapax', 3.740979237183, 0.013039409156, 1.003497752045], ['max(V1-1,0)-remove-hapax', 3.714771847524, -0.013167980503, 0.996467759376]], [3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.071327114895, 0.193795701913, 0.19264198662, 0.180258239926, 0.217601300872, 0.221343384515, 0.25085127983, 0.247102751565, -0.2362705432, 0.980866881392, 1.051984664682, 1.0516751867, 1.048353312618, 1.058370389789, 1.059374183792, 1.067289519521, 1.066283996782, 0.936621685408, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.018756031887, 0.050960120426, 0.050656741818, 0.047400337178, 0.057219991918, 0.058204002561, 0.065963338211, 0.064977632904, -0.062129217602, -1.165288099958, 3.166086636143, 3.14723811403, 2.944921888627, 3.55500438811, 3.616139701731, 4.098217230258, 4.036976629307, -3.860008255893, -0.031283871006, 0.038432281307, 0.038128902699, 0.03487249806, 0.0446921528, 0.045676163442, 0.053435499092, 0.052449793785, -0.074657056721, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 26.549526720552, 25.406669577695, 33.326669577695, 35.376317818901, 25.765401399944, 22.537104360303, 29.815698053985, 67.69012028192, 33.673124726786, 18.406669577695, 18.406669577695, -30.646458804876, -37.421400413305, -41.298330422305, 1.638312115211, 1.610835182462, 1.801250326418, 1.850528617442, 1.619459926347, 1.541844188274, 1.71683843903, 2.627427272465, 1.809579910647, 1.442538969369, 1.442538969369, 0.263188148347, 0.100302860258, 0.007092483266], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.104575163399, 0.132822796753, 0.132822796753], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.152505446623, 0.17733640247, 0.310159199223], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.137254901961, 0.149083363283, 0.459242562507], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.176470588235, 0.181159210996, 0.640401773502], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.023965141612, 0.023433046056, 0.663834819558], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.084967320261, 0.079574333338, 0.743409152896], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.065359477124, 0.058873381436, 0.802282534332], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.074074074074, 0.064385521418, 0.86666805575], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.041394335512, 0.034811322218, 0.901479377968], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.901479377968], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.139433551198, 0.098520622032, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['__file__', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['append', 9, 0.045, 0.041394335512, 0.139549175515, 0.036960972471, 3.730092803547, 0.00215297552, 1.000577524214, 3.804540451104, 0.001651048695, 1.00043415638, 3.711359089115, -0.016580738912, 0.995552305113, 3.787197467032, -0.015691935377, 0.995873680847], ['args', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['argv', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['check', 5, 0.025, 0.023965141612, 0.092221986353, 0.024425900664, 3.727525430558, -0.000414397468, 0.999888840087, 3.802784613889, -0.000104788521, 0.999972445025, 3.70576859053, -0.022171237497, 0.994052683649, 3.782499593643, -0.020389808767, 0.994638337693], ['cols', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['contract', 6, 0.03, 0.028322440087, 0.10519673692, 0.027862391039, 3.728321133761, 0.000381305734, 1.000102283232, 3.803374231219, 0.000484828809, 1.00012748959, 3.706168893995, -0.021770934031, 0.994160062921, 3.783009318168, -0.019880084241, 0.994772373809], ['errors', 15, 0.075, 0.067538126362, 0.194270037408, 0.051454331265, 3.732326927688, 0.004387099661, 1.001176816114, 3.805728241951, 0.002838839542, 1.000746495425, 3.735135198303, 0.007195370276, 1.001930119747, 3.803081391143, 0.000191988733, 1.000050484964], ['freeze', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['get', 16, 0.08, 0.071895424837, 0.202058291545, 0.053517127019, 3.732609273985, 0.004669445959, 1.001252554004, 3.805856206303, 0.002966803893, 1.000780144669, 3.740507258506, 0.012567430479, 1.003371146279, 3.806394948671, 0.003505546261, 1.000921811257], ['good', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['i', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['isinstance', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['items', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['json', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['key', 8, 0.04, 0.037037037037, 0.128755032995, 0.034102037597, 3.729577936768, 0.001638108742, 1.000439413944, 3.804222193967, 0.001332791558, 1.000350468135, 3.709036924347, -0.018902903679, 0.994929396784, 3.785431374026, -0.017458028383, 0.995409272651], ['limits', 7, 0.035, 0.032679738562, 0.117334252612, 0.031077131518, 3.728994421086, 0.00105459306, 1.00028288897, 3.803841099105, 0.000951696695, 1.000250256212, 3.707286004063, -0.020653823964, 0.994459721745, 3.784014710374, -0.018874692035, 0.995036749682], ['missing', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['parent', 6, 0.03, 0.028322440087, 0.10519673692, 0.027862391039, 3.728321133761, 0.000381305734, 1.000102283232, 3.803374231219, 0.000484828809, 1.00012748959, 3.706168893995, -0.021770934031, 0.994160062921, 3.783009318168, -0.019880084241, 0.994772373809], ['path', 8, 0.04, 0.037037037037, 0.128755032995, 0.034102037597, 3.729577936768, 0.001638108742, 1.000439413944, 3.804222193967, 0.001332791558, 1.000350468135, 3.709036924347, -0.018902903679, 0.994929396784, 3.785431374026, -0.017458028383, 0.995409272651], ['print', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['resolve', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['suction', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['sys', 3, 0.015, 0.015250544662, 0.062995576168, 0.016684998302, 3.725302513675, -0.002637314352, 0.999292554474, 3.800915407799, -0.00197399461, 0.999480922425, 3.70763007839, -0.020309749637, 0.994552017851, 3.783513923082, -0.019375479327, 0.994905063683], ['v', 7, 0.035, 0.032679738562, 0.117334252612, 0.031077131518, 3.728994421086, 0.00105459306, 1.00028288897, 3.803841099105, 0.000951696695, 1.000250256212, 3.707286004063, -0.020653823964, 0.994459721745, 3.784014710374, -0.018874692035, 0.995036749682], ['walk', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679], ['want', 6, 0.03, 0.028322440087, 0.10519673692, 0.027862391039, 3.728321133761, 0.000381305734, 1.000102283232, 3.803374231219, 0.000484828809, 1.00012748959, 3.706168893995, -0.021770934031, 0.994160062921, 3.783009318168, -0.019880084241, 0.994772373809], ['x', 4, 0.02, 0.019607843137, 0.078240460109, 0.020722755843, 3.726552904422, -0.001386923605, 0.999627965131, 3.802007520046, -0.000881882364, 0.999768102022, 3.706199767396, -0.021740060631, 0.994168344546, 3.782606306469, -0.02028309594, 0.994666398679]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.01868495605, -0.020653823964, -0.022171237497, 0.012567430479], [-0.000651506798, -0.001386923605, -0.002637314352, 0.004669445959]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.012567430479, 0.004669445959], ['errors', 15, 0.007195370276, 0.004387099661], ['append', 9, -0.016580738912, 0.00215297552], ['key', 8, -0.018902903679, 0.001638108742], ['path', 8, -0.018902903679, 0.001638108742], ['limits', 7, -0.020653823964, 0.00105459306], ['v', 7, -0.020653823964, 0.00105459306], ['contract', 6, -0.021770934031, 0.000381305734], ['parent', 6, -0.021770934031, 0.000381305734], ['want', 6, -0.021770934031, 0.000381305734]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.020309749637, -0.002637314352], ['cols', 3, -0.020309749637, -0.002637314352], ['freeze', 3, -0.020309749637, -0.002637314352], ['isinstance', 3, -0.020309749637, -0.002637314352], ['items', 3, -0.020309749637, -0.002637314352], ['json', 3, -0.020309749637, -0.002637314352], ['missing', 3, -0.020309749637, -0.002637314352], ['resolve', 3, -0.020309749637, -0.002637314352], ['sys', 3, -0.020309749637, -0.002637314352], ['Path', 4, -0.021740060631, -0.001386923605]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-jeffreys" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

