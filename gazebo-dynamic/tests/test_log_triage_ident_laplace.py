"""Identifier-laplace parity for log_triage.py (Issue #6171, static, no sim).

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


class TestLogTriageIdentLaplace(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 1.0, 1270.0, 4.977412443707, 7.180888248994, 2.161662758458, 145.098445090092, 0.933372382206, 0.066627617794, 0.355306349559, 0.037044297349, 0.007498286818, 0.09441630246, 1.007498286818, 5.332718793265, 5.055101799761, 0.077689356054, 0.00157480315, 0.028346456693, 0.004830917874, 0.162992125984, 0.837007874016, 0.113040644143, 0.011885186594, 0.012615763953, 0.011493028867, 0.0029949305, 25.415151378739, 5.041344203557, 1.012844376586, -0.063931759851, 10.018756647264, -5.105275963408, 15.060100850821, -10.146620166965, 20.101445054378, 0.070478494467], [['fixed-a', 0.001, 1063.207, 4.84988397312, 4.940520245047, 0.090636271927, 127.725569387001, 0.000194693978, -0.127528470586, 0.974378560742, 0.0, 0.0], ['fixed-a', 0.01, 1065.07, 4.851374723427, 4.941884673556, 0.090509950129, 127.916118313919, 0.001943534228, -0.126037720279, 0.974678063812, 0.001490750307, 1.000307378551], ['fixed-a', 0.05, 1073.35, 4.857904126921, 4.947853297194, 0.089949170273, 128.754066938998, 0.009642707411, -0.119508316786, 0.975989870613, 0.006529403493, 1.001345887272], ['fixed-a', 0.1, 1083.7, 4.865851508942, 4.955101894627, 0.089250385685, 129.781401599051, 0.019101227277, -0.111560934764, 0.97758656008, 0.007947382022, 1.001635969302], ['fixed-a', 0.25, 1114.75, 4.8883601505, 4.975537705305, 0.087177554805, 132.735728864873, 0.04642296479, -0.089052293206, 0.982108717288, 0.022508641558, 1.004625838153], ['fixed-a', 0.5, 1166.5, 4.921947627072, 5.005784330039, 0.083836702967, 137.269703196257, 0.088726960994, -0.055464816635, 0.988856696675, 0.033587476571, 1.006870908758], ['fixed-a', 1.0, 1270.0, 4.977412443707, 5.055101799761, 0.077689356054, 145.098445090092, 0.162992125984, 0.0, 1.0, 0.055464816635, 1.011268875827], ['fixed-a', 2.0, 1477.0, 5.056606631371, 5.124106791402, 0.067500160031, 157.056659907123, 0.280297901151, 0.079194187664, 1.015910714364, 0.079194187664, 1.015910714364], ['fixed-a', 5.0, 2098.0, 5.176123615349, 5.224267615846, 0.048144000497, 176.9953773116, 0.493326978074, 0.198711171643, 1.039922585056, 0.119516983978, 1.0236358081], ['fixed-a', 10.0, 3133.0, 5.248767119817, 5.281250008572, 0.032482888755, 190.331467852982, 0.66070858602, 0.271354676111, 1.054517217365, 0.072643504468, 1.014034344978], ['m/sqrt(N)', 0.000306713836, 1063.063489764066, 4.849768803325, 4.940414807702, 0.090646004377, 127.710860106373, 5.9723398e-05, -0.127643640381, 0.974355422255, 0.0, 0.0], ['m/sqrt(N)', 0.000920141508, 1063.190469292197, 4.849870709347, 4.940508102328, 0.09063739298, 127.723875275255, 0.000179148796, -0.127541734359, 0.97437589595, 0.000101906022, 1.000021012553], ['m/sqrt(N)', 0.003067138361, 1063.634897640656, 4.850227084694, 4.940834339173, 0.090607254478, 127.76940102728, 0.000596913134, -0.127185359012, 0.974447494466, 0.000356375347, 1.000073481412], ['m/sqrt(N)', 0.009201415082, 1064.904692921969, 4.851242771931, 4.941763929085, 0.090521157154, 127.899240704171, 0.001788604121, -0.126169671776, 0.974651553753, 0.001015687236, 1.000209410244], ['m/sqrt(N)', 0.030671383607, 1069.348976406563, 4.85476844583, 4.944988441179, 0.090219995349, 128.350967571764, 0.005937235221, -0.122643997877, 0.975359888443, 0.003525673899, 1.000726756847], ['m/sqrt(N)', 0.09201415082, 1082.046929219691, 4.864597777206, 4.953959567973, 0.089361790768, 129.61879249242, 0.017602683123, -0.112814666501, 0.977334675843, 0.009829331376, 1.002024675633], ['m/sqrt(N)', 0.306713836066, 1126.489764065635, 4.896385939111, 4.982791764383, 0.086405825272, 133.805324197518, 0.056360711025, -0.081026504595, 0.983721159234, 0.031788161905, 1.006534592038], ['m/sqrt(N)', 0.920141508198, 1253.469292196907, 4.969439625854, 5.048060987764, 0.07862136191, 143.946201036272, 0.151953696339, -0.007972817853, 0.998398200281, 0.073053686743, 1.014919920049], ['m/sqrt(N)', 3.067138360659, 1697.897640656355, 5.112893769066, 5.171988826369, 0.059095057303, 166.150460944816, 0.373931634896, 0.135481325359, 1.027219228242, 0.143454143212, 1.028867267542]], [['half-N-A-only', 2.873968547304, -2.103443896403, 0.577402130084], ['double-N-A-only', 6.573990068635, 1.596577624929, 1.320764582599], ['V+1-A-only', 4.979906348809, 0.002493905102, 1.000501044495], ['max(V-1,1)-A-only', 4.97491522859, -0.002497215117, 0.999498290498], ['a0=1/V', 4.850519506909, -0.126892936798, 0.974506244312], ['a0=1/N', 4.849874129597, -0.12753831411, 0.974376583104], ['uniform-shrinkage', 5.055101799761, 0.077689356054, 1.015608382253]], [['V1+1-add-hapax', 4.98094603245, 0.003533588743, 1.000709924842], ['max(V1-1,0)-remove-hapax', 4.973870191913, -0.003542251794, 0.999288334685]], [4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.055464816635, -0.122643997877, 0.064399608588, 0.059851281202, 0.053339742295, 0.081664168625, 0.085421156548, 0.088129590396, 0.086497496773, -0.386940311061, 0.988856696675, 0.975359888443, 1.012938370954, 1.012024577404, 1.010716359735, 1.016406952317, 1.017161759752, 1.017705904703, 1.017378004686, 0.92226074985, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.011001989627, -0.02432763821, 0.012774293123, 0.011872087837, 0.010580460318, 0.016198887703, 0.016944123055, 0.017481367437, 0.017157625681, -0.076753400569, -1.947730019643, -4.306827478874, 2.261488606844, 2.101767285729, 1.873104854788, 2.867759462862, 2.999691714781, 3.094802421579, 3.037489012154, -13.587987942452, -0.003653890419, -0.016979539002, 0.02012239233, 0.019220187045, 0.017928559526, 0.023546986911, 0.024292222263, 0.024829466644, 0.024505724889, -0.069405301361, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 79.951554909908, 79.047896373323, 99.865807026559, 97.907163880008, 83.18563939242, 69.575701251372, 90.614614530818, 222.317304566029, 108.134724818861, 89.901554909908, 89.901554909908, -115.538332759339, -138.749468683528, -144.903713199217, 1.551015931703, 1.544788032182, 1.688262420487, 1.674763701425, 1.573304829978, 1.47950687003, 1.624504380282, 2.53218254288, 1.745250748564, 1.619590064208, 1.619590064208, 0.203724528629, 0.043756336621, 0.001342067386], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.059842519685, 0.074834600561, 0.074834600561], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.094488188976, 0.111832097123, 0.186666697685], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.085039370079, 0.096377623424, 0.283044321109], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.090551181102, 0.098985837101, 0.38203015821], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.08031496063, 0.085106819415, 0.467136977625], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044094488189, 0.04545975292, 0.512596730545], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.113385826772, 0.114048998184, 0.626645728728], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.035433070866, 0.03484933712, 0.661495065848], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.055118110236, 0.053102715227, 0.714597781075], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.025984251969, 0.024559552291, 0.739157333366], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.315748031496, 0.260842666634, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['DataError', 16, 0.015051740357, 0.013385826772, 0.06316104092, 0.012784683054, 4.977912481015, 0.000500037309, 1.000100461297, 5.041751398603, 0.000407195046, 1.000080771126, 4.97333814268, -0.004074301026, 0.99918144195, 5.03744916056, -0.003895042997, 0.999227380072], ['Optional', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['Path', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['SeedTriage', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['Sequence', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['Thresholds', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['_parse_finite', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['_runs', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['_write_fixture', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['add_argument', 10, 0.009407337723, 0.008661417323, 0.043897133446, 0.008885397231, 4.977556483585, 0.000144039879, 1.000028938707, 5.041496747311, 0.000152543754, 1.000030258548, 4.971101162328, -0.006311281379, 0.99873201559, 5.035532171687, -0.00581203187, 0.998847126553], ['anomalies', 22, 0.020696142992, 0.01811023622, 0.080255667309, 0.016244875874, 4.978156834252, 0.000744390545, 1.00014955372, 5.041907144296, 0.000562940739, 1.000111664809, 4.977353907873, -5.8535834e-05, 0.999988239706, 5.040553128812, -0.000791074745, 0.999843082576], ['append', 15, 0.014111006585, 0.012598425197, 0.060124179359, 0.01216997956, 4.977863229636, 0.00045078593, 1.00009056632, 5.041718136739, 0.000373933182, 1.000074173309, 4.972825258688, -0.004587185019, 0.999078399656, 5.037032439559, -0.004311763998, 0.99914471938], ['args', 12, 0.011288805268, 0.010236220472, 0.050618367585, 0.010245869556, 4.97769379046, 0.000281346753, 1.000056524702, 5.041598887428, 0.000254683871, 1.00005051904, 4.971607369367, -0.005805074339, 0.998833716433, 5.036001437952, -0.005342765605, 0.998940210113], ['bad', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['beside_script', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['bool', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['breach', 8, 0.007525870179, 0.007086614173, 0.036797056156, 0.007448241723, 4.977390123371, -2.2320335e-05, 0.999995515675, 5.041366340006, 2.2136449e-05, 1.000004390981, 4.970888653519, -0.006523790188, 0.998689320955, 5.035284208379, -0.006059995178, 0.998797940602], ['burst', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['burst_rows', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['c', 13, 0.01222953904, 0.011023622047, 0.053857679465, 0.010901551842, 4.977754407542, 0.000341963835, 1.000068703134, 5.041642408682, 0.000298205125, 1.000059151907, 4.971956445861, -0.005455997845, 0.998903848554, 5.036305458311, -0.005038745246, 0.999000515529], ['check', 14, 0.013170272813, 0.011811023622, 0.057024555675, 0.011542572129, 4.977810694832, 0.000398251126, 1.000080011679, 5.041681963108, 0.000337759551, 1.000066997915, 4.972363628254, -0.005048815453, 0.998985654593, 5.036650243157, -0.004693960401, 0.99906890698], ['checks', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['clean', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['closure', 14, 0.013170272813, 0.011811023622, 0.057024555675, 0.011542572129, 4.977810694832, 0.000398251126, 1.000080011679, 5.041681963108, 0.000337759551, 1.000066997915, 4.972363628254, -0.005048815453, 0.998985654593, 5.036650243157, -0.004693960401, 0.99906890698], ['closure_breach_episodes', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['closure_breach_rows', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['closure_fail_mm', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['closure_max_mm', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['closure_warn_mm', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['closure_warn_rows', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['column', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['cubes', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['current', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['d', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['default', 8, 0.007525870179, 0.007086614173, 0.036797056156, 0.007448241723, 4.977390123371, -2.2320335e-05, 0.999995515675, 5.041366340006, 2.2136449e-05, 1.000004390981, 4.970888653519, -0.006523790188, 0.998689320955, 5.035284208379, -0.006059995178, 0.998797940602], ['deltas', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['detail', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['dict', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['directory', 14, 0.013170272813, 0.011811023622, 0.057024555675, 0.011542572129, 4.977810694832, 0.000398251126, 1.000080011679, 5.041681963108, 0.000337759551, 1.000066997915, 4.972363628254, -0.005048815453, 0.998985654593, 5.036650243157, -0.004693960401, 0.99906890698], ['encoding', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['entry', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['events', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['exc', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['failed', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['fieldnames', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['final', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['final_outside_box', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['float', 20, 0.018814675447, 0.016535433071, 0.074752927654, 0.015131043971, 4.978083490207, 0.0006710465, 1.000134818343, 5.041862014516, 0.000517810959, 1.000102712875, 4.975850422324, -0.001562021382, 0.999686178029, 5.039415476387, -0.00192872717, 0.999617418075], ['frozen', 8, 0.007525870179, 0.007086614173, 0.036797056156, 0.007448241723, 4.977390123371, -2.2320335e-05, 0.999995515675, 5.041366340006, 2.2136449e-05, 1.000004390981, 4.970888653519, -0.006523790188, 0.998689320955, 5.035284208379, -0.006059995178, 0.998797940602], ['frozen_rows', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['get', 10, 0.009407337723, 0.008661417323, 0.043897133446, 0.008885397231, 4.977556483585, 0.000144039879, 1.000028938707, 5.041496747311, 0.000152543754, 1.000030258548, 4.971101162328, -0.006311281379, 0.99873201559, 5.035532171687, -0.00581203187, 0.998847126553], ['help', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['i', 13, 0.01222953904, 0.011023622047, 0.053857679465, 0.010901551842, 4.977754407542, 0.000341963835, 1.000068703134, 5.041642408682, 0.000298205125, 1.000059151907, 4.971956445861, -0.005455997845, 0.998903848554, 5.036305458311, -0.005038745246, 0.999000515529], ['int', 29, 0.027281279398, 0.023622047244, 0.098255015901, 0.019888197193, 4.978370262579, 0.000957818873, 1.000192433093, 5.042030607071, 0.000686403514, 1.00013615486, 4.983710431176, 0.00629798747, 1.001265313562, 5.045175158512, 0.003830954955, 1.000759907437], ['isinstance', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['isolated', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['join', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['json', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['key', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['len', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['lengths', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['lines', 8, 0.007525870179, 0.007086614173, 0.036797056156, 0.007448241723, 4.977390123371, -2.2320335e-05, 0.999995515675, 5.041366340006, 2.2136449e-05, 1.000004390981, 4.970888653519, -0.006523790188, 0.998689320955, 5.035284208379, -0.006059995178, 0.998797940602], ['list', 12, 0.011288805268, 0.010236220472, 0.050618367585, 0.010245869556, 4.97769379046, 0.000281346753, 1.000056524702, 5.041598887428, 0.000254683871, 1.00005051904, 4.971607369367, -0.005805074339, 0.998833716433, 5.036001437952, -0.005342765605, 0.998940210113], ['main', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['max', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['max_saturation_pct', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['missed', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['missed_pick', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['missing', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['missing_events', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['name', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['ok', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['outcome', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['parser', 12, 0.011288805268, 0.010236220472, 0.050618367585, 0.010245869556, 4.97769379046, 0.000281346753, 1.000056524702, 5.041598887428, 0.000254683871, 1.00005051904, 4.971607369367, -0.005805074339, 0.998833716433, 5.036001437952, -0.005342765605, 0.998940210113], ['part', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['path', 19, 0.017873941675, 0.015748031496, 0.071932094623, 0.01456006769, 4.978044089104, 0.000631645397, 1.000126902362, 5.041837198016, 0.000492994459, 1.000097790279, 4.975157721814, -0.002254721892, 0.999547009231, 5.038882886197, -0.00246131736, 0.999511773594], ['payload', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['pose', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['positive', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['previous', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['print', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['r', 35, 0.032925682032, 0.028346456693, 0.1123918919, 0.022749699733, 4.97851614723, 0.001103703523, 1.000221742429, 5.042108285858, 0.0007640823, 1.000151563208, 4.990315637882, 0.012903194176, 1.002592349805, 5.049770253534, 0.008426049977, 1.001671389541], ['range', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['raw', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['reader', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['result', 11, 0.010348071496, 0.009448818898, 0.047300570236, 0.009574300707, 4.977628121955, 0.000215678248, 1.0000433314, 5.041550654936, 0.000206451378, 1.000040951653, 4.971320627353, -0.006091816354, 0.998776107782, 5.035742117354, -0.005602086203, 0.998888771332], ['results', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['results_dir', 8, 0.007525870179, 0.007086614173, 0.036797056156, 0.007448241723, 4.977390123371, -2.2320335e-05, 0.999995515675, 5.041366340006, 2.2136449e-05, 1.000004390981, 4.970888653519, -0.006523790188, 0.998689320955, 5.035284208379, -0.006059995178, 0.998797940602], ['row', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['row_number', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['rows', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['saturated', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['saturated_rows', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['saturation_bursts', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['saturation_max_run', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['saturation_pct', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['saturation_runs', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['seed', 14, 0.013170272813, 0.011811023622, 0.057024555675, 0.011542572129, 4.977810694832, 0.000398251126, 1.000080011679, 5.041681963108, 0.000337759551, 1.000066997915, 4.972363628254, -0.005048815453, 0.998985654593, 5.036650243157, -0.004693960401, 0.99906890698], ['seeds', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['self', 14, 0.013170272813, 0.011811023622, 0.057024555675, 0.011542572129, 4.977810694832, 0.000398251126, 1.000080011679, 5.041681963108, 0.000337759551, 1.000066997915, 4.972363628254, -0.005048815453, 0.998985654593, 5.036650243157, -0.004693960401, 0.99906890698], ['self_test', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['stale', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['stale_frozen_rows', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['stale_gap_factor', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['stale_gaps', 5, 0.004703668862, 0.004724409449, 0.025208901533, 0.005102636238, 4.977047709022, -0.000364734685, 0.999926722029, 5.041074667065, -0.000269536492, 0.999946534797, 4.971269044091, -0.006143399616, 0.998765744313, 5.035476181331, -0.005868022226, 0.998836020317], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['stale_rows', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['str', 26, 0.024459078081, 0.02125984252, 0.090761617919, 0.018371428046, 4.978285759757, 0.00087331605, 1.000175455834, 5.041983121669, 0.000638918112, 1.000126735665, 4.980792056565, 0.003379612859, 1.000678989916, 5.043084002196, 0.001739798639, 1.0003451061], ['sum', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['taus', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['thresholds', 24, 0.022577610536, 0.01968503937, 0.085587128083, 0.017324038522, 4.978223930333, 0.000811486627, 1.000163033833, 5.041947217526, 0.000603013969, 1.000119613727, 4.979004621835, 0.001592178129, 1.00031988069, 5.041778856806, 0.000434653249, 1.000086217729], ['times', 10, 0.009407337723, 0.008661417323, 0.043897133446, 0.008885397231, 4.977556483585, 0.000144039879, 1.000028938707, 5.041496747311, 0.000152543754, 1.000030258548, 4.971101162328, -0.006311281379, 0.99873201559, 5.035532171687, -0.00581203187, 0.998847126553], ['torque_cap', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['triage', 31, 0.029162746943, 0.025196850394, 0.103086320216, 0.02086612114, 4.978421950048, 0.001009506341, 1.000202817499, 5.042058751207, 0.000714547649, 1.000141737525, 4.985803405493, 0.008390961786, 1.001685808014, 5.046649670676, 0.005305467119, 1.001052391367], ['triage_seed', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['tuple', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['type', 6, 0.005644402634, 0.005511811024, 0.029221585564, 0.005914859925, 4.977179046033, -0.000233397674, 0.999953108633, 5.041190276097, -0.00015392746, 0.999969466981, 4.971033424476, -0.006379019231, 0.998718406541, 5.035320842095, -0.006023361462, 0.998805207258], ['unsorted', 3, 0.002822201317, 0.003149606299, 0.016566993668, 0.003353392536, 4.976693099093, -0.000719344614, 0.999855478198, 5.040738825448, -0.000605378109, 0.999879917323, 4.972162315239, -0.005250128468, 0.998945209277, 5.036165051523, -0.005179152034, 0.998972664467], ['v', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151], ['value', 7, 0.006585136406, 0.006299212598, 0.033076746571, 0.006695198736, 4.977291620613, -0.000120823093, 0.999975725722, 5.041285661421, -5.8542136e-05, 0.999988387594, 4.970911257847, -0.006501185859, 0.998693862337, 5.035261724205, -0.006082479352, 0.998793480646], ['verified', 9, 0.008466603951, 0.007874015748, 0.04039946586, 0.008177420116, 4.977477681379, 6.5237672e-05, 1.000013106744, 5.041435887971, 9.1684414e-05, 1.000018186501, 4.970954826114, -0.006457617593, 0.998702615533, 5.035377234395, -0.005966969162, 0.998816393223], ['warn_only', 4, 0.003762935089, 0.003937007874, 0.021006795926, 0.00425207096, 4.976890104609, -0.000522339098, 0.999895058104, 5.040929714983, -0.000414488574, 0.999917782132, 4.971636668897, -0.00577577481, 0.998839602931, 5.035747853488, -0.00559635007, 0.998889909151]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005298291809, -0.00577577481, -0.006523790188, 0.012903194176], [-0.000228005969, -0.000364734685, -0.000719344614, 0.001103703523]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], ['anomalies'], [], [], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 0, 1, 0, 0, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.012903194176, 0.001103703523], ['triage', 31, 0.008390961786, 0.001009506341], ['int', 29, 0.00629798747, 0.000957818873], ['str', 26, 0.003379612859, 0.00087331605], ['thresholds', 24, 0.001592178129, 0.000811486627], ['anomalies', 22, -5.8535834e-05, 0.000744390545], ['float', 20, -0.001562021382, 0.0006710465], ['path', 19, -0.002254721892, 0.000631645397], ['DataError', 16, -0.004074301026, 0.000500037309], ['append', 15, -0.004587185019, 0.00045078593]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005250128468, -0.000719344614], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005250128468, -0.000719344614], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005250128468, -0.000719344614], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005250128468, -0.000719344614], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005250128468, -0.000719344614], ['DEFAULT_TORQUE_CAP', 3, -0.005250128468, -0.000719344614], ['TORQUE_COLUMNS', 3, -0.005250128468, -0.000719344614], ['_runs', 3, -0.005250128468, -0.000719344614], ['bad', 3, -0.005250128468, -0.000719344614], ['beside_script', 3, -0.005250128468, -0.000719344614]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-laplace" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

