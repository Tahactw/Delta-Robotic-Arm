"""Identifier-simple-good-turing parity for log_triage.py (Issue #6381, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k
(V_1 hapax, V_2 dis), mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std, floats 12dp (0.0 on zero/non-positive denominator
unless fallback stated). Digamma psi via recurrence to x>=10 plus
asymptotic psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6)
(comparators only). Plugin H=-sum p_i ln p_i (nats).
Primary Simple-Good-Turing (Gale-Sampson): observed k>=1 V_k>0 sorted;
q=prev observed k (0 if none), t=next observed k (2k-q if none),
Z_k=2V_k/(t-q). OLS ln Z_k on ln k over observed k<=10 (slope b,
intercept a; <2 points b=0, a=ln Z sole point or 0). S(k)=exp(a)k^b,
f*(k)=(k+1)S(k+1)/S(k)=(k+1)(1+1/k)^b, d(k)=f*(k)/k.
p0=V_1/N, q_i=(1-p0)f*(f_i)/sum_j f*(f_j), H_sgt=-sum q_i ln q_i.
Indices [core,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness,redundancy,gap,regression ks,
Z_k values,a,b,R^2,residual min/max/mean/pop-sd,k rows k=1..10,max f_i
[k,S(k),f*(k),d(k),k_T=(k+1)V_{k+1}/V_k (0 if V_k=0),f*-k_T,f*/k_T],
p0,1-p0,sum f*,f*(f_i) min/max/mean,q min/max/mean,H_sgt,bits,log10,
exp,evenness,redundancy,gap,correction,corr/H,corr/gap,H_sgt/H,
H_full=H_sgt-p0 ln(p0/V_1) (reserve over V_1 unseen; H_sgt if p0/V_1=0),
exp(H_full),H_full/ln(V+V_1),redundancy vs ln(V+V_1),gap,
L1,L2,KL(q||p),KL(p||q),JS,lnV,ln(V+V_1)].
variants rows [label,a,b,p0,value,diff,ratio vs H_sgt (evenness rows:
value=H_sgt/ln(Vx), diff/ratio vs primary evenness)]: regression
k<=5,k<=20,all k,V_k-weighted k<=10,ln V_k (no Z) k<=10,forced b=-1
a=mean(ln Z_k+ln k); reserve p0 x0.5/x2 clipped [0,1) noted,
p0=0, p0=V_1/(N+V_1); discount raw Turing f*(k)=k_T where V_{k+1}>0
else smoothed, f*(k)=k; N half/double in p0 only; V=V_1/V-V_1 in
evenness denominator only.
sens rows [label,H_sgt',delta,ratio,p0',delta,ratio,a',delta,b',delta]:
adding/removing one hapax type (rebuilt; no-op removal if V_1==0).
comparators [stupid-backoff H_sb K0=5 alpha0=0.4 (S f_i>K0 r_i=p_i,
B r_i=0.4/V, q=r/Z), Katz H_katz K0=5 d0=0.75, Jelinek-Mercer
lambda0=0.1, Kneser-Ney D=0.75, modified H_mkn, Witten-Bell H_wb,
H_full_wb, Perks a0=1/V, Laplace a0=1, Jeffreys a0=1/2,
Wolpert-Wolf beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va, NSB alpha grid
10^(-3+0.25j) j=0..16, Miller-Madow, Panzeri-Treves, Grassberger,
Hausser-Strimmer, Chao-Shen, Basharin sd_b, Var_b, jackknife entropy,
Simpson S2, Gini-Simpson, Renyi-2, Berger-Parker, richness Chao1,
Chao1_bc, jack1, jack2, bootstrap, Good-Turing V/C, Zelterman,
Chao-Bunge S_cb(10), Chao-Lee, Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef, Menhinick, TTR] (formulas as previously defined batches).
pairs_vs entropy comparators diffs/ratios vs H_sgt, vs H, in sd_b
units vs both; richness diffs/ratios vs exp(H_sgt).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,SGT mass share,cum-eterm share fields: mass,contrib share,
cum contrib,Z_k (0 if unobserved/>10),S(k) (0 >10),f*(k) (>10 mean),
d(k) (>10 mean)] cumulative full at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,q_i,f*(f_i),-p_i ln p_i,share H,
loo H_sgt,delta,ratio,p0,delta,ratio,a,delta,b,delta,
lot H_sgt,delta,ratio,p0,delta,ratio,a,delta,b,delta]
loo=remove one occurrence rebuilt, lot=exclude type rebuilt.
Agg count+mean/median/min/max lot/loo H_sgt delta; lot bands;
top/bottom-10 eligible incl lot/loo delta.
Zero identifier-simple-good-turing anchors in repo Markdown (code
search total_count=0) -- code-only divergence pinned.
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
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr); V1=Vk[1]
        R=div(V1,N+V1)
        qs=[div(f,N+V1) for f in fr.values()] if N+V1>0 else []
        Hwb=entropy_p(qs)
        Hfull=Hwb+(R*math.log(V1/R) if V1>0 and R>0 else 0.0)
        return Hwb,Hfull
    def kn(fr,D=0.75):
        N=sum(fr.values()); V=len(fr)
        lam=div(D*V,N)
        qmap={v:(max(f-D,0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return lam,qmap,entropy_p(list(qmap.values()))
    def mkn(fr):
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr)
        V1,V2,V3,V4=Vk[1],Vk[2],Vk[3],Vk[4]
        Y=div(V1,V1+2*V2)
        D1=1-2*Y*div(V2,V1) if V1>0 else 0.0
        D2=2-3*Y*div(V3,V2) if V2>0 else 0.0
        D3=3-4*Y*div(V4,V3) if V3>0 else 0.0
        c1=min(1.0,max(0.0,D1)); c2=min(2.0,max(0.0,D2)); c3=min(3.0,max(0.0,D3))
        def Df(f): return c1 if f==1 else c2 if f==2 else c3
        lam=div(sum(Df(f) for f in fr.values()),N)
        qmap={v:(max(f-Df(f),0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return Y,D1,D2,D3,c1,c2,c3,lam,qmap,entropy_p(list(qmap.values()))
    def jm(fr,lam=0.1,weights=None):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return {},0.0
        if weights is None:
            u={v:1.0/V for v in fr}
        else:
            tot=sum(weights.values())
            u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(1-lam)*(fr[v]/N)+lam*u[v] for v in fr}
        return qmap,entropy_p(list(qmap.values()))
    def lam_wb(fr):
        N=sum(fr.values()); Vkx=vk_of(fr)
        return div(Vkx[1],N+Vkx[1])
    def katz(fr,K=5,d=0.75,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,0.0,[],[]
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(fr[v]-d)/N for v in S}
        R=1-sum(qmap.values())
        if not B:
            tot=sum(qmap.values())
            if tot>0: qmap={v:q/tot for v,q in qmap.items()}
            return qmap,entropy_p(list(qmap.values())),R,0.0,S,B
        denom=sum(u[v] for v in B)
        alpha=R/denom if denom>0 else 0.0
        for v in B: qmap[v]=alpha*u[v]
        return qmap,entropy_p(list(qmap.values())),R,alpha,S,B
    def sb(fr,K=5,alpha=0.4,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,[],[],{}
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        rmap={v:(fr[v]/N if v in S else alpha*u[v]) for v in fr}
        Z=sum(rmap.values())
        qmap={v:(rmap[v]/Z if Z>0 else 0.0) for v in fr}
        return qmap,entropy_p(list(qmap.values())),Z,S,B,rmap

    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    pv=[ps[v] for v in freq]
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    def sgt(fr,kmax=10,weighted=False,use_z=True,forced_b=None,p0_override=None,discount="sgt"):
        N=sum(fr.values()); V=len(fr)
        vk=collections.Counter(fr.values())
        obs=sorted(k for k in vk if k>=1 and vk[k]>0)
        pts=[k for k in obs if kmax is None or k<=kmax]
        Zmap={}
        for i,k in enumerate(obs):
            qq=obs[i-1] if i>0 else 0
            tt=obs[i+1] if i+1<len(obs) else 2*k-qq
            Zmap[k]=2*vk[k]/(tt-qq) if tt>qq else 0.0
        xs=[math.log(k) for k in pts]
        ys=[math.log(Zmap[k] if use_z else vk[k]) if (Zmap[k] if use_z else vk[k])>0 else 0.0 for k in pts]
        if forced_b is not None:
            b=forced_b; a=mean([y-b*x for x,y in zip(xs,ys)]) if pts else 0.0
        elif len(pts)>=2:
            if weighted:
                ws=[float(vk[k]) for k in pts]; sw=sum(ws)
                mx=sum(w*x for w,x in zip(ws,xs))/sw; my=sum(w*y for w,y in zip(ws,ys))/sw
                den=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
                b=sum(w*(x-mx)*(y-my) for w,x,y in zip(ws,xs,ys))/den if den>0 else 0.0
                a=my-b*mx
            else:
                mx=mean(xs); my=mean(ys)
                den=sum((x-mx)**2 for x in xs)
                b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den if den>0 else 0.0
                a=my-b*mx
        elif len(pts)==1:
            b=0.0; a=ys[0]
        else:
            b=0.0; a=0.0
        resid=[y-(a+b*x) for x,y in zip(xs,ys)]
        ss_res=sum(e*e for e in resid); ss_tot=sum((y-mean(ys))**2 for y in ys) if ys else 0.0
        R2=1-ss_res/ss_tot if ss_tot>0 else 0.0
        def S(k): return math.exp(a)*(k**b) if k>=1 else 0.0
        def fstar(k):
            if discount=="none": return float(k)
            if discount=="raw" and vk.get(k+1,0)>0 and vk.get(k,0)>0:
                return (k+1)*vk[k+1]/vk[k]
            return (k+1)*(1+1/k)**b if k>=1 else 0.0
        p0=div(vk.get(1,0),N) if p0_override is None else p0_override
        fsmap={v:fstar(f) for v,f in fr.items()}
        sumfs=sum(fsmap.values())
        qmap={v:((1-p0)*fsmap[v]/sumfs if sumfs>0 else 0.0) for v in fr}
        Hx=entropy_p(list(qmap.values()))
        return dict(pts=pts,Zmap=Zmap,a=a,b=b,R2=R2,resid=resid,S=S,fstar=fstar,
                    p0=p0,fsmap=fsmap,sumfs=sumfs,qmap=qmap,H=Hx,N=N,V=V,vk=vk)
    prim=sgt(freq)
    a0,b0,p0,Hsgt=prim["a"],prim["b"],prim["p0"],prim["H"]
    qmap=prim["qmap"]; qv=[qmap[v] for v in freq]
    fsv=list(prim["fsmap"].values())
    maxf=max(freq.values()) if freq else 0
    krows=[]
    for k in list(range(1,11))+[maxf]:
        Sk=prim["S"](k); fk=prim["fstar"](k)
        kT=(k+1)*Vk.get(k+1,0)/Vk[k] if Vk.get(k,0)>0 else 0.0
        # Vk only 1..10 from vk_of; recompute for maxf
        vkall=collections.Counter(freq.values())
        kT=(k+1)*vkall.get(k+1,0)/vkall[k] if vkall.get(k,0)>0 else 0.0
        krows.append([k,r(Sk),r(fk),r(div(fk,k)),r(kT),r(fk-kT),r(div(fk,kT))])
    Hfull=Hsgt+(-p0*math.log(p0/V1) if p0>0 and V1>0 else 0.0)
    lnVV1=math.log(n+V1) if n+V1>1 else 0.0
    def kl(aa,bb):
        return sum(x*math.log(x/y) for x,y in zip(aa,bb) if x>0 and y>0)
    def jsd(aa,bb):
        mv=[(x+y)/2 for x,y in zip(aa,bb)]
        return 0.5*kl(aa,mv)+0.5*kl(bb,mv)
    resid=prim["resid"]
    core=([r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          prim["pts"],[r(prim["Zmap"][k]) for k in prim["pts"]],
          r(a0),r(b0),r(prim["R2"]),
          r(min(resid)) if resid else 0.0,r(max(resid)) if resid else 0.0,
          r(mean(resid)),r(pstd(resid)),krows,
          r(p0),r(1-p0),r(prim["sumfs"]),
          r(min(fsv)) if fsv else 0.0,r(max(fsv)) if fsv else 0.0,r(mean(fsv)),
          r(min(qv)) if qv else 0.0,r(max(qv)) if qv else 0.0,r(mean(qv)),
          r(Hsgt),r(div(Hsgt,math.log(2))),r(div(Hsgt,math.log(10))),
          r(math.exp(Hsgt)),r(div(Hsgt,lnV)),
          r(1-div(Hsgt,lnV)) if lnV>0 else 0.0,r(lnV-Hsgt),r(Hsgt-H),
          r(div(Hsgt-H,H)),r(div(Hsgt-H,lnV-H)),r(div(Hsgt,H)),
          r(Hfull),r(math.exp(Hfull)),r(div(Hfull,lnVV1)),
          r(1-div(Hfull,lnVV1)) if lnVV1>0 else 0.0,r(lnVV1-Hfull),
          r(sum(abs(x-y) for x,y in zip(qv,pv))),
          r(math.sqrt(sum((x-y)**2 for x,y in zip(qv,pv)))),
          r(kl(qv,pv)),r(kl(pv,qv)),r(jsd(pv,qv)),r(lnV),r(lnVV1)])
    variants=[]
    for label,kw in [("reg-k<=5",dict(kmax=5)),("reg-k<=20",dict(kmax=20)),
                     ("reg-all-k",dict(kmax=None)),
                     ("reg-Vk-weighted-k<=10",dict(weighted=True)),
                     ("reg-lnVk-k<=10",dict(use_z=False)),
                     ("reg-forced-b=-1",dict(forced_b=-1.0))]:
        vx=sgt(freq,**kw)
        variants.append([label,r(vx["a"]),r(vx["b"]),r(vx["p0"]),r(vx["H"]),
                         r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt))])
    for c in [0.5,2.0]:
        raw=c*p0; clipped=min(max(raw,0.0),1-1e-15) if raw>=1 else max(raw,0.0)
        note="clipped" if clipped!=raw else "unclipped"
        vx=sgt(freq,p0_override=clipped)
        variants.append([f"reserve-p0-x{c}-{note}",r(vx["a"]),r(vx["b"]),r(vx["p0"]),
                         r(vx["H"]),r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt))])
    for label,p0x in [("reserve-p0=0",0.0),("reserve-p0=V1/(N+V1)",div(V1,total+V1))]:
        vx=sgt(freq,p0_override=p0x)
        variants.append([label,r(vx["a"]),r(vx["b"]),r(vx["p0"]),r(vx["H"]),
                         r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt))])
    for label,dc in [("discount-raw-turing","raw"),("discount-none-fstar=k","none")]:
        vx=sgt(freq,discount=dc)
        variants.append([label,r(vx["a"]),r(vx["b"]),r(vx["p0"]),r(vx["H"]),
                         r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt))])
    for label,Nx in [("N-half-p0-only",total/2),("N-double-p0-only",2*total)]:
        vx=sgt(freq,p0_override=div(V1,Nx))
        variants.append([label,r(vx["a"]),r(vx["b"]),r(vx["p0"]),r(vx["H"]),
                         r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt))])
    for label,Vx in [("V=V1-evenness-only",V1),("V=V-V1-evenness-only",n-V1)]:
        lnx=math.log(Vx) if Vx>1 else 0.0
        variants.append([label,r(a0),r(b0),r(p0),r(div(Hsgt,lnx)),
                         r(div(Hsgt,lnx)-div(Hsgt,lnV)),r(div(div(Hsgt,lnx),div(Hsgt,lnV)))])
    def srow(label,fr):
        vx=sgt(fr)
        return [label,r(vx["H"]),r(vx["H"]-Hsgt),r(div(vx["H"],Hsgt)),
                r(vx["p0"]),r(vx["p0"]-p0),r(div(vx["p0"],p0)),
                r(vx["a"]),r(vx["a"]-a0),r(vx["b"]),r(vx["b"]-b0)]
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
    Hwb,Hfull_wb=wb(freq)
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
        Var=sd_b=0.0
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
    Hsb=sb(freq,5,0.4)[1]; Hkatz=katz(freq,5,0.75)[1]; Hjm=jm(freq,0.1)[1]
    _,_,Hkn=kn(freq,0.75); Hmkn=mkn(freq)[9]
    ent_comp=[Hsb,Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull_wb,Hpk,Hl,Hj,Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(x) for x in ent_comp[:17]]+[r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hsgt)
    pairs_vs=([r(x-Hsgt) for x in ent_comp]+[r(div(x,Hsgt)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hsgt,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0,0.0]
    vkall=collections.Counter(freq.values())
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        fk=prim["fstar"](k)
        qq=(1-p0)*fk/prim["sumfs"] if prim["sumfs"]>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        mass=v*qq
        eterm=v*(-qq*math.log(qq)) if qq>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm;cum[4]+=mass
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mass),r(div(eterm,Hsgt)),r(div(cum[3],Hsgt)),
                         r(prim["Zmap"].get(k,0.0)),r(prim["S"](k)),r(fk),r(div(fk,k))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum((1-p0)*prim["fstar"](f)/prim["sumfs"] for f in gt) if prim["sumfs"]>0 else 0.0
    eterm_gt=0.0
    for f in gt:
        qq=(1-p0)*prim["fstar"](f)/prim["sumfs"] if prim["sumfs"]>0 else 0.0
        if qq>0: eterm_gt+=-qq*math.log(qq)
    fs_gt=[prim["fstar"](f) for f in gt]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,Hsgt)),
                     r(div(cum[3]+eterm_gt,Hsgt)),0.0,0.0,
                     r(mean(fs_gt)),r(mean([div(prim["fstar"](f),f) for f in gt]))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=sgt(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=sgt(lot_fr)
        per_id.append([v,f,r(p),r(qmap[v]),r(prim["fsmap"][v]),r(term),r(div(term,H)),
                       r(loo["H"]),r(loo["H"]-Hsgt),r(div(loo["H"],Hsgt)),
                       r(loo["p0"]),r(loo["p0"]-p0),r(div(loo["p0"],p0)),
                       r(loo["a"]),r(loo["a"]-a0),r(loo["b"]),r(loo["b"]-b0),
                       r(lot["H"]),r(lot["H"]-Hsgt),r(div(lot["H"],Hsgt)),
                       r(lot["p0"]),r(lot["p0"]-p0),r(div(lot["p0"],p0)),
                       r(lot["a"]),r(lot["a"]-a0),r(lot["b"]),r(lot["b"]-b0)])
    agg=[len(per_id),agg4([p[18] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[18]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[18]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[18]<0),
           sorted(p[0] for p in per_id if 0<=p[18]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[18]<0.001),
           sorted(p[0] for p in per_id if p[18]>=0.001)]
    top_elig=[[p[0],p[1],p[18],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[18],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentSimpleGoodTuring(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], [38.0, 40.0, 27.0, 23.0, 17.0, 8.0, 18.0, 5.0, 7.0, 3.0], 4.186062828833, -1.035845950517, 0.730669195411, -0.702327095865, 0.719972077033, 0.0, 0.437337942124, [[1, 65.76335898063, 0.975459614535, 0.975459614535, 2.105263157895, -1.12980354336, 0.463343316904], [2, 32.074750400871, 1.97114166123, 0.985570830615, 2.025, -0.05385833877, 0.973403289496], [3, 21.074625596241, 2.969222254454, 0.989740751485, 3.407407407407, -0.438185152953, 0.871402183372], [4, 15.643811831163, 3.968132450077, 0.992033112519, 3.695652173913, 0.272480276164, 1.07372995708], [5, 12.415343474027, 4.967429101799, 0.99348582036, 2.823529411765, 2.143899690034, 1.759297806887], [6, 10.278723080285, 5.966937365009, 0.994489560835, 15.75, -9.783062634991, 0.378853166032], [7, 8.761785258905, 6.9665741434, 0.995224877629, 2.222222222222, 4.744351921178, 3.13495836453], [8, 7.629953329339, 7.966294843466, 0.995786855433, 12.6, -4.633705156534, 0.632245622497], [9, 6.753606429267, 8.966073376002, 0.996230375111, 4.285714285714, 4.680359090288, 2.092083787734], [10, 6.055333079744, 9.965893455516, 0.996589345552, 3.666666666667, 6.29922678885, 2.717970942414], [35, 1.654121308904, 34.964674423933, 0.998990697827, 0.0, 34.964674423933, 0.0]], 0.035747883349, 0.964252116651, 1056.691374506745, 0.975459614535, 34.964674423933, 5.104789248825, 0.000890126503, 0.031905968133, 0.004658222786, 4.794874577343, 6.917541774417, 2.082387570358, 120.88921858514, 0.899142588092, 0.100857411908, 0.537844215923, -0.145493569015, -0.029449944762, -0.37082535778, 0.970550055238, 5.043996227744, 155.088547460702, 0.916880472557, 0.083119527443, 0.4572619828, 0.035747883349, 0.003330395901, -0.035088316113, 0.036415866706, 0.000165933533, 5.332718793265, 5.501258210545], [['reg-k<=5', 3.793239716876, -0.496123789274, 0.035747883349, 4.854926811997, 0.060052234655, 1.012524255575], ['reg-k<=20', 4.858959058317, -1.628891903409, 0.035747883349, 4.729346426162, -0.06552815118, 0.986333709021], ['reg-all-k', 5.049359094299, -1.753476934742, 0.035747883349, 4.715734147629, -0.079140429713, 0.983494786269], ['reg-Vk-weighted-k<=10', 3.922900716441, -0.709588961363, 0.035747883349, 4.831193520762, 0.036318943419, 1.007574534606], ['reg-lnVk-k<=10', 4.186062828833, -1.035845950517, 0.035747883349, 4.794874577343, 0.0, 1.0], ['reg-forced-b=-1', 4.131919626264, -1.0, 0.035747883349, 4.798861617079, 0.003987039736, 1.000831521174], ['reserve-p0-x0.5-unclipped', 4.186062828833, -1.035845950517, 0.017873941675, 4.86571659088, 0.070842013537, 1.014774529009], ['reserve-p0-x2.0-unclipped', 4.186062828833, -1.035845950517, 0.071495766698, 4.652190269136, -0.142684308207, 0.970242327322], ['reserve-p0=0', 4.186062828833, -1.035845950517, 0.0, 4.936233294416, 0.141358717074, 1.029481212656], ['reserve-p0=V1/(N+V1)', 4.186062828833, -1.035845950517, 0.034514078111, 4.79977524716, 0.004900669817, 1.001022064235], ['discount-raw-turing', 4.186062828833, -1.035845950517, 0.035747883349, 4.696425481045, -0.098449096298, 0.979467847446], ['discount-none-fstar=k', 4.186062828833, -1.035845950517, 0.035747883349, 4.798861617079, 0.003987039736, 1.000831521174], ['N-half-p0-only', 4.186062828833, -1.035845950517, 0.071495766698, 4.652190269136, -0.142684308207, 0.970242327322], ['N-double-p0-only', 4.186062828833, -1.035845950517, 0.017873941675, 4.86571659088, 0.070842013537, 1.014774529009], ['V=V1-evenness-only', 4.186062828833, -1.035845950517, 0.035747883349, 1.318147355636, 0.419004767544, 1.466004806238], ['V=V-V1-evenness-only', 4.186062828833, -1.035845950517, 0.035747883349, 0.934691861146, 0.035549273054, 1.039536858253]], [['V1+1-add-hapax', 4.793077254367, -0.001797322976, 0.999625157458, 0.036654135338, 0.000906251989, 1.025351206965, 4.200914793765, 0.014851964933, -1.043959087147, -0.00811313663], ['max(V1-1,0)-remove-hapax', 4.796680248107, 0.001805670764, 1.000376583524, 0.03483992467, -0.000907958679, 0.974601050649, 4.170814765165, -0.015248063668, -1.027516438265, 0.008329512253]], [4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [0.105523621794, 0.246691351717, 0.218697458269, 0.145493569015, 0.20673794693, 0.008892811156, 0.250628521597, 0.055644929566, 0.182537866364, 0.127073049729, 0.059893868487, 0.246937474952, 0.242389147566, 0.235877608659, 0.264202034989, 0.267959022912, 0.27066745676, 0.269035363137, -0.204402444697, 1.022007587496, 1.05144896863, 1.045610673385, 1.030343560956, 1.043116445195, 1.001854649379, 1.052270089145, 1.011605085528, 1.038069372498, 1.026501850607, 1.012491227356, 1.051500299115, 1.050551718018, 1.049193697323, 1.055100927194, 1.055884469675, 1.056449329882, 1.056108946918, 0.957370637876, -0.03996994722, 0.101197782702, 0.073203889254, 0.0, 0.061244377915, -0.136600757859, 0.105134952582, -0.089848639449, 0.037044297349, -0.018420519286, -0.085599700528, 0.101443905937, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, 3.705619858151, 8.662935902029, 7.679888450646, 5.10922435571, 7.259912316779, 0.312284368687, 8.801195512954, 1.954054954699, 6.410090280828, 4.462360261186, 2.103262801954, 8.671578887672, 8.511857566557, 8.283195135616, 9.27784974369, 9.409781995609, 9.504892702407, 9.447579292982, -7.177897661624, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 104.16078141486, 103.257122878275, 124.075033531511, 122.11639038496, 107.394865897372, 93.784927756323, 114.82384103577, 246.526531070981, 132.343951323812, 114.11078141486, 114.11078141486, -91.329106254387, -114.540242178577, -120.694486694265, 1.861621761096, 1.854146664912, 2.026353176765, 2.01015120963, 1.888374225215, 1.775792323368, 1.94982697696, 3.039276404929, 2.094753964603, 1.943928521918, 1.943928521918, 0.244522321153, 0.052518963071, 0.001610829263], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.033824807117, 0.049550913687, 0.049550913687, 38.0, 65.76335898063, 0.975459614535, 0.975459614535], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.071948255277, 0.094843448766, 0.144394362453, 40.0, 32.074750400871, 1.97114166123, 0.985570830615], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.073155824533, 0.090184654639, 0.234579017092, 27.0, 21.074625596241, 2.969222254454, 0.989740751485], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.083283014084, 0.0976322156, 0.332211232692, 23.0, 15.643811831163, 3.968132450077, 0.992033112519], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.077058941146, 0.086726088674, 0.418937321366, 17.0, 12.415343474027, 4.967429101799, 0.99348582036], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.043559602154, 0.047358717287, 0.466296038653, 8.0, 10.278723080285, 5.966937365009, 0.994489560835], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.114428500565, 0.120712144631, 0.587008183284, 18.0, 8.761785258905, 6.9665741434, 0.995224877629], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036347020757, 0.037326455497, 0.624334638782, 5.0, 7.629953329339, 7.966294843466, 0.995786855433], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057272055092, 0.057403181556, 0.681737820338, 7.0, 6.753606429267, 8.966073376002, 0.996230375111], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027282234219, 0.026743159932, 0.70848098027, 3.0, 6.055333079744, 9.965893455516, 0.996589345552], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.346091861707, 0.29151901973, 1.0, 0.0, 0.0, 18.060495192163, 0.997847663748]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['DataError', 16, 0.015051740357, 0.014568627371, 15.965267398097, 0.06316104092, 0.012784683054, 4.795391328177, 0.000516750835, 1.000107771502, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.789028138754, -0.005846438589, 0.998780689986, 0.03629417383, 0.000546290481, 1.015281757402, 4.186062828833, 0.0, -1.035845950517, 0.0], ['Optional', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['Path', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['SeedTriage', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['Sequence', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['Thresholds', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['_parse_finite', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['_runs', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['_write_fixture', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['add_argument', 10, 0.009407337723, 0.009094078073, 9.965893455516, 0.043897133446, 0.008885397231, 4.789666943285, -0.005207634058, 0.998913916522, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.23054468742, 0.044481858587, -1.083299123415, -0.047453172898, 4.779454083859, -0.015420493484, 0.996783963118, 0.036087369421, 0.000339486072, 1.009496676163, 4.245835188922, 0.05977236009, -1.102262880282, -0.066416929765], ['anomalies', 22, 0.020696142992, 0.020043479104, 21.964972768887, 0.080255667309, 0.016244875874, 4.795690834259, 0.000816256916, 1.000170235301, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.793371224245, -0.001503353098, 0.999686466648, 0.036503362152, 0.000755478803, 1.021133525456, 4.186062828833, 0.0, -1.035845950517, 0.0], ['append', 15, 0.014111006585, 0.0136561721, 14.965338439732, 0.060124179359, 0.01216997956, 4.795330254754, 0.000455677412, 1.000095034271, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.788497065391, -0.006377511952, 0.998669931434, 0.036259541985, 0.000511658636, 1.014312977099, 4.186062828833, 0.0, -1.035845950517, 0.0], ['args', 12, 0.011288805268, 0.010918867698, 11.965618863622, 0.050618367585, 0.010245869556, 4.795117884395, 0.000243307053, 1.000050743153, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.787303489056, -0.007571088287, 0.998421003894, 0.036156041865, 0.000408158516, 1.011417697431, 4.186062828833, 0.0, -1.035845950517, 0.0], ['bad', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['beside_script', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['bool', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['breach', 8, 0.007525870179, 0.007269404151, 7.966294843466, 0.036797056156, 0.007448241723, 4.792346381726, -0.002528195617, 0.999472729562, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.201458508911, 0.015395680078, -1.057232623403, -0.021386672885, 4.783918197236, -0.010956380107, 0.997714980876, 0.036018957346, 0.000271073997, 1.007582938389, 4.203405662524, 0.017342833692, -1.062101317041, -0.026255366524], ['burst', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['burst_rows', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['c', 13, 0.01222953904, 0.011831290016, 12.965511709712, 0.053857679465, 0.010901551842, 4.795194294708, 0.000319717365, 1.000066678984, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.787630156431, -0.007244420912, 0.998489132344, 0.03619047619, 0.000442592841, 1.012380952381, 4.186062828833, 0.0, -1.035845950517, 0.0], ['check', 14, 0.013170272813, 0.012743725668, 13.965419168011, 0.057024555675, 0.011542572129, 4.795264802522, 0.000390225179, 1.000081383814, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.78802965457, -0.006844922773, 0.99857245009, 0.036224976168, 0.000477092819, 1.013346043851, 4.186062828833, 0.0, -1.035845950517, 0.0], ['checks', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['clean', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['closure', 14, 0.013170272813, 0.012743725668, 13.965419168011, 0.057024555675, 0.011542572129, 4.795264802522, 0.000390225179, 1.000081383814, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.78802965457, -0.006844922773, 0.99857245009, 0.036224976168, 0.000477092819, 1.013346043851, 4.186062828833, 0.0, -1.035845950517, 0.0], ['closure_breach_episodes', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['closure_breach_rows', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['closure_fail_mm', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['closure_max_mm', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['closure_warn_mm', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['closure_warn_rows', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['column', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['cubes', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['current', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['d', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['default', 8, 0.007525870179, 0.007269404151, 7.966294843466, 0.036797056156, 0.007448241723, 4.792346381726, -0.002528195617, 0.999472729562, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.201458508911, 0.015395680078, -1.057232623403, -0.021386672885, 4.783918197236, -0.010956380107, 0.997714980876, 0.036018957346, 0.000271073997, 1.007582938389, 4.203405662524, 0.017342833692, -1.062101317041, -0.026255366524], ['deltas', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['detail', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['dict', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['directory', 14, 0.013170272813, 0.012743725668, 13.965419168011, 0.057024555675, 0.011542572129, 4.795264802522, 0.000390225179, 1.000081383814, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.78802965457, -0.006844922773, 0.99857245009, 0.036224976168, 0.000477092819, 1.013346043851, 4.186062828833, 0.0, -1.035845950517, 0.0], ['encoding', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['entry', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['events', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['exc', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['failed', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['fieldnames', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['final', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['final_outside_box', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['float', 20, 0.018814675447, 0.018218511184, 19.96505197352, 0.074752927654, 0.015131043971, 4.795601485764, 0.000726908421, 1.000151601134, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.791721137688, -0.003153439655, 0.999342331149, 0.036433365292, 0.000685481943, 1.019175455417, 4.186062828833, 0.0, -1.035845950517, 0.0], ['frozen', 8, 0.007525870179, 0.007269404151, 7.966294843466, 0.036797056156, 0.007448241723, 4.792346381726, -0.002528195617, 0.999472729562, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.201458508911, 0.015395680078, -1.057232623403, -0.021386672885, 4.783918197236, -0.010956380107, 0.997714980876, 0.036018957346, 0.000271073997, 1.007582938389, 4.203405662524, 0.017342833692, -1.062101317041, -0.026255366524], ['frozen_rows', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['get', 10, 0.009407337723, 0.009094078073, 9.965893455516, 0.043897133446, 0.008885397231, 4.789666943285, -0.005207634058, 0.998913916522, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.23054468742, 0.044481858587, -1.083299123415, -0.047453172898, 4.779454083859, -0.015420493484, 0.996783963118, 0.036087369421, 0.000339486072, 1.009496676163, 4.245835188922, 0.05977236009, -1.102262880282, -0.066416929765], ['help', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['i', 13, 0.01222953904, 0.011831290016, 12.965511709712, 0.053857679465, 0.010901551842, 4.795194294708, 0.000319717365, 1.000066678984, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.787630156431, -0.007244420912, 0.998489132344, 0.03619047619, 0.000442592841, 1.012380952381, 4.186062828833, 0.0, -1.035845950517, 0.0], ['int', 29, 0.027281279398, 0.026430943555, 28.964779637843, 0.098255015901, 0.019888197193, 4.795948668274, 0.001074090931, 1.000224008139, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.800480934153, 0.00560635681, 1.001169239512, 0.036750483559, 0.00100260021, 1.028046421663, 4.186062828833, 0.0, -1.035845950517, 0.0], ['isinstance', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['isolated', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['join', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['json', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['key', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['len', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['lengths', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['lines', 8, 0.007525870179, 0.007269404151, 7.966294843466, 0.036797056156, 0.007448241723, 4.792346381726, -0.002528195617, 0.999472729562, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.201458508911, 0.015395680078, -1.057232623403, -0.021386672885, 4.783918197236, -0.010956380107, 0.997714980876, 0.036018957346, 0.000271073997, 1.007582938389, 4.203405662524, 0.017342833692, -1.062101317041, -0.026255366524], ['list', 12, 0.011288805268, 0.010918867698, 11.965618863622, 0.050618367585, 0.010245869556, 4.795117884395, 0.000243307053, 1.000050743153, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.787303489056, -0.007571088287, 0.998421003894, 0.036156041865, 0.000408158516, 1.011417697431, 4.186062828833, 0.0, -1.035845950517, 0.0], ['main', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['max', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['max_saturation_pct', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['missed', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['missed_pick', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['missing', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['missing_events', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['name', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['ok', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['outcome', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['parser', 12, 0.011288805268, 0.010918867698, 11.965618863622, 0.050618367585, 0.010245869556, 4.795117884395, 0.000243307053, 1.000050743153, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.787303489056, -0.007571088287, 0.998421003894, 0.036156041865, 0.000408158516, 1.011417697431, 4.186062828833, 0.0, -1.035845950517, 0.0], ['part', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['path', 19, 0.017873941675, 0.017306032735, 18.96509761563, 0.071932094623, 0.01456006769, 4.795553304312, 0.000678726969, 1.000141552601, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.790968402285, -0.003906175057, 0.999185343643, 0.036398467433, 0.000650584084, 1.018199233716, 4.186062828833, 0.0, -1.035845950517, 0.0], ['payload', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['pose', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['positive', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['previous', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['print', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['r', 35, 0.032925682032, 0.031905968133, 34.964674423933, 0.1123918919, 0.022749699733, 4.796123383194, 0.001248805852, 1.000260445989, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.807980184873, 0.013105607531, 1.00273325346, 0.036964980545, 0.001217097196, 1.034046692607, 4.186062828833, 0.0, -1.035845950517, 0.0], ['range', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['raw', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['reader', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['result', 11, 0.010348071496, 0.010006462145, 10.965744388836, 0.047300570236, 0.009574300707, 4.792889535438, -0.001985041904, 0.999586007544, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.203426024528, 0.017363195695, -1.055139318677, -0.01929336816, 4.779617674266, -0.015256903077, 0.996818080884, 0.036121673004, 0.000373789655, 1.010456273764, 4.245835188922, 0.05977236009, -1.102262880282, -0.066416929765], ['results', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['results_dir', 8, 0.007525870179, 0.007269404151, 7.966294843466, 0.036797056156, 0.007448241723, 4.792346381726, -0.002528195617, 0.999472729562, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.201458508911, 0.015395680078, -1.057232623403, -0.021386672885, 4.783918197236, -0.010956380107, 0.997714980876, 0.036018957346, 0.000271073997, 1.007582938389, 4.203405662524, 0.017342833692, -1.062101317041, -0.026255366524], ['row', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['row_number', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['rows', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['saturated', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['saturated_rows', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['saturation_bursts', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['saturation_max_run', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['saturation_pct', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['saturation_runs', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['seed', 14, 0.013170272813, 0.012743725668, 13.965419168011, 0.057024555675, 0.011542572129, 4.795264802522, 0.000390225179, 1.000081383814, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.78802965457, -0.006844922773, 0.99857245009, 0.036224976168, 0.000477092819, 1.013346043851, 4.186062828833, 0.0, -1.035845950517, 0.0], ['seeds', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['self', 14, 0.013170272813, 0.012743725668, 13.965419168011, 0.057024555675, 0.011542572129, 4.795264802522, 0.000390225179, 1.000081383814, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.78802965457, -0.006844922773, 0.99857245009, 0.036224976168, 0.000477092819, 1.013346043851, 4.186062828833, 0.0, -1.035845950517, 0.0], ['self_test', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['stale', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['stale_frozen_rows', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['stale_gap_factor', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['stale_gaps', 5, 0.004703668862, 0.004532878891, 4.967429101799, 0.025208901533, 0.005102636238, 4.793995865483, -0.00087871186, 0.999816739344, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.187781151747, 0.001718322914, -1.038179588874, -0.002333638357, 4.787592458086, -0.007282119257, 0.998481270127, 0.035916824197, 0.000168940848, 1.004725897921, 4.181874906446, -0.004187922387, -1.037087004935, -0.001241054418], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['stale_rows', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['str', 26, 0.024459078081, 0.023693447463, 25.964849995327, 0.090761617919, 0.018371428046, 4.795846934389, 0.000972357046, 1.000202790924, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.797197675644, 0.002323098301, 1.000484496156, 0.036644165863, 0.000896282514, 1.025072324012, 4.186062828833, 0.0, -1.035845950517, 0.0], ['sum', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['taus', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['thresholds', 24, 0.022577610536, 0.021868458743, 23.964906405852, 0.085587128083, 0.017324038522, 4.795772215342, 0.000897637999, 1.000187207816, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.795201151435, 0.000326574092, 1.000068108996, 0.036573628489, 0.00082574514, 1.023099133782, 4.186062828833, 0.0, -1.035845950517, 0.0], ['times', 10, 0.009407337723, 0.009094078073, 9.965893455516, 0.043897133446, 0.008885397231, 4.789666943285, -0.005207634058, 0.998913916522, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.23054468742, 0.044481858587, -1.083299123415, -0.047453172898, 4.779454083859, -0.015420493484, 0.996783963118, 0.036087369421, 0.000339486072, 1.009496676163, 4.245835188922, 0.05977236009, -1.102262880282, -0.066416929765], ['torque_cap', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['triage', 31, 0.029162746943, 0.028255947706, 30.964740137433, 0.103086320216, 0.02086612114, 4.79601069513, 0.001136117787, 1.000236944214, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186062828833, 0.0, -1.035845950517, 0.0, 4.802848753175, 0.007974175832, 1.001663062444, 0.036821705426, 0.001073822077, 1.03003875969, 4.186062828833, 0.0, -1.035845950517, 0.0], ['triage_seed', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['tuple', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['type', 6, 0.005644402634, 0.005444950269, 5.966937365009, 0.029221585564, 0.005914859925, 4.793706023315, -0.001168554028, 0.999756291013, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188391093724, 0.002328264891, -1.042443732934, -0.006597782417, 4.786424287446, -0.008450289897, 0.998237641098, 0.035950804163, 0.000202920814, 1.005676442763, 4.18444261547, -0.001620213363, -1.043613830164, -0.007767879646], ['unsorted', 3, 0.002822201317, 0.002709474983, 2.969222254454, 0.016566993668, 0.003353392536, 4.793604831464, -0.001269745879, 0.999735186842, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.186206858536, 0.000144029703, -1.036805141241, -0.000959190723, 4.789567652463, -0.00530692488, 0.998893208822, 0.035849056604, 0.000101173255, 1.002830188679, 4.177434260734, -0.008628568099, -1.032631965679, 0.003213984839], ['v', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879], ['value', 7, 0.006585136406, 0.00635713892, 6.9665741434, 0.033076746571, 0.006695198736, 4.794784049001, -9.0528342e-05, 0.999981119769, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189550436793, 0.00348760796, -1.0341412472, 0.001704703317, 4.786433181091, -0.008441396252, 0.998239495921, 0.035984848485, 0.000236965136, 1.006628787879, 4.188121307324, 0.002058478491, -1.040993002637, -0.00514705212], ['verified', 9, 0.008466603951, 0.008181722156, 8.966073376002, 0.04039946586, 0.008177420116, 4.794791738771, -8.2838572e-05, 0.999982723516, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.189544290491, 0.003481461658, -1.036285804738, -0.00043985422, 4.784371298741, -0.010503278602, 0.997809477926, 0.03605313093, 0.000305247581, 1.008538899431, 4.203714417386, 0.017651588553, -1.057738001185, -0.021892050668], ['warn_only', 4, 0.003762935089, 0.003621000612, 3.968132450077, 0.021006795926, 0.00425207096, 4.793805792611, -0.001068784732, 0.999777098501, 0.035781544256, 3.3660907e-05, 1.000941619586, 4.188208730635, 0.002145901803, -1.037801878051, -0.001955927533, 4.788481796753, -0.00639278059, 0.998666747068, 0.035882908404, 0.000135025055, 1.003777148253, 4.179893999124, -0.006168829708, -1.034704791639, 0.001141158879]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.006871050116, -0.006844922773, -0.015420493484, 0.013105607531], [-0.000804389239, -0.001068784732, -0.005207634058, 0.001248805852]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], ['thresholds'], ['int', 'r', 'str', 'triage']])
        self.assertEqual(self.band_counts, [124, 0, 0, 0, 1, 4])
        self.assertEqual(self.top_elig, [['r', 35, 0.013105607531, 0.001248805852], ['triage', 31, 0.007974175832, 0.001136117787], ['int', 29, 0.00560635681, 0.001074090931], ['str', 26, 0.002323098301, 0.000972357046], ['thresholds', 24, 0.000326574092, 0.000897637999], ['anomalies', 22, -0.001503353098, 0.000816256916], ['float', 20, -0.003153439655, 0.000726908421], ['path', 19, -0.003906175057, 0.000678726969], ['DataError', 16, -0.005846438589, 0.000516750835], ['append', 15, -0.006377511952, 0.000455677412]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.00530692488, -0.001269745879], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.00530692488, -0.001269745879], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.00530692488, -0.001269745879], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.00530692488, -0.001269745879], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.00530692488, -0.001269745879], ['DEFAULT_TORQUE_CAP', 3, -0.00530692488, -0.001269745879], ['TORQUE_COLUMNS', 3, -0.00530692488, -0.001269745879], ['_runs', 3, -0.00530692488, -0.001269745879], ['bad', 3, -0.00530692488, -0.001269745879], ['beside_script', 3, -0.00530692488, -0.001269745879]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-simple-good-turing" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

