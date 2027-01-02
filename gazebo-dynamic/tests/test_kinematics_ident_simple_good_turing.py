"""Identifier-simple-good-turing parity for kinematics.py (Issue #6380, static, no sim).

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


class TestKinematicsIdentSimpleGoodTuring(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, [1, 2, 3, 4, 5, 6, 7, 8, 9], [12.0, 16.0, 15.0, 4.0, 5.0, 1.0, 1.0, 1.0, 0.285714285714], 3.537206956126, -1.728374152938, 0.735733399742, -1.052300306338, 1.06965632881, 0.0, 0.702440473742, [[1, 34.370785888114, 0.603583740193, 0.603583740193, 2.666666666667, -2.063082926474, 0.226343902572], [2, 10.372823749856, 1.48857141164, 0.74428570582, 2.8125, -1.32392858836, 0.52926983525], [3, 5.146896297339, 2.43287114937, 0.81095704979, 1.066666666667, 1.366204482703, 2.280816702534], [4, 3.130433877649, 3.399955576998, 0.849988894249, 6.25, -2.850044423002, 0.54399289232], [5, 2.128667224147, 4.378208414578, 0.875641682916, 1.2, 3.178208414578, 3.648507012148], [6, 1.553291458766, 5.362767134925, 0.893794522488, 7.0, -1.637232865075, 0.766109590704], [7, 1.189991483719, 6.351235329493, 0.907319332785, 8.0, -1.648764670507, 0.793904416187], [8, 0.944739494149, 7.342294697484, 0.917786837186, 9.0, -1.657705302516, 0.815810521943], [9, 0.770728419821, 8.335159906743, 0.926128878527, 0.0, 8.335159906743, 0.0], [10, 0.642414462388, 9.329333923854, 0.932933392385, 0.0, 9.329333923854, 0.0], [26, 0.123193019675, 25.295017980994, 0.972885306961, 0.0, 25.295017980994, 0.0]], 0.059701492537, 0.940298507463, 170.041747884801, 0.603583740193, 25.295017980994, 2.931754273876, 0.003337703223, 0.139876635883, 0.016212043232, 3.449034989859, 4.975905675722, 1.497896863987, 31.470008773289, 0.849423321766, 0.150576678234, 0.611408020688, -0.261490491583, -0.070472630599, -0.747291775442, 0.929527369401, 3.76565020825, 43.191780383686, 0.886349164518, 0.113650835482, 0.482845033799, 0.094593877936, 0.015892753232, -0.051640268492, 0.068476730574, 0.002096961024, 4.060443010546, 4.248495242049], [['reg-k<=5', 2.836159788833, -0.672485984406, 0.059701492537, 3.588521158337, 0.139486168479, 1.040442085653], ['reg-k<=20', 3.75546235189, -1.933359851096, 0.059701492537, 3.420479833903, -0.028555155956, 0.991720827408], ['reg-all-k', 3.722085988904, -1.906033758265, 0.059701492537, 3.424307590786, -0.024727399073, 0.992830632584], ['reg-Vk-weighted-k<=10', 3.102859410448, -0.948007995654, 0.059701492537, 3.553606550609, 0.10457156075, 1.030319077962], ['reg-lnVk-k<=10', 3.342804904165, -1.493846587181, 0.059701492537, 3.481213533228, 0.03217854337, 1.009329723666], ['reg-forced-b=-1', 2.501149150919, -1.0, 0.059701492537, 3.546884367012, 0.097849377153, 1.028370073786], ['reserve-p0-x0.5-unclipped', 3.537206956126, -1.728374152938, 0.029850746269, 3.528208532382, 0.079173542524, 1.022955273796], ['reserve-p0-x2.0-unclipped', 3.537206956126, -1.728374152938, 0.119402985075, 3.287813412441, -0.161221577418, 0.953256033096], ['reserve-p0=0', 3.537206956126, -1.728374152938, 0.0, 3.606463445422, 0.157428455563, 1.045644203676], ['reserve-p0=V1/(N+V1)', 3.537206956126, -1.728374152938, 0.056338028169, 3.458002776139, 0.00896778628, 1.00260008562], ['discount-raw-turing', 3.537206956126, -1.728374152938, 0.059701492537, 3.516788535655, 0.067753545797, 1.019644203667], ['discount-none-fstar=k', 3.537206956126, -1.728374152938, 0.059701492537, 3.546884367012, 0.097849377153, 1.028370073786], ['N-half-p0-only', 3.537206956126, -1.728374152938, 0.119402985075, 3.287813412441, -0.161221577418, 0.953256033096], ['N-double-p0-only', 3.537206956126, -1.728374152938, 0.029850746269, 3.528208532382, 0.079173542524, 1.022955273796], ['V=V1-evenness-only', 3.537206956126, -1.728374152938, 0.059701492537, 1.387993786468, 0.538570464702, 1.634042474349], ['V=V-V1-evenness-only', 3.537206956126, -1.728374152938, 0.059701492537, 0.900850884865, 0.051427563099, 1.060544091246]], [['V1+1-add-hapax', 3.44278702144, -0.006247968419, 0.998188487958, 0.064356435644, 0.004654943106, 1.07797029703, 3.585231186168, 0.048024230042, -1.755883925527, -0.027509772589], ['max(V1-1,0)-remove-hapax', 3.455429979243, 0.006394989384, 1.001854138738, 0.055, -0.004701492537, 0.92125, 3.485001645908, -0.052205310218, -1.698469327586, 0.029904825352]], [3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.049125045589, 0.366033091945, 0.322552552166, 0.261490491583, 0.358217757259, 0.107167172383, 0.409211801437, 0.134402602089, 0.285505884983, 0.221058956468, 0.145554290546, 0.413158935521, 0.403281536359, 0.391819766873, 0.455026612175, 0.394605763137, 0.481518890403, 0.449646841107, -0.176101569398, 1.014243127638, 1.106126233286, 1.093519652052, 1.075815551988, 1.103860285069, 1.031071639661, 1.118645303002, 1.038968175876, 1.082778483205, 1.064092987493, 1.042201453732, 1.119789719946, 1.11692590465, 1.113602723088, 1.131928673821, 1.114410484178, 1.139609743542, 1.130368883595, 0.94894178519, -0.212365445994, 0.104542600362, 0.061062060583, 0.0, 0.096727265676, -0.1543233192, 0.147721309854, -0.127087889494, 0.0240153934, -0.040431535115, -0.115936201037, 0.151668443938, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, 0.709696646392, 5.287984055928, 4.659832104218, 3.777684533713, 5.175077965956, 1.548216025686, 5.911775544663, 1.941679133831, 4.12462862208, 3.193580752521, 2.102784651495, 5.968798755296, 5.826102560799, 5.660517383854, 6.573650096554, 5.700765941027, 6.956377090254, 6.495929955234, -2.544093175442, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 31.029991226711, 30.412344167887, 38.470289734174, 34.589294709298, 33.912874668425, 30.212530909251, 30.860962208601, 80.998076333094, 43.494365124418, 38.529991226711, 38.529991226711, -20.721993905545, -27.379004201309, -31.181451559359, 1.986017876584, 1.96639134698, 2.222442930071, 2.099119322097, 2.077625205405, 1.960042023722, 1.980646762158, 3.573818041063, 2.382089386684, 2.224340021774, 2.224340021774, 0.341531994642, 0.12999693141, 0.009169276565], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.040052438681, 0.066220819867, 0.066220819867, 12.0, 34.370785888114, 0.603583740193, 0.603583740193], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.131704266184, 0.183283777375, 0.249504597242, 16.0, 10.372823749856, 1.48857141164, 0.74428570582], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.201799717339, 0.252087929774, 0.501592527016, 15.0, 5.146896297339, 2.43287114937, 0.81095704979], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.075204429365, 0.086647521292, 0.588240048308, 4.0, 3.130433877649, 3.399955576998, 0.849988894249], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.121053296876, 0.130597327076, 0.718837375384, 5.0, 2.128667224147, 4.378208414578, 0.875641682916], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029655081741, 0.030249095526, 0.749086470909, 1.0, 1.553291458766, 5.362767134925, 0.893794522488], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.035121122755, 0.034101994807, 0.783188465716, 1.0, 1.189991483719, 6.351235329493, 0.907319332785], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.040601492465, 0.037716396195, 0.820904861911, 1.0, 0.944739494149, 7.342294697484, 0.917786837186], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.046091848133, 0.041121678993, 0.862026540904, 0.285714285714, 0.770728419821, 8.335159906743, 0.926128878527], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.862026540904, 0.0, 0.642414462388, 9.329333923854, 0.932933392385], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.219014813924, 0.137973459096, 1.0, 0.0, 0.0, 19.803105863085, 0.963482444987]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.018801107341, 3.399955576998, 0.077950458646, 0.021007929749, 3.445405328706, -0.003629661153, 0.998947629942, 0.06, 0.000298507463, 1.005, 3.516023401106, -0.02118355502, -1.7309121934, -0.002538040462, 3.421327487768, -0.027707502091, 0.991966592924, 0.060913705584, 0.001212213046, 1.020304568528, 3.501669906907, -0.035537049219, -1.725862685683, 0.002511467255], ['L1', 4, 0.019900497512, 0.018801107341, 3.399955576998, 0.077950458646, 0.021007929749, 3.445405328706, -0.003629661153, 0.998947629942, 0.06, 0.000298507463, 1.005, 3.516023401106, -0.02118355502, -1.7309121934, -0.002538040462, 3.421327487768, -0.027707502091, 0.991966592924, 0.060913705584, 0.001212213046, 1.020304568528, 3.501669906907, -0.035537049219, -1.725862685683, 0.002511467255], ['L2', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['PHIS', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['Rp', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['S', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['ValueError', 5, 0.024875621891, 0.024210659375, 4.378208414578, 0.091887238697, 0.024763942239, 3.445632153233, -0.003402836626, 0.999013394577, 0.06, 0.000298507463, 1.005, 3.554320261889, 0.017113305763, -1.740405228353, -0.012031075415, 3.417738004794, -0.031296985065, 0.990925871974, 0.061224489796, 0.001522997259, 1.025510204082, 3.526755585028, -0.010451371098, -1.738457183008, -0.01008303007], ['a', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['array', 9, 0.044776119403, 0.046091848133, 8.335159906743, 0.139078223764, 0.037482082918, 3.464762997744, 0.015728007885, 1.00456011839, 0.06, 0.000298507463, 1.005, 3.44354150549, -0.093665450636, -1.629500089373, 0.098874063565, 3.415620000848, -0.033414989011, 0.990311786019, 0.0625, 0.002798507463, 1.046875, 3.556897107261, 0.019690151135, -1.78037721409, -0.052003061152], ['b', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['base', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['c', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['cos', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['d', 4, 0.019900497512, 0.018801107341, 3.399955576998, 0.077950458646, 0.021007929749, 3.445405328706, -0.003629661153, 0.998947629942, 0.06, 0.000298507463, 1.005, 3.516023401106, -0.02118355502, -1.7309121934, -0.002538040462, 3.421327487768, -0.027707502091, 0.991966592924, 0.060913705584, 0.001212213046, 1.020304568528, 3.501669906907, -0.035537049219, -1.725862685683, 0.002511467255], ['dt', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['du', 5, 0.024875621891, 0.024210659375, 4.378208414578, 0.091887238697, 0.024763942239, 3.445632153233, -0.003402836626, 0.999013394577, 0.06, 0.000298507463, 1.005, 3.554320261889, 0.017113305763, -1.740405228353, -0.012031075415, 3.417738004794, -0.031296985065, 0.990925871974, 0.061224489796, 0.001522997259, 1.025510204082, 3.526755585028, -0.010451371098, -1.738457183008, -0.01008303007], ['dz', 5, 0.024875621891, 0.024210659375, 4.378208414578, 0.091887238697, 0.024763942239, 3.445632153233, -0.003402836626, 0.999013394577, 0.06, 0.000298507463, 1.005, 3.554320261889, 0.017113305763, -1.740405228353, -0.012031075415, 3.417738004794, -0.031296985065, 0.990925871974, 0.061224489796, 0.001522997259, 1.025510204082, 3.526755585028, -0.010451371098, -1.738457183008, -0.01008303007], ['e', 4, 0.019900497512, 0.018801107341, 3.399955576998, 0.077950458646, 0.021007929749, 3.445405328706, -0.003629661153, 0.998947629942, 0.06, 0.000298507463, 1.005, 3.516023401106, -0.02118355502, -1.7309121934, -0.002538040462, 3.421327487768, -0.027707502091, 0.991966592924, 0.060913705584, 0.001212213046, 1.020304568528, 3.501669906907, -0.035537049219, -1.725862685683, 0.002511467255], ['elbows', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['h2', 5, 0.024875621891, 0.024210659375, 4.378208414578, 0.091887238697, 0.024763942239, 3.445632153233, -0.003402836626, 0.999013394577, 0.06, 0.000298507463, 1.005, 3.554320261889, 0.017113305763, -1.740405228353, -0.012031075415, 3.417738004794, -0.031296985065, 0.990925871974, 0.061224489796, 0.001522997259, 1.025510204082, 3.526755585028, -0.010451371098, -1.738457183008, -0.01008303007], ['i', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['max', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['np', 26, 0.129353233831, 0.139876635883, 25.295017980994, 0.264554316522, 0.071298342471, 3.457594084545, 0.008559094686, 1.002481591144, 0.06, 0.000298507463, 1.005, 3.537206956126, 0.0, -1.728374152938, 0.0, 3.552190453896, 0.103155464037, 1.029908500302, 0.068571428571, 0.008869936034, 1.148571428571, 3.537206956126, 0.0, -1.728374152938, 0.0], ['p', 15, 0.074626865672, 0.079138178042, 14.311193745175, 0.1936757244, 0.052196306256, 3.458280612467, 0.009245622608, 1.002680640421, 0.06, 0.000298507463, 1.005, 3.513286063488, -0.023920892637, -1.699515873592, 0.028858279346, 3.427374159855, -0.021660830004, 0.993719741879, 0.064516129032, 0.004814636495, 1.08064516129, 3.683767222812, 0.146560266686, -1.905185160002, -0.176811007064], ['perp', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['phi', 8, 0.039800995025, 0.040601492465, 7.342294697484, 0.128312969806, 0.034580808149, 3.451094450471, 0.002059460612, 1.000597112125, 0.06, 0.000298507463, 1.005, 3.542846717883, 0.005639761757, -1.72350708986, 0.004867063078, 3.404969056093, -0.044065933766, 0.987223691875, 0.062176165803, 0.002474673266, 1.041450777202, 3.610218277174, 0.073011321048, -1.838418049227, -0.110043896289], ['qs', 6, 0.029850746269, 0.029655081741, 5.362767134925, 0.104822251905, 0.028249974951, 3.445051989064, -0.003983000795, 0.998845183999, 0.06, 0.000298507463, 1.005, 3.548221982589, 0.011015026463, -1.753474149562, -0.025099996624, 3.413543419985, -0.035491569873, 0.989709710114, 0.061538461538, 0.001836969001, 1.030769230769, 3.540113385694, 0.002906429568, -1.764141911243, -0.035767758305], ['r2', 5, 0.024875621891, 0.024210659375, 4.378208414578, 0.091887238697, 0.024763942239, 3.445632153233, -0.003402836626, 0.999013394577, 0.06, 0.000298507463, 1.005, 3.554320261889, 0.017113305763, -1.740405228353, -0.012031075415, 3.417738004794, -0.031296985065, 0.990925871974, 0.061224489796, 0.001522997259, 1.025510204082, 3.526755585028, -0.010451371098, -1.738457183008, -0.01008303007], ['sin', 3, 0.014925373134, 0.013453314489, 2.43287114937, 0.06275660626, 0.016913131731, 3.442965365162, -0.006069624696, 0.998240196254, 0.06, 0.000298507463, 1.005, 3.543794110404, 0.006587154278, -1.733658760802, -0.005284607864, 3.425103786601, -0.023931203258, 0.99306147855, 0.060606060606, 0.000904568069, 1.015151515152, 3.521862805638, -0.015344150488, -1.722976135896, 0.005398017042], ['u', 7, 0.034825870647, 0.035121122755, 6.351235329493, 0.116924195587, 0.031511492421, 3.447190669904, -0.001844319955, 0.999465264933, 0.06, 0.000298507463, 1.005, 3.567401068042, 0.030194111916, -1.745451455093, -0.017077302155, 3.405507587687, -0.043527402172, 0.987379831663, 0.061855670103, 0.002154177566, 1.036082474227, 3.587519476714, 0.050312520588, -1.824126929849, -0.095752776911]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.023376274778, -0.023931203258, -0.044065933766, 0.103155464037], [-0.003093744438, -0.005026312746, -0.006069624696, 0.015728007885]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np']])
        self.assertEqual(self.band_counts, [29, 0, 0, 0, 0, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.103155464037, 0.008559094686], ['p', 15, -0.021660830004, 0.009245622608], ['array', 9, -0.033414989011, 0.015728007885], ['phi', 8, -0.044065933766, 0.002059460612], ['u', 7, -0.043527402172, -0.001844319955], ['qs', 6, -0.035491569873, -0.003983000795], ['ValueError', 5, -0.031296985065, -0.003402836626], ['du', 5, -0.031296985065, -0.003402836626], ['dz', 5, -0.031296985065, -0.003402836626], ['h2', 5, -0.031296985065, -0.003402836626]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.023931203258, -0.006069624696], ['PHIS', 3, -0.023931203258, -0.006069624696], ['Rp', 3, -0.023931203258, -0.006069624696], ['S', 3, -0.023931203258, -0.006069624696], ['a', 3, -0.023931203258, -0.006069624696], ['b', 3, -0.023931203258, -0.006069624696], ['base', 3, -0.023931203258, -0.006069624696], ['c', 3, -0.023931203258, -0.006069624696], ['cos', 3, -0.023931203258, -0.006069624696], ['dt', 3, -0.023931203258, -0.006069624696]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-simple-good-turing" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

