"""Identifier-simple-good-turing parity for hw_interface_check.py (Issue #6379, static, no sim).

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


class TestHwInterfaceCheckIdentSimpleGoodTuring(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, [1, 2, 3, 4, 5, 6, 7, 8, 9], [16.0, 14.0, 9.0, 9.0, 1.0, 3.0, 2.0, 2.0, 0.285714285714], 3.428109165379, -1.547805860642, 0.68348652832, -1.279995055928, 0.914829948673, 0.0, 0.714263517694, [[1, 30.818315285767, 0.684059697721, 0.684059697721, 1.75, -1.065940302279, 0.390891255841], [2, 10.540783719328, 1.601644666802, 0.800822333401, 1.928571428571, -0.326926761769, 0.830482419823], [3, 5.627530009326, 2.562589737536, 0.854196579179, 4.0, -1.437410262464, 0.640647434384], [4, 3.605262662394, 3.539746151454, 0.884936537863, 0.555555555556, 2.984190595898, 6.371543072616], [5, 2.552342926837, 4.524744425938, 0.904948885188, 18.0, -13.475255574062, 0.25137469033], [6, 1.924783238548, 5.514135154181, 0.919022525697, 4.666666666667, 0.847468487514, 1.181600390182], [7, 1.516216417122, 6.506234490516, 0.929462070074, 8.0, -1.493765509484, 0.813279311315], [8, 1.233107443521, 7.500122130401, 0.9375152663, 4.5, 3.000122130401, 1.666693806756], [9, 1.02760626959, 8.495252426344, 0.94391693626, 0.0, 8.495252426344, 0.0], [10, 0.872977465507, 9.491281286753, 0.949128128675, 0.0, 9.491281286753, 0.0], [16, 0.421759552536, 15.477358268512, 0.967334891782, 0.0, 15.477358268512, 0.0]], 0.08, 0.92, 175.82042371191, 0.684059697721, 15.477358268512, 2.980007181558, 0.003579418754, 0.080987005414, 0.015593220339, 3.486173381751, 5.029485049532, 1.514025862653, 32.660728136986, 0.854970292661, 0.145029707339, 0.591364062154, -0.289408432895, -0.076652671589, -0.958446887063, 0.923347328411, 3.910038771075, 49.900886646934, 0.905628149575, 0.094371850425, 0.407449342461, 0.083499418342, 0.011043108624, -0.073021533354, 0.087563600865, 0.00181257411, 4.077537443906, 4.317488113536], [['reg-k<=5', 3.205985370244, -1.300019295924, 0.08, 3.515367814373, 0.029194432622, 1.008374349014], ['reg-k<=20', 3.355736498992, -1.48380557475, 0.08, 3.493739377011, 0.00756599526, 1.002170286567], ['reg-all-k', 3.355736498992, -1.48380557475, 0.08, 3.493739377011, 0.00756599526, 1.002170286567], ['reg-Vk-weighted-k<=10', 3.059665190578, -0.988359717864, 0.08, 3.551586085683, 0.065412703932, 1.018763468356], ['reg-lnVk-k<=10', 3.233707113419, -1.313278294885, 0.08, 3.513813082439, 0.027639700688, 1.007928378099], ['reg-forced-b=-1', 2.6488962631, -1.0, 0.08, 3.550246349698, 0.064072967947, 1.018379168484], ['reserve-p0-x0.5-unclipped', 3.428109165379, -1.547805860642, 0.04, 3.596888907638, 0.110715525886, 1.031758468029], ['reserve-p0-x2.0-unclipped', 3.428109165379, -1.547805860642, 0.16, 3.259444163988, -0.226729217764, 0.934963298455], ['reserve-p0=0', 3.428109165379, -1.547805860642, 0.0, 3.705937284269, 0.219763902518, 1.063038718518], ['reserve-p0=V1/(N+V1)', 3.428109165379, -1.547805860642, 0.074074074074, 3.502683634634, 0.016510252883, 1.0047359242], ['discount-raw-turing', 3.428109165379, -1.547805860642, 0.08, 3.460797013661, -0.02537636809, 0.992720853121], ['discount-none-fstar=k', 3.428109165379, -1.547805860642, 0.08, 3.550246349698, 0.064072967947, 1.018379168484], ['N-half-p0-only', 3.428109165379, -1.547805860642, 0.16, 3.259444163988, -0.226729217764, 0.934963298455], ['N-double-p0-only', 3.428109165379, -1.547805860642, 0.04, 3.596888907638, 0.110715525886, 1.031758468029], ['V=V1-evenness-only', 3.428109165379, -1.547805860642, 0.08, 1.257371262383, 0.402400969722, 1.47066076234], ['V=V-V1-evenness-only', 3.428109165379, -1.547805860642, 0.08, 0.926877931117, 0.071907638456, 1.084105423397]], [['V1+1-add-hapax', 3.480981356461, -0.005192025291, 0.998510680703, 0.084577114428, 0.004577114428, 1.057213930348, 3.464482882223, 0.036373716844, -1.568641856923, -0.020835996282], ['max(V1-1,0)-remove-hapax', 3.491374384608, 0.005201002856, 1.001491894489, 0.075376884422, -0.004623115578, 0.942211055276, 3.389387177134, -0.038721988245, -1.525624701466, 0.022181159175]], [3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [0.143689882397, 0.406641260788, 0.345442549845, 0.289408432895, 0.357672662849, 0.080995929158, 0.479164700098, 0.159701844154, 0.301688090355, 0.241766446275, 0.170439331381, 0.435562148188, 0.434408432895, 0.422024686202, 0.459367747147, 0.463109830791, 0.492617726106, 0.48886919784, 0.005495903075, 1.041217078631, 1.116644015159, 1.099089320013, 1.083016075566, 1.102597496935, 1.023233477022, 1.137447179938, 1.045810069284, 1.086538464189, 1.069350092437, 1.048890090284, 1.124939898419, 1.124608958111, 1.121056711755, 1.131768474153, 1.132841881363, 1.141306146356, 1.140230890523, 1.001576485869, -0.145718550498, 0.117232827893, 0.05603411695, 0.0, 0.068264229954, -0.208412503737, 0.189756267203, -0.129706588741, 0.01227965746, -0.04764198662, -0.118969101514, 0.146153715294, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, 2.347495903746, 6.643395332176, 5.643577384955, 4.728134642461, 5.843383660109, 1.323249826277, 7.828228069635, 2.60908714462, 4.928750337218, 3.949796136155, 2.784508036197, 7.115882772298, 7.097034250185, 6.894718024782, 7.504800524265, 7.565935837886, 8.048013366413, 7.986772765462, 0.089787880262, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 35.482129005872, 34.339271863014, 42.259271863014, 44.30892010422, 34.698003685263, 31.469706645623, 38.748300339304, 76.62272256724, 42.605727012106, 27.339271863014, 27.339271863014, -21.713856519556, -28.488798127985, -32.365728136986, 2.086385118453, 2.051393334496, 2.29388639732, 2.356642139709, 2.062376917616, 1.963533529125, 2.186388134912, 3.346020035006, 2.304494095582, 1.837068657758, 1.837068657758, 0.335169245815, 0.127735364365, 0.009032254234], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.057270700058, 0.092531358631, 0.092531358631, 16.0, 30.818315285767, 0.684059697721, 0.684059697721], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.117330983926, 0.160937179607, 0.253468538237, 14.0, 10.540783719328, 1.601644666802, 0.800822333401], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.120681332571, 0.149263074086, 0.402731612323, 9.0, 5.627530009326, 2.562589737536, 0.854196579179], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.166699053018, 0.190732760754, 0.593464373077, 9.0, 3.605262662394, 3.539746151454, 0.884936537863], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.023676230463, 0.025422386413, 0.61888675949, 1.0, 2.552342926837, 4.524744425938, 0.904948885188], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.086559983785, 0.088033778157, 0.706920537647, 3.0, 1.924783238548, 5.514135154181, 0.919022525697], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.068089196976, 0.066017140524, 0.772937678171, 2.0, 1.516216417122, 6.506234490516, 0.929462070074], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.078490453092, 0.072901203844, 0.845838882015, 2.0, 1.233107443521, 7.500122130401, 0.9375152663], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.04445235694, 0.039698306857, 0.885537188872, 0.285714285714, 1.02760626959, 8.495252426344, 0.94391693626], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.885537188872, 0.0, 0.872977465507, 9.491281286753, 0.949128128675], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.156749709171, 0.114462811128, 1.0, 0.0, 0.0, 14.978152327788, 0.966298992126]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['__file__', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['append', 9, 0.045, 0.04445235694, 8.495252426344, 0.139549175515, 0.036960972471, 3.501044410781, 0.01487102903, 1.004265716992, 0.08040201005, 0.00040201005, 1.005025125628, 3.321481219648, -0.106627945732, -1.439155930103, 0.108649930538, 3.464162375919, -0.022011005833, 0.993686198757, 0.083769633508, 0.003769633508, 1.047120418848, 3.38778999593, -0.040319169449, -1.527413390279, 0.020392470362], ['args', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['argv', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['check', 5, 0.025, 0.023676230463, 4.524744425938, 0.092221986353, 0.024425900664, 3.485905080058, -0.000268301694, 0.999923038339, 0.08040201005, 0.00040201005, 1.005025125628, 3.442796139327, 0.014686973948, -1.537625171403, 0.010180689239, 3.458905681301, -0.027267700451, 0.992178329227, 0.082051282051, 0.002051282051, 1.025641025641, 3.42916745511, 0.001058289731, -1.537297363113, 0.010508497528], ['cols', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['contract', 6, 0.03, 0.028853327928, 5.514135154181, 0.10519673692, 0.027862391039, 3.485261579472, -0.000911802279, 0.999738451827, 0.08040201005, 0.00040201005, 1.005025125628, 3.466990522135, 0.038881356756, -1.552668458458, -0.004862597816, 3.45288313557, -0.033290246181, 0.990450777246, 0.082474226804, 0.002474226804, 1.030927835052, 3.434525598246, 0.006416432867, -1.583989210607, -0.036183349966], ['errors', 15, 0.075, 0.075762703757, 14.478946387064, 0.194270037408, 0.051454331265, 3.494597473769, 0.008424092017, 1.002416429447, 0.08040201005, 0.00040201005, 1.005025125628, 3.404188272742, -0.023920892637, -1.518947581295, 0.028858279346, 3.485916289892, -0.00025709186, 0.999926253852, 0.086486486486, 0.006486486486, 1.081081081081, 3.448830385099, 0.02072121972, -1.572804039269, -0.024998178627], ['freeze', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['get', 16, 0.08, 0.080987005414, 15.477358268512, 0.202058291545, 0.053517127019, 3.491594316908, 0.005420935156, 1.001554981512, 0.08040201005, 0.00040201005, 1.005025125628, 3.428109165379, 0.0, -1.547805860642, 0.0, 3.495052984548, 0.008879602797, 1.00254709156, 0.086956521739, 0.006956521739, 1.086956521739, 3.428109165379, 0.0, -1.547805860642, 0.0], ['good', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['i', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['isinstance', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['items', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['json', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['key', 8, 0.04, 0.039245226546, 7.500122130401, 0.128755032995, 0.034102037597, 3.480655321327, -0.005518060424, 0.998417158351, 0.08040201005, 0.00040201005, 1.005025125628, 3.479713809895, 0.051604644515, -1.606557150195, -0.058751289553, 3.446136600657, -0.040036781094, 0.988515550803, 0.083333333333, 0.003333333333, 1.041666666667, 3.507611720839, 0.079502555459, -1.657842508291, -0.110036647649], ['limits', 7, 0.035, 0.034044598488, 6.506234490516, 0.117334252612, 0.031077131518, 3.47945049287, -0.006722888882, 0.998071556361, 0.08040201005, 0.00040201005, 1.005025125628, 3.471248427574, 0.043139262194, -1.609806264029, -0.062000403387, 3.44728465564, -0.038888726112, 0.988844867466, 0.082901554404, 0.002901554404, 1.036269430052, 3.475800959143, 0.047691793764, -1.635478759388, -0.087672898747], ['missing', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['parent', 6, 0.03, 0.028853327928, 5.514135154181, 0.10519673692, 0.027862391039, 3.485261579472, -0.000911802279, 0.999738451827, 0.08040201005, 0.00040201005, 1.005025125628, 3.466990522135, 0.038881356756, -1.552668458458, -0.004862597816, 3.45288313557, -0.033290246181, 0.990450777246, 0.082474226804, 0.002474226804, 1.030927835052, 3.434525598246, 0.006416432867, -1.583989210607, -0.036183349966], ['path', 8, 0.04, 0.039245226546, 7.500122130401, 0.128755032995, 0.034102037597, 3.480655321327, -0.005518060424, 0.998417158351, 0.08040201005, 0.00040201005, 1.005025125628, 3.479713809895, 0.051604644515, -1.606557150195, -0.058751289553, 3.446136600657, -0.040036781094, 0.988515550803, 0.083333333333, 0.003333333333, 1.041666666667, 3.507611720839, 0.079502555459, -1.657842508291, -0.110036647649], ['print', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['resolve', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['suction', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['sys', 3, 0.015, 0.013409036952, 2.562589737536, 0.062995576168, 0.016684998302, 3.480977291217, -0.005196090534, 0.998509514598, 0.08040201005, 0.00040201005, 1.005025125628, 3.426872553392, -0.001236611987, -1.550747679405, -0.002941818764, 3.463285119585, -0.022888262166, 0.99343456, 0.081218274112, 0.001218274112, 1.015228426396, 3.401913986296, -0.026195179083, -1.538590490705, 0.009215369937], ['v', 7, 0.035, 0.034044598488, 6.506234490516, 0.117334252612, 0.031077131518, 3.47945049287, -0.006722888882, 0.998071556361, 0.08040201005, 0.00040201005, 1.005025125628, 3.471248427574, 0.043139262194, -1.609806264029, -0.062000403387, 3.44728465564, -0.038888726112, 0.988844867466, 0.082901554404, 0.002901554404, 1.036269430052, 3.475800959143, 0.047691793764, -1.635478759388, -0.087672898747], ['walk', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032], ['want', 6, 0.03, 0.028853327928, 5.514135154181, 0.10519673692, 0.027862391039, 3.485261579472, -0.000911802279, 0.999738451827, 0.08040201005, 0.00040201005, 1.005025125628, 3.466990522135, 0.038881356756, -1.552668458458, -0.004862597816, 3.45288313557, -0.033290246181, 0.990450777246, 0.082474226804, 0.002474226804, 1.030927835052, 3.434525598246, 0.006416432867, -1.583989210607, -0.036183349966], ['x', 4, 0.02, 0.018522117002, 3.539746151454, 0.078240460109, 0.020722755843, 3.482394163314, -0.003779218437, 0.998915940769, 0.08040201005, 0.00040201005, 1.005025125628, 3.436991943021, 0.008882777642, -1.555021042921, -0.007215182279, 3.459300171089, -0.026873210663, 0.992291487623, 0.081632653061, 0.001632653061, 1.020408163265, 3.413559556849, -0.01454960853, -1.546777613609, 0.001028247032]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.025732110475, -0.026873210663, -0.040036781094, 0.008879602797], [-0.002743011437, -0.003779218437, -0.006722888882, 0.01487102903]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['errors'], [], [], [], ['get']])
        self.assertEqual(self.band_counts, [27, 1, 0, 0, 0, 1])
        self.assertEqual(self.top_elig, [['get', 16, 0.008879602797, 0.005420935156], ['errors', 15, -0.00025709186, 0.008424092017], ['append', 9, -0.022011005833, 0.01487102903], ['key', 8, -0.040036781094, -0.005518060424], ['path', 8, -0.040036781094, -0.005518060424], ['limits', 7, -0.038888726112, -0.006722888882], ['v', 7, -0.038888726112, -0.006722888882], ['contract', 6, -0.033290246181, -0.000911802279], ['parent', 6, -0.033290246181, -0.000911802279], ['want', 6, -0.033290246181, -0.000911802279]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.022888262166, -0.005196090534], ['cols', 3, -0.022888262166, -0.005196090534], ['freeze', 3, -0.022888262166, -0.005196090534], ['isinstance', 3, -0.022888262166, -0.005196090534], ['items', 3, -0.022888262166, -0.005196090534], ['json', 3, -0.022888262166, -0.005196090534], ['missing', 3, -0.022888262166, -0.005196090534], ['resolve', 3, -0.022888262166, -0.005196090534], ['sys', 3, -0.022888262166, -0.005196090534], ['Path', 4, -0.026873210663, -0.003779218437]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-simple-good-turing" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

