"""Identifier-nsb parity for kinematics.py (Issue #6080, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Digamma psi via recurrence to x>=10 plus asymptotic
psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6).
Plugin H=-sum p_i ln p_i (nats). Symmetric Dirichlet a>0 per type:
A=N+V*a; q_i(a)=(f_i+a)/A; E_a[H]=psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1);
Hq(a)=-sum q_i(a)ln q_i(a); Jensen gap Hq(a)-E_a[H]. Grid
a_j=10^(-3+0.25j) j=0..16, log-uniform prior, L_j=lgamma(V*a_j)
-lgamma(N+V*a_j)+sum_i[lgamma(f_i+a_j)-lgamma(a_j)], w_j=softmax(L_j).
Primary H_nsb=sum w_j E_a_j[H].
Indices [core,grid,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,H_nsb,H_nsb/ln2,H_nsb/ln10,exp(H_nsb),H_nsb/lnV,redundancy,
gap lnV-H_nsb,correction H_nsb-H,(H_nsb-H)/H,(H_nsb-H)/(lnV-H),
H_nsb/H,lnV,weighted Hq sum w_j Hq(a_j),weighted Hq-H_nsb,
posterior alpha mean sum w_j a_j,geometric mean exp(sum w_j ln a_j),
grid median smallest a_j cumw>=0.5,MAP a_j (max w, smallest a tie),
MAP weight,MAP E,MAP Hq,MAP Jensen gap,weight entropy -sum w ln w,
exp(weight entropy),posterior sd of E_a[H] under w,H_nsb-sd,H_nsb+sd,
H_nsb-2sd,H_nsb+2sd,sd/H_nsb].
grid rows [a_j,L_j-L_max,w_j,cumulative w,E_a[H],Hq(a),Jensen gap].
variants/sens rows [label,H_variant,H_variant-H_nsb,H_variant/H_nsb,
weighted-or-fixed Hq,Hq-H_nsb,Hq/H_nsb,MAP-or-fixed a]: fixed a
0.01,0.05,0.1,0.25,0.5,1,2,5,10 E_a[H]/Hq(a); grid step 0.5 (j even,
renormalized), grid a<=1, grid a>=0.01 (renormalized), uniform-in-a
prior weights prop a_j, prior prop sqrt(a_j), N halved/doubled in A
and L_j only (f_i,V fixed, E with A'=N'+V*a, numerators f_i+a),
V+1 and max(V-1,1) in A/L_j/grid formulas only (f_i list fixed).
sens: V_1+1 adding one hapax type and max(V_1-1,0) removing one hapax
type (N,V,spectrum rebuilt; no-op removal if V_1==0), delta/ratio.
comparators [Miller-Madow H+(V-1)/(2N), Panzeri-Treves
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
pairs_vs: entropy comparators [H_mm,H_pt,H_g,H_hs,H_cs,H_jack,Renyi-2]
diffs then ratios vs H_nsb, diffs then ratios vs H, (comp-H_nsb)/sd_b,
(comp-H)/sd_b; richness comparators diffs then ratios vs exp(H_nsb).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,posterior-mean mass share at MAP V_k q_MAP(k)
q_MAP(k)=(k+a_MAP)/(N+V*a_MAP) (f_i>10 sum q_i),expected-entropy
contribution share at MAP V_k((k+a_MAP)/A_MAP)
(psi(A_MAP+1)-psi(k+a_MAP+1))/E_MAP[H] (f_i>10 per type),cumulative],
cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,-p_i ln p_i,share of H,q_i at MAP,
loo H_nsb,delta,ratio,loo MAP a,delta,ratio,lot H_nsb,delta,ratio,
lot MAP a,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot H_nsb delta,
loo H_nsb delta; lot H_nsb delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_nsb delta.
Zero identifier-nsb anchors in repo Markdown (code search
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
    def nsb(fr,N_override=None,V_override=None,grid=None,prior=None):
        # returns dict with grid rows raw, H_nsb, weighted Hq, MAP info, weights
        fs=list(fr.values()); N=sum(fs) if N_override is None else N_override
        V=len(fs) if V_override is None else V_override
        if grid is None: grid=[10**(-3+0.25*j) for j in range(17)]
        rows=[]
        for a in grid:
            A=N+V*a
            if A<=0 or a<=0:
                rows.append([a,0.0,0.0,0.0,0.0]); continue
            L=(math.lgamma(V*a)-math.lgamma(N+V*a)
               +sum(math.lgamma(f+a)-math.lgamma(a) for f in fs))
            if prior=="a": L+=math.log(a)
            elif prior=="sqrt_a": L+=0.5*math.log(a)
            E=psi(A+1)-sum(((f+a)/A)*psi(f+a+1) for f in fs)
            Hq=entropy_p([(f+a)/A for f in fs])
            rows.append([a,L,E,Hq,Hq-E])
        if not rows:
            return {"rows":[],"w":[],"H":0.0,"Hq":0.0,"map_a":0.0,"map_w":0.0,
                    "map_E":0.0,"map_Hq":0.0,"map_gap":0.0,"Lmax":0.0}
        Lmax=max(x[1] for x in rows)
        ex=[math.exp(x[1]-Lmax) for x in rows]; s=sum(ex)
        w=[x/s if s>0 else 0.0 for x in ex]
        H=sum(wi*x[2] for wi,x in zip(w,rows))
        Hq=sum(wi*x[3] for wi,x in zip(w,rows))
        mi=max(range(len(rows)),key=lambda i:(w[i],-i))
        # max w, smallest a on tie: first index attaining max
        mi=[i for i in range(len(rows)) if w[i]==w[mi]][0]
        return {"rows":rows,"w":w,"H":H,"Hq":Hq,"map_a":rows[mi][0],
                "map_w":w[mi],"map_E":rows[mi][2],"map_Hq":rows[mi][3],
                "map_gap":rows[mi][4],"Lmax":Lmax}
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    prim=nsb(freq); Hnsb=prim["H"]; w=prim["w"]; rows=prim["rows"]
    cumw=[]; acc=0.0
    for wi in w: acc+=wi; cumw.append(acc)
    grid=[[r(a),r(L-prim["Lmax"]),r(wi),r(cw),r(E),r(Hq),r(gap)]
          for (a,L,E,Hq,gap),wi,cw in zip(rows,w,cumw)]
    a_mean=sum(wi*x[0] for wi,x in zip(w,rows))
    a_geo=math.exp(sum(wi*math.log(x[0]) for wi,x in zip(w,rows))) if rows else 0.0
    a_med=0.0
    for x,cw in zip(rows,cumw):
        if cw>=0.5: a_med=x[0]; break
    w_ent=entropy_p(w); post_sd=math.sqrt(sum(wi*(x[2]-Hnsb)**2 for wi,x in zip(w,rows)))
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(Hnsb),r(div(Hnsb,math.log(2))),r(div(Hnsb,math.log(10))),
          r(math.exp(Hnsb)),r(div(Hnsb,lnV)),
          r(1-div(Hnsb,lnV)) if lnV>0 else 0.0,r(lnV-Hnsb),r(Hnsb-H),
          r(div(Hnsb-H,H)),r(div(Hnsb-H,lnV-H)),r(div(Hnsb,H)),r(lnV),
          r(prim["Hq"]),r(prim["Hq"]-Hnsb),
          r(a_mean),r(a_geo),r(a_med),r(prim["map_a"]),r(prim["map_w"]),
          r(prim["map_E"]),r(prim["map_Hq"]),r(prim["map_gap"]),
          r(w_ent),r(math.exp(w_ent)),r(post_sd),
          r(Hnsb-post_sd),r(Hnsb+post_sd),r(Hnsb-2*post_sd),r(Hnsb+2*post_sd),
          r(div(post_sd,Hnsb))]
    def vrow(label,res):
        return [label,r(res["H"]),r(res["H"]-Hnsb),r(div(res["H"],Hnsb)),
                r(res["Hq"]),r(res["Hq"]-Hnsb),r(div(res["Hq"],Hnsb)),
                r(res["map_a"])]
    variants=[]
    for a in [0.01,0.05,0.1,0.25,0.5,1,2,5,10]:
        variants.append(vrow(f"fixed-a-{a}",nsb(freq,grid=[float(a)])))
    full=[10**(-3+0.25*j) for j in range(17)]
    variants.append(vrow("grid-step-0.5",nsb(freq,grid=full[::2])))
    variants.append(vrow("grid-a<=1",nsb(freq,grid=[a for a in full if a<=1])))
    variants.append(vrow("grid-a>=0.01",nsb(freq,grid=[a for a in full if a>=0.01])))
    variants.append(vrow("prior-uniform-in-a",nsb(freq,prior="a")))
    variants.append(vrow("prior-sqrt-a",nsb(freq,prior="sqrt_a")))
    variants.append(vrow("half-N",nsb(freq,N_override=total/2)))
    variants.append(vrow("double-N",nsb(freq,N_override=2*total)))
    variants.append(vrow("V+1",nsb(freq,V_override=n+1)))
    variants.append(vrow("max(V-1,1)",nsb(freq,V_override=max(n-1,1))))
    # sensitivities: add/remove one hapax type, rebuilt
    sens=[]
    fr_add=dict(freq); fr_add["\x00a3_hapax"]=1
    sens.append(vrow("V1+1-add-hapax",nsb(fr_add)))
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        fr_rm={x:fx for x,fx in freq.items() if x!=hap}
    else:
        fr_rm=dict(freq)
    sens.append(vrow("max(V1-1,0)-remove-hapax",nsb(fr_rm)))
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
    # Basharin sd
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
    ent_comp=[Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Hmm),r(Hpt),r(Hg),r(Hhs),r(Hcs),r(sd_b),r(Var),r(Hjack),
                  r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all])
    eff=math.exp(Hnsb)
    pairs_vs=([r(x-Hnsb) for x in ent_comp]+[r(div(x,Hnsb)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(div(x-Hnsb,sd_b)) for x in ent_comp]
              +[r(div(x-H,sd_b)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,grid,variants,sens,comparators,pairs_vs,shares]
    a_map=prim["map_a"]; A_map=total+n*a_map; E_map=prim["map_E"]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        qk=div(k+a_map,A_map)
        eterm=v*((k+a_map)/A_map)*(psi(A_map+1)-psi(k+a_map+1)) if A_map>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=eterm
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(v*qk),r(div(eterm,E_map)),r(div(cum[3],E_map))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    mass_gt=sum(div(f+a_map,A_map) for f in gt) if A_map>0 else 0.0
    eterm_gt=sum(((f+a_map)/A_map)*(psi(A_map+1)-psi(f+a_map+1)) for f in gt) if A_map>0 else 0.0
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mass_gt),r(div(eterm_gt,E_map)),
                     r(div(cum[3]+eterm_gt,E_map))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        q_map=div(f+a_map,A_map)
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=nsb(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=nsb(lot_fr)
        per_id.append([v,f,r(p),r(term),r(div(term,H)),r(q_map),
                       r(loo["H"]),r(loo["H"]-Hnsb),r(div(loo["H"],Hnsb)),
                       r(loo["map_a"]),r(loo["map_a"]-a_map),r(div(loo["map_a"],a_map)),
                       r(lot["H"]),r(lot["H"]-Hnsb),r(div(lot["H"],Hnsb)),
                       r(lot["map_a"]),r(lot["map_a"]-a_map),r(div(lot["map_a"],a_map))])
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


class TestKinematicsIdentNsb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 3.86219392538, 5.571968023097, 1.677329509833, 47.569601124147, 0.951175503596, 0.048824496404, 0.198249085167, 0.151668443938, 0.040875192664, 0.433440543335, 1.040875192664, 4.060443010546, 3.938006979176, 0.075813053796, 2.926684516602, 2.791638529987, 3.162277660168, 3.162277660168, 0.67039197132, 3.878850552271, 3.950818145271, 0.071967593, 0.796810059894, 2.218452897436, 0.03894005004, 3.823253875339, 3.90113397542, 3.784313825299, 3.94007402546, 0.010082365307], [[0.001, -320.846221427691, 0.0, 0.0, 3.5799459696, 3.710710668617, 0.130764699017], [0.00177827941, -288.237056162681, 0.0, 0.0, 3.580114304447, 3.710854684549, 0.130740380102], [0.00316227766, -255.778650806821, 0.0, 0.0, 3.580413396364, 3.711110544491, 0.130697148127], [0.005623413252, -223.575531415413, 0.0, 0.0, 3.580944462054, 3.711564775529, 0.130620313474], [0.01, -191.79340485864, 0.0, 0.0, 3.581886312881, 3.712370132079, 0.130483819198], [0.0177827941, -160.682716447743, 0.0, 0.0, 3.583553223088, 3.713794759992, 0.130241536904], [0.031622776602, -130.603182138084, 0.0, 0.0, 3.586492518038, 3.716304622405, 0.129812104368], [0.056234132519, -102.045061308992, 0.0, 0.0, 3.5916419067, 3.720694897075, 0.129052990375], [0.1, -75.63717831408, 0.0, 0.0, 3.60056127508, 3.728279026861, 0.127717751781], [0.177827941004, -52.123973106528, 0.0, 0.0, 3.615709963848, 3.741101095563, 0.125391131716], [0.316227766017, -32.295555968368, 0.0, 0.0, 3.640594654315, 3.762003771609, 0.121409117294], [0.56234132519, -16.873263994198, 3.1504e-08, 3.1504e-08, 3.679293607676, 3.794113014327, 0.114819406651], [1.0, -6.367908136547, 0.00115022139, 0.001150252893, 3.734540874842, 3.839087070877, 0.104546196035], [1.778279410039, -0.902966176187, 0.271753769458, 0.272904022351, 3.804206993387, 3.894200141327, 0.08999314794], [3.162277660168, 0.0, 0.67039197132, 0.943295993671, 3.878850552271, 3.950818145271, 0.071967593], [5.623413251903, -2.483994648228, 0.055916970727, 0.999212964399, 3.945084421402, 3.998055495838, 0.052971074436], [10.0, -6.747344367938, 0.000787035601, 1.0, 3.993761039239, 4.029773601732, 0.036012562493]], [['fixed-a-0.01', 3.581886312881, -0.280307612498, 0.927422698623, 3.712370132079, -0.149823793301, 0.961207594389, 0.01], ['fixed-a-0.05', 3.590346819909, -0.27184710547, 0.929613294743, 3.71959154154, -0.14260238384, 0.963077363127, 0.05], ['fixed-a-0.1', 3.60056127508, -0.261632650299, 0.932258023457, 3.728279026861, -0.133914898518, 0.965326728511, 0.1], ['fixed-a-0.25', 3.628997656105, -0.233196269274, 0.939620776745, 3.752287252783, -0.109906672596, 0.971542943022, 0.25], ['fixed-a-0.5', 3.670093946326, -0.192099979053, 0.950261436177, 3.78652409231, -0.075669833069, 0.98040755215, 0.5], ['fixed-a-1', 3.734540874842, -0.127653050538, 0.966948047404, 3.839087070877, -0.023106854502, 0.994017168752, 1.0], ['fixed-a-2', 3.819465442118, -0.042728483262, 0.988936732829, 3.906001417383, 0.043807492003, 1.011342644323, 2.0], ['fixed-a-5', 3.93281563544, 0.07062171006, 1.018285386862, 3.98958860074, 0.12739467536, 1.032985054045, 5.0], ['fixed-a-10', 3.993761039239, 0.13156711386, 1.03406538263, 4.029773601732, 0.167579676353, 1.043389762293, 10.0], ['grid-step-0.5', 3.878738182571, 0.016544257192, 1.00428364228, 3.950719421738, 0.088525496359, 1.022921038681, 3.162277660168], ['grid-a<=1', 3.734539361696, -0.127654563684, 0.96694765562, 3.8390858391, -0.02310808628, 0.99401684982, 1.0], ['grid-a>=0.01', 3.86219392538, 0.0, 1.0, 3.938006979176, 0.075813053796, 1.019629530588, 3.162277660168], ['prior-uniform-in-a', 3.873893900759, 0.01169997538, 1.003029359894, 3.946712994032, 0.084519068652, 1.021883693643, 3.162277660168], ['prior-sqrt-a', 3.868117337639, 0.00592341226, 1.001533691051, 3.942427835723, 0.080233910343, 1.020774179623, 3.162277660168], ['half-N', 3.462163845402, -0.400030079977, 0.89642413413, 4.466822218929, 0.60462829355, 1.156550474997, 10.0], ['double-N', 5.120560403729, 1.258366478349, 1.325816492559, 2.374018940234, -1.488174985146, 0.614681444304, 0.56234132519], ['V+1', 3.876050945835, 0.013857020456, 1.003587862423, 3.909858152566, 0.047664227186, 1.012341230945, 3.162277660168], ['max(V-1,1)', 3.845590927444, -0.016602997936, 0.995701148555, 3.967814984348, 0.105621058968, 1.027347425067, 3.162277660168]], [['V1+1-add-hapax', 3.876816426153, 0.014622500774, 1.003786060735, 3.953567442797, 0.091373517417, 1.023658448846, 3.162277660168], ['max(V1-1,0)-remove-hapax', 3.847400498127, -0.014793427253, 0.996169682947, 3.922249592405, 0.060055667026, 1.01554962495, 3.162277660168]], [3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 0.069219779801, 0.004791377916, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.009877399162, -0.021339168648, 0.041867676654, -0.018553172383, 0.068359954883, 0.036487905586, -0.589260504919, 0.997442541894, 0.994474858316, 1.010840386957, 0.995196209009, 1.017699772772, 1.009447455589, 0.847428555815, 0.141791044776, 0.13032927529, 0.193536120592, 0.133115271554, 0.22002839882, 0.188156349524, -0.437592060981, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.142696194497, -0.308281371442, 0.604851341258, -0.268032814268, 0.987578334959, 0.527131199939, -8.512891930738, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 14.930398875853, 14.31275181703, 22.370697383316, 18.48970235844, 17.813282317567, 14.112938558393, 14.761369857743, 64.898483982236, 27.39477277356, 22.430398875853, 22.430398875853, -36.821586256403, -43.478596552167, -47.281043910217, 1.313864285658, 1.30088021507, 1.470272965395, 1.388687353299, 1.374467767158, 1.296679775001, 1.310310986616, 2.364284804761, 1.575888216974, 1.471527999937, 1.471527999937, 0.225942926023, 0.086000396793, 0.006066000284], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.129931735668, 0.147777816763, 0.147777816763], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.21486431265, 0.233645357132, 0.381423173894], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.240455916635, 0.251414052073, 0.632837225968], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.074527077376, 0.075240825126, 0.708078051093], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.106165721228, 0.103829192438, 0.811907243531], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.023834519147, 0.022639305377, 0.834546548908], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.026435894049, 0.024439574732, 0.85898612364], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.029037268951, 0.02617384942, 0.88515997306], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.031638643852, 0.027848041735, 0.913008014795], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.913008014795], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.123108910443, 0.086991985205, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.077950458646, 0.021007929749, 0.018631769344, 3.861246793371, -0.000947132008, 0.999754768397, 3.162277660168, 0.0, 1.0, 3.83852334853, -0.02367057685, 0.993871209653, 3.162277660168, 0.0, 1.0], ['L1', 4, 0.019900497512, 0.077950458646, 0.021007929749, 0.018631769344, 3.861246793371, -0.000947132008, 0.999754768397, 3.162277660168, 0.0, 1.0, 3.83852334853, -0.02367057685, 0.993871209653, 3.162277660168, 0.0, 1.0], ['L2', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['PHIS', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['Rp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['S', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['ValueError', 5, 0.024875621891, 0.091887238697, 0.024763942239, 0.021233144246, 3.862492535764, 0.000298610384, 1.000077316259, 3.162277660168, 0.0, 1.0, 3.838837087298, -0.023356838082, 0.993952442955, 3.162277660168, 0.0, 1.0], ['a', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['array', 9, 0.044776119403, 0.139078223764, 0.037482082918, 0.031638643852, 3.86547474273, 0.00328081735, 1.000849469864, 3.162277660168, 0.0, 1.0, 3.84874621172, -0.013447713659, 0.996518115372, 3.162277660168, 0.0, 1.0], ['b', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['base', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['c', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['cos', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['d', 4, 0.019900497512, 0.077950458646, 0.021007929749, 0.018631769344, 3.861246793371, -0.000947132008, 0.999754768397, 3.162277660168, 0.0, 1.0, 3.83852334853, -0.02367057685, 0.993871209653, 3.162277660168, 0.0, 1.0], ['dt', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['du', 5, 0.024875621891, 0.091887238697, 0.024763942239, 0.021233144246, 3.862492535764, 0.000298610384, 1.000077316259, 3.162277660168, 0.0, 1.0, 3.838837087298, -0.023356838082, 0.993952442955, 3.162277660168, 0.0, 1.0], ['dz', 5, 0.024875621891, 0.091887238697, 0.024763942239, 0.021233144246, 3.862492535764, 0.000298610384, 1.000077316259, 3.162277660168, 0.0, 1.0, 3.838837087298, -0.023356838082, 0.993952442955, 3.162277660168, 0.0, 1.0], ['e', 4, 0.019900497512, 0.077950458646, 0.021007929749, 0.018631769344, 3.861246793371, -0.000947132008, 0.999754768397, 3.162277660168, 0.0, 1.0, 3.83852334853, -0.02367057685, 0.993871209653, 3.162277660168, 0.0, 1.0], ['elbows', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['h2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 0.021233144246, 3.862492535764, 0.000298610384, 1.000077316259, 3.162277660168, 0.0, 1.0, 3.838837087298, -0.023356838082, 0.993952442955, 3.162277660168, 0.0, 1.0], ['i', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['max', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['np', 26, 0.129353233831, 0.264554316522, 0.071298342471, 0.075862017181, 3.869846852814, 0.007652927435, 1.001981497455, 3.162277660168, 0.0, 1.0, 3.962032559158, 0.099838633779, 1.025850238416, 5.623413251903, 2.461135591735, 1.778279410039], ['p', 15, 0.074626865672, 0.1936757244, 0.052196306256, 0.047246893262, 3.867723682989, 0.005529757609, 1.001431765912, 3.162277660168, 0.0, 1.0, 3.878658589784, 0.016464664405, 1.0042630341, 3.162277660168, 0.0, 1.0], ['perp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['phi', 8, 0.039800995025, 0.128312969806, 0.034580808149, 0.029037268951, 3.864912248682, 0.002718323303, 1.000703828797, 3.162277660168, 0.0, 1.0, 3.845271534882, -0.016922390497, 0.995618451371, 3.162277660168, 0.0, 1.0], ['qs', 6, 0.029850746269, 0.104822251905, 0.028249974951, 0.023834519147, 3.863464604258, 0.001270678879, 1.000329004422, 3.162277660168, 0.0, 1.0, 3.840189414654, -0.022004510726, 0.994302587816, 3.162277660168, 0.0, 1.0], ['r2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 0.021233144246, 3.862492535764, 0.000298610384, 1.000077316259, 3.162277660168, 0.0, 1.0, 3.838837087298, -0.023356838082, 0.993952442955, 3.162277660168, 0.0, 1.0], ['sin', 3, 0.014925373134, 0.06275660626, 0.016913131731, 0.016030394442, 3.859557586385, -0.002636338994, 0.999317398596, 3.162277660168, 0.0, 1.0, 3.839527621849, -0.022666303531, 0.994131236295, 3.162277660168, 0.0, 1.0], ['u', 7, 0.034825870647, 0.116924195587, 0.031511492421, 0.026435894049, 3.864253430825, 0.002059505445, 1.000533247549, 3.162277660168, 0.0, 1.0, 3.842382732746, -0.019811192634, 0.994870482162, 3.162277660168, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016911452004, -0.022666303531, -0.02367057685, 0.099838633779], [-0.000644285033, -0.001791735501, -0.002636338994, 0.007652927435]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.099838633779, 0.007652927435], ['p', 15, 0.016464664405, 0.005529757609], ['array', 9, -0.013447713659, 0.00328081735], ['phi', 8, -0.016922390497, 0.002718323303], ['u', 7, -0.019811192634, 0.002059505445], ['qs', 6, -0.022004510726, 0.001270678879], ['ValueError', 5, -0.023356838082, 0.000298610384], ['du', 5, -0.023356838082, 0.000298610384], ['dz', 5, -0.023356838082, 0.000298610384], ['h2', 5, -0.023356838082, 0.000298610384]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022666303531, -0.002636338994], ['PHIS', 3, -0.022666303531, -0.002636338994], ['Rp', 3, -0.022666303531, -0.002636338994], ['S', 3, -0.022666303531, -0.002636338994], ['a', 3, -0.022666303531, -0.002636338994], ['b', 3, -0.022666303531, -0.002636338994], ['base', 3, -0.022666303531, -0.002636338994], ['c', 3, -0.022666303531, -0.002636338994], ['cos', 3, -0.022666303531, -0.002636338994], ['dt', 3, -0.022666303531, -0.002636338994]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-nsb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

