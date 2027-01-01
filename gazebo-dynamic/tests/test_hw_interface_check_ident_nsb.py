"""Identifier-nsb parity for hw_interface_check.py (Issue #6079, static, no sim).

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


class TestHwInterfaceCheckIdentNsb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 3.92173552994, 5.657868400722, 1.703188100137, 50.487992207575, 0.961790194177, 0.038209805823, 0.155801913966, 0.146153715294, 0.038710249829, 0.48402381387, 1.038710249829, 4.077537443906, 3.99294932962, 0.07121379968, 3.515919635973, 3.306716985942, 3.162277660168, 3.162277660168, 0.675364512222, 3.918536599097, 3.991345552001, 0.072808952904, 0.895895285362, 2.449527834477, 0.036284793178, 3.885450736762, 3.958020323118, 3.849165943583, 3.994305116296, 0.009252228484], [[0.001, -327.350279256629, 0.0, 0.0, 3.642596977006, 3.775757031638, 0.133160054632], [0.00177827941, -294.170441086658, 0.0, 0.0, 3.642757960504, 3.775893285359, 0.133135324854], [0.00316227766, -261.145002653581, 0.0, 0.0, 3.643043975966, 3.776135336279, 0.133091360313], [0.005623413252, -228.380928423055, 0.0, 0.0, 3.643551776458, 3.776564993332, 0.133013216874], [0.01, -196.047719155904, 0.0, 0.0, 3.644452219131, 3.777326595378, 0.132874376248], [0.0177827941, -164.401517994328, 0.0, 0.0, 3.646045383053, 3.778673245976, 0.132627862923], [0.031622776602, -133.810345509318, 0.0, 0.0, 3.648853203266, 3.781043932169, 0.132190728903], [0.056234132519, -104.776076026097, 0.0, 0.0, 3.653767836181, 3.785185235347, 0.131417399165], [0.1, -77.942422939017, 0.0, 0.0, 3.662267229514, 3.792322676143, 0.130055446628], [0.177827941004, -54.069360929135, 0.0, 0.0, 3.676663722025, 3.804341524426, 0.127677802401], [0.316227766017, -33.954411015091, 0.0, 0.0, 3.700205854865, 3.823804149578, 0.123598294713], [0.56234132519, -18.299018138534, 7.627e-09, 7.627e-09, 3.736550019931, 3.85337938406, 0.116829364129], [1.0, -7.539331055712, 0.000359127251, 0.000359134879, 3.787861472106, 3.894119940846, 0.10625846874], [1.778279410039, -1.655910542953, 0.128939334721, 0.1292984696, 3.851569572865, 3.942859971445, 0.091290398579], [3.162277660168, 0.0, 0.675364512222, 0.804662981823, 3.918536599097, 3.991345552001, 0.072808952904], [5.623413251903, -1.303428603286, 0.183428319167, 0.98809130099, 3.976787915441, 4.030218669911, 0.053430754469], [10.0, -4.037983420895, 0.01190869901, 1.0, 4.018934131468, 4.055161327218, 0.03622719575]], [['fixed-a-0.01', 3.644452219131, -0.277283310809, 0.929295764925, 3.777326595378, -0.144408934561, 0.963177288866, 0.01], ['fixed-a-0.05', 3.652532321646, -0.269203208294, 0.931356103379, 3.784145112629, -0.137590417311, 0.964915936768, 0.05], ['fixed-a-0.1', 3.662267229514, -0.259468300425, 0.933838399238, 3.792322676143, -0.129412853797, 0.967001126718, 0.1], ['fixed-a-0.25', 3.689251126701, -0.232484403239, 0.940719000181, 3.814777300935, -0.106958229005, 0.972726812354, 0.25], ['fixed-a-0.5', 3.727939828027, -0.193795701913, 0.950584199155, 3.846425155539, -0.075310374401, 0.980796671824, 0.5], ['fixed-a-1', 3.787861472106, -0.133874057834, 0.965863568104, 3.894119940846, -0.027615589094, 0.992958324476, 1.0], ['fixed-a-2', 3.865369931721, -0.056365598219, 0.985627384155, 3.95310965239, 0.03137412245, 1.008000060741, 2.0], ['fixed-a-5', 3.966081147595, 0.044345617655, 1.011307651247, 4.023381313038, 0.101645783098, 1.025918571592, 5.0], ['fixed-a-10', 4.018934131468, 0.097198601528, 1.024784588554, 4.055161327218, 0.133425797278, 1.034022130319, 10.0], ['grid-step-0.5', 3.920207077536, -0.001528452404, 0.999610261224, 3.992399962115, 0.070664432175, 1.018018663328, 3.162277660168], ['grid-a<=1', 3.787860382342, -0.133875147598, 0.965863290226, 3.894119075589, -0.027616454351, 0.992958103845, 1.0], ['grid-a>=0.01', 3.92173552994, 0.0, 1.0, 3.99294932962, 0.07121379968, 1.01815874608, 3.162277660168], ['prior-uniform-in-a', 3.934646201895, 0.012910671956, 1.003292081237, 4.001739647165, 0.080004117225, 1.020400181658, 3.162277660168], ['prior-sqrt-a', 3.928048011519, 0.006312481579, 1.001609614297, 3.997272357387, 0.075536827448, 1.019261071245, 3.162277660168], ['half-N', 3.49908568695, -0.42264984299, 0.892228876791, 4.487909831428, 0.566174301488, 1.144368302545, 10.0], ['double-N', 5.14768483338, 1.22594930344, 1.312603767919, 2.408621667061, -1.513113862879, 0.614172385841, 0.56234132519], ['V+1', 3.938336790959, 0.016601261019, 1.004233141397, 3.963453166688, 0.041717636748, 1.010637544636, 3.162277660168], ['max(V-1,1)', 3.902350976068, -0.019384553872, 0.995057149131, 4.024677558145, 0.102942028205, 1.026249100027, 3.162277660168]], [['V1+1-add-hapax', 3.936039828699, 0.014304298759, 1.003647440948, 4.008230162558, 0.086494632618, 1.022055192646, 3.162277660168], ['max(V1-1,0)-remove-hapax', 3.907293462228, -0.014442067712, 0.996317429464, 3.977489810434, 0.055754280494, 1.01421673646, 3.162277660168]], [3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 0.061209854367, 0.003746646272, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.001153715294, -0.013537461987, 0.023805598959, 0.027547682602, 0.057055577917, 0.053307049652, -0.430066245114, 0.999705815121, 0.996548094107, 1.006070169387, 1.007024360106, 1.014548553181, 1.013592719153, 0.890337774735, 0.145, 0.132616253307, 0.169959314252, 0.173701397896, 0.203209293211, 0.199460764945, -0.28391252982, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.018848522112, -0.221164747516, 0.388917751967, 0.450053065589, 0.932130594115, 0.870889993164, -7.026094892036, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 17.654864935282, 16.512007792425, 24.432007792425, 26.481656033631, 16.870739614674, 13.642442575034, 20.921036268715, 58.795458496651, 24.778462941517, 9.512007792425, 9.512007792425, -39.541120590145, -46.316062198574, -50.192992207575, 1.349684433136, 1.327048216228, 1.4839171994, 1.524513946301, 1.334153506151, 1.270211628122, 1.414376475553, 2.164543407766, 1.490779329066, 1.188401387667, 1.188401387667, 0.216821290346, 0.082632123532, 0.005842973489], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.172273295056, 0.194196869166, 0.194196869166], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.186954673193, 0.20150449744, 0.395701366606], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.143466565637, 0.148690554647, 0.544391921253], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.166747984221, 0.166878354544, 0.711270275797], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.021114378089, 0.020470735565, 0.731741011362], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.07110360713, 0.066955660506, 0.798696671869], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.052576053327, 0.048188641024, 0.846885312893], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.057749701901, 0.051610253265, 0.898495566158], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.031461675238, 0.027456791543, 0.925952357701], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.925952357701], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.096552066208, 0.074047642299, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['__file__', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['append', 9, 0.045, 0.139549175515, 0.036960972471, 0.031461675238, 3.92525821458, 0.00352268464, 1.000898246354, 3.162277660168, 0.0, 1.0, 3.910835432844, -0.010900097096, 0.997220593532, 3.162277660168, 0.0, 1.0], ['args', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['argv', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['check', 5, 0.025, 0.092221986353, 0.024425900664, 0.021114378089, 3.922239961465, 0.000504431525, 1.000128624565, 3.162277660168, 0.0, 1.0, 3.900007167574, -0.021728362365, 0.994459503401, 3.162277660168, 0.0, 1.0], ['cols', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['contract', 6, 0.03, 0.10519673692, 0.027862391039, 0.023701202377, 3.923209511761, 0.001473981821, 1.000375849368, 3.162277660168, 0.0, 1.0, 3.901550374238, -0.020185155702, 0.994853004353, 3.162277660168, 0.0, 1.0], ['errors', 15, 0.075, 0.194270037408, 0.051454331265, 0.04698262096, 3.927592363868, 0.005856833929, 1.001493429091, 3.162277660168, 0.0, 1.0, 3.944384842118, 0.022649312179, 1.005775328807, 3.162277660168, 0.0, 1.0], ['freeze', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['get', 16, 0.08, 0.202058291545, 0.053517127019, 0.049569445248, 3.927866807604, 0.006131277664, 1.001563409265, 3.162277660168, 0.0, 1.0, 3.951368544442, 0.029633014502, 1.00755609711, 5.623413251903, 2.461135591735, 1.778279410039], ['good', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['i', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['isinstance', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['items', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['json', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['key', 8, 0.04, 0.128755032995, 0.034102037597, 0.028874850951, 3.924679880793, 0.002944350853, 1.000750777514, 3.162277660168, 0.0, 1.0, 3.907066497893, -0.014669032047, 0.996259556022, 3.162277660168, 0.0, 1.0], ['limits', 7, 0.035, 0.117334252612, 0.031077131518, 0.026288026664, 3.924007167871, 0.002271637931, 1.00057924302, 3.162277660168, 0.0, 1.0, 3.903943462288, -0.017792067652, 0.995463215835, 3.162277660168, 0.0, 1.0], ['missing', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['parent', 6, 0.03, 0.10519673692, 0.027862391039, 0.023701202377, 3.923209511761, 0.001473981821, 1.000375849368, 3.162277660168, 0.0, 1.0, 3.901550374238, -0.020185155702, 0.994853004353, 3.162277660168, 0.0, 1.0], ['path', 8, 0.04, 0.128755032995, 0.034102037597, 0.028874850951, 3.924679880793, 0.002944350853, 1.000750777514, 3.162277660168, 0.0, 1.0, 3.907066497893, -0.014669032047, 0.996259556022, 3.162277660168, 0.0, 1.0], ['print', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['resolve', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['suction', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['sys', 3, 0.015, 0.062995576168, 0.016684998302, 0.015940729515, 3.919414235701, -0.002321294239, 0.999408095161, 3.162277660168, 0.0, 1.0, 3.900238057357, -0.021497472583, 0.99451837779, 3.162277660168, 0.0, 1.0], ['v', 7, 0.035, 0.117334252612, 0.031077131518, 0.026288026664, 3.924007167871, 0.002271637931, 1.00057924302, 3.162277660168, 0.0, 1.0, 3.903943462288, -0.017792067652, 0.995463215835, 3.162277660168, 0.0, 1.0], ['walk', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0], ['want', 6, 0.03, 0.10519673692, 0.027862391039, 0.023701202377, 3.923209511761, 0.001473981821, 1.000375849368, 3.162277660168, 0.0, 1.0, 3.901550374238, -0.020185155702, 0.994853004353, 3.162277660168, 0.0, 1.0], ['x', 4, 0.02, 0.078240460109, 0.020722755843, 0.018527553802, 3.921021361689, -0.00071416825, 0.999817894847, 3.162277660168, 0.0, 1.0, 3.899485966472, -0.022249563468, 0.994326602776, 3.162277660168, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.017225762888, -0.021497472583, -0.022249563468, 0.029633014502], [0.000122413393, -0.00071416825, -0.002321294239, 0.006131277664]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.029633014502, 0.006131277664], ['errors', 15, 0.022649312179, 0.005856833929], ['append', 9, -0.010900097096, 0.00352268464], ['key', 8, -0.014669032047, 0.002944350853], ['path', 8, -0.014669032047, 0.002944350853], ['limits', 7, -0.017792067652, 0.002271637931], ['v', 7, -0.017792067652, 0.002271637931], ['contract', 6, -0.020185155702, 0.001473981821], ['parent', 6, -0.020185155702, 0.001473981821], ['want', 6, -0.020185155702, 0.001473981821]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.021497472583, -0.002321294239], ['cols', 3, -0.021497472583, -0.002321294239], ['freeze', 3, -0.021497472583, -0.002321294239], ['isinstance', 3, -0.021497472583, -0.002321294239], ['items', 3, -0.021497472583, -0.002321294239], ['json', 3, -0.021497472583, -0.002321294239], ['missing', 3, -0.021497472583, -0.002321294239], ['resolve', 3, -0.021497472583, -0.002321294239], ['sys', 3, -0.021497472583, -0.002321294239], ['Path', 4, -0.022249563468, -0.00071416825]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-nsb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

