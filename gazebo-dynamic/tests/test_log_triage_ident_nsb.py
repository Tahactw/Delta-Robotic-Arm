"""Identifier-nsb parity for log_triage.py (Issue #6081, static, no sim).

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


class TestLogTriageIdentNsb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 5.041812052295, 7.27379724494, 2.189631153105, 154.750176528052, 0.945448700326, 0.054551299674, 0.290906740971, 0.101443905937, 0.020533673389, 0.258554195683, 1.020533673389, 5.332718793265, 5.111350588057, 0.069538535762, 1.778441858004, 1.778395612982, 1.778279410039, 1.778279410039, 0.999868836207, 5.041803425544, 5.111343246926, 0.069539821382, 0.001335975824, 1.001336868637, 0.000853004633, 5.040959047662, 5.042665056927, 5.040106043029, 5.04351806156, 0.000169186123], [[0.001, -1133.030250781446, 0.0, 0.0, 4.84988397312, 4.940520245047, 0.090636271927], [0.00177827941, -1015.341510179641, 0.0, 0.0, 4.850013204959, 4.940638551554, 0.090625346595], [0.00316227766, -898.28364819127, 0.0, 0.0, 4.850242866025, 4.940848785035, 0.09060591901], [0.005623413252, -782.254459810503, 0.0, 0.0, 4.850650796252, 4.941222169906, 0.090571373654], [0.01, -667.859925145657, 0.0, 0.0, 4.851374723427, 4.941884673556, 0.090509950129], [0.0177827941, -555.998017063056, 0.0, 0.0, 4.852657387341, 4.943058136294, 0.090400748953], [0.031622776602, -447.959318919718, 0.0, 0.0, 4.854923634935, 4.945130292453, 0.090206657518], [0.056234132519, -345.525336689511, 0.0, 0.0, 4.858907847581, 4.948769740056, 0.089861892475], [0.1, -251.023878755569, 0.0, 0.0, 4.865851508942, 4.955101894627, 0.089250385685], [0.177827941004, -167.284206172525, 0.0, 0.0, 4.877770803344, 4.965940538021, 0.088169734677], [0.316227766017, -97.448845588783, 0.0, 0.0, 4.897707777876, 4.983984884212, 0.086277106336], [0.56234132519, -44.658718113081, 0.0, 0.0, 4.929648142274, 5.012678134442, 0.083029992168], [1.0, -11.637770080273, 8.825183e-06, 8.825183e-06, 4.977412443707, 5.055101799761, 0.077689356054], [1.778279410039, 0.0, 0.999868836207, 0.999877661389, 5.041803425544, 5.111343246926, 0.069539821382], [3.162277660168, -9.008586687375, 0.000122338611, 1.0, 5.11696377468, 5.175407007088, 0.058443232408], [5.623413251903, -34.335911542814, 0.0, 1.0, 5.190222460893, 5.235642328978, 0.045419868085], [10.0, -68.418444627814, 0.0, 1.0, 5.248767119817, 5.281250008572, 0.032482888755]], [['fixed-a-0.01', 4.851374723427, -0.190437328867, 0.962228395884, 4.941884673556, -0.099927378738, 0.980180265011, 0.01], ['fixed-a-0.05', 4.857904126921, -0.183907925374, 0.963523446835, 4.947853297194, -0.093958755101, 0.981364090108, 0.05], ['fixed-a-0.1', 4.865851508942, -0.175960543352, 0.965099741615, 4.955101894627, -0.086710157667, 0.982801786983, 0.1], ['fixed-a-0.25', 4.8883601505, -0.153451901794, 0.969564136822, 4.975537705305, -0.06627434699, 0.986855054036, 0.25], ['fixed-a-0.5', 4.921947627072, -0.119864425223, 0.976225923541, 5.005784330039, -0.036027722256, 0.992854211565, 0.5], ['fixed-a-1', 4.977412443707, -0.064399608588, 0.987226892252, 5.055101799761, 0.013289747466, 1.002635906957, 1.0], ['fixed-a-2', 5.056606631371, 0.014794579076, 1.002934377347, 5.124106791402, 0.082294739108, 1.016322452772, 2.0], ['fixed-a-5', 5.176123615349, 0.134311563055, 1.026639541828, 5.224267615846, 0.182455563552, 1.036188489705, 5.0], ['fixed-a-10', 5.248767119817, 0.206955067523, 1.041047755326, 5.281250008572, 0.239437956277, 1.047490456565, 10.0], ['grid-step-0.5', 5.10757424759, 0.065762195295, 1.013043365086, 5.167312430021, 0.125500377727, 1.024891919101, 3.162277660168], ['grid-a<=1', 4.977412443707, -0.064399608588, 0.987226892252, 5.055101799761, 0.013289747466, 1.002635906957, 1.0], ['grid-a>=0.01', 5.041812052295, 0.0, 1.0, 5.111350588057, 0.069538535762, 1.013792369696, 1.778279410039], ['prior-uniform-in-a', 5.041819455824, 7.40353e-06, 1.000001468426, 5.11135690378, 0.069544851485, 1.013793622365, 1.778279410039], ['prior-sqrt-a', 5.041815260697, 3.208403e-06, 1.000000636359, 5.11135332577, 0.069541273475, 1.013792912698, 1.778279410039], ['half-N', 4.49060967385, -0.551202378445, 0.890673755244, 6.13635317026, 1.094541117965, 1.217092804454, 10.0], ['double-N', 6.588120349269, 1.546308296974, 1.306696933748, 2.974391537466, -2.067420514829, 0.589944945709, 0.56234132519], ['V+1', 5.045809793984, 0.003997741689, 1.000792917635, 5.106243208385, 0.06443115609, 1.012779364923, 1.778279410039], ['max(V-1,1)', 5.037809189849, -0.004002862446, 0.999206066707, 5.116472692017, 0.074660639723, 1.014808294904, 1.778279410039]], [['V1+1-add-hapax', 5.045751539133, 0.003939486838, 1.000781363287, 5.11548367385, 0.073671621555, 1.014612131668, 1.778279410039], ['max(V1-1,0)-remove-hapax', 5.037861534387, -0.003950517907, 0.999216448795, 5.107205641065, 0.065393588771, 1.012970255157, 1.778279410039]], [5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 0.028476645159, 0.00081091932, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.004548327386, -0.011059866293, 0.017264560037, 0.02102154796, 0.023729981808, 0.022097888185, -0.451339919649, 0.999097878434, 0.997806370769, 1.003424276799, 1.004169442998, 1.004706637527, 1.004382925812, 0.910480613921, 0.096895578551, 0.090384039644, 0.118708465974, 0.122465453897, 0.125173887745, 0.123541794122, -0.349896013712, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.159721321116, -0.388383752056, 0.606270856018, 0.738203107937, 0.833313814735, 0.77600040531, -15.849476549297, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 70.299823471948, 69.396164935363, 90.214075588599, 88.255432442048, 73.53390795446, 59.923969813412, 80.962883092858, 212.665573128069, 98.482993380901, 80.249823471948, 80.249823471948, -125.190064197299, -148.401200121488, -154.555444637177, 1.454279439605, 1.448439972686, 1.582965897763, 1.570309090575, 1.475178184634, 1.387230380978, 1.523184431251, 2.374250924292, 1.63639987747, 1.518576619894, 1.518576619894, 0.191018278583, 0.041027264388, 0.001258362964], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.073771458637, 0.088895224101, 0.088895224101], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.105604619596, 0.12171070801, 0.210605932112], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.090149673739, 0.100156655168, 0.31076258728], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.092865676769, 0.099986494508, 0.410749081787], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.080518790406, 0.08433677522, 0.495085857007], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.043481286007, 0.044434303614, 0.539520160622], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.11041059719, 0.110335879934, 0.649856040556], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.034163416907, 0.033447330147, 0.683303370703], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.052720112876, 0.050644911385, 0.733948282088], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.024690618035, 0.023302950172, 0.75725123226], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.291623749839, 0.24274876774, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['DataError', 16, 0.015051740357, 0.06316104092, 0.012784683054, 0.012422773903, 5.042250490461, 0.000438438166, 1.000086960434, 1.778279410039, 0.0, 1.0, 5.037889275335, -0.00392277696, 0.999221950973, 1.778279410039, 0.0, 1.0], ['Optional', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['Path', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['SeedTriage', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['Sequence', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['Thresholds', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['_parse_finite', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['_runs', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['_write_fixture', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['add_argument', 10, 0.009407337723, 0.043897133446, 0.008885397231, 0.008230206012, 5.041951921443, 0.000139869149, 1.000027741841, 1.778279410039, 0.0, 1.0, 5.035901687555, -0.00591036474, 0.998827730055, 1.778279410039, 0.0, 1.0], ['anomalies', 22, 0.020696142992, 0.080255667309, 0.016244875874, 0.016615341795, 5.042459081638, 0.000647029343, 1.000128332698, 1.778279410039, 0.0, 1.0, 5.041387368645, -0.000424683649, 0.999915767656, 1.778279410039, 0.0, 1.0], ['append', 15, 0.014111006585, 0.060124179359, 0.01216997956, 0.011724012588, 5.04220876522, 0.000396712925, 1.000078684592, 1.778279410039, 0.0, 1.0, 5.037439915161, -0.004372137134, 0.999132824253, 1.778279410039, 0.0, 1.0], ['args', 12, 0.011288805268, 0.050618367585, 0.010245869556, 0.009627728642, 5.042066191181, 0.000254138887, 1.000050406259, 1.778279410039, 0.0, 1.0, 5.036363073847, -0.005448978447, 0.998919242052, 1.778279410039, 0.0, 1.0], ['bad', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['beside_script', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['bool', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['breach', 8, 0.007525870179, 0.036797056156, 0.007448241723, 0.006832683381, 5.041815282524, 3.230229e-06, 1.000000640688, 1.778279410039, 0.0, 1.0, 5.035683898401, -0.006128153893, 0.998784533452, 1.778279410039, 0.0, 1.0], ['burst', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['burst_rows', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['c', 13, 0.01222953904, 0.053857679465, 0.010901551842, 0.010326489958, 5.042117013377, 0.000304961083, 1.000060486404, 1.778279410039, 0.0, 1.0, 5.036674083852, -0.005137968443, 0.998980928208, 1.778279410039, 0.0, 1.0], ['check', 14, 0.013170272813, 0.057024555675, 0.011542572129, 0.011025251273, 5.042164392427, 0.000352340132, 1.000069883631, 1.778279410039, 0.0, 1.0, 5.037034000769, -0.004778051526, 0.999052314629, 1.778279410039, 0.0, 1.0], ['checks', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['clean', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['closure', 14, 0.013170272813, 0.057024555675, 0.011542572129, 0.011025251273, 5.042164392427, 0.000352340132, 1.000069883631, 1.778279410039, 0.0, 1.0, 5.037034000769, -0.004778051526, 0.999052314629, 1.778279410039, 0.0, 1.0], ['closure_breach_episodes', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['closure_breach_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['closure_fail_mm', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['closure_max_mm', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['closure_warn_mm', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['closure_warn_rows', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['column', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['cubes', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['current', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['d', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['default', 8, 0.007525870179, 0.036797056156, 0.007448241723, 0.006832683381, 5.041815282524, 3.230229e-06, 1.000000640688, 1.778279410039, 0.0, 1.0, 5.035683898401, -0.006128153893, 0.998784533452, 1.778279410039, 0.0, 1.0], ['deltas', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['detail', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['dict', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['directory', 14, 0.013170272813, 0.057024555675, 0.011542572129, 0.011025251273, 5.042164392427, 0.000352340132, 1.000069883631, 1.778279410039, 0.0, 1.0, 5.037034000769, -0.004778051526, 0.999052314629, 1.778279410039, 0.0, 1.0], ['encoding', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['entry', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['events', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['exc', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['failed', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['fieldnames', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['final', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['final_outside_box', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['float', 20, 0.018814675447, 0.074752927654, 0.015131043971, 0.015217819164, 5.04239621892, 0.000584166625, 1.000115864419, 1.778279410039, 0.0, 1.0, 5.04007967006, -0.001732382235, 0.999656396903, 1.778279410039, 0.0, 1.0], ['frozen', 8, 0.007525870179, 0.036797056156, 0.007448241723, 0.006832683381, 5.041815282524, 3.230229e-06, 1.000000640688, 1.778279410039, 0.0, 1.0, 5.035683898401, -0.006128153893, 0.998784533452, 1.778279410039, 0.0, 1.0], ['frozen_rows', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['get', 10, 0.009407337723, 0.043897133446, 0.008885397231, 0.008230206012, 5.041951921443, 0.000139869149, 1.000027741841, 1.778279410039, 0.0, 1.0, 5.035901687555, -0.00591036474, 0.998827730055, 1.778279410039, 0.0, 1.0], ['help', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['i', 13, 0.01222953904, 0.053857679465, 0.010901551842, 0.010326489958, 5.042117013377, 0.000304961083, 1.000060486404, 1.778279410039, 0.0, 1.0, 5.036674083852, -0.005137968443, 0.998980928208, 1.778279410039, 0.0, 1.0], ['int', 29, 0.027281279398, 0.098255015901, 0.019888197193, 0.021506671001, 5.042643040281, 0.000830987986, 1.00016481931, 1.778279410039, 0.0, 1.0, 5.046921192646, 0.005109140351, 1.001013353988, 1.778279410039, 0.0, 1.0], ['isinstance', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['isolated', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['join', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['json', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['key', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['len', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['lengths', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['lines', 8, 0.007525870179, 0.036797056156, 0.007448241723, 0.006832683381, 5.041815282524, 3.230229e-06, 1.000000640688, 1.778279410039, 0.0, 1.0, 5.035683898401, -0.006128153893, 0.998784533452, 1.778279410039, 0.0, 1.0], ['list', 12, 0.011288805268, 0.050618367585, 0.010245869556, 0.009627728642, 5.042066191181, 0.000254138887, 1.000050406259, 1.778279410039, 0.0, 1.0, 5.036363073847, -0.005448978447, 0.998919242052, 1.778279410039, 0.0, 1.0], ['main', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['max', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['max_saturation_pct', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['missed', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['missed_pick', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['missing', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['missing_events', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['name', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['ok', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['outcome', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['parser', 12, 0.011288805268, 0.050618367585, 0.010245869556, 0.009627728642, 5.042066191181, 0.000254138887, 1.000050406259, 1.778279410039, 0.0, 1.0, 5.036363073847, -0.005448978447, 0.998919242052, 1.778279410039, 0.0, 1.0], ['part', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['path', 19, 0.017873941675, 0.071932094623, 0.01456006769, 0.014519057849, 5.042362533414, 0.000550481119, 1.000109183189, 1.778279410039, 0.0, 1.0, 5.039476719052, -0.002335333243, 0.999536806763, 1.778279410039, 0.0, 1.0], ['payload', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['pose', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['positive', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['previous', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['print', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['r', 35, 0.032925682032, 0.1123918919, 0.022749699733, 0.025699238893, 5.042769524889, 0.000957472595, 1.000189906443, 1.778279410039, 0.0, 1.0, 5.052716572397, 0.010904520102, 1.002162817652, 1.778279410039, 0.0, 1.0], ['range', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['raw', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['reader', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['result', 11, 0.010348071496, 0.047300570236, 0.009574300707, 0.008928967327, 5.042011386261, 0.000199333966, 1.000039536176, 1.778279410039, 0.0, 1.0, 5.03610431495, -0.005707737345, 0.998867919453, 1.778279410039, 0.0, 1.0], ['results', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['results_dir', 8, 0.007525870179, 0.036797056156, 0.007448241723, 0.006832683381, 5.041815282524, 3.230229e-06, 1.000000640688, 1.778279410039, 0.0, 1.0, 5.035683898401, -0.006128153893, 0.998784533452, 1.778279410039, 0.0, 1.0], ['row', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['row_number', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['rows', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['saturated', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['saturated_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['saturation_bursts', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['saturation_max_run', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['saturation_pct', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['saturation_runs', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['seed', 14, 0.013170272813, 0.057024555675, 0.011542572129, 0.011025251273, 5.042164392427, 0.000352340132, 1.000069883631, 1.778279410039, 0.0, 1.0, 5.037034000769, -0.004778051526, 0.999052314629, 1.778279410039, 0.0, 1.0], ['seeds', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['self', 14, 0.013170272813, 0.057024555675, 0.011542572129, 0.011025251273, 5.042164392427, 0.000352340132, 1.000069883631, 1.778279410039, 0.0, 1.0, 5.037034000769, -0.004778051526, 0.999052314629, 1.778279410039, 0.0, 1.0], ['self_test', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['stale', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['stale_frozen_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['stale_gap_factor', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['stale_gaps', 5, 0.004703668862, 0.025208901533, 0.005102636238, 0.004736399436, 5.041541917313, -0.000270134982, 0.999946421053, 1.778279410039, 0.0, 1.0, 5.035926444816, -0.005885607479, 0.998832640444, 1.778279410039, 0.0, 1.0], ['stale_nonincreasing_t', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['stale_rows', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['str', 26, 0.024459078081, 0.090761617919, 0.018371428046, 0.019410387056, 5.042570036374, 0.00075798408, 1.000150339614, 1.778279410039, 0.0, 1.0, 5.044377874031, 0.002565821736, 1.000508908644, 1.778279410039, 0.0, 1.0], ['sum', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['taus', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['thresholds', 24, 0.022577610536, 0.085587128083, 0.017324038522, 0.018012864425, 5.042516757098, 0.000704704804, 1.000139772129, 1.778279410039, 0.0, 1.0, 5.042822779224, 0.00101072693, 1.000200468982, 1.778279410039, 0.0, 1.0], ['times', 10, 0.009407337723, 0.043897133446, 0.008885397231, 0.008230206012, 5.041951921443, 0.000139869149, 1.000027741841, 1.778279410039, 0.0, 1.0, 5.035901687555, -0.00591036474, 0.998827730055, 1.778279410039, 0.0, 1.0], ['torque_cap', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['triage', 31, 0.029162746943, 0.103086320216, 0.02086612114, 0.022904193632, 5.042687792387, 0.000875740092, 1.000173695505, 1.778279410039, 0.0, 1.0, 5.048750328202, 0.006938275908, 1.001376147273, 1.778279410039, 0.0, 1.0], ['triage_seed', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['tuple', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['type', 6, 0.005644402634, 0.029221585564, 0.005914859925, 0.005435160751, 5.041645348778, -0.000166703516, 0.999966935793, 1.778279410039, 0.0, 1.0, 5.03575815385, -0.006053898444, 0.99879926138, 1.778279410039, 0.0, 1.0], ['unsorted', 3, 0.002822201317, 0.016566993668, 0.003353392536, 0.003338876805, 5.041273693808, -0.000538358486, 0.999893221231, 1.778279410039, 0.0, 1.0, 5.036592812537, -0.005219239758, 0.998964808743, 1.778279410039, 0.0, 1.0], ['v', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0], ['value', 7, 0.006585136406, 0.033076746571, 0.006695198736, 0.006133922066, 5.041735457225, -7.6595069e-05, 0.999984808028, 1.778279410039, 0.0, 1.0, 5.035680685934, -0.00613136636, 0.998783896286, 1.778279410039, 0.0, 1.0], ['verified', 9, 0.008466603951, 0.04039946586, 0.008177420116, 0.007531444697, 5.041886930833, 7.4878539e-05, 1.000014851513, 1.778279410039, 0.0, 1.0, 5.035759744516, -0.006052307778, 0.998799576875, 1.778279410039, 0.0, 1.0], ['warn_only', 4, 0.003762935089, 0.021006795926, 0.00425207096, 0.00403763812, 5.041420541804, -0.000391510491, 0.999922347266, 1.778279410039, 0.0, 1.0, 5.036198732538, -0.005613319757, 0.998886646369, 1.778279410039, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005132516671, -0.005613319757, -0.00613136636, 0.010904520102], [-0.000153550813, -0.000270134982, -0.000538358486, 0.000957472595]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['anomalies'], [], [], [], ['int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [123, 1, 0, 0, 0, 5])
        self.assertEqual(self.top_elig, [['r', 35, 0.010904520102, 0.000957472595], ['triage', 31, 0.006938275908, 0.000875740092], ['int', 29, 0.005109140351, 0.000830987986], ['str', 26, 0.002565821736, 0.00075798408], ['thresholds', 24, 0.00101072693, 0.000704704804], ['anomalies', 22, -0.000424683649, 0.000647029343], ['float', 20, -0.001732382235, 0.000584166625], ['path', 19, -0.002335333243, 0.000550481119], ['DataError', 16, -0.00392277696, 0.000438438166], ['append', 15, -0.004372137134, 0.000396712925]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005219239758, -0.000538358486], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005219239758, -0.000538358486], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005219239758, -0.000538358486], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005219239758, -0.000538358486], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005219239758, -0.000538358486], ['DEFAULT_TORQUE_CAP', 3, -0.005219239758, -0.000538358486], ['TORQUE_COLUMNS', 3, -0.005219239758, -0.000538358486], ['_runs', 3, -0.005219239758, -0.000538358486], ['bad', 3, -0.005219239758, -0.000538358486], ['beside_script', 3, -0.005219239758, -0.000538358486]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-nsb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

