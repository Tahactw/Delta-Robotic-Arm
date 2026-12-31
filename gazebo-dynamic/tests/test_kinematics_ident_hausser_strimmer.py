"""Identifier-hausser-strimmer parity for kinematics.py (Issue #6050, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Plugin H=-sum p_i ln p_i (nats). Uniform target t=1/V; S2=sum p_i^2;
D=sum(t-p_i)^2=S2-1/V; U=1-S2; lambda_raw=U/((N-1)D) (0.0 if N<=1
or D<=0); lambda=clip(lambda_raw,0,1); q_i=lambda*t+(1-lambda)p_i;
primary H_hs=-sum q_i ln q_i.
Indices [core,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,exp(H),evenness H/lnV,redundancy 1-evenness,
gap lnV-H,t,S2,D,U,lambda_raw,lambda,clipped flag,1-lambda,sum q_i,
min q_i,sorted ids at min,max q_i,sorted ids at max,q range,
L1 sum|q_i-p_i|,L2 sqrt(sum(q_i-p_i)^2),max|q_i-p_i|,sorted ids there,
KL(p||q),KL(q||p),Jensen-Shannon 0.5KL(p||m)+0.5KL(q||m) m=(p+q)/2,
H_hs,H_hs/ln2,H_hs/ln10,exp(H_hs),H_hs/lnV,redundancy,gap lnV-H_hs,
correction H_hs-H,(H_hs-H)/H,(H_hs-H)/(lnV-H),H_hs/H,lnV].
variants/sens rows [label,lambda,H,H-H_hs,H/H_hs,lambda-lambda_primary,
lambda/lambda_primary]: lambda scaled 0,0.25,0.5,0.75,1,1.25,1.5,2
(clipped, q/H recomputed), lambda_raw unclipped, half/double/quadruple
N and N+1,max(N-1,1) in lambda only (p_i,V,D fixed), no-(N-1) lambda
U/(N*D) clipped, target t halved/doubled (q renormalized before H).
sens: V+1 and max(V-1,1) in t=1/V' and D=S2-1/V' (p_i fixed, lambda
recomputed clipped, q renormalized), and V_1+1 via Chao1/Chao1_bc/
Good-Turing richness S as V' likewise (definitions below).
comparators [Miller-Madow H+(V-1)/(2N), Panzeri-Treves
H+(V-1)/(2N)+(1/(12N^2))(1-sum 1/p_i), Grassberger H_g=lnN-(1/N)sum
f_i G(f_i) digamma psi recurrence to x>=20 then
lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6),
G(k)=psi(k)+0.5(-1)^k(psi((k+1)/2)-psi(k/2)), Chao-Shen
sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i C=1-V_1/N, jackknife entropy
N*H-(N-1)*mean delete-one-occurrence H, Simpson S2, Gini-Simpson 1-S2,
Renyi-2 -lnS2, Berger-Parker max p_i, richness: Chao1 classic
V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2, Chao1_bc
V+V_1(V_1-1)/(2(V_2+1)), jack1 V+V_1(N-1)/N,
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap V+sum(1-p_i)^N,
Good-Turing V/C (V if C<=0), Zelterman V/q_z q_z=1-exp(-2V_2/V_1)
(V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum k<=10 kV_k
B10=sum k<=10 k(k-1)V_k (unseen 0 if B10<=0), Chao-Lee
V/C+N(1-C)/C*max(gamma2_raw,0) gamma2_raw=(V/C)P/(N(N-1))-1
P=sum f_i(f_i-1) (V if C<=0), Efron-Thisted/Good-Toulmin
S_10(1.0)=V+sum k<=10 (-1)^(k+1)V_k, Margalef (V-1)/lnN,
Menhinick V/sqrtN, TTR].
pairs_vs: entropy comparators [H_mm,H_pt,H_g,H_cs,H_jack,Renyi-2]
diffs then ratios vs H_hs, diffs then ratios vs H; richness
comparators diffs then ratios vs exp(H_hs). shares
[V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,plugin entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per
type),cumulative,shrunk mass share V_k q(k) q(k)=lambda/V+(1-lambda)k/N
(f_i>10 sum q_i),shrunk entropy term share -V_k q(k)ln q(k)/H_hs
(f_i>10 per type),cumulative,shrinkage shift share V_k(q(k)-k/N)
(f_i>10 sum(q_i-p_i))], cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,-p_i ln p_i,share of H,
-q_i ln q_i,share of H_hs,shift q_i-p_i,loo lambda,delta,ratio,
loo H_hs,delta,ratio,lot lambda,delta,ratio,lot H_hs,delta,ratio]
loo=remove one occurrence (N,V,spectrum rebuilt), lot=exclude type.
Aggregate count + mean/median/min/max of rounded lot H_hs delta,
lot lambda delta, loo H_hs delta; lot H_hs delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo H_hs delta.
Zero identifier-hausser-strimmer anchors in repo Markdown (code search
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
        while x<20:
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
        # returns H, lambda_raw, lambda, H_hs, q dict
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return (0.0,0.0,0.0,0.0,{})
        ps={v:f/N for v,f in fr.items()}
        H=entropy_p(ps.values()); t=1.0/V
        S2=sum(p*p for p in ps.values()); D=S2-1.0/V; U=1-S2
        lam_raw=U/((N-1)*D) if N>1 and D>0 else 0.0
        lam=min(1.0,max(0.0,lam_raw))
        qs={v:lam*t+(1-lam)*p for v,p in ps.items()}
        return (H,lam_raw,lam,entropy_p(qs.values()),qs)
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H,lam_raw,lam,Hhs,qs=hs(freq)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    t=div(1,n); S2=sum(p*p for p in ps.values())
    D=S2-div(1,n); U=1-S2; lnV=math.log(n) if n>1 else 0.0
    clipped=1 if lam!=lam_raw else 0
    if qs:
        qmin=min(qs.values()); qmax=max(qs.values())
        at_qmin=sorted(v for v in qs if qs[v]==qmin); at_qmax=sorted(v for v in qs if qs[v]==qmax)
        dev={v:abs(qs[v]-ps[v]) for v in qs}; dmax=max(dev.values())
        at_dmax=sorted(v for v in dev if dev[v]==dmax)
        L1=sum(dev.values()); L2=math.sqrt(sum((qs[v]-ps[v])**2 for v in qs))
        kl_pq=sum(ps[v]*math.log(ps[v]/qs[v]) for v in qs if ps[v]>0 and qs[v]>0)
        kl_qp=sum(qs[v]*math.log(qs[v]/ps[v]) for v in qs if ps[v]>0 and qs[v]>0)
        js=0.0
        for v in qs:
            m=(ps[v]+qs[v])/2
            if ps[v]>0 and m>0: js+=0.5*ps[v]*math.log(ps[v]/m)
            if qs[v]>0 and m>0: js+=0.5*qs[v]*math.log(qs[v]/m)
        sum_q=sum(qs.values())
    else:
        qmin=qmax=dmax=L1=L2=kl_pq=kl_qp=js=sum_q=0.0; at_qmin=at_qmax=at_dmax=[]
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(t),r(S2),r(D),r(U),r(lam_raw),r(lam),clipped,r(1-lam),
          r(sum_q),r(qmin),at_qmin,r(qmax),at_qmax,r(qmax-qmin),
          r(L1),r(L2),r(dmax),at_dmax,r(kl_pq),r(kl_qp),r(js),
          r(Hhs),r(div(Hhs,math.log(2))),r(div(Hhs,math.log(10))),
          r(math.exp(Hhs)),r(div(Hhs,lnV)),
          r(1-div(Hhs,lnV)) if lnV>0 else 0.0,r(lnV-Hhs),r(Hhs-H),
          r(div(Hhs-H,H)),r(div(Hhs-H,lnV-H)),r(div(Hhs,H)),r(lnV)]
    def H_of_q(qvals):
        s=sum(qvals)
        if s<=0: return 0.0
        return entropy_p([x/s for x in qvals])
    def lam_for(Np,Vp=None):
        Vp=n if Vp is None else Vp
        Dp=S2-div(1,Vp)
        raw=U/((Np-1)*Dp) if Np>1 and Dp>0 else 0.0
        return min(1.0,max(0.0,raw)),raw
    def vrow(label,lam_v,H_v):
        return [label,r(lam_v),r(H_v),r(H_v-Hhs),r(div(H_v,Hhs)),r(lam_v-lam),r(div(lam_v,lam))]
    def H_at_lam(lam_v,tv=None,renorm=False):
        tv=t if tv is None else tv
        qvals=[lam_v*tv+(1-lam_v)*p for p in ps.values()]
        return H_of_q(qvals) if renorm else entropy_p(qvals)
    variants=[]
    for scale in [0,0.25,0.5,0.75,1,1.25,1.5,2]:
        lv=min(1.0,max(0.0,scale*lam))
        variants.append(vrow(f"lambda-x{scale}",lv,H_at_lam(lv)))
    variants.append(vrow("lambda_raw-unclipped",lam_raw,H_at_lam(lam_raw)))
    for label,Np in [("half-N",total/2),("double-N",2*total),("quadruple-N",4*total),
                     ("N+1",total+1),("max(N-1,1)",max(total-1,1))]:
        lv,_=lam_for(Np); variants.append(vrow(label,lv,H_at_lam(lv)))
    raw_n=U/(total*D) if total>0 and D>0 else 0.0
    lv=min(1.0,max(0.0,raw_n)); variants.append(vrow("no-(N-1)",lv,H_at_lam(lv)))
    for label,tv in [("target-half",t/2),("target-double",2*t)]:
        variants.append(vrow(label,lam,H_at_lam(lam,tv,renorm=True)))
    # richness estimators (shared definitions, see docstring)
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
    sens=[]
    for label,Vp in [("V+1",n+1),("max(V-1,1)",max(n-1,1))]:
        lv,_=lam_for(total,Vp)
        sens.append(vrow(label,lv,H_at_lam(lv,div(1,Vp),renorm=True)))
    rich_p=richness(n,V1+1,V2,freq,total)
    for label,S in [("V1+1-Chao1-target",rich_p[0]),("V1+1-Chao1_bc-target",rich_p[1]),
                    ("V1+1-GoodTuring-target",rich_p[5])]:
        lv,_=lam_for(total,S)
        sens.append(vrow(label,lv,H_at_lam(lv,div(1,S),renorm=True)))
    # entropy comparators
    Hmm=H+div(n-1,2*total)
    B1=div(n-1,2*total)
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    Hg=(math.log(total)-sum(f*G(f) for f in freq.values())/total) if total>0 else 0.0
    C=1-div(V1,total) if total>0 else 0.0
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(S2) if S2>0 else 0.0
    ent_comp=[Hmm,Hpt,Hg,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=[r(Hmm),r(Hpt),r(Hg),r(Hcs),r(Hjack),r(S2),r(1-S2),r(renyi2),r(BP)]+[r(x) for x in rich_all]
    eff_hs=math.exp(Hhs)
    pairs_vs=([r(x-Hhs) for x in ent_comp]+[r(div(x,Hhs)) for x in ent_comp]
              +[r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(x-eff_hs) for x in rich_all]+[r(div(x,eff_hs)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total); qk=lam*t+(1-lam)*p if total>0 else 0.0
        term=v*p*(-math.log(p)) if p>0 else 0.0
        sterm=-v*qk*math.log(qk) if qk>0 else 0.0
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=sterm;cum[4]+=v*(qk-p)
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(v*qk),r(div(sterm,Hhs)),r(div(cum[3],Hhs)),
                         r(v*(qk-p))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    q_gt=[lam*t+(1-lam)*div(f,total) for f in gt]
    sterm_gt=sum(-x*math.log(x) for x in q_gt if x>0)
    shift_gt=sum(q_gt)-div(tok_gt,total)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(sum(q_gt)),r(div(sterm_gt,Hhs)),
                     r(div(cum[3]+sterm_gt,Hhs)),r(shift_gt)])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); qq=qs.get(v,0.0)
        term=-p*math.log(p) if p>0 else 0.0
        sterm=-qq*math.log(qq) if qq>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        _,_,l_lam,lH,_=hs(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        _,_,t_lam,tH,_=hs(lot_fr)
        per_id.append([v,f,r(p),r(qq),r(term),r(div(term,H)),r(sterm),
                       r(div(sterm,Hhs)),r(qq-p),
                       r(l_lam),r(l_lam-lam),r(div(l_lam,lam)),
                       r(lH),r(lH-Hhs),r(div(lH,Hhs)),
                       r(t_lam),r(t_lam-lam),r(div(t_lam,lam)),
                       r(tH),r(tH-Hhs),r(div(tH,Hhs))])
    agg=[len(per_id),agg4([p[19] for p in per_id]),agg4([p[16] for p in per_id]),
         agg4([p[13] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[19]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[19]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[19]<0),
           sorted(p[0] for p in per_id if 0<=p[19]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[19]<0.001),
           sorted(p[0] for p in per_id if p[19]>=0.001)]
    top_elig=[[p[0],p[1],p[19],p[13]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[19],p[13]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentHausserStrimmer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 0.01724137931, 0.037895101606, 0.020653722296, 0.962104898394, 0.232913197099, 0.232913197099, 0, 0.767086802901, 1.0, 0.007832097031, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'], 0.103240903362, ['np'], 0.095408806331, 0.139092612644, 0.033472894096, 0.026112330469, ['np'], 0.015515009133, 0.016426317519, 0.003973227912, 3.843640752996, 5.545201453307, 1.669271969445, 46.695170924309, 0.946606255281, 0.053393744719, 0.21680225755, 0.133115271554, 0.035875045791, 0.380418985854, 1.035875045791, 4.060443010546], [['lambda-x0', 0.0, 3.710525481442, -0.133115271554, 0.965367400309, -0.232913197099, 0.0], ['lambda-x0.25', 0.058228299275, 3.746829937648, -0.096810815348, 0.974812730541, -0.174684897824, 0.25], ['lambda-x0.5', 0.116456598549, 3.781056345131, -0.062584407865, 0.983717414845, -0.116456598549, 0.5], ['lambda-x0.75', 0.174684897824, 3.813303330167, -0.030337422829, 0.992107112819, -0.058228299275, 0.75], ['lambda-x1', 0.232913197099, 3.843640752996, 0.0, 1.0, 0.0, 1.0], ['lambda-x1.25', 0.291141496374, 3.872115897206, 0.028475144209, 1.00740837816, 0.058228299275, 1.25], ['lambda-x1.5', 0.349369795648, 3.898757227005, 0.055116474009, 1.014339652832, 0.116456598549, 1.5], ['lambda-x2', 0.465826394198, 3.946569930622, 0.102929177626, 1.026779083749, 0.232913197099, 2.0], ['lambda_raw-unclipped', 0.232913197099, 3.843640752996, 0.0, 1.0, 0.0, 1.0], ['half-N', 0.46816723035, 3.947455886566, 0.103815133569, 1.027009582903, 0.235254033251, 2.010050251256], ['double-N', 0.116166183092, 3.78089062022, -0.062750132776, 0.983674298196, -0.116747014007, 0.498753117207], ['quadruple-N', 0.058010758929, 3.746698243808, -0.096942509189, 0.974778467755, -0.17490243817, 0.249066002491], ['N+1', 0.231754424974, 3.843055308563, -0.000585444433, 0.999847684924, -0.001158772125, 0.995024875622], ['max(N-1,1)', 0.234083615175, 3.844231333244, 0.000590580248, 1.000153651261, 0.001170418076, 1.005025125628], ['no-(N-1)', 0.231754424974, 3.843055308563, -0.000585444433, 0.999847684924, -0.001158772125, 0.995024875622], ['target-half', 0.232913197099, 3.789745875683, -0.053894877313, 0.985978169976, 0.0, 1.0], ['target-double', 0.232913197099, 3.911113861438, 0.067473108442, 1.017554478365, 0.0, 1.0]], [['V+1', 0.229663715751, 3.840469348175, -0.003171404821, 0.99917489562, -0.003249481348, 0.986048530574], ['max(V-1,1)', 0.236374983997, 3.846968940657, 0.003328187661, 1.000865894571, 0.003461786898, 1.014862991625], ['V1+1-Chao1-target', 0.217743381119, 3.828428992067, -0.015211760929, 0.996042356217, -0.01516981598, 0.934869229529], ['V1+1-Chao1_bc-target', 0.219481684245, 3.830225599309, -0.013415153688, 0.996509779516, -0.013431512854, 0.942332538382], ['V1+1-GoodTuring-target', 0.220982160361, 3.831765014446, -0.01187573855, 0.996910289147, -0.011931036738, 0.948774750049]], [3.852316526218, 3.840854756731, 3.904061602007, 3.930553880262, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [0.008675773222, -0.002785996265, 0.060420849011, 0.086913127266, 0.055041077969, -0.570707332536, 1.002257175886, 0.999275167362, 1.015719692056, 1.022612187988, 1.014320037045, 0.851519075478, 0.141791044776, 0.13032927529, 0.193536120565, 0.22002839882, 0.188156349524, -0.437592060981, 1.038213197965, 1.035124209749, 1.052158682519, 1.059298447058, 1.05070881482, 0.882067361302, 15.804829075691, 15.187182016868, 23.245127583154, 19.364132558278, 18.687712517405, 14.987368758231, 15.635800057581, 65.772914182074, 28.269202973398, 23.304829075691, 23.304829075691, -35.947156056565, -42.604166352329, -46.406613710378, 1.338468170538, 1.325240955676, 1.497805814242, 1.414692401269, 1.400206534155, 1.320961856688, 1.334848331167, 2.408559233859, 1.605398854182, 1.499084351002, 1.499084351002, 0.230174012751, 0.087610870482, 0.00617959434], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.09398516437, 0.118581166166, 0.118581166166, 0.034283671832], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.186375188545, 0.215902292498, 0.334483458664, 0.027171208445], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.231972023059, 0.251619545318, 0.586103003982, 0.008091426044], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.077124615162, 0.079231220802, 0.665334224784, -0.002477374888], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.115487530219, 0.113215718976, 0.778549943759, -0.008890579234], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.026913858297, 0.025313672828, 0.803863616587, -0.002936887972], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.03073021055, 0.027842934152, 0.831706550739, -0.004095660097], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.034546562803, 0.030248569303, 0.861955120042, -0.005254432221], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.038362915057, 0.032544294752, 0.894499414794, -0.006413204346], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0, 0.894499414794, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.164501931938, 0.105500585206, 1.0, -0.039478167565]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.019281153791, 0.077950458646, 0.021007929749, 0.076134087296, 0.0198078052, -0.000619343722, 0.231734802297, -0.001178394802, 0.994940626738, 3.841788897675, -0.001851855321, 0.999518202808, 0.228109706003, -0.004803491096, 0.979376475204, 3.819379420496, -0.0242613325, 0.993687929216], ['L1', 4, 0.019900497512, 0.019281153791, 0.077950458646, 0.021007929749, 0.076134087296, 0.0198078052, -0.000619343722, 0.231734802297, -0.001178394802, 0.994940626738, 3.841788897675, -0.001851855321, 0.999518202808, 0.228109706003, -0.004803491096, 0.979376475204, 3.819379420496, -0.0242613325, 0.993687929216], ['L2', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['PHIS', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['Rp', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['S', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['ValueError', 5, 0.024875621891, 0.023097506044, 0.091887238697, 0.024763942239, 0.087032110267, 0.022643143795, -0.001778115847, 0.232303700956, -0.000609496143, 0.997383161835, 3.842843762336, -0.000796990661, 0.999792646943, 0.227492871486, -0.005420325613, 0.976728130132, 3.818542719395, -0.025098033601, 0.993470244694], ['a', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['array', 9, 0.044776119403, 0.038362915057, 0.139078223764, 0.037482082918, 0.125088577586, 0.032544294752, -0.006413204346, 0.234606900477, 0.001693703378, 1.007271822291, 3.846084928614, 0.002444175618, 1.000635901161, 0.230825490679, -0.00208770642, 0.991036547323, 3.824163076288, -0.019477676709, 0.994932492925], ['b', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['base', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['c', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['cos', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['d', 4, 0.019900497512, 0.019281153791, 0.077950458646, 0.021007929749, 0.076134087296, 0.0198078052, -0.000619343722, 0.231734802297, -0.001178394802, 0.994940626738, 3.841788897675, -0.001851855321, 0.999518202808, 0.228109706003, -0.004803491096, 0.979376475204, 3.819379420496, -0.0242613325, 0.993687929216], ['dt', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['du', 5, 0.024875621891, 0.023097506044, 0.091887238697, 0.024763942239, 0.087032110267, 0.022643143795, -0.001778115847, 0.232303700956, -0.000609496143, 0.997383161835, 3.842843762336, -0.000796990661, 0.999792646943, 0.227492871486, -0.005420325613, 0.976728130132, 3.818542719395, -0.025098033601, 0.993470244694], ['dz', 5, 0.024875621891, 0.023097506044, 0.091887238697, 0.024763942239, 0.087032110267, 0.022643143795, -0.001778115847, 0.232303700956, -0.000609496143, 0.997383161835, 3.842843762336, -0.000796990661, 0.999792646943, 0.227492871486, -0.005420325613, 0.976728130132, 3.818542719395, -0.025098033601, 0.993470244694], ['e', 4, 0.019900497512, 0.019281153791, 0.077950458646, 0.021007929749, 0.076134087296, 0.0198078052, -0.000619343722, 0.231734802297, -0.001178394802, 0.994940626738, 3.841788897675, -0.001851855321, 0.999518202808, 0.228109706003, -0.004803491096, 0.979376475204, 3.819379420496, -0.0242613325, 0.993687929216], ['elbows', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['h2', 5, 0.024875621891, 0.023097506044, 0.091887238697, 0.024763942239, 0.087032110267, 0.022643143795, -0.001778115847, 0.232303700956, -0.000609496143, 0.997383161835, 3.842843762336, -0.000796990661, 0.999792646943, 0.227492871486, -0.005420325613, 0.976728130132, 3.818542719395, -0.025098033601, 0.993470244694], ['i', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['max', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['np', 26, 0.129353233831, 0.103240903362, 0.264554316522, 0.071298342471, 0.234428102759, 0.060991158598, -0.026112330469, 0.244915677866, 0.012002480767, 1.051531990957, 3.855052629899, 0.011411876903, 1.00296902797, 0.538500352253, 0.305587155154, 2.31202164137, 3.991297431265, 0.147656678269, 1.03841583742], ['p', 15, 0.074626865672, 0.061261028576, 0.1936757244, 0.052196306256, 0.171078246004, 0.044509426608, -0.013365837095, 0.238146757218, 0.005233560119, 1.022470002489, 3.8497045069, 0.006063753903, 1.00157760683, 0.257414016938, 0.024500819839, 1.105192922275, 3.855143269413, 0.011502516416, 1.002992609652], ['perp', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['phi', 8, 0.039800995025, 0.034546562803, 0.128312969806, 0.034580808149, 0.116264633693, 0.030248569303, -0.005254432221, 0.234026919777, 0.001113722678, 1.004781707055, 3.845371095993, 0.001730342997, 1.000450183331, 0.22908736791, -0.003825829189, 0.983574012824, 3.821535633632, -0.022105119364, 0.99424891118], ['qs', 6, 0.029850746269, 0.026913858297, 0.104822251905, 0.028249974951, 0.097296664489, 0.025313672828, -0.002936887972, 0.232875340156, -3.7856943e-05, 0.999837463297, 3.843769850916, 0.00012909792, 1.000033587405, 0.227443128568, -0.005470068531, 0.976514561651, 3.818673668683, -0.024967084314, 0.99350431377], ['r2', 5, 0.024875621891, 0.023097506044, 0.091887238697, 0.024763942239, 0.087032110267, 0.022643143795, -0.001778115847, 0.232303700956, -0.000609496143, 0.997383161835, 3.842843762336, -0.000796990661, 0.999792646943, 0.227492871486, -0.005420325613, 0.976728130132, 3.818542719395, -0.025098033601, 0.993470244694], ['sin', 3, 0.014925373134, 0.015464801537, 0.06275660626, 0.016913131731, 0.064475675909, 0.016774636355, 0.000539428403, 0.231168624519, -0.00174457258, 0.992509773593, 3.840539125958, -0.003101627038, 0.999193049705, 0.22929366363, -0.003619533469, 0.984459732147, 3.821298370225, -0.022342382771, 0.99418718236], ['u', 7, 0.034825870647, 0.03073021055, 0.116924195587, 0.031511492421, 0.107018236388, 0.027842934152, -0.004095660097, 0.233449739749, 0.00053654265, 1.002303616353, 3.84460455043, 0.000963797434, 1.000250751175, 0.227968876075, -0.004944321024, 0.978771829655, 3.819691120011, -0.023949632986, 0.993769024078]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016300385275, -0.022342382771, -0.025098033601, 0.147656678269], [0.007105048511, -0.003619533469, -0.005470068531, 0.305587155154], [-0.001172457846, -0.00247674118, -0.003101627038, 0.011411876903]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.147656678269, 0.011411876903], ['p', 15, 0.011502516416, 0.006063753903], ['array', 9, -0.019477676709, 0.002444175618], ['phi', 8, -0.022105119364, 0.001730342997], ['u', 7, -0.023949632986, 0.000963797434], ['qs', 6, -0.024967084314, 0.00012909792], ['ValueError', 5, -0.025098033601, -0.000796990661], ['du', 5, -0.025098033601, -0.000796990661], ['dz', 5, -0.025098033601, -0.000796990661], ['h2', 5, -0.025098033601, -0.000796990661]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022342382771, -0.003101627038], ['PHIS', 3, -0.022342382771, -0.003101627038], ['Rp', 3, -0.022342382771, -0.003101627038], ['S', 3, -0.022342382771, -0.003101627038], ['a', 3, -0.022342382771, -0.003101627038], ['b', 3, -0.022342382771, -0.003101627038], ['base', 3, -0.022342382771, -0.003101627038], ['c', 3, -0.022342382771, -0.003101627038], ['cos', 3, -0.022342382771, -0.003101627038], ['dt', 3, -0.022342382771, -0.003101627038]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-hausser-strimmer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

