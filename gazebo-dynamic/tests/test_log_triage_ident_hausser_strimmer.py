"""Identifier-hausser-strimmer parity for log_triage.py (Issue #6051, static, no sim).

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


class TestLogTriageIdentHausserStrimmer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 0.004830917874, 0.010148066009, 0.005317148134, 0.989851933991, 0.175293962929, 0.175293962929, 0, 0.824706037071, 1.0, 0.00162265956, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'], 0.028000839485, ['r'], 0.026378179925, 0.121572391085, 0.012782221507, 0.004924842547, ['r'], 0.01314701563, 0.014495665607, 0.003431502178, 5.062833600255, 7.304124927933, 2.198760695385, 158.037698118545, 0.949390694789, 0.050609305211, 0.269885193011, 0.122465453897, 0.024788730368, 0.3121326672, 1.024788730368, 5.332718793265], [['lambda-x0', 0.0, 4.940368146358, -0.122465453897, 0.975810887032, -0.175293962929, 0.0], ['lambda-x0.25', 0.043823490732, 4.97362472248, -0.089208877775, 0.982379654395, -0.131470472197, 0.25], ['lambda-x0.5', 0.087646981465, 5.005032375484, -0.05780122477, 0.988583226443, -0.087646981465, 0.5], ['lambda-x0.75', 0.131470472197, 5.03473303514, -0.028100565115, 0.994449636837, -0.043823490732, 0.75], ['lambda-x1', 0.175293962929, 5.062833600255, 0.0, 1.0, 0.0, 1.0], ['lambda-x1.25', 0.219117453661, 5.089416260894, 0.02658266064, 1.005250549937, 0.043823490732, 1.25], ['lambda-x1.5', 0.262940944394, 5.114544863659, 0.051711263404, 1.01021389749, 0.087646981465, 1.5], ['lambda-x2', 0.350587925858, 5.160626892642, 0.097793292388, 1.019315920709, 0.175293962929, 2.0], ['lambda_raw-unclipped', 0.175293962929, 5.062833600255, 0.0, 1.0, 0.0, 1.0], ['half-N', 0.350918357457, 5.160790360415, 0.09795676016, 1.019348208512, 0.175624394527, 2.001885014138], ['double-N', 0.087605735826, 5.005003636984, -0.057829963271, 0.988577550076, -0.087688227103, 0.499764705882], ['quadruple-N', 0.04379256378, 4.973601923978, -0.089231676276, 0.982375151285, -0.131501399149, 0.249823570924], ['N+1', 0.175129057978, 5.062730749971, -0.000102850283, 0.999979685233, -0.000164904951, 0.999059266228], ['max(N-1,1)', 0.175459178728, 5.06293662288, 0.000103022625, 1.000020348807, 0.000165215799, 1.000942507069], ['no-(N-1)', 0.175129057978, 5.062730749971, -0.000102850283, 0.999979685233, -0.000164904951, 0.999059266228], ['target-half', 0.175293962929, 5.010867651332, -0.051965948922, 0.989735797574, 0.0, 1.0], ['target-double', 0.175293962929, 5.133793221938, 0.070959621683, 1.014015791805, 0.0, 1.0]], [['V+1', 0.174531600245, 5.061925014799, -0.000908585456, 0.999820538156, -0.000762362684, 0.995650947293], ['max(V-1,1)', 0.176070514509, 5.063755814261, 0.000922214006, 1.000182153726, 0.00077655158, 1.004429996145], ['V1+1-Chao1-target', 0.162847691469, 5.047589689559, -0.015243910696, 0.996989055557, -0.01244627146, 0.928997717592], ['V1+1-Chao1_bc-target', 0.163374778786, 5.048253400475, -0.014580199779, 0.997120150309, -0.011919184144, 0.932004594201], ['V1+1-GoodTuring-target', 0.169639274964, 5.05601735174, -0.006816248514, 0.998653669259, -0.005654687965, 0.967741684479]], [5.037263724909, 5.030752186002, 5.05907661231, 5.065542034103, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.025569875346, -0.032081414253, -0.003756987944, 0.002708433848, 0.001076340225, -0.472361467609, 0.994949493235, 0.99366334808, 0.999257927824, 1.000534964027, 1.000212596406, 0.906700179207, 0.096895578551, 0.090384039644, 0.118708465953, 0.125173887745, 0.123541794122, -0.349896013712, 1.019613027953, 1.018295000892, 1.024028263165, 1.025336955473, 1.025006596768, 0.929176125474, 67.012301881455, 66.10864334487, 86.926553998106, 84.967910851555, 70.246386363967, 56.636448222918, 77.675361502365, 209.378051537576, 95.195471790408, 76.962301881455, 76.962301881455, -128.477585787792, -151.688721711981, -157.84296622767, 1.42402732183, 1.418309328293, 1.550036826865, 1.537643308294, 1.444491328337, 1.358373026798, 1.491498942512, 2.324861435153, 1.602359265692, 1.486986983471, 1.486986983471, 0.187044690493, 0.040173809681, 0.001232186328], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.061661063284, 0.078235136915, 0.078235136915, 0.025913179935], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.095939535258, 0.114322385198, 0.192557522113, 0.02068083347], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.085706564475, 0.097384389373, 0.289941911486, 0.009507128915], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.090853358554, 0.099308563979, 0.389250475465, 0.004305851499], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.080341572372, 0.084972874684, 0.47422335015, 0.000379201723], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044014429334, 0.045230196867, 0.519453547017, -0.001140791738], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.112997384785, 0.11317434682, 0.632627893837, -0.00553507053], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.035267306547, 0.034510829768, 0.667138723605, -0.002362044347], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.054805030915, 0.052499851364, 0.719638574969, -0.004461196742], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.025815356856, 0.024247744785, 0.743886319755, -0.002406656314], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.312598397619, 0.256113680245, 1.0, -0.044880435871]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['DataError', 16, 0.015051740357, 0.01326009188, 0.06316104092, 0.012784683054, 0.057323328999, 0.011322380612, -0.001791648477, 0.175737161092, 0.000443198163, 1.002528313902, 5.063576285407, 0.000742685152, 1.000146693573, 0.176121212946, 0.000827250017, 1.00471921567, 5.059011203893, -0.003822396361, 0.999245008495], ['Optional', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['Path', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['SeedTriage', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['Sequence', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['Thresholds', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['_parse_finite', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['_runs', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['_write_fixture', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['add_argument', 10, 0.009407337723, 0.008605118952, 0.043897133446, 0.008885397231, 0.040920765677, 0.008082581595, -0.000802218771, 0.175383771027, 8.9808098e-05, 1.000512328525, 5.063007653368, 0.000174053113, 1.000034378596, 0.174318266248, -0.000975696681, 0.994433940197, 5.055830553073, -0.007003047182, 0.998616773188], ['anomalies', 22, 0.020696142992, 0.017915064808, 0.080255667309, 0.016244875874, 0.072056420626, 0.014232429172, -0.002781078184, 0.17609197052, 0.00079800759, 1.004552396312, 5.064036480697, 0.001202880443, 1.000237590357, 0.180245720269, 0.00495175734, 1.028248305062, 5.065338037724, 0.00250443747, 1.000494671101], ['append', 15, 0.014111006585, 0.012484263059, 0.060124179359, 0.01216997956, 0.054722100269, 0.01080859151, -0.001626743526, 0.175678164412, 0.000384201483, 1.002191755359, 5.063491312426, 0.000657712172, 1.000129909893, 0.175666424424, 0.000372461495, 1.002124782217, 5.058248652945, -0.004584947309, 0.999094391072], ['args', 12, 0.011288805268, 0.010156776595, 0.050618367585, 0.010245869556, 0.046615685592, 0.009207429924, -0.001132028673, 0.175501410535, 0.000207447605, 1.001183426982, 5.063215318971, 0.000381718716, 1.00007539626, 0.174675680779, -0.00061828215, 0.996472883949, 5.056504869318, -0.006328730937, 0.998749962682], ['bad', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['beside_script', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['bool', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['breach', 8, 0.007525870179, 0.007053461309, 0.036797056156, 0.007448241723, 0.034944517705, 0.006902165954, -0.000472408869, 0.17526628828, -2.7674649e-05, 0.999842124348, 5.062771746705, -6.1853549e-05, 0.99998778282, 0.174198013756, -0.001095949173, 0.993747935442, 5.055593027808, -0.007240572446, 0.998569857709], ['burst', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['burst_rows', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['c', 13, 0.01222953904, 0.010932605416, 0.053857679465, 0.010901551842, 0.049371707634, 0.009751793468, -0.001296933624, 0.175560289172, 0.000266326243, 1.001519312124, 5.063311338629, 0.000477738374, 1.000094361856, 0.174944585428, -0.000349377501, 0.998006905113, 5.056992423118, -0.005841177136, 0.998846263259], ['check', 14, 0.013170272813, 0.011708434237, 0.057024555675, 0.011542572129, 0.05207262693, 0.010285273237, -0.001461838575, 0.175619207118, 0.000325244189, 1.001855421508, 5.063403149127, 0.000569548872, 1.000112496068, 0.17527454714, -1.9415789e-05, 0.999889238689, 5.05757478794, -0.005258812315, 0.998961290706], ['checks', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['clean', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['closure', 14, 0.013170272813, 0.011708434237, 0.057024555675, 0.011542572129, 0.05207262693, 0.010285273237, -0.001461838575, 0.175619207118, 0.000325244189, 1.001855421508, 5.063403149127, 0.000569548872, 1.000112496068, 0.17527454714, -1.9415789e-05, 0.999889238689, 5.05757478794, -0.005258812315, 0.998961290706], ['closure_breach_episodes', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['closure_breach_rows', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['closure_fail_mm', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['closure_max_mm', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['closure_warn_mm', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['closure_warn_rows', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['column', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['cubes', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['current', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['d', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['default', 8, 0.007525870179, 0.007053461309, 0.036797056156, 0.007448241723, 0.034944517705, 0.006902165954, -0.000472408869, 0.17526628828, -2.7674649e-05, 0.999842124348, 5.062771746705, -6.1853549e-05, 0.99998778282, 0.174198013756, -0.001095949173, 0.993747935442, 5.055593027808, -0.007240572446, 0.998569857709], ['deltas', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['detail', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['dict', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['directory', 14, 0.013170272813, 0.011708434237, 0.057024555675, 0.011542572129, 0.05207262693, 0.010285273237, -0.001461838575, 0.175619207118, 0.000325244189, 1.001855421508, 5.063403149127, 0.000569548872, 1.000112496068, 0.17527454714, -1.9415789e-05, 0.999889238689, 5.05757478794, -0.005258812315, 0.998961290706], ['encoding', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['entry', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['events', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['exc', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['failed', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['fieldnames', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['final', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['final_outside_box', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['float', 20, 0.018814675447, 0.016363407165, 0.074752927654, 0.015131043971, 0.067297910771, 0.013292538543, -0.002451268282, 0.175973542476, 0.000679579547, 1.003876799496, 5.06389094067, 0.001057340416, 1.000208843604, 0.178594531754, 0.003300568825, 1.018828764949, 5.06290558724, 7.1986985e-05, 1.000014218714], ['frozen', 8, 0.007525870179, 0.007053461309, 0.036797056156, 0.007448241723, 0.034944517705, 0.006902165954, -0.000472408869, 0.17526628828, -2.7674649e-05, 0.999842124348, 5.062771746705, -6.1853549e-05, 0.99998778282, 0.174198013756, -0.001095949173, 0.993747935442, 5.055593027808, -0.007240572446, 0.998569857709], ['frozen_rows', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['get', 10, 0.009407337723, 0.008605118952, 0.043897133446, 0.008885397231, 0.040920765677, 0.008082581595, -0.000802218771, 0.175383771027, 8.9808098e-05, 1.000512328525, 5.063007653368, 0.000174053113, 1.000034378596, 0.174318266248, -0.000975696681, 0.994433940197, 5.055830553073, -0.007003047182, 0.998616773188], ['help', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['i', 13, 0.01222953904, 0.010932605416, 0.053857679465, 0.010901551842, 0.049371707634, 0.009751793468, -0.001296933624, 0.175560289172, 0.000266326243, 1.001519312124, 5.063311338629, 0.000477738374, 1.000094361856, 0.174944585428, -0.000349377501, 0.998006905113, 5.056992423118, -0.005841177136, 0.998846263259], ['int', 29, 0.027281279398, 0.023345866557, 0.098255015901, 0.019888197193, 0.087718249263, 0.017325919868, -0.003935412841, 0.176507720201, 0.001213757272, 1.006924124775, 5.064504085278, 0.001670485024, 1.000329950608, 0.188507922259, 0.01321395933, 1.075381713717, 5.076303997137, 0.013470396883, 1.002660643811], ['isinstance', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['isolated', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['join', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['json', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['key', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['len', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['lengths', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['lines', 8, 0.007525870179, 0.007053461309, 0.036797056156, 0.007448241723, 0.034944517705, 0.006902165954, -0.000472408869, 0.17526628828, -2.7674649e-05, 0.999842124348, 5.062771746705, -6.1853549e-05, 0.99998778282, 0.174198013756, -0.001095949173, 0.993747935442, 5.055593027808, -0.007240572446, 0.998569857709], ['list', 12, 0.011288805268, 0.010156776595, 0.050618367585, 0.010245869556, 0.046615685592, 0.009207429924, -0.001132028673, 0.175501410535, 0.000207447605, 1.001183426982, 5.063215318971, 0.000381718716, 1.00007539626, 0.174675680779, -0.00061828215, 0.996472883949, 5.056504869318, -0.006328730937, 0.998749962682], ['main', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['max', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['max_saturation_pct', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['missed', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['missed_pick', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['missing', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['missing_events', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['name', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['ok', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['outcome', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['parser', 12, 0.011288805268, 0.010156776595, 0.050618367585, 0.010245869556, 0.046615685592, 0.009207429924, -0.001132028673, 0.175501410535, 0.000207447605, 1.001183426982, 5.063215318971, 0.000381718716, 1.00007539626, 0.174675680779, -0.00061828215, 0.996472883949, 5.056504869318, -0.006328730937, 0.998749962682], ['part', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['path', 19, 0.017873941675, 0.015587578344, 0.071932094623, 0.01456006769, 0.064864292693, 0.012811855537, -0.00228636333, 0.175914387852, 0.000620424923, 1.003539339932, 5.063815527478, 0.000981927223, 1.000193948153, 0.177875183777, 0.002581220848, 1.014725098369, 5.061808810232, -0.001024790023, 0.99979758568], ['payload', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['pose', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['positive', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['previous', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['print', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['r', 35, 0.032925682032, 0.028000839485, 0.1123918919, 0.022749699733, 0.100117583651, 0.019775009719, -0.004924842547, 0.176865634396, 0.001571671467, 1.008965918969, 5.064869331501, 0.002035731246, 1.000402093256, 0.199341179243, 0.024047216313, 1.137182227566, 5.088782723609, 0.025949123355, 1.005125415015], ['range', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['raw', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['reader', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['result', 11, 0.010348071496, 0.009380947773, 0.047300570236, 0.009574300707, 0.043800343839, 0.008651349678, -0.000967123722, 0.175442571166, 0.000148608237, 1.000847765857, 5.063114388162, 0.000280787907, 1.000055460623, 0.174467107022, -0.000826855907, 0.995283032607, 5.056116033625, -0.006717566629, 0.998673160692], ['results', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['results_dir', 8, 0.007525870179, 0.007053461309, 0.036797056156, 0.007448241723, 0.034944517705, 0.006902165954, -0.000472408869, 0.17526628828, -2.7674649e-05, 0.999842124348, 5.062771746705, -6.1853549e-05, 0.99998778282, 0.174198013756, -0.001095949173, 0.993747935442, 5.055593027808, -0.007240572446, 0.998569857709], ['row', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['row_number', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['rows', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['saturated', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['saturated_rows', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['saturation_bursts', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['saturation_max_run', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['saturation_pct', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['saturation_runs', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['seed', 14, 0.013170272813, 0.011708434237, 0.057024555675, 0.011542572129, 0.05207262693, 0.010285273237, -0.001461838575, 0.175619207118, 0.000325244189, 1.001855421508, 5.063403149127, 0.000569548872, 1.000112496068, 0.17527454714, -1.9415789e-05, 0.999889238689, 5.05757478794, -0.005258812315, 0.998961290706], ['seeds', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['self', 14, 0.013170272813, 0.011708434237, 0.057024555675, 0.011542572129, 0.05207262693, 0.010285273237, -0.001461838575, 0.175619207118, 0.000325244189, 1.001855421508, 5.063403149127, 0.000569548872, 1.000112496068, 0.17527454714, -1.9415789e-05, 0.999889238689, 5.05757478794, -0.005258812315, 0.998961290706], ['self_test', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['stale', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['stale_frozen_rows', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['stale_gap_factor', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['stale_gaps', 5, 0.004703668862, 0.004725974845, 0.025208901533, 0.005102636238, 0.02530608971, 0.004998404393, 2.2305984e-05, 0.175090357405, -0.000203605524, 0.998838490951, 5.062327674578, -0.000505925676, 0.999900070649, 0.174457738754, -0.000836224175, 0.995229589424, 5.056197941938, -0.006635658316, 0.998689339046], ['stale_nonincreasing_t', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['stale_rows', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['str', 26, 0.024459078081, 0.021018380093, 0.090761617919, 0.018371428046, 0.081180508112, 0.016034599302, -0.003440697988, 0.1763293029, 0.001035339971, 1.00590630706, 5.064310393584, 0.00147679333, 1.000291693041, 0.184460387468, 0.009166424539, 1.052291729766, 5.071139491854, 0.0083058916, 1.001640561839], ['sum', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['taus', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['thresholds', 24, 0.022577610536, 0.019466722451, 0.085587128083, 0.017324038522, 0.076680369947, 0.015145741694, -0.003110888086, 0.176210557221, 0.000916594292, 1.005228898227, 5.064175978448, 0.001342378194, 1.000265143653, 0.18219435676, 0.006900393831, 1.039364697536, 5.068083810445, 0.005250210191, 1.001037010221], ['times', 10, 0.009407337723, 0.008605118952, 0.043897133446, 0.008885397231, 0.040920765677, 0.008082581595, -0.000802218771, 0.175383771027, 8.9808098e-05, 1.000512328525, 5.063007653368, 0.000174053113, 1.000034378596, 0.174318266248, -0.000975696681, 0.994433940197, 5.055830553073, -0.007003047182, 0.998616773188], ['torque_cap', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['triage', 31, 0.029162746943, 0.0248975242, 0.103086320216, 0.02086612114, 0.091946230966, 0.018161021717, -0.004265222743, 0.176626864724, 0.001332901795, 1.007603808898, 5.064628754773, 0.001795154519, 1.000354575058, 0.191681893782, 0.016387930852, 1.093488278652, 5.08013900763, 0.017305407376, 1.003418126832], ['triage_seed', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['tuple', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['type', 6, 0.005644402634, 0.005501803667, 0.029221585564, 0.005914859925, 0.028624120056, 0.005653774608, -0.000142598967, 0.175148961983, -0.000145000946, 0.999172812665, 5.062492398262, -0.000341201993, 0.999932606516, 0.174312593556, -0.000981369374, 0.994401579169, 5.055853155491, -0.006980444764, 0.998621237569], ['unsorted', 3, 0.002822201317, 0.003174317203, 0.016566993668, 0.003353392536, 0.018260776247, 0.003606829236, 0.000352115886, 0.174973265195, -0.000320697734, 0.998170514668, 5.061908894563, -0.000924705691, 0.999817354121, 0.174924356815, -0.000369606114, 0.997891506883, 5.057408588431, -0.005425011824, 0.998928463337], ['v', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382], ['value', 7, 0.006585136406, 0.006277632488, 0.033076746571, 0.006695198736, 0.031832382543, 0.006287463712, -0.000307503918, 0.175207605595, -8.6357334e-05, 0.999507357056, 5.062638905547, -0.000194694708, 0.99996154432, 0.17422602048, -0.001067942449, 0.993907705482, 5.055655965783, -0.007177634471, 0.998582289082], ['verified', 9, 0.008466603951, 0.007829290131, 0.04039946586, 0.008177420116, 0.037971144499, 0.007499978766, -0.00063731382, 0.175325010078, 3.1047149e-05, 1.000177114764, 5.062893954708, 6.0354454e-05, 1.000011921082, 0.174228685439, -0.00106527749, 0.993922908282, 5.055653977731, -0.007179622523, 0.998581896406], ['warn_only', 4, 0.003762935089, 0.003950146024, 0.021006795926, 0.00425207096, 0.021860118892, 0.004317763651, 0.000187210935, 0.175031791822, -0.000262171107, 0.998504391693, 5.062137444108, -0.000696156147, 0.999862496736, 0.174661579421, -0.000632383508, 0.99639243989, 5.056708120318, -0.006125479937, 0.998790108382]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005371571661, -0.006125479937, -0.007240572446, 0.025949123355], [-2.6403466e-05, -0.000632383508, -0.001095949173, 0.024047216313], [-0.000286712221, -0.000505925676, -0.000924705691, 0.002035731246]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], ['float'], [], ['anomalies', 'int', 'r', 'str', 'thresholds', 'triage']])
        self.assertEqual(self.band_counts, [122, 0, 0, 1, 0, 6])
        self.assertEqual(self.top_elig, [['r', 35, 0.025949123355, 0.002035731246], ['triage', 31, 0.017305407376, 0.001795154519], ['int', 29, 0.013470396883, 0.001670485024], ['str', 26, 0.0083058916, 0.00147679333], ['thresholds', 24, 0.005250210191, 0.001342378194], ['anomalies', 22, 0.00250443747, 0.001202880443], ['float', 20, 7.1986985e-05, 0.001057340416], ['path', 19, -0.001024790023, 0.000981927223], ['DataError', 16, -0.003822396361, 0.000742685152], ['append', 15, -0.004584947309, 0.000657712172]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.005425011824, -0.000924705691], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.005425011824, -0.000924705691], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.005425011824, -0.000924705691], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.005425011824, -0.000924705691], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.005425011824, -0.000924705691], ['DEFAULT_TORQUE_CAP', 3, -0.005425011824, -0.000924705691], ['TORQUE_COLUMNS', 3, -0.005425011824, -0.000924705691], ['_runs', 3, -0.005425011824, -0.000924705691], ['bad', 3, -0.005425011824, -0.000924705691], ['beside_script', 3, -0.005425011824, -0.000924705691]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-hausser-strimmer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

