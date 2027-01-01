"""Identifier-hausser-strimmer parity for hw_interface_check.py (Issue #6049, static, no sim).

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


class TestHwInterfaceCheckIdentHausserStrimmer(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 0.016949152542, 0.03045, 0.013500847458, 0.96955, 0.360874424221, 0.360874424221, 0, 0.639125575779, 1.0, 0.009312143544, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'], 0.057246561727, ['get'], 0.047934418183, 0.220867380654, 0.041931135096, 0.022753438273, ['get'], 0.037260599829, 0.040742992862, 0.009652424107, 3.949283212542, 5.697611305801, 1.71515190668, 51.898153553863, 0.968546154848, 0.031453845152, 0.128254231364, 0.173701397896, 0.046006524669, 0.575254709845, 1.046006524669, 4.077537443906], [['lambda-x0', 0.0, 3.775581814646, -0.173701397896, 0.956016981172, -0.360874424221, 0.0], ['lambda-x0.25', 0.090218606055, 3.826423458523, -0.122859754019, 0.968890619536, -0.270655818166, 0.25], ['lambda-x0.5', 0.18043721211, 3.872084937701, -0.077198274841, 0.980452585777, -0.18043721211, 0.5], ['lambda-x0.75', 0.270655818166, 3.912956032404, -0.036327180138, 0.990801576341, -0.090218606055, 0.75], ['lambda-x1', 0.360874424221, 3.949283212542, 0.0, 1.0, 0.0, 1.0], ['lambda-x1.25', 0.451093030276, 3.981209034044, 0.031925821502, 1.008083953412, 0.090218606055, 1.25], ['lambda-x1.5', 0.541311636331, 4.008791390561, 0.059508178019, 1.015068095858, 0.18043721211, 1.5], ['lambda-x2', 0.721748848442, 4.050763999372, 0.10148078683, 1.025696001367, 0.360874424221, 2.0], ['lambda_raw-unclipped', 0.360874424221, 3.949283212542, 0.0, 1.0, 0.0, 1.0], ['half-N', 0.725394044646, 4.051425425625, 0.102142213083, 1.025863481443, 0.364519620425, 2.010101010101], ['double-N', 0.179984988521, 3.871868260938, -0.077414951604, 0.980397720944, -0.1808894357, 0.498746867168], ['quadruple-N', 0.089879862853, 3.826242552276, -0.123040660266, 0.968844812174, -0.270994561367, 0.249061326658], ['N+1', 0.3590700521, 3.948600129535, -0.000683083007, 0.999827036206, -0.001804372121, 0.995], ['max(N-1,1)', 0.362697022323, 3.949971410883, 0.000688198341, 1.00017425905, 0.001822598102, 1.005050505051], ['no-(N-1)', 0.3590700521, 3.948600129535, -0.000683083007, 0.999827036206, -0.001804372121, 0.995], ['target-half', 0.360874424221, 3.890654476206, -0.058628736336, 0.985154588015, 0.0, 1.0], ['target-double', 0.360874424221, 4.005673780361, 0.056390567819, 1.014278684203, 0.0, 1.0]], [['V+1', 0.353478395606, 3.945004231277, -0.004278981265, 0.998916516989, -0.007396028615, 0.979505256902], ['max(V-1,1)', 0.368858389323, 3.953771136145, 0.004487923603, 1.001136389406, 0.007983965102, 1.022123942752], ['V1+1-Chao1-target', 0.304042367741, 3.913121415287, -0.036161797255, 0.990843453024, -0.05683205648, 0.84251569891], ['V1+1-Chao1_bc-target', 0.309173083876, 3.916715491333, -0.032567721209, 0.991753510838, -0.051701340345, 0.856733154597], ['V1+1-GoodTuring-target', 0.326078523751, 3.928072640185, -0.021210572357, 0.994629260244, -0.034795900469, 0.903578923487]], [3.920581814646, 3.908198067953, 3.945541128871, 3.978791107857, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.028701397896, -0.041085144589, -0.003742083672, 0.029507895315, 0.025759367049, -0.457613927716, 0.99273250452, 0.989596809756, 0.999052465101, 1.007471709099, 1.006522542361, 0.884127345878, 0.145, 0.132616253307, 0.169959314224, 0.203209293211, 0.199460764945, -0.28391252982, 1.038404676979, 1.035124719796, 1.045015396982, 1.053821981137, 1.052829146536, 0.924802972427, 16.244703588994, 15.101846446137, 23.021846446137, 25.071494687343, 15.460578268386, 12.232281228746, 19.510874922427, 57.385297150362, 23.368301595228, 8.101846446137, 8.101846446137, -40.951281936433, -47.726223544863, -51.603153553863, 1.313011205151, 1.290990052863, 1.443596638216, 1.483090302265, 1.29790227994, 1.235697811793, 1.37594545444, 2.105729071667, 1.450272312116, 1.156110495101, 1.156110495101, 0.210929886091, 0.080386867804, 0.005684209934], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.148994296698, 0.176427531626, 0.176427531626, 0.068994296698], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.175108799916, 0.194268820486, 0.370696352113, 0.035108799916], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.141330593713, 0.148652305449, 0.519348657562, 0.006330593713], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.170091244623, 0.170925128005, 0.690273785567, -0.009908755377], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.022094655059, 0.021328957792, 0.711602743359, -0.002905344941], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.075870848814, 0.070646371793, 0.782249115151, -0.014129151186], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.056971821634, 0.051332209919, 0.83358132507, -0.013028178366], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.063363077392, 0.055384906852, 0.888966231922, -0.016636922608], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.034877166575, 0.029637044568, 0.91860327649, -0.010122833425], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0, 0.91860327649, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.111297495575, 0.08139672351, 1.0, -0.043702504425]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['__file__', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['append', 9, 0.045, 0.034877166575, 0.139549175515, 0.036960972471, 0.11704508258, 0.029637044568, -0.010122833425, 0.366063863409, 0.005189439188, 1.014380180028, 3.952541024445, 0.003257811903, 1.0008249122, 0.366170746738, 0.005296322517, 1.01467635876, 3.934703359806, -0.014579852736, 0.996308228113], ['args', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['argv', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['check', 5, 0.025, 0.022094655059, 0.092221986353, 0.024425900664, 0.084234094948, 0.021328957792, -0.002905344941, 0.360543347118, -0.000331077103, 0.999082569778, 3.948920760044, -0.000362452498, 0.99990822322, 0.353287845808, -0.007586578413, 0.978977234451, 3.926360407861, -0.022922804681, 0.994195705031], ['cols', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['contract', 6, 0.03, 0.025290282938, 0.10519673692, 0.027862391039, 0.093000843383, 0.023548790598, -0.004709717062, 0.36190802112, 0.001033596899, 1.002864145613, 3.949902103879, 0.000618891337, 1.000156709789, 0.354304271763, -0.006570152458, 0.98179379857, 3.927001680427, -0.022281532115, 0.994358081982], ['errors', 15, 0.075, 0.054050933848, 0.194270037408, 0.051454331265, 0.15771135294, 0.039934171456, -0.020949066152, 0.374664484452, 0.013790060231, 1.038212905391, 3.957134317147, 0.007851104605, 1.001987982169, 0.448256422946, 0.087381998725, 1.242139627694, 3.975338143902, 0.02605493136, 1.006597382349], ['freeze', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['get', 16, 0.08, 0.057246561727, 0.202058291545, 0.053517127019, 0.163747360775, 0.041462552054, -0.022753438273, 0.376136828325, 0.015262404105, 1.042292839504, 3.957853250054, 0.008570037511, 1.002170023533, 0.475178703967, 0.114304279746, 1.31674253445, 3.985596938497, 0.036313725954, 1.009195016918], ['good', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['i', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['isinstance', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['items', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['json', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['key', 8, 0.04, 0.031681538696, 0.128755032995, 0.034102037597, 0.10936534143, 0.027692453426, -0.008318461304, 0.364668163017, 0.003793738796, 1.010512628609, 3.95170027733, 0.002417064788, 1.000612026198, 0.360645016148, -0.000229408072, 0.999364299443, 3.931200230314, -0.018082982228, 0.995421198923], ['limits', 7, 0.035, 0.028485910817, 0.117334252612, 0.031077131518, 0.101362717447, 0.025666104959, -0.006514089183, 0.363282921294, 0.002408497073, 1.006674058652, 3.950823901741, 0.001540689198, 1.000390118691, 0.356729835586, -0.004144588635, 0.98851514999, 3.928625941189, -0.020657271353, 0.994769361871], ['missing', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['parent', 6, 0.03, 0.025290282938, 0.10519673692, 0.027862391039, 0.093000843383, 0.023548790598, -0.004709717062, 0.36190802112, 0.001033596899, 1.002864145613, 3.949902103879, 0.000618891337, 1.000156709789, 0.354304271763, -0.006570152458, 0.98179379857, 3.927001680427, -0.022281532115, 0.994358081982], ['path', 8, 0.04, 0.031681538696, 0.128755032995, 0.034102037597, 0.10936534143, 0.027692453426, -0.008318461304, 0.364668163017, 0.003793738796, 1.010512628609, 3.95170027733, 0.002417064788, 1.000612026198, 0.360645016148, -0.000229408072, 0.999364299443, 3.931200230314, -0.018082982228, 0.995421198923], ['print', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['resolve', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['suction', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['sys', 3, 0.015, 0.015703399301, 0.062995576168, 0.016684998302, 0.065230006046, 0.016516922828, 0.000703399301, 0.35784422464, -0.003030199581, 0.991603174464, 3.946679945008, -0.002603267534, 0.999340825311, 0.355332629012, -0.005541795209, 0.984643424867, 3.928231780027, -0.021051432515, 0.994669556124], ['v', 7, 0.035, 0.028485910817, 0.117334252612, 0.031077131518, 0.101362717447, 0.025666104959, -0.006514089183, 0.363282921294, 0.002408497073, 1.006674058652, 3.950823901741, 0.001540689198, 1.000390118691, 0.356729835586, -0.004144588635, 0.98851514999, 3.928625941189, -0.020657271353, 0.994769361871], ['walk', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511], ['want', 6, 0.03, 0.025290282938, 0.10519673692, 0.027862391039, 0.093000843383, 0.023548790598, -0.004709717062, 0.36190802112, 0.001033596899, 1.002864145613, 3.949902103879, 0.000618891337, 1.000156709789, 0.354304271763, -0.006570152458, 0.98179379857, 3.927001680427, -0.022281532115, 0.994358081982], ['x', 4, 0.02, 0.01889902718, 0.078240460109, 0.020722755843, 0.075003526515, 0.018991680889, -0.00110097282, 0.359188785621, -0.0016856386, 0.99532901617, 3.947858395455, -0.001424817087, 0.999639221345, 0.353635127386, -0.007239296835, 0.979939568035, 3.926748948135, -0.022534264407, 0.994294087511]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.017645875031, -0.021051432515, -0.022922804681, 0.036313725954], [0.00192785322, -0.005541795209, -0.007586578413, 0.114304279746], [-0.000247037175, -0.001424817087, -0.002603267534, 0.008570037511]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.036313725954, 0.008570037511], ['errors', 15, 0.02605493136, 0.007851104605], ['append', 9, -0.014579852736, 0.003257811903], ['key', 8, -0.018082982228, 0.002417064788], ['path', 8, -0.018082982228, 0.002417064788], ['limits', 7, -0.020657271353, 0.001540689198], ['v', 7, -0.020657271353, 0.001540689198], ['contract', 6, -0.022281532115, 0.000618891337], ['parent', 6, -0.022281532115, 0.000618891337], ['want', 6, -0.022281532115, 0.000618891337]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.021051432515, -0.002603267534], ['cols', 3, -0.021051432515, -0.002603267534], ['freeze', 3, -0.021051432515, -0.002603267534], ['isinstance', 3, -0.021051432515, -0.002603267534], ['items', 3, -0.021051432515, -0.002603267534], ['json', 3, -0.021051432515, -0.002603267534], ['missing', 3, -0.021051432515, -0.002603267534], ['resolve', 3, -0.021051432515, -0.002603267534], ['sys', 3, -0.021051432515, -0.002603267534], ['Path', 4, -0.022534264407, -0.001424817087]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-hausser-strimmer" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

