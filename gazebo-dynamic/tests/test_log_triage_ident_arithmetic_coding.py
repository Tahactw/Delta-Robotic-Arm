"""Identifier-arithmetic-coding parity for log_triage.py (Issue #6441, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers in sequence order: Name.id, arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef.name, Attribute.attr,
keyword.arg (skip None), ordered by (lineno, col_offset) of owning
node, collection order tie-break, distinct case-sensitively.
Sequence x_1..x_N, N=total, V=distinct, f_i freq, p_i=f_i/N,
V_k counts at f_i==k (V_1 hapax, V_2 dis), mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std, floats 12dp (0.0 on
zero/non-positive denominator unless fallback stated). Digamma psi
via recurrence to x>=10 plus asymptotic (comparators only).
Plugin H=-sum p_i ln p_i (nats), H_bits=H/ln2.
Alphabet order identifier ascending; C_i cumulative p before i,
interval [C_i,C_i+p_i).
Indices [core,prefix,models,adaptive,sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness H/lnV,redundancy_entropy,gap,
top-10,bottom-10 interval rows [id,f_i,p_i,C_i,C_i+p_i,width=p_i,
midpoint,self-information -log2 p_i,f_i*self-information]
(top f_i desc id asc, bottom f_i asc id asc),
L_ideal=N*H_bits,bits/token=H_bits,log2 final width=-L_ideal,
log10 final width=-L_ideal*log10(2),per-token log2,per-token log10,
length rows [L,L/N,L/N-H_bits,H_bits/(L/N),(L/N)/H_bits] for
L_ideal,L_term=L_ideal+2,L_int=ceil(L_ideal)+1 (0 if N==0),
Huffman L_huff (tree exactly as identifier-huffman tickets: heap
(weight,height,min-identifier,creation-seq), V==1 length 1),
Huffman total N*L_huff,Shannon expected sum p_i ceil(-log2 p_i)
(0 if p_i==1),Shannon total,fixed ceil(log2 V) (0 if V<=1),
fixed total,8N,length comparisons [length,comparator total label,
diff,ratio,bits saved=comparator-length] for ideal/terminated/
integer vs huffman/shannon/fixed/bytes8,lnV].
prefix [rows,alt-order rows,quantized rows]: rows for k in sorted
unique [1,2,4,8,16,32,64,128] cap k<=N plus k=N if N<=128:
[k,float(low_k),float(high_k),float(midpoint),log2 width,
log10 width,ideal bits -log2 width,bits/token,terminated
bits/token (ideal+2)/k,first min(64,ceil(ideal)+2) binary-expansion
bits of midpoint string] exact fractions.Fraction p_i=f_i/N.
alt prefix-min(64,N) under freq-desc-id-asc and first-occurrence
(ties first position then id) orders: [label,k,low,high,log2 width,
ideal bits,low-primary low,high-primary high,ideal-primary ideal]
(ideal order-invariant identity pinned). quantized prefix-64
outward to 2^-16/2^-32 grids (low floor, high ceil, Fraction):
[m,qlow,qhigh,log2 qwidth,extra bits vs exact ideal].
models rows [label,cross-entropy X_q=-sum p_i log2 q_i bits/token,
total N*X_q,terminated +2,redundancy X_q-H_bits,KL(p||q) bits
(=X_q-H_bits),X_q/H_bits,N*X_q-L_ideal,unseen reserve] for Laplace
(f+1)/(N+V),Jeffreys (f+0.5)/(N+0.5V),Perks (f+1/V)/(N+1),
Wolpert-Wolf (f+1/sqrtN)/(N+V/sqrtN),Jelinek-Mercer 0.9p+0.1/V,
Kneser-Ney D=0.75 max(f-D,0)/N+(DV/N)/V,modified Kneser-Ney
Chen-Goodman D1/D2/D3 as previously defined,Witten-Bell seen
f/(N+V_1) reserve V_1/(N+V_1),simple-good-turing q as previously
defined reserve p0=V_1/N,stupid-backoff K0=5 alpha0=0.4 normalized
as previously defined,Katz-backoff K0=5 d0=0.75 as previously
defined,uniform 1/V,hapax-merged (hapax share V_1/N split equally,
others p_i),hapax-removed (raw f/(N-V_1) for f>=2, hapax raw Perks
floor 1/(V(N+1)), then renormalized by raw sum),cap proportional
min(f,k) k=2,5,10,floor proportional max(f,2),Laplace/Jeffreys with
N replaced by N/2 and 2N in denominators only,V=V_1/V-V_1
evenness rows [label,evenness',diff,0,diff,diff,ratio,diff,0].
adaptive [rows,prefix rows]: known alphabet V, counts start alpha
per type, update after token; alpha in [0.1,0.5,1,2,1/V] rows
[alpha,A_alpha=-sum_t log2((count_before+alpha)/(t-1+alpha V)),
A/N,regret A-L_ideal,regret/N,A/L_ideal,final predictive entropy
bits,final predictive top-1 prob,successive A diff,ratio];
prefix alpha=0.5 at prefix ks [k,A,A/k,regret vs prefix ideal,
regret/k].
sens rows [label,H_bits',delta,ratio,L_ideal'/N',delta vs H_bits,
L_term'/N',delta,ratio,adaptive regret alpha=0.5',delta,ratio]:
adding appends one new hapax occurrence; removing deletes sole
occurrence of alphabetically first hapax type (identity if V_1==0);
sequence/model rebuilt.
comparators [Huffman L_huff,redundancy L_huff-H_bits,Shannon
expected,fixed bits,simple-good-turing H_sgt,H_full,stupid-backoff
H_sb,Katz H_katz,Jelinek-Mercer lambda0=0.1,Kneser-Ney D=0.75,
modified H_mkn,Witten-Bell H_wb,H_full_wb,Perks a0=1/V,Laplace
a0=1,Jeffreys a0=1/2,Wolpert-Wolf beta0=1/sqrt(N) posterior
expected entropies psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,
NSB alpha grid 10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,
Grassberger,Hausser-Strimmer,Chao-Shen,jackknife entropy,Renyi-2,
Basharin sd_b,Var_b,Simpson S2,Gini-Simpson,Berger-Parker,
richness Chao1,Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,
Zelterman,Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin
S_10(1.0),Margalef,Menhinick,TTR] (formulas as previously defined;
entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and vs
adaptive bits/token alpha=0.5, in Basharin sd units (sd_b/ln2) vs
both; richness diffs/ratios vs exp(H) and vs 2^(L_term/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,ideal-bit share,cum,mean self-information] cumulative
full at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,C_i,C_i+p_i,self-information,
-p_i ln p_i,share H,loo H_bits,delta,ratio,L_ideal,delta,ratio,
L_term/N,delta,ratio,A_0.5,delta,ratio,regret,delta,ratio,
lot same 15 fields] loo=remove first occurrence rebuilt,
lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot/loo L_ideal delta; lot bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,1),[1,inf);
top/bottom-10 eligible incl f_i,self-information,lot/loo delta.
First-10/last-10 sequence occurrences pinned in rankings test.
Zero identifier-arithmetic-coding anchors in repo Markdown (code
search total_count=0) -- code-only divergence pinned.
"""
import ast
import collections
import fractions
import heapq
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
    mu=div(total,n); H=entropy(freq); LN2=math.log(2); Hbits=div(H,LN2)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    alpha_order=sorted(freq)
    Cmap={}; _c=0.0
    for v in alpha_order:
        Cmap[v]=_c; _c+=ps[v]
    ranked_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))]
    bottom_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))]
    def interval_rows(ids):
        out=[]
        for v in ids[:10]:
            p=ps[v]; si=-math.log(p,2) if p>0 else 0.0
            out.append([v,freq[v],r(p),r(Cmap[v]),r(Cmap[v]+p),r(p),
                        r(Cmap[v]+p/2),r(si),r(freq[v]*si)])
        return out
    def huffman_lengths(weights):
        ids=sorted(weights)
        if not ids: return {}
        if len(ids)==1: return {ids[0]:1}
        heap=[]
        for rank,v in enumerate(ids):
            node=[float(weights[v]),0,v,rank,v,None,None]
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        seqn=len(ids)
        while len(heap)>1:
            left=heapq.heappop(heap)[4]; right=heapq.heappop(heap)[4]
            node=[left[0]+right[0],1+max(left[1],right[1]),
                  min(left[2],right[2]),seqn,None,left,right]; seqn+=1
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        lengths={}; stack=[(heap[0][4],0)]
        while stack:
            node,d=stack.pop()
            if node[4] is not None: lengths[node[4]]=d
            else:
                stack.append((node[6],d+1)); stack.append((node[5],d+1))
        return lengths
    lengths=huffman_lengths({v:float(f) for v,f in freq.items()})
    Lhuff=sum(ps[v]*lengths[v] for v in freq) if freq else 0.0
    huff_total=sum(freq[v]*lengths[v] for v in freq)
    sh={v:(0 if ps[v]>=1 else math.ceil(-math.log(ps[v],2))) for v in freq}
    exp_sh=sum(ps[v]*sh[v] for v in freq) if freq else 0.0
    sh_total=sum(freq[v]*sh[v] for v in freq)
    fixed=math.ceil(math.log(n,2)) if n>1 else 0
    Lideal=total*Hbits
    Lterm=Lideal+2 if total>0 else 0.0
    Lint=(math.ceil(Lideal)+1) if total>0 else 0
    def len_row(Lx):
        pt=div(Lx,total)
        return [r(Lx),r(pt),r(pt-Hbits),r(div(Hbits,pt)),r(div(pt,Hbits))]
    comp_totals=[("huffman",float(huff_total)),("shannon",float(sh_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total))]
    length_cmps=[]
    for lab,Lx in [("ideal",Lideal),("terminated",Lterm),("integer",float(Lint))]:
        for clab,ct in comp_totals:
            length_cmps.append([lab,clab,r(Lx-ct),r(div(Lx,ct)),r(ct-Lx)])
    core=([r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
           r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
           interval_rows(ranked_ids),interval_rows(bottom_ids),
           r(Lideal),r(Hbits),r(-Lideal),r(-Lideal/LN2*math.log10(2)) if False else r(-Lideal*math.log10(2)),
           r(div(-Lideal,total)),r(div(-Lideal*math.log10(2),total)),
           len_row(Lideal),len_row(Lterm),len_row(float(Lint)),
           r(Lhuff),huff_total,r(exp_sh),sh_total,fixed,total*fixed,8*total,
           length_cmps,r(lnV)])
    # prefix arithmetic coding, exact fractions
    ks=sorted({k for k in (1,2,4,8,16,32,64,128) if k<=total}
              | ({total} if 0<total<=128 else set()))
    def prefix_interval(tokens,order):
        cum={}; c=fractions.Fraction(0)
        for v in order:
            cum[v]=c; c+=fractions.Fraction(freq[v],total)
        low=fractions.Fraction(0); width=fractions.Fraction(1)
        for tok in tokens:
            low=low+width*cum[tok]
            width=width*fractions.Fraction(freq[tok],total)
        return low,low+width,width
    def bin_bits(mid,m):
        out=[]; x=mid
        for _ in range(m):
            x*=2; b=int(x); out.append(str(b)); x-=b
        return "".join(out)
    prefix=[]; prefix_ideal={}
    for k in ks:
        low,high,width=prefix_interval(seq[:k],alpha_order)
        ideal=-math.log(float(width),2) if width>0 else 0.0
        prefix_ideal[k]=ideal
        mid=(low+high)/2
        m=min(64,math.ceil(ideal)+2)
        prefix.append([k,r(float(low)),r(float(high)),r(float(mid)),
                       r(-ideal),r(-ideal*math.log10(2)),r(ideal),
                       r(div(ideal,k)),r(div(ideal+2,k)),bin_bits(mid,m)])
    k64=min(64,total)
    low0,high0,width0=prefix_interval(seq[:k64],alpha_order)
    ideal0=-math.log(float(width0),2) if width0>0 else 0.0
    first_occ={}
    for i,tok in enumerate(seq):
        if tok not in first_occ: first_occ[tok]=i
    alt_orders=[("freq-desc",ranked_ids),
                ("first-occurrence",sorted(freq,key=lambda v:(first_occ[v],v)))]
    prefix_alt=[]
    for lab,order in alt_orders:
        low,high,width=prefix_interval(seq[:k64],order)
        ideal=-math.log(float(width),2) if width>0 else 0.0
        prefix_alt.append([lab,k64,r(float(low)),r(float(high)),
                           r(-ideal),r(ideal),r(float(low-low0)),
                           r(float(high-high0)),r(ideal-ideal0)])
    prefix_quant=[]
    for m in (16,32):
        grid=2**m
        qlow=fractions.Fraction(math.floor(low0*grid),grid)
        qhigh=fractions.Fraction(math.ceil(high0*grid),grid)
        qw=qhigh-qlow
        qideal=-math.log(float(qw),2) if qw>0 else 0.0
        prefix_quant.append([m,r(float(qlow)),r(float(qhigh)),
                             r(-qideal),r(qideal-ideal0)])
    # model-mismatch cross-entropy
    def sgt_q(fr):
        N=sum(fr.values()); vk=collections.Counter(fr.values())
        obs=sorted(k for k in vk if k>=1 and vk[k]>0)
        pts=[k for k in obs if k<=10]; Zmap={}
        for i,k in enumerate(obs):
            qq=obs[i-1] if i>0 else 0
            tt=obs[i+1] if i+1<len(obs) else 2*k-qq
            Zmap[k]=2*vk[k]/(tt-qq) if tt>qq else 0.0
        xs=[math.log(k) for k in pts]
        ys=[math.log(Zmap[k]) if Zmap[k]>0 else 0.0 for k in pts]
        if len(pts)>=2:
            mx=mean(xs); my=mean(ys); den=sum((x-mx)**2 for x in xs)
            b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den if den>0 else 0.0
            a=my-b*mx
        elif len(pts)==1: b=0.0; a=ys[0]
        else: b=0.0; a=0.0
        p0=div(vk.get(1,0),N)
        fs={v:(f+1)*(1+1/f)**b for v,f in fr.items()}; sfs=sum(fs.values())
        qmap={v:((1-p0)*fs[v]/sfs if sfs>0 else 0.0) for v in fr}
        Hx=entropy_p(list(qmap.values()))
        Hfull=Hx+(-p0*math.log(p0/vk.get(1,0))
                   if p0>0 and vk.get(1,0)>0 else 0.0)
        return qmap,Hx,Hfull,p0
    qsgt,Hsgt,Hfull_sgt,p0_sgt=sgt_q(freq)
    _,qkn,Hkn=kn(freq,0.75)
    qmkn=mkn(freq)[8]
    models=[]
    def model_row(label,qmap,reserve=0.0):
        X=-sum(ps[v]*math.log(qmap[v],2) for v in freq if qmap.get(v,0)>0)
        models.append([label,r(X),r(total*X),r(total*X+2),r(X-Hbits),
                       r(X-Hbits),r(div(X,Hbits)),r(total*X-Lideal),
                       r(reserve)])
    if total>0 and n>0:
        model_row("laplace",{v:(f+1)/(total+n) for v,f in freq.items()})
        model_row("jeffreys",{v:(f+0.5)/(total+0.5*n) for v,f in freq.items()})
        model_row("perks",{v:(f+1.0/n)/(total+1) for v,f in freq.items()})
        model_row("wolpert-wolf",{v:(f+1/math.sqrt(total))/(total+n/math.sqrt(total)) for v,f in freq.items()})
        model_row("jelinek-mercer",{v:0.9*ps[v]+0.1/n for v in freq})
        model_row("kneser-ney",dict(qkn))
        model_row("modified-kneser-ney",dict(qmkn))
        model_row("witten-bell-seen",{v:f/(total+V1) for v,f in freq.items()},
                  div(V1,total+V1))
        model_row("simple-good-turing",dict(qsgt),p0_sgt)
        model_row("stupid-backoff",dict(sb(freq,5,0.4)[0]))
        model_row("katz-backoff",dict(katz(freq,5,0.75)[0]))
        model_row("uniform",{v:1.0/n for v in freq})
        model_row("hapax-merged",{v:(div(V1,total)/V1 if f==1 and V1>0 else ps[v]) for v,f in freq.items()})
        raw={v:(f/(total-V1) if f>=2 and total>V1 else 1.0/(n*(total+1)))
             for v,f in freq.items()}
        sraw=sum(raw.values())
        model_row("hapax-removed-floor-renorm",
                  {v:raw[v]/sraw for v in freq})
        for k in (2,5,10):
            w={v:float(min(f,k)) for v,f in freq.items()}; sw=sum(w.values())
            model_row(f"cap-{k}",{v:w[v]/sw for v in freq})
        w={v:float(max(f,2)) for v,f in freq.items()}; sw=sum(w.values())
        model_row("floor-2",{v:w[v]/sw for v in freq})
        for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
            model_row(f"laplace-{lab}",{v:(f+1)/(Nx+n) for v,f in freq.items()})
            model_row(f"jeffreys-{lab}",{v:(f+0.5)/(Nx+0.5*n) for v,f in freq.items()})
        for lab,Vx in [("V=V1-evenness-only",V1),("V=V-V1-evenness-only",n-V1)]:
            lnx=math.log(Vx) if Vx>1 else 0.0; ev=div(H,lnx); ev0=div(H,lnV)
            models.append([lab,r(ev),r(ev-ev0),0.0,r(ev-ev0),r(ev-ev0),
                           r(div(ev,ev0)),r(ev-ev0),0.0])
    # adaptive arithmetic coding
    def adaptive(tokens,alpha,Vx):
        if not tokens or Vx<=0: return 0.0
        counts={}; A=0.0
        for t,tok in enumerate(tokens):
            A+=-math.log((counts.get(tok,0)+alpha)/(t+alpha*Vx),2)
            counts[tok]=counts.get(tok,0)+1
        return A
    alphas=[0.1,0.5,1.0,2.0]+([1.0/n] if n>0 else [])
    adaptive_rows=[]; prev=None
    A_half=adaptive(seq,0.5,n); adapt_pt=div(A_half,total)
    for alpha in alphas:
        A=adaptive(seq,alpha,n)
        denom=total+alpha*n
        qfin=[(f+alpha)/denom for f in freq.values()] if denom>0 else []
        Hfin=entropy_p(qfin)/LN2
        top1=(max(freq.values())+alpha)/denom if freq and denom>0 else 0.0
        adaptive_rows.append([r(alpha),r(A),r(div(A,total)),r(A-Lideal),
                              r(div(A-Lideal,total)),r(div(A,Lideal)),
                              r(Hfin),r(top1),
                              r(A-prev) if prev is not None else 0.0,
                              r(div(A,prev)) if prev else 0.0])
        prev=A
    adaptive_prefix=[]
    for k in ks:
        A=adaptive(seq[:k],0.5,n)
        adaptive_prefix.append([k,r(A),r(div(A,k)),r(A-prefix_ideal[k]),
                                r(div(A-prefix_ideal[k],k))])
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); N=len(tokens); V=len(fr)
        Hb=entropy(fr)/LN2; Li=N*Hb
        A=adaptive(tokens,0.5,V)
        return Hb,Li,div(Li+2,N) if N>0 else 0.0,A,A-Li
    def sens_row(label,tokens):
        Hb,Li,ltn,A,reg=seq_quantities(tokens)
        base_ltn=div(Lterm,total)
        return [label,r(Hb),r(Hb-Hbits),r(div(Hb,Hbits)),r(div(Li,len(tokens))),
                r(div(Li,len(tokens))-Hbits),r(ltn),r(ltn-base_ltn),
                r(div(ltn,base_ltn)),r(reg),r(reg-(A_half-Lideal)),
                r(div(reg,A_half-Lideal))]
    sens=[sens_row("V1+1-add-hapax",seq+["\x00a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(sens_row("max(V1-1,0)-remove-hapax",rm))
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
        A10=sum(k*Vkx[k] for k in range(1,11))
        B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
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
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else
                f*entropy({x:fx for x,fx in freq.items() if x!=v})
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
    Hmkn=mkn(freq)[9]
    ent_comp=[Hsgt,Hfull_sgt,Hsb,Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull_wb,Hpk,Hl,Hj,
              Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed]
                 +[r(x) for x in ent_comp]
                 +[r(sd_b),r(Var),r(S2),r(1-S2),r(BP)]
                 +[r(x) for x in rich_all])
    ent_bits=[x/LN2 for x in ent_comp]; sd_bits=sd_b/LN2
    pairs_vs=([r(x-Hbits) for x in ent_bits]+[r(div(x,Hbits)) for x in ent_bits]
              +[r(x-adapt_pt) for x in ent_bits]
              +[r(div(x,adapt_pt)) for x in ent_bits]
              +[r(div(x-Hbits,sd_bits)) for x in ent_bits]
              +[r(div(x-adapt_pt,sd_bits)) for x in ent_bits]
              +[r(x-math.exp(H)) for x in rich_all]
              +[r(div(x,math.exp(H))) for x in rich_all]
              +[r(x-2.0**div(Lterm,total)) for x in rich_all]
              +[r(div(x,2.0**div(Lterm,total))) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
            r(div(2*V2,total))]
    indices=[core,[prefix,prefix_alt,prefix_quant],models,
             [adaptive_rows,adaptive_prefix],sens,comparators,pairs_vs,shares]
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        ideal_k=sum(freq[x]*(-math.log(ps[x],2)) for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=ideal_k
        sis=[-math.log(ps[x],2) for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(ideal_k,Lideal)),r(div(cum[3],Lideal)),
                         r(mean(sis))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]
    v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    ideal_gt=sum(freq[x]*(-math.log(ps[x],2)) for x in gt_ids)
    sis_gt=[-math.log(ps[x],2) for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(ideal_gt,Lideal)),r(div(cum[3]+ideal_gt,Lideal)),
                     r(mean(sis_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    base_ltn=div(Lterm,total); base_reg=A_half-Lideal
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,Li1,ltn1,A1,reg1=seq_quantities(loo_tokens)
        Hb2,Li2,ltn2,A2,reg2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(Cmap[v]),r(Cmap[v]+p),r(si),r(term),
                       r(div(term,H)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(Li1),r(Li1-Lideal),r(div(Li1,Lideal)),
                       r(ltn1),r(ltn1-base_ltn),r(div(ltn1,base_ltn)),
                       r(A1),r(A1-A_half),r(div(A1,A_half)),
                       r(reg1),r(reg1-base_reg),r(div(reg1,base_reg)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(Li2),r(Li2-Lideal),r(div(Li2,Lideal)),
                       r(ltn2),r(ltn2-base_ltn),r(div(ltn2,base_ltn)),
                       r(A2),r(A2-A_half),r(div(A2,A_half)),
                       r(reg2),r(reg2-base_reg),r(div(reg2,base_reg))])
    agg=[len(per_id),agg4([p[27] for p in per_id]),
         agg4([p[12] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[27]<-1),
           sorted(p[0] for p in per_id if -1<=p[27]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[27]<0),
           sorted(p[0] for p in per_id if 0<=p[27]<0.1),
           sorted(p[0] for p in per_id if 0.1<=p[27]<1),
           sorted(p[0] for p in per_id if p[27]>=1)]
    top_elig=[[p[0],p[1],p[5],p[27],p[12]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[5],p[27],p[12]]
              for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentArithmeticCoding(unittest.TestCase):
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
        self.assertEqual(self.seq[:10], ['DEFAULT_TORQUE_CAP', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_BURST_ROWS', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'TORQUE_COLUMNS', 'FROZEN_COLUMNS', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS'])
        self.assertEqual(self.seq[-10:], ['thresholds', 'any', 'anomalies', 'r', 'r', 'results', '__name__', 'exit', 'sys', 'main'])

    def test_indices(self):
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, [['r', 35, 0.032925682032, 0.648165569144, 0.681091251176, 0.032925682032, 0.66462841016, 4.924642864586, 172.362500260515], ['triage', 31, 0.029162746943, 0.920978363123, 0.950141110066, 0.029162746943, 0.935559736595, 5.099729571144, 158.091616705471], ['int', 29, 0.027281279398, 0.442144873001, 0.469426152399, 0.027281279398, 0.4557855127, 5.195944886404, 150.682401705702], ['str', 26, 0.024459078081, 0.83537158984, 0.859830667921, 0.024459078081, 0.847601128881, 5.35348616339, 139.19064024814], ['thresholds', 24, 0.022577610536, 0.881467544685, 0.904045155221, 0.022577610536, 0.892756349953, 5.46896338081, 131.255121139439], ['anomalies', 22, 0.020696142992, 0.117591721543, 0.138287864534, 0.020696142992, 0.127939793039, 5.594494262894, 123.078873783664], ['float', 20, 0.018814675447, 0.380997177799, 0.399811853246, 0.018814675447, 0.390404515522, 5.731997786644, 114.639955732875], ['path', 19, 0.017873941675, 0.61053621825, 0.628410159925, 0.017873941675, 0.619473189087, 5.805998368088, 110.313968993663], ['DataError', 16, 0.015051740357, 0.017873941675, 0.032925682032, 0.015051740357, 0.025399811853, 6.053925881531, 96.862814104498], ['append', 15, 0.014111006585, 0.140169332079, 0.154280338664, 0.014111006585, 0.147224835372, 6.147035285923, 92.205529288839]], [['ArgumentParser', 1, 0.000940733772, 0.0, 0.000940733772, 0.000940733772, 0.000470366886, 10.053925881531, 10.053925881531], ['DictReader', 1, 0.000940733772, 0.032925682032, 0.033866415804, 0.000940733772, 0.033396048918, 10.053925881531, 10.053925881531], ['Error', 1, 0.000940733772, 0.033866415804, 0.034807149577, 0.000940733772, 0.03433678269, 10.053925881531, 10.053925881531], ['Exception', 1, 0.000940733772, 0.034807149577, 0.035747883349, 0.000940733772, 0.035277516463, 10.053925881531, 10.053925881531], ['JSONDecodeError', 1, 0.000940733772, 0.037629350894, 0.038570084666, 0.000940733772, 0.03809971778, 10.053925881531, 10.053925881531], ['TemporaryDirectory', 1, 0.000940733772, 0.07619943556, 0.077140169332, 0.000940733772, 0.076669802446, 10.053925881531, 10.053925881531], ['TypeError', 1, 0.000940733772, 0.083725305738, 0.084666039511, 0.000940733772, 0.084195672625, 10.053925881531, 10.053925881531], ['__doc__', 1, 0.000940733772, 0.0884289746, 0.089369708373, 0.000940733772, 0.088899341486, 10.053925881531, 10.053925881531], ['__file__', 1, 0.000940733772, 0.089369708373, 0.090310442145, 0.000940733772, 0.089840075259, 10.053925881531, 10.053925881531], ['__name__', 1, 0.000940733772, 0.090310442145, 0.091251175917, 0.000940733772, 0.090780809031, 10.053925881531, 10.053925881531]], 7576.473636285627, 7.127444624916, -7576.473636285627, -2280.74582587933, -7.127444624916, -2.145574624534, [7576.473636285627, 7.127444624916, 0.0, 1.0, 1.0], [7578.473636285627, 7.129326092461, 0.001881467545, 0.999736094615, 1.000263975049], [7578.0, 7.128880526811, 0.001435901895, 0.99979857961, 1.000201460968], 7.155221072437, 7606, 7.748824082785, 8237, 8, 8504, 8504, [['ideal', 'huffman', -29.526363714373, 0.996118016866, 29.526363714373], ['ideal', 'shannon', -660.526363714373, 0.919809838083, 660.526363714373], ['ideal', 'fixed', -927.526363714373, 0.890930578114, 927.526363714373], ['ideal', 'bytes8', -927.526363714373, 0.890930578114, 927.526363714373], ['terminated', 'huffman', -27.526363714373, 0.996380967169, 27.526363714373], ['terminated', 'shannon', -658.526363714373, 0.92005264493, 658.526363714373], ['terminated', 'fixed', -925.526363714373, 0.891165761558, 925.526363714373], ['terminated', 'bytes8', -925.526363714373, 0.891165761558, 925.526363714373], ['integer', 'huffman', -28.0, 0.996318695767, 28.0], ['integer', 'shannon', -659.0, 0.919995143863, 659.0], ['integer', 'fixed', -926.0, 0.891110065851, 926.0], ['integer', 'bytes8', -926.0, 0.891110065851, 926.0]], 5.332718793265], [[[1, 0.015051740357, 0.017873941675, 0.016462841016, -8.46896338081, -2.549412009804, 8.46896338081, 8.46896338081, 10.46896338081, '00000100001'], [2, 0.015070324938, 0.015078289758, 0.015074307348, -16.93792676162, -5.098824019607, 16.93792676162, 8.46896338081, 9.46896338081, '0000001111011011111'], [4, 0.01507035493, 0.015070354994, 0.015070354962, -33.87585352324, -10.197648039215, 33.87585352324, 8.46896338081, 8.96896338081, '000000111101101110100110100110011011'], [8, 0.015070354931, 0.015070354931, 0.015070354931, -68.336669547201, -20.571387337485, 68.336669547201, 8.5420836934, 8.7920836934, '0000001111011011101001101001100110010001010011101001010000101101'], [16, 0.015070354931, 0.015070354931, 0.015070354931, -129.347853180101, -38.937583681951, 129.347853180101, 8.084240823756, 8.209240823756, '0000001111011011101001101001100110010001010011101001010000101101'], [32, 0.015070354931, 0.015070354931, 0.015070354931, -237.338969876086, -71.446149072692, 237.338969876086, 7.416842808628, 7.479342808628, '0000001111011011101001101001100110010001010011101001010000101101'], [64, 0.015070354931, 0.015070354931, 0.015070354931, -455.772212114428, -137.201107036569, 455.772212114428, 7.121440814288, 7.152690814288, '0000001111011011101001101001100110010001010011101001010000101101'], [128, 0.015070354931, 0.015070354931, 0.015070354931, -911.613323311623, -274.422954763725, 911.613323311623, 7.121979088372, 7.137604088372, '0000001111011011101001101001100110010001010011101001010000101101']], [['freq-desc', 64, 0.829221298327, 0.829221298327, -455.772212114428, 455.772212114428, 0.814150943396, 0.814150943396, 0.0], ['first-occurrence', 64, 8.009968e-06, 8.009968e-06, -455.772212114428, 455.772212114428, -0.015062344963, -0.015062344963, 0.0]], [[16, 0.015060424805, 0.015075683594, -16.0, -439.772212114428], [32, 0.015070354799, 0.015070355032, -32.0, -423.772212114428]]], [['laplace', 7.144025560667, 7594.099170989199, 7596.099170989199, 0.016580935751, 0.016580935751, 1.002326350694, 17.625534703572, 0.0], ['jeffreys', 7.132755122992, 7582.118695740219, 7584.118695740219, 0.005310498076, 0.005310498076, 1.000745077423, 5.645059454592, 0.0], ['perks', 7.12744529964, 7576.474353517582, 7578.474353517582, 6.74724e-07, 6.74724e-07, 1.000000094666, 0.000717231956, 0.0], ['wolpert-wolf', 7.12747132762, 7576.502021260464, 7578.502021260464, 2.6702704e-05, 2.6702704e-05, 1.000003746463, 0.028384974838, 0.0], ['jelinek-mercer', 7.134102227666, 7583.550668008768, 7585.550668008768, 0.00665760275, 0.00665760275, 1.000934079898, 7.077031723142, 0.0], ['kneser-ney', 7.127444624916, 7576.473636285627, 7578.473636285627, 0.0, 0.0, 1.0, 0.0, 0.0], ['modified-kneser-ney', 7.151390930754, 7601.92855939144, 7603.92855939144, 0.023946305838, 0.023946305838, 1.003359732288, 25.454923105814, 0.0], ['witten-bell-seen', 7.178117496949, 7630.338899256986, 7632.338899256986, 0.050672872033, 0.050672872033, 1.007109542718, 53.86526297136, 0.034514078111], ['simple-good-turing', 7.179981615222, 7632.320456981013, 7634.320456981013, 0.052536990306, 0.052536990306, 1.007371083617, 55.846820695387, 0.035747883349], ['stupid-backoff', 7.204728266165, 7658.626146933306, 7660.626146933306, 0.077283641249, 0.077283641249, 1.010843106515, 82.152510647679, 0.0], ['katz-backoff', 7.202419013717, 7656.171411581357, 7658.171411581357, 0.074974388801, 0.074974388801, 1.010519112073, 79.697775295731, 0.0], ['uniform', 7.693486957499, 8178.176635821783, 8180.176635821783, 0.566042332583, 0.566042332583, 1.079417289417, 601.702999536156, 0.0], ['hapax-merged', 7.127444624916, 7576.473636285627, 7578.473636285627, 0.0, 0.0, 1.0, 0.0, 0.0], ['hapax-removed-floor-renorm', 7.352127592886, 7815.3116312375, 7817.3116312375, 0.22468296797, 0.22468296797, 1.03152363572, 238.837994951874, 0.0], ['cap-2', 7.590336735027, 8068.527949333329, 8070.527949333329, 0.462892110111, 0.462892110111, 1.064945030719, 492.054313047703, 0.0], ['cap-5', 7.36664571461, 7830.744394630244, 7832.744394630244, 0.239201089694, 0.239201089694, 1.033560567957, 254.270758344617, 0.0], ['cap-10', 7.216207273087, 7670.828331291463, 7672.828331291463, 0.088762648171, 0.088762648171, 1.012453642623, 94.354695005836, 0.0], ['floor-2', 7.1423696136, 7592.338899256985, 7594.338899256985, 0.014924988684, 0.014924988684, 1.002094016786, 15.865262971359, 0.0], ['laplace-N-half', 6.361866889772, 6762.66450382809, 6764.66450382809, -0.765577735143, -0.765577735143, 0.892587347158, -813.809132457536, 0.0], ['jeffreys-N-half', 6.255397312667, 6649.487343365093, 6651.487343365093, -0.872047312249, -0.872047312249, 0.877649373914, -926.986292920534, 0.0], ['laplace-N-double', 8.021383370992, 8526.730523364322, 8528.730523364322, 0.893938746076, 0.893938746076, 1.125422054203, 950.256887078695, 0.0], ['jeffreys-N-double', 8.067289015321, 8575.528223286696, 8577.528223286696, 0.939844390406, 0.939844390406, 1.131862741819, 999.054587001069, 0.0], ['V=V1-evenness-only', 1.358144640271, 0.431718864249, 0.0, 0.431718864249, 0.431718864249, 1.466004806238, 0.431718864249, 0.0], ['V=V-V1-evenness-only', 0.96305374061, 0.036627964588, 0.0, 0.036627964588, 0.036627964588, 1.039536858253, 0.036627964588, 0.0]], [[[0.1, 8264.638111869072, 7.774824188024, 688.164475583445, 0.647379563108, 1.090829125609, 7.148700930478, 0.032389037557, 0.0, 0.0], [0.5, 7980.258434844292, 7.507298621679, 403.784798558666, 0.379853996763, 1.053294556009, 7.221820228706, 0.030432918988, -284.379677024779, 0.965590788952], [1.0, 7919.276960025512, 7.449931288829, 342.803323739886, 0.322486663913, 1.045245762105, 7.292970297704, 0.028346456693, -60.98147481878, 0.992358458649], [2.0, 7902.841266471962, 7.434469676832, 326.367630186335, 0.307025051916, 1.043076455598, 7.392523456941, 0.025050778605, -16.435693553551, 0.997924596698], [0.004830917874, 9075.027312903483, 8.537184678178, 1498.553676617857, 1.409740053262, 1.197790390168, 7.128503357657, 0.032899277178, 1172.186046431521, 1.148324635015]], [[1, 7.693486957499, 7.693486957499, -0.775476423311, -0.775476423311], [2, 15.40084608958, 7.70042304479, -1.53708067204, -0.76854033602], [4, 30.856654898513, 7.714163724628, -3.019198624727, -0.754799656182], [8, 61.92908859954, 7.741136074942, -6.407580947661, -0.800947618458], [16, 123.105754846877, 7.69410967793, -6.242098333223, -0.390131145826], [32, 227.681713172436, 7.115053536639, -9.657256703649, -0.301789271989], [64, 442.399659880121, 6.912494685627, -13.372552234307, -0.208946128661], [128, 879.299631530435, 6.869528371332, -32.313691781188, -0.252450717041]]], [['V1+1-add-hapax', 7.131551631195, 0.004107006279, 1.000576224228, 7.131551631195, 0.004107006279, 7.133431330443, 0.004105237982, 1.000575824128, 405.224917697899, 1.440119139234, 1.003566551154], ['max(V1-1,0)-remove-hapax', 7.123331162121, -0.004113462795, 0.999422869905, 7.123331162121, -0.004113462795, 7.125214401292, -0.004111691169, 0.999423270711, 402.342604485901, -1.442194072765, 0.996428310135]], [7.155221072437, 0.027776447521, 7.748824082785, 8, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.589756847262, -0.230350277649, -0.437518441402, -0.23385645751, -0.274243108762, -0.379853996763, -0.291497036462, -0.576927232708, -0.228176322049, -0.509478183326, -0.326410372684, -0.406429188587, -0.503348260215, -0.233501376739, -0.240063226103, -0.249457390992, -0.20859388159, -0.203173693745, -0.199266249664, -0.20162086304, -0.884647240572, 0.921442202185, 0.969316489292, 0.941720922072, 0.96884945314, 0.963469801512, 0.949402039814, 0.961171514395, 0.923151154392, 0.969606068235, 0.93213561775, 0.956520928615, 0.94586212577, 0.932952146227, 0.968896751214, 0.968022688559, 0.966771350979, 0.97221452188, 0.97293651099, 0.973456997023, 0.973143353795, 0.882161708871, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -14.355212617706, -5.606933141265, -10.649592759554, -5.692276715676, -6.67532416706, -9.245988261996, -7.095300300927, -14.042928249019, -5.554017104752, -12.401157663007, -7.945122336877, -9.89285235652, -12.251949815752, -5.683633730033, -5.843355051149, -6.072017482089, -5.077362874016, -4.945430622096, -4.850319915298, -4.907633324723, -21.53311027933, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 85.045819863485, 84.1421613269, 104.960071980136, 103.001428833585, 88.279904345997, 74.669966204949, 95.708879484395, 227.411569519606, 113.228989772438, 94.995819863485, 94.995819863485, -110.444067805762, -133.655203729951, -139.80944824564, 1.607452004508, 1.600997493395, 1.749692415454, 1.735702524976, 1.630551918235, 1.533340976906, 1.683614442019, 2.624319854578, 1.808754350492, 1.678521311084, 1.678521311084, 0.211137355341, 0.045348477455, 0.001390900548], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.050425725983, 0.050425725983, 10.053925881531], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.095600421158, 0.146026147141, 9.053925881531], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.090541598477, 0.236567745617, 8.46896338081], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.097797632074, 0.334365377692, 8.053925881531], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.086744816047, 0.421110193739, 7.731997786644], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.047318879401, 0.468429073139, 7.46896338081], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.120513577256, 0.588942650395, 7.246570959473], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037241208616, 0.626183859011, 7.053925881531], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057241940811, 0.683425799822, 6.884000880089], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026656191692, 0.710081991514, 6.731997786644], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.289918008486, 1.0, 5.967496665756]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.000940733772, 0.003762935089, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.003762935089, 0.006585136406, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650057, -8.864805194235, 0.998889158131, 403.66104797582, -0.123750582846, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.006585136406, 0.009407337723, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315098, 0.99606532087, 402.113904391374, -1.670894167291, 0.995861919088], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.009407337723, 0.01222953904, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650057, -8.864805194235, 0.998889158131, 403.66104797582, -0.123750582846, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.01222953904, 0.015051740357, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650057, -8.864805194235, 0.998889158131, 403.66104797582, -0.123750582846, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529196, -31.399756315096, 0.99606532087, 402.113904391376, -1.67089416729, 0.995861919088], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.015051740357, 0.017873941675, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529194, -31.399756315099, 0.99606532087, 402.113904391374, -1.670894167292, 0.995861919088], ['DataError', 16, 0.015051740357, 0.017873941675, 0.032925682032, 6.053925881531, 0.06316104092, 0.012784683054, 7.128412745045, 0.000968120129, 1.000135829905, 7570.374335237945, -6.099301047681, 0.999194968353, 7.130295984217, 0.000969891756, 1.000136042558, 7974.025897865557, -6.232536978736, 0.999219005621, 403.651562627611, -0.133235931055, 0.999670032325, 7.121969723319, -0.005474901597, 0.999231856312, 7456.702300314618, -119.771335971009, 0.984191677854, 7.123879942994, -0.005446149467, 0.999236091968, 7857.090975487166, -123.167459357126, 0.984565981119, 400.388675172549, -3.396123386117, 0.991589273796], ['Optional', 9, 0.008466603951, 0.040451552211, 0.048918156162, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.159164396421, -7.099270447871, 0.999110395922, 403.652145211367, -0.132653347298, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987949, -77.343964856344, 0.990308087703, 401.325974931283, -2.458823627383, 0.993910559198], ['Path', 9, 0.008466603951, 0.048918156162, 0.057384760113, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.159164396419, -7.099270447873, 0.999110395922, 403.652145211366, -0.1326533473, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987944, -77.343964856348, 0.990308087703, 401.325974931278, -2.458823627388, 0.993910559198], ['SeedTriage', 9, 0.008466603951, 0.059266227658, 0.067732831609, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.15916439642, -7.099270447872, 0.999110395922, 403.652145211367, -0.132653347299, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987956, -77.343964856336, 0.990308087703, 401.32597493129, -2.458823627376, 0.993910559198], ['Sequence', 6, 0.005644402634, 0.067732831609, 0.073377234243, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173807, -7.727301670486, 0.999031697816, 403.653304471844, -0.131494086821, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371051, -55.506500473241, 0.993044523442, 401.723773067167, -2.061025491499, 0.994895732829], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.073377234243, 0.07619943556, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529201, -31.399756315092, 0.99606532087, 402.113904391381, -1.670894167285, 0.995861919088], ['Thresholds', 7, 0.006585136406, 0.077140169332, 0.083725305738, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.77214127331, -7.486293570983, 0.999061898354, 403.652737651162, -0.132060907504, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238182, -62.98472560611, 0.992107432846, 401.591610523191, -2.193188035475, 0.994568423469], ['_parse_finite', 4, 0.003762935089, 0.091251175917, 0.095014111007, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097848, -39.774795746444, 0.995015851169, 401.985615321903, -1.799183236763, 0.995544202647], ['_runs', 3, 0.002822201317, 0.095014111007, 0.097836312324, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529197, -31.399756315095, 0.99606532087, 402.113904391377, -1.670894167289, 0.995861919088], ['_write_fixture', 5, 0.004703668862, 0.097836312324, 0.102539981185, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556617, -8.016808287675, 0.998995419966, 403.654291910108, -0.130506648558, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.47241184243, -47.786023001862, 0.99401197049, 401.855248133292, -1.929550425374, 0.995221339604], ['add_argument', 10, 0.009407337723, 0.107243650047, 0.11665098777, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 7569.667650107966, -6.805986177661, 0.999101694732, 7.129630555657, 0.000304463197, 1.000042705747, 7973.319629068611, -6.938805775681, 0.999130503626, 403.651978960645, -0.13281959802, 0.999671063402, 7.117563894973, -0.009880729943, 0.99861370653, 7494.794781407015, -81.678854878612, 0.989219410137, 7.119463230206, -0.009862862255, 0.998616578604, 7895.987471818892, -84.2709630254, 0.989440070931, 401.192690411877, -2.592108146789, 0.993580471191], ['anomalies', 22, 0.020696142992, 0.117591721543, 0.138287864534, 5.594494262894, 0.080255667309, 0.016244875874, 7.128857367141, 0.001412742225, 1.000198211603, 7570.84652390374, -5.627112381887, 0.999257291366, 7.130740606312, 0.001414513852, 1.000198407792, 7974.497966309871, -5.760468534421, 0.999278160152, 403.651442406132, -0.133356152534, 0.999669734589, 7.129669742183, 0.002225117267, 1.000312190046, 7421.986201612775, -154.487434672851, 0.979609585925, 7.13159097177, 0.00226487931, 1.000317684909, 7821.565210733417, -158.693224110875, 0.980114275069, 399.579009120642, -4.205789438024, 0.989584081786], ['append', 15, 0.014111006585, 0.140169332079, 0.154280338664, 6.147035285923, 0.060124179359, 0.01216997956, 7.12832211318, 0.000877488264, 1.000123114007, 7570.278084197394, -6.195552088233, 0.999182264417, 7.130205352352, 0.000879259891, 1.000123330015, 7973.929682550297, -6.328752293995, 0.999206948955, 403.651598352903, -0.133200205762, 0.999670120801, 7.120974321339, -0.006470303577, 0.999092198689, 7462.781088763437, -113.69254752219, 0.984994002094, 7.122882718286, -0.006443374175, 0.999096215534, 7863.30419732262, -116.954237521672, 0.985344555132, 400.523108559183, -3.261689999483, 0.991922207049], ['args', 12, 0.011288805268, 0.155221072437, 0.166509877705, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 7569.943496375716, -6.530139909911, 0.999138102998, 7.129890297906, 0.000564205445, 1.000079138678, 7973.595263511224, -6.663171333068, 0.999165043164, 403.651767135509, -0.133031423157, 0.999670538803, 7.118584036956, -0.00886058796, 0.998756835244, 7481.631822840965, -94.841813444661, 0.987482063821, 7.120486986528, -0.008839105933, 0.998760176513, 7882.55724655278, -97.701188291512, 0.987757139811, 400.925423711815, -2.859374846851, 0.992918567373], ['bad', 3, 0.002822201317, 0.171213546566, 0.174035747883, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.39362965006, -8.864805194233, 0.998889158131, 403.661047975823, -0.123750582843, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529205, -31.399756315088, 0.99606532087, 402.113904391384, -1.670894167281, 0.995861919088], ['beside_script', 3, 0.002822201317, 0.174035747883, 0.1768579492, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650053, -8.864805194239, 0.998889158131, 403.661047975816, -0.123750582849, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529198, -31.399756315094, 0.99606532087, 402.113904391378, -1.670894167288, 0.995861919088], ['bool', 5, 0.004703668862, 0.1768579492, 0.181561618062, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842433, -47.78602300186, 0.99401197049, 401.855248133294, -1.929550425371, 0.995221339604], ['breach', 8, 0.007525870179, 0.181561618062, 0.189087488241, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 7569.32620971767, -7.147426567956, 0.99905662886, 7.129309048698, -1.7043762e-05, 0.999997609345, 7972.978592150779, -7.279842693513, 0.999087768554, 403.652382433109, -0.132416125557, 0.999672062628, 7.117103515081, -0.010341109835, 0.99854911397, 7508.54420841031, -67.929427875317, 0.991034162971, 7.118999249678, -0.010326842783, 0.998551498045, 7910.003180295805, -70.255254548488, 0.991196368498, 401.458971885495, -2.325826673171, 0.994239935031], ['burst', 5, 0.004703668862, 0.189087488241, 0.193791157103, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556617, -8.016808287675, 0.998995419966, 403.654291910108, -0.130506648558, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842432, -47.78602300186, 0.99401197049, 401.855248133294, -1.929550425372, 0.995221339604], ['burst_rows', 7, 0.006585136406, 0.193791157103, 0.200376293509, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.77214127331, -7.486293570983, 0.999061898354, 403.652737651162, -0.132060907504, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238194, -62.984725606098, 0.992107432846, 401.591610523203, -2.193188035463, 0.994568423469], ['c', 13, 0.01222953904, 0.200376293509, 0.212605832549, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 7570.063860499253, -6.409775786374, 0.999153989561, 7.130003635122, 0.000677542661, 1.000095036004, 7973.715557744945, -6.542877099348, 0.999180117141, 403.651697245692, -0.133101312974, 0.999670365716, 7.119274698795, -0.008169926121, 0.998853736991, 7475.238433735054, -101.235202550572, 0.986638216219, 7.1211794607, -0.008146631761, 0.998857306896, 7876.029925944907, -104.228508899386, 0.986939206324, 400.791492209853, -2.993306348813, 0.99258687707], ['check', 14, 0.013170272813, 0.212605832549, 0.225776105362, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 7570.174946745045, -6.298689540581, 0.99916865156, 7.130108236106, 0.000782143646, 1.000109707935, 7973.82658905734, -6.431845786952, 0.999194030389, 403.651642312295, -0.133156246371, 0.99967022967, 7.120073884529, -0.007370740387, 0.998965864938, 7468.957504870423, -107.516131415204, 0.985809211966, 7.121980462222, -0.007345630239, 0.998969659945, 7869.614888445619, -110.643546398674, 0.986135342946, 400.657383575196, -3.12741498347, 0.992254748087], ['checks', 6, 0.005644402634, 0.225776105362, 0.231420507996, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173813, -7.727301670479, 0.999031697816, 403.653304471851, -0.131494086815, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371049, -55.506500473243, 0.993044523442, 401.723773067165, -2.061025491501, 0.994895732829], ['clean', 3, 0.002822201317, 0.235183443086, 0.238005644403, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650063, -8.864805194229, 0.998889158131, 403.661047975826, -0.123750582839, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315098, 0.99606532087, 402.113904391374, -1.670894167291, 0.995861919088], ['closure', 14, 0.013170272813, 0.238005644403, 0.251175917215, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 7570.174946745045, -6.298689540581, 0.99916865156, 7.130108236106, 0.000782143646, 1.000109707935, 7973.826589057333, -6.431845786959, 0.999194030389, 403.651642312288, -0.133156246378, 0.99967022967, 7.120073884529, -0.007370740387, 0.998965864938, 7468.957504870423, -107.516131415204, 0.985809211966, 7.121980462222, -0.007345630239, 0.998969659945, 7869.614888445615, -110.643546398677, 0.986135342946, 400.657383575192, -3.127414983473, 0.992254748087], ['closure_breach_episodes', 4, 0.003762935089, 0.251175917215, 0.254938852305, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097846, -39.774795746446, 0.995015851169, 401.985615321901, -1.799183236765, 0.995544202647], ['closure_breach_rows', 5, 0.004703668862, 0.254938852305, 0.259642521167, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842431, -47.786023001861, 0.99401197049, 401.855248133293, -1.929550425373, 0.995221339604], ['closure_fail_mm', 7, 0.006585136406, 0.259642521167, 0.266227657573, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.77214127331, -7.486293570983, 0.999061898354, 403.652737651162, -0.132060907504, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238193, -62.984725606099, 0.992107432846, 401.591610523202, -2.193188035464, 0.994568423469], ['closure_max_mm', 3, 0.002822201317, 0.266227657573, 0.26904985889, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['closure_warn_mm', 7, 0.006585136406, 0.26904985889, 0.275634995296, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273311, -7.486293570982, 0.999061898354, 403.652737651163, -0.132060907503, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238193, -62.984725606099, 0.992107432846, 401.591610523202, -2.193188035464, 0.994568423469], ['closure_warn_rows', 4, 0.003762935089, 0.275634995296, 0.279397930386, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.48363909785, -39.774795746443, 0.995015851169, 401.985615321904, -1.799183236762, 0.995544202647], ['column', 3, 0.002822201317, 0.279397930386, 0.282220131703, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529199, -31.399756315093, 0.99606532087, 402.113904391379, -1.670894167287, 0.995861919088], ['cubes', 7, 0.006585136406, 0.284101599247, 0.290686735654, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238184, -62.984725606108, 0.992107432846, 401.591610523193, -2.193188035473, 0.994568423469], ['current', 7, 0.006585136406, 0.290686735654, 0.29727187206, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.27370923819, -62.984725606102, 0.992107432846, 401.591610523199, -2.193188035467, 0.994568423469], ['d', 7, 0.006585136406, 0.29727187206, 0.303857008467, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.77214127331, -7.486293570983, 0.999061898354, 403.652737651162, -0.132060907504, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238192, -62.9847256061, 0.992107432846, 401.591610523201, -2.193188035465, 0.994568423469], ['default', 8, 0.007525870179, 0.305738476011, 0.31326434619, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 7569.32620971767, -7.147426567956, 0.99905662886, 7.129309048698, -1.7043762e-05, 0.999997609345, 7972.978592150775, -7.279842693518, 0.999087768554, 403.652382433104, -0.132416125562, 0.999672062628, 7.117103515081, -0.010341109835, 0.99854911397, 7508.54420841031, -67.929427875317, 0.991034162971, 7.118999249678, -0.010326842783, 0.998551498045, 7910.003180295804, -70.255254548489, 0.991196368498, 401.458971885494, -2.325826673172, 0.994239935031], ['deltas', 4, 0.003762935089, 0.314205079962, 0.317968015052, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.77479574644, 0.995015851169, 401.985615321907, -1.799183236759, 0.995544202647], ['detail', 4, 0.003762935089, 0.318908748824, 0.322671683913, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477232, -8.379378367061, 0.998949986591, 403.656249807323, -0.128548751343, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097848, -39.774795746444, 0.995015851169, 401.985615321903, -1.799183236763, 0.995544202647], ['dict', 4, 0.003762935089, 0.322671683913, 0.326434619003, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.48363909785, -39.774795746443, 0.995015851169, 401.985615321904, -1.799183236762, 0.995544202647], ['directory', 14, 0.013170272813, 0.326434619003, 0.339604891816, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 7570.174946745045, -6.298689540581, 0.99916865156, 7.130108236106, 0.000782143646, 1.000109707935, 7973.826589057337, -6.431845786956, 0.999194030389, 403.651642312291, -0.133156246375, 0.99967022967, 7.120073884529, -0.007370740387, 0.998965864938, 7468.957504870423, -107.516131415204, 0.985809211966, 7.121980462222, -0.007345630239, 0.998969659945, 7869.614888445627, -110.643546398665, 0.986135342946, 400.657383575204, -3.127414983462, 0.992254748087], ['encoding', 4, 0.003762935089, 0.34148635936, 0.34524929445, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.774795746439, 0.995015851169, 401.985615321908, -1.799183236758, 0.995544202647], ['entry', 7, 0.006585136406, 0.34524929445, 0.351834430856, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273313, -7.48629357098, 0.999061898354, 403.652737651165, -0.132060907501, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238186, -62.984725606107, 0.992107432846, 401.591610523195, -2.193188035471, 0.994568423469], ['events', 3, 0.002822201317, 0.353715898401, 0.356538099718, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529199, -31.399756315093, 0.99606532087, 402.113904391379, -1.670894167287, 0.995861919088], ['exc', 3, 0.002822201317, 0.356538099718, 0.359360301035, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529194, -31.399756315099, 0.99606532087, 402.113904391374, -1.670894167292, 0.995861919088], ['failed', 3, 0.002822201317, 0.362182502352, 0.365004703669, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.39362965006, -8.864805194233, 0.998889158131, 403.661047975823, -0.123750582843, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['fieldnames', 4, 0.003762935089, 0.365945437441, 0.369708372531, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.48363909785, -39.774795746443, 0.995015851169, 401.985615321904, -1.799183236762, 0.995544202647], ['final', 3, 0.002822201317, 0.370649106303, 0.37347130762, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529199, -31.399756315093, 0.99606532087, 402.113904391379, -1.670894167287, 0.995861919088], ['final_outside_box', 4, 0.003762935089, 0.37347130762, 0.377234242709, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097849, -39.774795746443, 0.995015851169, 401.985615321903, -1.799183236762, 0.995544202647], ['float', 20, 0.018814675447, 0.380997177799, 0.399811853246, 5.731997786644, 0.074752927654, 0.015131043971, 7.128724701803, 0.001280076887, 1.000179598293, 7570.705633314392, -5.768002971235, 0.999238695566, 7.130607940974, 0.001281848513, 1.000179799394, 7974.357103774035, -5.901331070258, 0.999260508777, 403.651470459643, -0.133328099023, 0.999669804065, 7.126800514539, -0.000644110377, 0.99990962955, 7433.252936663925, -143.220699621702, 0.981096654394, 7.12871806008, -0.00060803238, 0.999914713905, 7833.102397193867, -147.156037650426, 0.981559990964, 399.849460529942, -3.935338028724, 0.990253872749], ['frozen', 8, 0.007525870179, 0.399811853246, 0.407337723424, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 7569.32620971767, -7.147426567956, 0.99905662886, 7.129309048698, -1.7043762e-05, 0.999997609345, 7972.978592150777, -7.279842693515, 0.999087768554, 403.652382433107, -0.132416125559, 0.999672062628, 7.117103515081, -0.010341109835, 0.99854911397, 7508.54420841031, -67.929427875317, 0.991034162971, 7.118999249678, -0.010326842783, 0.998551498045, 7910.003180295803, -70.25525454849, 0.991196368498, 401.458971885493, -2.325826673173, 0.994239935031], ['frozen_rows', 3, 0.002822201317, 0.407337723424, 0.410159924741, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['get', 10, 0.009407337723, 0.412041392286, 0.421448730009, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 7569.667650107966, -6.805986177661, 0.999101694732, 7.129630555657, 0.000304463197, 1.000042705747, 7973.319629068614, -6.938805775679, 0.999130503626, 403.651978960648, -0.132819598018, 0.999671063402, 7.117563894973, -0.009880729943, 0.99861370653, 7494.794781407015, -81.678854878612, 0.989219410137, 7.119463230206, -0.009862862255, 0.998616578604, 7895.987471818889, -84.270963025403, 0.989440070931, 401.192690411875, -2.592108146791, 0.993580471191], ['help', 4, 0.003762935089, 0.423330197554, 0.427093132643, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.77479574644, 0.995015851169, 401.985615321907, -1.799183236759, 0.995544202647], ['i', 13, 0.01222953904, 0.427093132643, 0.439322671684, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 7570.063860499253, -6.409775786374, 0.999153989561, 7.130003635122, 0.000677542661, 1.000095036004, 7973.715557744948, -6.542877099344, 0.999180117141, 403.651697245696, -0.13310131297, 0.999670365716, 7.119274698795, -0.008169926121, 0.998853736991, 7475.238433735054, -101.235202550572, 0.986638216219, 7.1211794607, -0.008146631761, 0.998857306896, 7876.029925944912, -104.22850889938, 0.986939206324, 400.791492209858, -2.993306348808, 0.99258687707], ['int', 29, 0.027281279398, 0.442144873001, 0.469426152399, 5.195944886404, 0.098255015901, 0.019888197193, 7.129240306227, 0.001795681311, 1.000251939006, 7571.253205213159, -5.220431072467, 0.999310968226, 7.131123545398, 0.001797452938, 1.000252121016, 7974.904591569335, -5.353843274957, 0.999329114048, 403.651386356176, -0.13341220249, 0.999669595777, 7.141710869809, 0.014266244893, 1.002001593228, 7384.529039382403, -191.944596903223, 0.974665707806, 7.143645105786, 0.014319013325, 1.002008466598, 7783.157246827952, -197.101188016341, 0.975301402877, 398.628207445548, -5.156591113117, 0.987229357986], ['isinstance', 5, 0.004703668862, 0.472248353716, 0.476952022578, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556613, -8.016808287679, 0.998995419966, 403.654291910104, -0.130506648562, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842433, -47.78602300186, 0.99401197049, 401.855248133294, -1.929550425371, 0.995221339604], ['isolated', 5, 0.004703668862, 0.476952022578, 0.481655691439, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556617, -8.016808287675, 0.998995419966, 403.654291910108, -0.130506648558, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842434, -47.786023001859, 0.99401197049, 401.855248133295, -1.929550425371, 0.995221339604], ['join', 6, 0.005644402634, 0.481655691439, 0.487300094073, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173807, -7.727301670486, 0.999031697816, 403.653304471844, -0.131494086821, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371046, -55.506500473247, 0.993044523442, 401.723773067161, -2.061025491505, 0.994895732829], ['json', 5, 0.004703668862, 0.487300094073, 0.492003762935, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556613, -8.016808287679, 0.998995419966, 403.654291910104, -0.130506648562, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842426, -47.786023001866, 0.99401197049, 401.855248133288, -1.929550425378, 0.995221339604], ['key', 4, 0.003762935089, 0.492003762935, 0.495766698024, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097849, -39.774795746443, 0.995015851169, 401.985615321903, -1.799183236762, 0.995544202647], ['len', 9, 0.008466603951, 0.497648165569, 0.50611476952, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.159164396419, -7.099270447873, 0.999110395922, 403.652145211366, -0.1326533473, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987941, -77.343964856352, 0.990308087703, 401.325974931275, -2.458823627391, 0.993910559198], ['lengths', 4, 0.003762935089, 0.50611476952, 0.50987770461, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.48363909785, -39.774795746443, 0.995015851169, 401.985615321904, -1.799183236762, 0.995544202647], ['lines', 8, 0.007525870179, 0.50987770461, 0.517403574788, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 7569.32620971767, -7.147426567956, 0.99905662886, 7.129309048698, -1.7043762e-05, 0.999997609345, 7972.978592150776, -7.279842693517, 0.999087768554, 403.652382433105, -0.132416125561, 0.999672062628, 7.117103515081, -0.010341109835, 0.99854911397, 7508.54420841031, -67.929427875317, 0.991034162971, 7.118999249678, -0.010326842783, 0.998551498045, 7910.003180295805, -70.255254548488, 0.991196368498, 401.458971885495, -2.325826673171, 0.994239935031], ['list', 12, 0.011288805268, 0.517403574788, 0.528692380056, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 7569.943496375716, -6.530139909911, 0.999138102998, 7.129890297906, 0.000564205445, 1.000079138678, 7973.595263511227, -6.663171333065, 0.999165043164, 403.651767135511, -0.133031423155, 0.999670538803, 7.118584036956, -0.00886058796, 0.998756835244, 7481.631822840965, -94.841813444661, 0.987482063821, 7.120486986528, -0.008839105933, 0.998760176513, 7882.557246552778, -97.701188291515, 0.987757139811, 400.925423711812, -2.859374846854, 0.992918567373], ['main', 7, 0.006585136406, 0.529633113829, 0.536218250235, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273316, -7.486293570976, 0.999061898354, 403.652737651169, -0.132060907497, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238186, -62.984725606107, 0.992107432846, 401.591610523195, -2.193188035471, 0.994568423469], ['max', 5, 0.004703668862, 0.539040451552, 0.543744120414, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842431, -47.786023001861, 0.99401197049, 401.855248133293, -1.929550425373, 0.995221339604], ['max_saturation_pct', 6, 0.005644402634, 0.543744120414, 0.549388523048, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173806, -7.727301670487, 0.999031697816, 403.653304471844, -0.131494086822, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.75193437105, -55.506500473242, 0.993044523442, 401.723773067166, -2.0610254915, 0.994895732829], ['missed', 7, 0.006585136406, 0.55032925682, 0.556914393227, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238189, -62.984725606104, 0.992107432846, 401.591610523197, -2.193188035469, 0.994568423469], ['missed_pick', 7, 0.006585136406, 0.556914393227, 0.563499529633, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238177, -62.984725606116, 0.992107432846, 401.591610523185, -2.19318803548, 0.994568423469], ['missing', 3, 0.002822201317, 0.563499529633, 0.56632173095, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529201, -31.399756315092, 0.99606532087, 402.113904391381, -1.670894167285, 0.995861919088], ['missing_events', 3, 0.002822201317, 0.56632173095, 0.569143932267, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529197, -31.399756315095, 0.99606532087, 402.113904391377, -1.670894167289, 0.995861919088], ['name', 6, 0.005644402634, 0.569143932267, 0.574788334901, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173807, -7.727301670486, 0.999031697816, 403.653304471844, -0.131494086821, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371048, -55.506500473244, 0.993044523442, 401.723773067164, -2.061025491502, 0.994895732829], ['ok', 5, 0.004703668862, 0.577610536218, 0.58231420508, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556617, -8.016808287675, 0.998995419966, 403.654291910108, -0.130506648558, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842427, -47.786023001865, 0.99401197049, 401.855248133289, -1.929550425377, 0.995221339604], ['outcome', 9, 0.008466603951, 0.583254938852, 0.591721542803, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.159164396426, -7.099270447867, 0.999110395922, 403.652145211372, -0.132653347294, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987948, -77.343964856344, 0.990308087703, 401.325974931282, -2.458823627384, 0.993910559198], ['parser', 12, 0.011288805268, 0.596425211665, 0.607714016933, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 7569.943496375716, -6.530139909911, 0.999138102998, 7.129890297906, 0.000564205445, 1.000079138678, 7973.595263511225, -6.663171333067, 0.999165043164, 403.65176713551, -0.133031423156, 0.999670538803, 7.118584036956, -0.00886058796, 0.998756835244, 7481.631822840965, -94.841813444661, 0.987482063821, 7.120486986528, -0.008839105933, 0.998760176513, 7882.557246552782, -97.70118829151, 0.987757139811, 400.925423711817, -2.859374846849, 0.992918567373], ['part', 3, 0.002822201317, 0.607714016933, 0.61053621825, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529195, -31.399756315097, 0.99606532087, 402.113904391375, -1.67089416729, 0.995861919088], ['path', 19, 0.017873941675, 0.61053621825, 0.628410159925, 5.805998368088, 0.071932094623, 0.01456006769, 7.12865317034, 0.001208545425, 1.000169562233, 7570.62966690154, -5.843969384086, 0.999228668948, 7.130536409512, 0.001210317051, 1.000169765983, 7974.2811549208, -5.977279923492, 0.999250991685, 403.65148801926, -0.133310539406, 0.999669847553, 7.125474049226, -0.001970575689, 0.999723522834, 7438.994907392449, -137.478728893178, 0.981854522896, 7.127389758039, -0.001936334422, 0.999728398674, 7838.979386303768, -141.279048540525, 0.982296431915, 399.984478911319, -3.800319647347, 0.990588254781], ['payload', 3, 0.002822201317, 0.628410159925, 0.631232361242, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650053, -8.864805194239, 0.998889158131, 403.661047975816, -0.123750582849, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529194, -31.399756315099, 0.99606532087, 402.113904391374, -1.670894167292, 0.995861919088], ['pose', 5, 0.004703668862, 0.631232361242, 0.635936030103, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556619, -8.016808287673, 0.998995419966, 403.654291910109, -0.130506648557, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842435, -47.786023001858, 0.99401197049, 401.855248133296, -1.92955042537, 0.995221339604], ['positive', 3, 0.002822201317, 0.635936030103, 0.638758231421, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650056, -8.864805194236, 0.998889158131, 403.661047975819, -0.123750582847, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529201, -31.399756315092, 0.99606532087, 402.113904391381, -1.670894167285, 0.995861919088], ['previous', 4, 0.003762935089, 0.638758231421, 0.64252116651, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097849, -39.774795746443, 0.995015851169, 401.985615321903, -1.799183236762, 0.995544202647], ['print', 5, 0.004703668862, 0.64252116651, 0.647224835372, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556613, -8.016808287679, 0.998995419966, 403.654291910104, -0.130506648562, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842431, -47.786023001861, 0.99401197049, 401.855248133293, -1.929550425373, 0.995221339604], ['r', 35, 0.032925682032, 0.648165569144, 0.681091251176, 4.924642864586, 0.1123918919, 0.022749699733, 7.129499871151, 0.002055246235, 1.000288356675, 7571.528863162634, -4.944773122992, 0.999347351636, 7.131383110323, 0.002057017862, 1.000288529075, 7975.180226011947, -5.078208832346, 0.999363653587, 403.651362849312, -0.133435709354, 0.999669537561, 7.154141406987, 0.026696782071, 1.003745631636, 7354.457366382443, -222.016269903183, 0.970696622128, 7.156086932279, 0.026760839818, 1.003753628249, 7752.265486369367, -227.992948474925, 0.971430380315, 397.808119986924, -5.976678571742, 0.985198356667], ['range', 5, 0.004703668862, 0.681091251176, 0.685794920038, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556617, -8.016808287675, 0.998995419966, 403.654291910108, -0.130506648558, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.47241184244, -47.786023001852, 0.99401197049, 401.855248133302, -1.929550425364, 0.995221339604], ['raw', 7, 0.006585136406, 0.685794920038, 0.692380056444, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238188, -62.984725606105, 0.992107432846, 401.591610523196, -2.19318803547, 0.994568423469], ['reader', 3, 0.002822201317, 0.693320790216, 0.696142991533, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529201, -31.399756315092, 0.99606532087, 402.113904391381, -1.670894167285, 0.995861919088], ['result', 11, 0.010348071496, 0.69896519285, 0.709313264346, 6.594494262894, 0.047300570236, 0.009574300707, 7.127883390799, 0.000438765883, 1.000061560055, 7569.81216102821, -6.661475257417, 0.999120768371, 7.12976662997, 0.000440537509, 1.000061792307, 7973.464018977949, -6.794415866343, 0.999148597013, 403.65185794974, -0.132940608926, 0.99967076371, 7.118010407565, -0.009434217351, 0.998676353469, 7488.146948758574, -88.326687527053, 0.988341979162, 7.11991154825, -0.009414544211, 0.998679462254, 7889.206112105356, -91.052322738937, 0.988590304001, 401.059163346782, -2.725635211884, 0.993249782504], ['results', 7, 0.006585136406, 0.709313264346, 0.715898400753, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273309, -7.486293570983, 0.999061898354, 403.652737651161, -0.132060907505, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238185, -62.984725606108, 0.992107432846, 401.591610523194, -2.193188035472, 0.994568423469], ['results_dir', 8, 0.007525870179, 0.715898400753, 0.723424270931, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 7569.32620971767, -7.147426567956, 0.99905662886, 7.129309048698, -1.7043762e-05, 0.999997609345, 7972.978592150776, -7.279842693517, 0.999087768554, 403.652382433105, -0.132416125561, 0.999672062628, 7.117103515081, -0.010341109835, 0.99854911397, 7508.54420841031, -67.929427875317, 0.991034162971, 7.118999249678, -0.010326842783, 0.998551498045, 7910.003180295808, -70.255254548484, 0.991196368498, 401.458971885499, -2.325826673167, 0.994239935031], ['row', 7, 0.006585136406, 0.723424270931, 0.730009407338, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.77214127331, -7.486293570983, 0.999061898354, 403.652737651162, -0.132060907504, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238192, -62.9847256061, 0.992107432846, 401.591610523201, -2.193188035465, 0.994568423469], ['row_number', 7, 0.006585136406, 0.730009407338, 0.736594543744, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.27370923819, -62.984725606102, 0.992107432846, 401.591610523199, -2.193188035467, 0.994568423469], ['rows', 9, 0.008466603951, 0.736594543744, 0.745061147695, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.15916439642, -7.099270447872, 0.999110395922, 403.652145211367, -0.132653347299, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987943, -77.343964856349, 0.990308087703, 401.325974931277, -2.458823627388, 0.993910559198], ['saturated', 4, 0.003762935089, 0.745061147695, 0.748824082785, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097849, -39.774795746443, 0.995015851169, 401.985615321903, -1.799183236762, 0.995544202647], ['saturated_rows', 5, 0.004703668862, 0.748824082785, 0.753527751646, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842436, -47.786023001857, 0.99401197049, 401.855248133297, -1.929550425369, 0.995221339604], ['saturation_bursts', 5, 0.004703668862, 0.753527751646, 0.758231420508, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842431, -47.786023001861, 0.99401197049, 401.855248133293, -1.929550425373, 0.995221339604], ['saturation_max_run', 5, 0.004703668862, 0.758231420508, 0.76293508937, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556613, -8.016808287679, 0.998995419966, 403.654291910104, -0.130506648562, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842426, -47.786023001866, 0.99401197049, 401.855248133288, -1.929550425378, 0.995221339604], ['saturation_pct', 4, 0.003762935089, 0.76293508937, 0.766698024459, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097849, -39.774795746443, 0.995015851169, 401.985615321903, -1.799183236762, 0.995544202647], ['saturation_runs', 4, 0.003762935089, 0.766698024459, 0.770460959548, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.774795746439, 0.995015851169, 401.985615321908, -1.799183236758, 0.995544202647], ['seed', 14, 0.013170272813, 0.770460959548, 0.783631232361, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 7570.174946745045, -6.298689540581, 0.99916865156, 7.130108236106, 0.000782143646, 1.000109707935, 7973.826589057335, -6.431845786958, 0.999194030389, 403.651642312289, -0.133156246377, 0.99967022967, 7.120073884529, -0.007370740387, 0.998965864938, 7468.957504870423, -107.516131415204, 0.985809211966, 7.121980462222, -0.007345630239, 0.998969659945, 7869.614888445622, -110.643546398671, 0.986135342946, 400.657383575199, -3.127414983467, 0.992254748087], ['seeds', 4, 0.003762935089, 0.783631232361, 0.787394167451, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097846, -39.774795746446, 0.995015851169, 401.985615321901, -1.799183236765, 0.995544202647], ['self', 14, 0.013170272813, 0.787394167451, 0.800564440263, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 7570.174946745045, -6.298689540581, 0.99916865156, 7.130108236106, 0.000782143646, 1.000109707935, 7973.826589057335, -6.431845786958, 0.999194030389, 403.651642312289, -0.133156246377, 0.99967022967, 7.120073884529, -0.007370740387, 0.998965864938, 7468.957504870423, -107.516131415204, 0.985809211966, 7.121980462222, -0.007345630239, 0.998969659945, 7869.614888445626, -110.643546398666, 0.986135342946, 400.657383575203, -3.127414983463, 0.992254748087], ['self_test', 3, 0.002822201317, 0.800564440263, 0.80338664158, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650063, -8.864805194229, 0.998889158131, 403.661047975826, -0.123750582839, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529192, -31.399756315101, 0.99606532087, 402.113904391372, -1.670894167294, 0.995861919088], ['stale', 4, 0.003762935089, 0.80714957667, 0.810912511759, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477232, -8.379378367061, 0.998949986591, 403.656249807323, -0.128548751343, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.77479574644, 0.995015851169, 401.985615321907, -1.799183236759, 0.995544202647], ['stale_frozen_rows', 5, 0.004703668862, 0.810912511759, 0.815616180621, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842434, -47.786023001859, 0.99401197049, 401.855248133295, -1.929550425371, 0.995221339604], ['stale_gap_factor', 6, 0.005644402634, 0.815616180621, 0.821260583255, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173808, -7.727301670485, 0.999031697816, 403.653304471845, -0.131494086821, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371052, -55.506500473241, 0.993044523442, 401.723773067168, -2.061025491498, 0.994895732829], ['stale_gaps', 5, 0.004703668862, 0.821260583255, 0.825964252117, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 7568.58733464651, -7.886301639117, 0.998959106569, 7.12861330946, -0.000712783001, 0.999900020985, 7972.241626556612, -8.016808287681, 0.998995419966, 403.654291910102, -0.130506648564, 0.999676791576, 7.117785598969, -0.009659025947, 0.998644812208, 7530.617163709138, -45.856472576488, 0.9939475177, 7.119675958137, -0.009650134323, 0.998646417039, 7932.472411842436, -47.786023001857, 0.99401197049, 401.855248133297, -1.929550425369, 0.995221339604], ['stale_nonincreasing_t', 4, 0.003762935089, 0.825964252117, 0.829727187206, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097854, -39.774795746438, 0.995015851169, 401.985615321909, -1.799183236757, 0.995544202647], ['stale_rows', 4, 0.003762935089, 0.829727187206, 0.833490122295, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477226, -8.379378367066, 0.998949986591, 403.656249807317, -0.128548751349, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097848, -39.774795746444, 0.995015851169, 401.985615321903, -1.799183236763, 0.995544202647], ['str', 26, 0.024459078081, 0.83537158984, 0.859830667921, 5.35348616339, 0.090761617919, 0.018371428046, 7.129089192184, 0.001644567268, 1.000230737291, 7571.092722099373, -5.380914186254, 0.999289786457, 7.130972431355, 0.001646338895, 1.000230924897, 7974.744126897142, -5.51430794715, 0.999309006345, 403.65140479777, -0.133393760896, 0.999669641449, 7.136196183528, 0.008751558613, 1.00122786764, 7400.235442319046, -176.23819396658, 0.976738757049, 7.138124823837, 0.008798731376, 1.001234160321, 7799.271930058607, -180.986504785686, 0.977320721345, 399.03648773956, -4.748310819105, 0.98824049138], ['sum', 7, 0.006585136406, 0.861712135466, 0.868297271872, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238189, -62.984725606104, 0.992107432846, 401.591610523197, -2.193188035469, 0.994568423469], ['taus', 7, 0.006585136406, 0.873941674506, 0.880526810913, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273314, -7.486293570979, 0.999061898354, 403.652737651166, -0.1320609075, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238194, -62.984725606098, 0.992107432846, 401.591610523203, -2.193188035463, 0.994568423469], ['thresholds', 24, 0.022577610536, 0.881467544685, 0.904045155221, 5.46896338081, 0.085587128083, 0.017324038522, 7.128978219586, 0.00153359467, 1.000215167532, 7570.97486920007, -5.498767085556, 0.999274231344, 7.130861458757, 0.001535366297, 1.000215359247, 7974.626290406848, -5.632144437444, 0.999294240345, 403.651421206778, -0.133377351888, 0.999669682087, 7.132808162422, 0.005363537506, 1.000752519001, 7410.987680756844, -165.485955528782, 0.978157918384, 7.134733090238, 0.005406997777, 1.000758416393, 7810.295696057849, -169.962738786443, 0.978702100919, 399.308015301005, -4.476783257661, 0.988912947507], ['times', 10, 0.009407337723, 0.904045155221, 0.913452492944, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 7569.667650107966, -6.805986177661, 0.999101694732, 7.129630555657, 0.000304463197, 1.000042705747, 7973.319629068614, -6.938805775679, 0.999130503626, 403.651978960648, -0.132819598018, 0.999671063402, 7.117563894973, -0.009880729943, 0.99861370653, 7494.794781407015, -81.678854878612, 0.989219410137, 7.119463230206, -0.009862862255, 0.998616578604, 7895.987471818884, -84.270963025408, 0.989440070931, 401.192690411869, -2.592108146797, 0.993580471191], ['torque_cap', 6, 0.005644402634, 0.915333960489, 0.920978363123, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173808, -7.727301670484, 0.999031697816, 403.653304471846, -0.13149408682, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371052, -55.506500473241, 0.993044523442, 401.723773067168, -2.061025491498, 0.994895732829], ['triage', 31, 0.029162746943, 0.920978363123, 0.950141110066, 5.099729571144, 0.103086320216, 0.02086612114, 7.129332450024, 0.001887825108, 1.000264867033, 7571.35106192581, -5.122574359816, 0.999323884091, 7.131215689196, 0.001889596735, 1.000265045631, 7975.002438892732, -5.25599595156, 0.999341375221, 403.651376966922, -0.133421591744, 0.999669572524, 7.145656044028, 0.018211419112, 1.002555111975, 7374.317037436853, -202.156598848774, 0.973317850948, 7.147594028524, 0.018267936063, 1.002562365058, 7772.67240351319, -207.586031331102, 0.973987555287, 398.355366076337, -5.429432482329, 0.986553648127], ['triage_seed', 3, 0.002822201317, 0.953904045155, 0.956726246472, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650055, -8.864805194237, 0.998889158131, 403.661047975818, -0.123750582848, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529193, -31.3997563151, 0.99606532087, 402.113904391373, -1.670894167293, 0.995861919088], ['tuple', 4, 0.003762935089, 0.956726246472, 0.960489181562, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477232, -8.379378367061, 0.998949986591, 403.656249807323, -0.128548751343, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097848, -39.774795746444, 0.995015851169, 401.985615321903, -1.799183236763, 0.995544202647], ['type', 6, 0.005644402634, 0.960489181562, 0.966133584196, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 7568.877828701962, -7.595807583664, 0.99899744816, 7.128886844352, -0.000439248108, 0.999938388551, 7972.531133173806, -7.727301670487, 0.999031697816, 403.653304471844, -0.131494086822, 0.999674346119, 7.117339793097, -0.010104831819, 0.998582264423, 7523.028161303884, -53.445474981742, 0.992945864059, 7.119231940685, -0.010094151776, 0.998584136615, 7924.751934371051, -55.506500473241, 0.993044523442, 401.723773067167, -2.061025491499, 0.994895732829], ['unsorted', 3, 0.002822201317, 0.966133584196, 0.968955785513, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 7567.732581674237, -8.74105461139, 0.99884628984, 7.12780845732, -0.00151763514, 0.999787127827, 7971.393629650058, -8.864805194235, 0.998889158131, 403.661047975821, -0.123750582845, 0.999693523423, 7.119570541639, -0.007874083276, 0.998895244552, 7546.74477413782, -29.728862147806, 0.996076161078, 7.121457334092, -0.007868758368, 0.998896283005, 7948.858678529197, -31.399756315095, 0.99606532087, 402.113904391377, -1.670894167289, 0.995861919088], ['v', 4, 0.003762935089, 0.968955785513, 0.972718720602, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477228, -8.379378367064, 0.998949986591, 403.656249807319, -0.128548751347, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097853, -39.774795746439, 0.995015851169, 401.985615321908, -1.799183236758, 0.995544202647], ['value', 7, 0.006585136406, 0.974600188147, 0.981185324553, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 7569.119403622148, -7.354232663479, 0.999029333036, 7.129114316028, -0.000211776432, 0.999970295028, 7972.772141273312, -7.486293570981, 0.999061898354, 403.652737651164, -0.132060907502, 0.99967294235, 7.117123199541, -0.010321425375, 0.998551875754, 7515.682098714991, -60.791537570635, 0.991976275443, 7.119017138935, -0.010308953526, 0.998554007294, 7917.273709238192, -62.9847256061, 0.992107432846, 401.591610523201, -2.193188035465, 0.994568423469], ['verified', 9, 0.008466603951, 0.98400752587, 0.992474129821, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 7569.507019185054, -6.966617100573, 0.999080493454, 7.129479302434, 0.000153209974, 1.000021490106, 7973.15916439642, -7.099270447872, 0.999110395922, 403.652145211367, -0.132653347299, 0.999671475133, 7.117256636676, -0.01018798824, 0.998570597349, 7501.588495056666, -74.88514122896, 0.990116095584, 7.119154169883, -0.010171922578, 0.998573228038, 7902.914469987952, -77.343964856341, 0.990308087703, 401.325974931286, -2.45882362738, 0.993910559198], ['warn_only', 4, 0.003762935089, 0.992474129821, 0.996237064911, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 7568.222806669909, -8.250829615718, 0.998910993424, 7.128270062778, -0.001056029683, 0.999851875245, 7971.879056477233, -8.379378367059, 0.998949986591, 403.656249807324, -0.128548751341, 0.999681640439, 7.118506160317, -0.008938464599, 0.998745908938, 7538.498023775946, -37.975612509681, 0.994987692912, 7.120394734444, -0.008931358017, 0.998747236709, 7940.483639097848, -39.774795746444, 0.995015851169, 401.985615321903, -1.799183236763, 0.995544202647]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-60.664845892433, -45.856472576488, -222.016269903183, -29.728862147806], [-7.629263838649, -7.886301639117, -8.74105461139, -4.944773122992]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], [], [], []])
        self.assertEqual(self.band_counts, [129, 0, 0, 0, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, -222.016269903183, -4.944773122992], ['triage', 31, 5.099729571144, -202.156598848774, -5.122574359816], ['int', 29, 5.195944886404, -191.944596903223, -5.220431072467], ['str', 26, 5.35348616339, -176.23819396658, -5.380914186254], ['thresholds', 24, 5.46896338081, -165.485955528782, -5.498767085556], ['anomalies', 22, 5.594494262894, -154.487434672851, -5.627112381887], ['float', 20, 5.731997786644, -143.220699621702, -5.768002971235], ['path', 19, 5.805998368088, -137.478728893178, -5.843969384086], ['DataError', 16, 6.053925881531, -119.771335971009, -6.099301047681], ['append', 15, 6.147035285923, -113.69254752219, -6.195552088233]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['TORQUE_COLUMNS', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['_runs', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['bad', 3, 8.46896338081, -29.728862147806, -8.74105461139], ['beside_script', 3, 8.46896338081, -29.728862147806, -8.74105461139]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-arithmetic-coding" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

