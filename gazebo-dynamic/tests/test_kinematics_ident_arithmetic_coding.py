"""Identifier-arithmetic-coding parity for kinematics.py (Issue #6440, static, no sim).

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


class TestKinematicsIdentArithmeticCoding(unittest.TestCase):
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
        self.assertEqual(self.seq[:10], ['Rb', 'Rp', 'L1', 'L2', 'ZB', 'PHIS', 'deg2rad', 'np', 'ik', 'p'])
        self.assertEqual(self.seq[-10:], ['u', 'print', 'i', 'round', 'norm', 'linalg', 'np', 'e', 'i', 'A'])

    def test_indices(self):
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, [['np', 26, 0.129353233831, 0.567164179104, 0.696517412935, 0.129353233831, 0.63184079602, 2.950611973038, 76.715911298984], ['p', 15, 0.074626865672, 0.696517412935, 0.771144278607, 0.074626865672, 0.733830845771, 3.74416109557, 56.162416433556], ['array', 9, 0.044776119403, 0.203980099502, 0.248756218905, 0.044776119403, 0.226368159204, 4.481126689737, 40.33014020763], ['phi', 8, 0.039800995025, 0.786069651741, 0.825870646766, 0.039800995025, 0.805970149254, 4.651051691179, 37.208413529431], ['u', 7, 0.034825870647, 0.955223880597, 0.990049751244, 0.034825870647, 0.97263681592, 4.843696769121, 33.905877383849], ['qs', 6, 0.029850746269, 0.845771144279, 0.875621890547, 0.029850746269, 0.860696517413, 5.066089190458, 30.396535142747], ['ValueError', 5, 0.024875621891, 0.119402985075, 0.144278606965, 0.024875621891, 0.13184079602, 5.329123596292, 26.645617981458], ['du', 5, 0.024875621891, 0.363184079602, 0.388059701493, 0.024875621891, 0.375621890547, 5.329123596292, 26.645617981458], ['dz', 5, 0.024875621891, 0.388059701493, 0.412935323383, 0.024875621891, 0.400497512438, 5.329123596292, 26.645617981458], ['h2', 5, 0.024875621891, 0.467661691542, 0.492537313433, 0.024875621891, 0.480099502488, 5.329123596292, 26.645617981458]], [['__name__', 1, 0.004975124378, 0.154228855721, 0.1592039801, 0.004975124378, 0.15671641791, 7.651051691179, 7.651051691179], ['abs', 1, 0.004975124378, 0.174129353234, 0.179104477612, 0.004975124378, 0.176616915423, 7.651051691179, 7.651051691179], ['arctan2', 1, 0.004975124378, 0.199004975124, 0.203980099502, 0.004975124378, 0.201492537313, 7.651051691179, 7.651051691179], ['asarray', 1, 0.004975124378, 0.248756218905, 0.253731343284, 0.004975124378, 0.251243781095, 7.651051691179, 7.651051691179], ['deg2rad', 1, 0.004975124378, 0.34328358209, 0.348258706468, 0.004975124378, 0.345771144279, 7.651051691179, 7.651051691179], ['enumerate', 1, 0.004975124378, 0.44776119403, 0.452736318408, 0.004975124378, 0.450248756219, 7.651051691179, 7.651051691179], ['float', 1, 0.004975124378, 0.452736318408, 0.457711442786, 0.004975124378, 0.455223880597, 7.651051691179, 7.651051691179], ['key', 1, 0.004975124378, 0.52736318408, 0.532338308458, 0.004975124378, 0.529850746269, 7.651051691179, 7.651051691179], ['linalg', 1, 0.004975124378, 0.532338308458, 0.537313432836, 0.004975124378, 0.534825870647, 7.651051691179, 7.651051691179], ['norm', 1, 0.004975124378, 0.562189054726, 0.567164179104, 0.004975124378, 0.564676616915, 7.651051691179, 7.651051691179]], 1075.984498944821, 5.353156711168, -1075.984498944821, -323.903609051871, -5.353156711168, -1.611460741552, [1075.984498944821, 5.353156711168, 0.0, 1.0, 1.0], [1077.984498944821, 5.363106959924, 0.009950248756, 0.998144685752, 1.001858762837], [1077.0, 5.358208955224, 0.005052244056, 0.999057102084, 1.000943787811], 5.383084577114, 1082, 5.845771144279, 1175, 6, 1206, 1608, [['ideal', 'huffman', -6.015501055179, 0.994440387195, 6.015501055179], ['ideal', 'shannon', -99.015501055179, 0.915731488464, 99.015501055179], ['ideal', 'fixed', -130.015501055179, 0.892192785195, 130.015501055179], ['ideal', 'bytes8', -532.015501055179, 0.669144588896, 532.015501055179], ['terminated', 'huffman', -4.015501055179, 0.99628881603, 4.015501055179], ['terminated', 'shannon', -97.015501055179, 0.917433616123, 97.015501055179], ['terminated', 'fixed', -128.015501055179, 0.893851159987, 128.015501055179], ['terminated', 'bytes8', -530.015501055179, 0.670388369991, 530.015501055179], ['integer', 'huffman', -5.0, 0.995378927911, 5.0], ['integer', 'shannon', -98.0, 0.916595744681, 98.0], ['integer', 'fixed', -129.0, 0.893034825871, 129.0], ['integer', 'bytes8', -531.0, 0.669776119403, 531.0]], 4.060443010546], [[[1, 0.07960199005, 0.089552238806, 0.084577114428, -6.651051691179, -2.002166061757, 6.651051691179, 6.651051691179, 8.651051691179, '000101011'], [2, 0.080493057103, 0.080641568278, 0.08056731269, -12.717140881637, -3.828240864457, 12.717140881637, 6.358570440818, 7.358570440818, '000101001010000'], [4, 0.080496130179, 0.08049617429, 0.080496152234, -24.434281763273, -7.355451733251, 24.434281763273, 6.108570440818, 6.608570440818, '000101001001101101100101010'], [8, 0.080496136573, 0.080496136573, 0.080496136573, -47.753086309127, -14.375111364578, 47.753086309127, 5.969135788641, 6.219135788641, '00010100100110110110010100010010000010011001010110'], [16, 0.080496136573, 0.080496136573, 0.080496136573, -91.540388333592, -27.55640270314, 91.540388333592, 5.721274270849, 5.846274270849, '0001010010011011011001010001001000001001100101011001010010110110'], [32, 0.080496136573, 0.080496136573, 0.080496136573, -167.496166429934, -50.421370254136, 167.496166429934, 5.234255200935, 5.296755200935, '0001010010011011011001010001001000001001100101011001010010110110'], [64, 0.080496136573, 0.080496136573, 0.080496136573, -326.304745680045, -98.227516177201, 326.304745680045, 5.098511651251, 5.129761651251, '0001010010011011011001010001001000001001100101011001010010110110'], [128, 0.080496136573, 0.080496136573, 0.080496136573, -684.404920748328, -206.026410325277, 684.404920748328, 5.346913443346, 5.362538443346, '0001010010011011011001010001001000001001100101011001010010110110']], [['freq-desc', 64, 0.796961784251, 0.796961784251, -326.304745680045, 326.304745680045, 0.716465647677, 0.716465647677, 0.0], ['first-occurrence', 64, 0.000102836756, 0.000102836756, -326.304745680045, 326.304745680045, -0.080393299817, -0.080393299817, 0.0]], [[16, 0.080490112305, 0.080505371094, -16.0, -310.304745680045], [32, 0.080496136565, 0.080496136798, -32.0, -294.304745680045]]], [['laplace', 5.37391440951, 1080.156796311573, 1082.156796311573, 0.020757698342, 0.020757698342, 1.003877655645, 4.172297366752, 0.0], ['jeffreys', 5.360029303033, 1077.365889909621, 1079.365889909621, 0.006872591865, 0.006872591865, 1.001283839094, 1.3813909648, 0.0], ['perks', 5.35316819309, 1075.986806811127, 1077.986806811127, 1.1481922e-05, 1.1481922e-05, 1.000002144888, 0.002307866306, 0.0], ['wolpert-wolf', 5.353340919839, 1076.021524887557, 1078.021524887557, 0.00018420867, 0.00018420867, 1.000034411223, 0.037025942736, 0.0], ['jelinek-mercer', 5.357542967205, 1076.86613640812, 1078.86613640812, 0.004386256036, 0.004386256036, 1.000819377476, 0.881637463298, 0.0], ['kneser-ney', 5.353156711168, 1075.984498944821, 1077.984498944821, 0.0, 0.0, 1.0, 0.0, 0.0], ['modified-kneser-ney', 5.440329097264, 1093.506148550007, 1095.506148550007, 0.087172386095, 0.087172386095, 1.016284295566, 17.521649605185, 0.0], ['witten-bell-seen', 5.436814640215, 1092.79974268325, 1094.79974268325, 0.083657929047, 0.083657929047, 1.015627775079, 16.815243738429, 0.056338028169], ['simple-good-turing', 5.451947750784, 1095.841497907569, 1097.841497907569, 0.098791039616, 0.098791039616, 1.018454725865, 19.856998962747, 0.059701492537], ['stupid-backoff', 5.520139291042, 1109.547997499438, 1111.547997499438, 0.166982579874, 0.166982579874, 1.031193291899, 33.563498554616, 0.0], ['katz-backoff', 5.462175644222, 1097.897304488585, 1099.897304488585, 0.109018933054, 0.109018933054, 1.020365354301, 21.912805543764, 0.0], ['uniform', 5.857980995128, 1177.454180020642, 1179.454180020642, 0.504824283959, 0.504824283959, 1.094304036141, 101.469681075821, 0.0], ['hapax-merged', 5.353156711168, 1075.984498944821, 1077.984498944821, 0.0, 0.0, 1.0, 0.0, 0.0], ['hapax-removed-floor-renorm', 5.621284059161, 1129.878095891336, 1131.878095891336, 0.268127347993, 0.268127347993, 1.050087707583, 53.893596946514, 0.0], ['cap-2', 5.760141210678, 1157.78838334636, 1159.78838334636, 0.40698449951, 0.40698449951, 1.07602701013, 81.803884401538, 0.0], ['cap-5', 5.539697201148, 1113.479137430721, 1115.479137430721, 0.18654048998, 0.18654048998, 1.034846820305, 37.4946384859, 0.0], ['cap-10', 5.415926970625, 1088.601321095536, 1090.601321095536, 0.062770259456, 0.062770259456, 1.011725840068, 12.616822150714, 0.0], ['floor-2', 5.377113147678, 1080.79974268325, 1082.79974268325, 0.02395643651, 0.02395643651, 1.004475198056, 4.815243738429, 0.0], ['laplace-N-half', 4.665445151963, 937.754475544597, 939.754475544597, -0.687711559205, -0.687711559205, 0.871531584762, -138.230023400225, 0.0], ['jeffreys-N-half', 4.531347539775, 910.800855494799, 912.800855494799, -0.821809171393, -0.821809171393, 0.846481391124, -165.183643450023, 0.0], ['laplace-N-double', 6.202596172768, 1246.721830726395, 1248.721830726395, 0.8494394616, 0.8494394616, 1.158680103616, 170.737331781574, 0.0], ['jeffreys-N-double', 6.266083311178, 1259.48274554671, 1261.48274554671, 0.912926600009, 0.912926600009, 1.170539860734, 183.498246601889, 0.0], ['V=V1-evenness-only', 1.493225301545, 0.579402481768, 0.0, 0.579402481768, 0.579402481768, 1.634042474349, 0.579402481768, 0.0], ['V=V-V1-evenness-only', 0.96914939196, 0.055326572183, 0.0, 0.055326572183, 0.055326572183, 1.060544091246, 0.055326572183, 0.0]], [[[0.1, 1253.621919428203, 6.23692497228, 177.637420483382, 0.883768261111, 1.165092917842, 5.378769663103, 0.126208897485, 0.0, 0.0], [0.5, 1172.826640297512, 5.83495840944, 96.842141352691, 0.481801698272, 1.090003286709, 5.462799530183, 0.115217391304, -80.795279130691, 0.935550521351], [1.0, 1153.687486857078, 5.739738740582, 77.702987912257, 0.386582029414, 1.072215713134, 5.538631878696, 0.104247104247, -19.139153440434, 0.983681174367], [2.0, 1145.043880867345, 5.696735725708, 69.059381922524, 0.34357901454, 1.064182506337, 5.635168874563, 0.08832807571, -8.643605989733, 0.992507844552], [0.01724137931, 1378.695061012713, 6.859179408023, 302.710562067892, 1.506022696855, 1.281333571594, 5.357730752, 0.12879822465, 233.651180145368, 1.204054345907]], [[1, 5.857980995128, 5.857980995128, -0.793070696051, -0.793070696051], [2, 11.764871590736, 5.882435795368, -0.952269290901, -0.47613464545], [4, 23.719067901123, 5.929766975281, -0.71521386215, -0.178803465538], [8, 48.150132880119, 6.018766610015, 0.397046570992, 0.049630821374], [16, 93.358556777348, 5.834909798584, 1.818168443756, 0.113635527735], [32, 181.375999461462, 5.667999983171, 13.879833031528, 0.433744782235], [64, 350.269816952212, 5.472965889878, 23.965071272167, 0.374454238628], [128, 735.756625330849, 5.748098635397, 51.351704582521, 0.401185192051]]], [['V1+1-add-hapax', 5.371692220464, 0.018535509296, 1.003462538143, 5.371692220464, 0.018535509296, 5.381593210563, 0.018486250638, 1.003446929322, 98.092623364483, 1.250482011792, 1.012912581179], ['max(V1-1,0)-remove-hapax', 5.334471734864, -0.018684976304, 0.996509540573, 5.334471734864, -0.018684976304, 5.344471734864, -0.01863522506, 0.996525293044, 95.585971300665, -1.256170052026, 0.987028683645]], [5.383084577114, 0.029927865946, 5.845771144279, 6, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.859052733718, -0.402273528275, -0.788180274064, -0.330978607168, -0.393707766283, -0.481801698272, -0.342253751763, -0.704443185575, -0.268684897112, -0.665150766202, -0.447154809309, -0.540132073479, -0.649062280567, -0.262990386344, -0.277240461131, -0.293776299129, -0.202588096861, -0.289756956134, -0.164367818439, -0.210349465902, -1.113113594582, 0.852774831723, 0.931058029887, 0.864921012498, 0.943276612455, 0.932526037264, 0.917428426312, 0.941344268845, 0.879271944006, 0.953952560026, 0.886005911349, 0.923366238809, 0.907431718347, 0.888763169328, 0.954928489993, 0.952486300385, 0.949652374787, 0.96528028434, 0.950341213116, 0.971830507279, 0.963950134493, 0.809233671181, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -8.60230965827, -4.028252657514, -7.892613011879, -3.314325602342, -3.942477554052, -4.824625124557, -3.427231692315, -7.054093632585, -2.690534113607, -6.660630524439, -4.47768103619, -5.40872890575, -6.499525006776, -2.633510902975, -2.776207097472, -2.941792274416, -2.028659561717, -2.901543717243, -1.645932568016, -2.106379703036, -11.146402833712, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 21.34182921894, 20.724182160117, 28.782127726403, 24.901132701527, 24.224712660654, 20.52436890148, 21.17280020083, 71.309914325323, 33.806203116647, 28.84182921894, 28.84182921894, -30.410155913316, -37.06716620908, -40.869613567129, 1.51853201476, 1.503525345438, 1.699305318487, 1.605010675377, 1.588576027577, 1.498670580154, 1.514425199153, 2.732582205965, 1.821372827682, 1.700755856531, 1.700755856531, 0.261139274749, 0.099397142641, 0.007010933879], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.085328943293, 0.085328943293, 7.651051691179], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.197803643386, 0.283132586678, 6.651051691179], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.253696975968, 0.536829562646, 6.066089190458], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.084031718996, 0.620861281642, 5.651051691179], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.123819711193, 0.744680992834, 5.329123596292], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028249974951, 0.772930967785, 5.066089190458], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031511492421, 0.804442460206, 4.843696769121], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.034580808149, 0.839023268356, 4.651051691179], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.037482082918, 0.876505351273, 4.481126689737], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.876505351273, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.123494648727, 1.0, 3.347386534304]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.0, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 1070.139459470638, -5.845039474183, 0.994567728922, 5.360697297353, -0.002409662571, 0.999550696529, 1166.794791431473, -6.03184886604, 0.994856998759, 96.655331960834, -0.186809391857, 0.998070990694, 5.31810821041, -0.035048500758, 0.993452741504, 1047.667317450763, -28.317181494059, 0.973682537693, 5.328260494674, -0.034846465251, 0.993502560081, 1142.724490192744, -30.102150104768, 0.974333674671, 95.057172741981, -1.78496861071, 0.98156826578], ['L1', 4, 0.019900497512, 0.019900497512, 0.039800995025, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 1070.139459470638, -5.845039474183, 0.994567728922, 5.360697297353, -0.002409662571, 0.999550696529, 1166.794791431473, -6.03184886604, 0.994856998759, 96.655331960834, -0.186809391857, 0.998070990694, 5.31810821041, -0.035048500758, 0.993452741504, 1047.667317450763, -28.317181494059, 0.973682537693, 5.328260494674, -0.034846465251, 0.993502560081, 1142.724490192744, -30.102150104768, 0.974333674671, 95.057172741982, -1.784968610709, 0.98156826578], ['L2', 3, 0.014925373134, 0.039800995025, 0.054726368159, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['PHIS', 3, 0.014925373134, 0.064676616915, 0.07960199005, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['Rp', 3, 0.014925373134, 0.089552238806, 0.10447761194, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604303, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893941, -24.092521403571, 0.979457730089, 95.243511598158, -1.598629754533, 0.983492416295], ['S', 3, 0.014925373134, 0.10447761194, 0.119402985075, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604303, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['ValueError', 5, 0.024875621891, 0.119402985075, 0.144278606965, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 1070.503987447239, -5.480511497583, 0.99490651445, 5.362519937236, -0.000587022688, 0.999890544288, 1167.157361510858, -5.669278786655, 0.99516614085, 96.653374063619, -0.188767289072, 0.998050773285, 5.31742795377, -0.035728757398, 0.99332566571, 1042.215878938875, -33.768620005947, 0.968616072035, 5.327632035402, -0.035474924522, 0.993385378142, 1137.083843559445, -35.742796738067, 0.969524228467, 94.867964620571, -1.97417673212, 0.979614486994], ['a', 3, 0.014925373134, 0.1592039801, 0.174129353234, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['array', 9, 0.044776119403, 0.203980099502, 0.248756218905, 4.481126689737, 0.139078223764, 0.037482082918, 5.357118359929, 0.003961648761, 1.000740058432, 1071.423671985783, -4.560826959039, 0.995761252171, 5.367118359929, 0.004011400004, 1.000747961962, 1168.074899350665, -4.751740946847, 0.995948471169, 96.651227364883, -0.190913987808, 0.998028606295, 5.327943927965, -0.025212783203, 0.995290109264, 1022.965234169299, -53.019264775522, 0.950724880491, 5.338360594632, -0.024746365293, 0.995385815447, 1117.060478051933, -55.766162245579, 0.952451487433, 94.095243882633, -2.746897470058, 0.971635308434], ['b', 3, 0.014925373134, 0.253731343284, 0.268656716418, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['base', 3, 0.014925373134, 0.268656716418, 0.283582089552, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['c', 3, 0.014925373134, 0.283582089552, 0.298507462687, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893941, -24.092521403571, 0.979457730089, 95.243511598158, -1.598629754533, 0.983492416295], ['cos', 3, 0.014925373134, 0.308457711443, 0.323383084577, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604303, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['d', 4, 0.019900497512, 0.323383084577, 0.34328358209, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 1070.139459470638, -5.845039474183, 0.994567728922, 5.360697297353, -0.002409662571, 0.999550696529, 1166.794791431473, -6.03184886604, 0.994856998759, 96.655331960834, -0.186809391857, 0.998070990694, 5.31810821041, -0.035048500758, 0.993452741504, 1047.667317450763, -28.317181494059, 0.973682537693, 5.328260494674, -0.034846465251, 0.993502560081, 1142.724490192745, -30.102150104768, 0.974333674671, 95.057172741982, -1.784968610709, 0.98156826578], ['dt', 3, 0.014925373134, 0.348258706468, 0.363184079602, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['du', 5, 0.024875621891, 0.363184079602, 0.388059701493, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 1070.503987447239, -5.480511497583, 0.99490651445, 5.362519937236, -0.000587022688, 0.999890544288, 1167.157361510857, -5.669278786655, 0.99516614085, 96.653374063619, -0.188767289072, 0.998050773285, 5.31742795377, -0.035728757398, 0.99332566571, 1042.215878938875, -33.768620005947, 0.968616072035, 5.327632035402, -0.035474924522, 0.993385378142, 1137.083843559445, -35.742796738067, 0.969524228467, 94.867964620571, -1.97417673212, 0.979614486994], ['dz', 5, 0.024875621891, 0.388059701493, 0.412935323383, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 1070.503987447239, -5.480511497583, 0.99490651445, 5.362519937236, -0.000587022688, 0.999890544288, 1167.157361510858, -5.669278786655, 0.99516614085, 96.653374063619, -0.188767289072, 0.998050773285, 5.31742795377, -0.035728757398, 0.99332566571, 1042.215878938875, -33.768620005947, 0.968616072035, 5.327632035402, -0.035474924522, 0.993385378142, 1137.083843559445, -35.742796738067, 0.969524228467, 94.867964620571, -1.97417673212, 0.979614486994], ['e', 4, 0.019900497512, 0.412935323383, 0.432835820896, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 1070.139459470638, -5.845039474183, 0.994567728922, 5.360697297353, -0.002409662571, 0.999550696529, 1166.794791431473, -6.03184886604, 0.994856998759, 96.655331960834, -0.186809391857, 0.998070990694, 5.31810821041, -0.035048500758, 0.993452741504, 1047.667317450763, -28.317181494059, 0.973682537693, 5.328260494674, -0.034846465251, 0.993502560081, 1142.724490192744, -30.102150104769, 0.974333674671, 95.057172741981, -1.78496861071, 0.98156826578], ['elbows', 3, 0.014925373134, 0.432835820896, 0.44776119403, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893941, -24.092521403571, 0.979457730089, 95.243511598158, -1.598629754533, 0.983492416295], ['h2', 5, 0.024875621891, 0.467661691542, 0.492537313433, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 1070.503987447239, -5.480511497583, 0.99490651445, 5.362519937236, -0.000587022688, 0.999890544288, 1167.157361510857, -5.669278786655, 0.99516614085, 96.653374063619, -0.188767289072, 0.998050773285, 5.31742795377, -0.035728757398, 0.99332566571, 1042.215878938875, -33.768620005947, 0.968616072035, 5.327632035402, -0.035474924522, 0.993385378142, 1137.083843559445, -35.742796738067, 0.969524228467, 94.867964620571, -1.97417673212, 0.979614486994], ['i', 3, 0.014925373134, 0.492537313433, 0.507462686567, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604303, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.09252140357, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['max', 3, 0.014925373134, 0.537313432836, 0.55223880597, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604303, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893941, -24.092521403571, 0.979457730089, 95.243511598158, -1.598629754533, 0.983492416295], ['np', 26, 0.129353233831, 0.567164179104, 0.696517412935, 2.950611973038, 0.264554316522, 0.071298342471, 5.365046874501, 0.011890163332, 1.00222114987, 1073.009374900102, -2.975124044719, 0.997234974995, 5.375046874501, 0.011939914576, 1.00222630551, 1169.659861851387, -3.166778446126, 0.997299875073, 96.650486951285, -0.191654401406, 0.998020960723, 5.510265635772, 0.157108924604, 1.029348837159, 964.296486260183, -111.688012684639, 0.896199236333, 5.521694207201, 0.158587247277, 1.029570032532, 1054.910979582267, -117.915660715245, 0.899460281116, 90.614493322085, -6.227648030606, 0.935692788866], ['p', 15, 0.074626865672, 0.696517412935, 0.771144278607, 3.74416109557, 0.1936757244, 0.052196306256, 5.360973684991, 0.007816973822, 1.001460254994, 1072.194736998123, -3.789761946698, 0.996477865666, 5.370973684991, 0.007866725066, 1.001466822334, 1168.845417504543, -3.981222792969, 0.996605446486, 96.65068050642, -0.191460846271, 0.998022959389, 5.371021542033, 0.017864830864, 1.003337251612, 999.010006818078, -76.974492126743, 0.928461337313, 5.381774230205, 0.01866727028, 1.003480682078, 1091.911970330191, -80.914669967321, 0.931008840363, 92.901963512113, -3.940177840578, 0.959313396156], ['perp', 3, 0.014925373134, 0.771144278607, 0.786069651741, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['phi', 8, 0.039800995025, 0.786069651741, 0.825870646766, 4.651051691179, 0.128312969806, 0.034580808149, 5.356214312592, 0.003057601424, 1.000571177268, 1071.242862518398, -4.741636426423, 0.995593211212, 5.366214312592, 0.003107352668, 1.000579394126, 1167.894327105024, -4.932313192489, 0.995794507881, 96.651464586625, -0.190676766066, 0.998031055867, 5.323664856013, -0.029491855155, 0.994490754382, 1027.467317210596, -48.517181734225, 0.954909032814, 5.334027550314, -0.029079409611, 0.994577879981, 1121.75765005624, -51.068990241273, 0.956456488549, 94.290332845643, -2.551808507048, 0.97364981328], ['qs', 6, 0.029850746269, 0.845771144279, 0.875621890547, 5.066089190458, 0.104822251905, 0.028249974951, 5.353972407513, 0.000815696345, 1.000152376698, 1070.794481502692, -5.190017442129, 0.995176494227, 5.363972407513, 0.000865447589, 1.000161370563, 1167.446868128052, -5.37977216946, 0.995412986042, 96.65238662536, -0.189754727331, 0.998040576915, 5.31826818053, -0.034888530638, 0.993482624829, 1037.062295203358, -38.922203741464, 0.963826427072, 5.328524590786, -0.034582369138, 0.9935518032, 1131.739144156898, -41.087496140614, 0.964967118985, 94.676848953541, -2.16529239915, 0.977641010732], ['r2', 5, 0.024875621891, 0.875621890547, 0.900497512438, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 1070.503987447239, -5.480511497583, 0.99490651445, 5.362519937236, -0.000587022688, 0.999890544288, 1167.157361510857, -5.669278786655, 0.99516614085, 96.653374063619, -0.188767289072, 0.998050773285, 5.31742795377, -0.035728757398, 0.99332566571, 1042.215878938875, -33.768620005947, 0.968616072035, 5.327632035402, -0.035474924522, 0.993385378142, 1137.083843559445, -35.742796738067, 0.969524228467, 94.867964620571, -1.97417673212, 0.979614486994], ['sin', 3, 0.014925373134, 0.92039800995, 0.935323383085, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 1069.649234474965, -6.335264469856, 0.99411212292, 5.358246172375, -0.00486078755, 0.999093662016, 1166.309364604302, -6.51727569321, 0.994443103977, 96.660130129337, -0.182011223354, 0.998120536981, 5.320659632807, -0.032497078361, 0.993929361662, 1053.490607295783, -22.493891649038, 0.97909459507, 5.330760642908, -0.032346317016, 0.993968735426, 1148.734118893942, -24.092521403571, 0.979457730089, 95.243511598159, -1.598629754532, 0.983492416295], ['u', 7, 0.034825870647, 0.955223880597, 0.990049751244, 4.843696769121, 0.116924195587, 0.031511492421, 5.355180282114, 0.002023570946, 1.000378014517, 1071.036056422878, -4.948442521943, 0.995401009469, 5.365180282114, 0.00207332219, 1.000386589752, 1167.687876227556, -5.138764069956, 0.995618479413, 96.651819804678, -0.190321548013, 0.998034723878, 5.320400437405, -0.032756273763, 0.993880942492, 1032.157684856563, -43.826814088259, 0.959268173351, 5.330709715755, -0.032397244169, 0.993959239595, 1126.641922349186, -46.184717948326, 0.960621019031, 94.484237492624, -2.357903860067, 0.975652088779]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-33.082272329746, -25.405536571549, -111.688012684639, -22.493891649038], [-5.733916392448, -6.09015197202, -6.335264469856, -2.975124044719]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], []])
        self.assertEqual(self.band_counts, [30, 0, 0, 0, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, -111.688012684639, -2.975124044719], ['p', 15, 3.74416109557, -76.974492126743, -3.789761946698], ['array', 9, 4.481126689737, -53.019264775522, -4.560826959039], ['phi', 8, 4.651051691179, -48.517181734225, -4.741636426423], ['u', 7, 4.843696769121, -43.826814088259, -4.948442521943], ['qs', 6, 5.066089190458, -38.922203741464, -5.190017442129], ['ValueError', 5, 5.329123596292, -33.768620005947, -5.480511497583], ['du', 5, 5.329123596292, -33.768620005947, -5.480511497583], ['dz', 5, 5.329123596292, -33.768620005947, -5.480511497583], ['h2', 5, 5.329123596292, -33.768620005947, -5.480511497583]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['PHIS', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['Rp', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['S', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['a', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['b', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['base', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['c', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['cos', 3, 6.066089190458, -22.493891649038, -6.335264469856], ['dt', 3, 6.066089190458, -22.493891649038, -6.335264469856]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-arithmetic-coding" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

