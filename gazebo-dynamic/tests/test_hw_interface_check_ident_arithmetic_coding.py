"""Identifier-arithmetic-coding parity for hw_interface_check.py (Issue #6439, static, no sim).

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


class TestHwInterfaceCheckIdentArithmeticCoding(unittest.TestCase):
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
        self.assertEqual(self.seq[:10], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'check', 'contract', 'errors', 'names', 'get', 's', 's'])
        self.assertEqual(self.seq[-10:], ['errors', 'print', 'e', 'print', 'errors', 'errors', '__name__', 'exit', 'sys', 'main'])

    def test_indices(self):
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, [['get', 16, 0.08, 0.385, 0.465, 0.08, 0.425, 3.643856189775, 58.301699036396], ['errors', 15, 0.075, 0.27, 0.345, 0.075, 0.3075, 3.736965594166, 56.054483912493], ['append', 9, 0.045, 0.07, 0.115, 0.045, 0.0925, 4.473931188332, 40.265380694992], ['key', 8, 0.04, 0.565, 0.605, 0.04, 0.585, 4.643856189775, 37.150849518198], ['path', 8, 0.04, 0.73, 0.77, 0.04, 0.75, 4.643856189775, 37.150849518198], ['limits', 7, 0.035, 0.61, 0.645, 0.035, 0.6275, 4.836501267717, 33.85550887402], ['v', 7, 0.035, 0.895, 0.93, 0.035, 0.9125, 4.836501267717, 33.85550887402], ['contract', 6, 0.03, 0.205, 0.235, 0.03, 0.22, 5.058893689054, 30.353362134321], ['parent', 6, 0.03, 0.7, 0.73, 0.03, 0.715, 5.058893689054, 30.353362134321], ['want', 6, 0.03, 0.95, 0.98, 0.03, 0.965, 5.058893689054, 30.353362134321]], [['__name__', 1, 0.005, 0.065, 0.07, 0.005, 0.0675, 7.643856189775, 7.643856189775], ['count', 1, 0.005, 0.235, 0.24, 0.005, 0.2375, 7.643856189775, 7.643856189775], ['dict', 1, 0.005, 0.24, 0.245, 0.005, 0.2425, 7.643856189775, 7.643856189775], ['dumps', 1, 0.005, 0.245, 0.25, 0.005, 0.2475, 7.643856189775, 7.643856189775], ['ensure_ascii', 1, 0.005, 0.26, 0.265, 0.005, 0.2625, 7.643856189775, 7.643856189775], ['enumerate', 1, 0.005, 0.265, 0.27, 0.005, 0.2675, 7.643856189775, 7.643856189775], ['exit', 1, 0.005, 0.355, 0.36, 0.005, 0.3575, 7.643856189775, 7.643856189775], ['file', 1, 0.005, 0.36, 0.365, 0.005, 0.3625, 7.643856189775, 7.643856189775], ['float', 1, 0.005, 0.365, 0.37, 0.005, 0.3675, 7.643856189775, 7.643856189775], ['isfinite', 1, 0.005, 0.505, 0.51, 0.005, 0.5075, 7.643856189775, 7.643856189775]], 1089.402632092141, 5.447013160461, -1089.402632092141, -327.942869615027, -5.447013160461, -1.639714348075, [1089.402632092141, 5.447013160461, 0.0, 1.0, 1.0], [1091.402632092141, 5.457013160461, 0.01, 0.998167495715, 1.001835868522], [1091.0, 5.455, 0.007986839539, 0.998535868095, 1.00146627873], 5.495, 1099, 5.93, 1186, 6, 1200, 1600, [['ideal', 'huffman', -9.597367907859, 0.991267181158, 9.597367907859], ['ideal', 'shannon', -96.597367907859, 0.918551966351, 96.597367907859], ['ideal', 'fixed', -110.597367907859, 0.907835526743, 110.597367907859], ['ideal', 'bytes8', -510.597367907859, 0.680876645058, 510.597367907859], ['terminated', 'huffman', -7.597367907859, 0.993087017372, 7.597367907859], ['terminated', 'shannon', -94.597367907859, 0.920238306992, 94.597367907859], ['terminated', 'fixed', -108.597367907859, 0.90950219341, 108.597367907859], ['terminated', 'bytes8', -508.597367907859, 0.682126645058, 508.597367907859], ['integer', 'huffman', -8.0, 0.992720655141, 8.0], ['integer', 'shannon', -95.0, 0.919898819562, 95.0], ['integer', 'fixed', -109.0, 0.909166666667, 109.0], ['integer', 'bytes8', -509.0, 0.681875, 509.0]], 4.077537443906], [[[1, 0.0, 0.01, 0.005, -6.643856189775, -2.0, 6.643856189775, 6.643856189775, 8.643856189775, '000000010'], [2, 0.0001, 0.0002, 0.00015, -13.287712379549, -4.0, 13.287712379549, 6.643856189775, 7.643856189775, '0000000000001001'], [4, 0.000104165, 0.00010419, 0.0001041775, -25.253496664212, -7.602059991328, 25.253496664212, 6.313374166053, 6.813374166053, '0000000000000110110100111100'], [8, 0.000104170367, 0.000104170367, 0.000104170367, -44.337068326981, -13.346787486225, 44.337068326981, 5.542133540873, 5.792133540873, '00000000000001101101001110110000010100010100101'], [16, 0.000104170367, 0.000104170367, 0.000104170367, -91.733030343015, -27.614393726402, 91.733030343015, 5.733314396438, 5.858314396438, '0000000000000110110100111011000001010001010011110011001011111100'], [32, 0.000104170367, 0.000104170367, 0.000104170367, -172.248466433197, -51.851955103513, 172.248466433197, 5.382764576037, 5.445264576037, '0000000000000110110100111011000001010001010011110011001011111100'], [64, 0.000104170367, 0.000104170367, 0.000104170367, -321.882223022278, -96.896204200709, 321.882223022278, 5.029409734723, 5.060659734723, '0000000000000110110100111011000001010001010011110011001011111100'], [128, 0.000104170367, 0.000104170367, 0.000104170367, -674.888329895263, -203.161631022043, 674.888329895263, 5.272565077307, 5.288190077307, '0000000000000110110100111011000001010001010011110011001011111100']], [['freq-desc', 64, 0.787980448859, 0.787980448859, -321.882223022278, 321.882223022278, 0.787876278492, 0.787876278492, 0.0], ['first-occurrence', 64, 0.000102031448, 0.000102031448, -321.882223022278, 321.882223022278, -2.138919e-06, -2.138919e-06, 0.0]], [[16, 9.1552734e-05, 0.000106811523, -16.0, -305.882223022278], [32, 0.000104170293, 0.000104170525, -32.0, -289.882223022278]]], [['laplace', 5.469602683317, 1093.920536663462, 1095.920536663462, 0.022589522857, 0.022589522857, 1.004147139394, 4.517904571321, 0.0], ['jeffreys', 5.454626270311, 1090.925254062117, 1092.925254062117, 0.00761310985, 0.00761310985, 1.001397666873, 1.522621969976, 0.0], ['perks', 5.447025739951, 1089.405147990172, 1091.405147990172, 1.257949e-05, 1.257949e-05, 1.000002309429, 0.002515898031, 0.0], ['wolpert-wolf', 5.44722234388, 1089.444468775996, 1091.444468775996, 0.000209183419, 0.000209183419, 1.000038403325, 0.041836683855, 0.0], ['jelinek-mercer', 5.45171214312, 1090.342428624, 1092.342428624, 0.004698982659, 0.004698982659, 1.000862671435, 0.939796531859, 0.0], ['kneser-ney', 5.447013160461, 1089.402632092141, 1091.402632092141, 0.0, 0.0, 1.0, 0.0, 0.0], ['modified-kneser-ney', 5.475849736642, 1095.169947328449, 1097.169947328449, 0.028836576182, 0.028836576182, 1.005294016249, 5.767315236308, 0.0], ['witten-bell-seen', 5.558044472849, 1111.60889456989, 1113.60889456989, 0.111031312389, 0.111031312389, 1.020383889137, 22.206262477749, 0.074074074074], ['simple-good-turing', 5.573340733191, 1114.668146638267, 1116.668146638267, 0.126327572731, 0.126327572731, 1.023192081423, 25.265514546126, 0.08], ['stupid-backoff', 5.600084467507, 1120.0168935015, 1122.0168935015, 0.153071307047, 0.153071307047, 1.028101879422, 30.614261409359, 0.0], ['katz-backoff', 5.555667835627, 1111.133567125396, 1113.133567125396, 0.108654675166, 0.108654675166, 1.01994756979, 21.730935033255, 0.0], ['uniform', 5.882643049362, 1176.528609872368, 1178.528609872368, 0.435629888901, 0.435629888901, 1.079975920026, 87.125977780227, 0.0], ['hapax-merged', 5.447013160461, 1089.402632092141, 1091.402632092141, 0.0, 0.0, 1.0, 0.0, 0.0], ['hapax-removed-floor-renorm', 5.809474701954, 1161.894940390792, 1163.894940390792, 0.362461541493, 0.362461541493, 1.066543173445, 72.492308298651, 0.0], ['cap-2', 5.752425341971, 1150.485068394299, 1152.485068394299, 0.305412181511, 0.305412181511, 1.056069661026, 61.082436302158, 0.0], ['cap-5', 5.546183501165, 1109.236700232929, 1111.236700232929, 0.099170340704, 0.099170340704, 1.018206370681, 19.834068140788, 0.0], ['cap-10', 5.46351733487, 1092.70346697403, 1094.70346697403, 0.016504174409, 0.016504174409, 1.003029949428, 3.300834881889, 0.0], ['floor-2', 5.478044472849, 1095.60889456989, 1097.60889456989, 0.031031312389, 0.031031312389, 1.005696940961, 6.206262477749, 0.0], ['laplace-N-half', 4.765677350915, 953.135470183022, 955.135470183022, -0.681335809546, -0.681335809546, 0.874915703437, -136.267161909118, 0.0], ['jeffreys-N-half', 4.629084214583, 925.816842916666, 927.816842916666, -0.817928945877, -0.817928945877, 0.849838999506, -163.585789175475, 0.0], ['laplace-N-double', 6.295144739045, 1259.028947808913, 1261.028947808913, 0.848131578584, 0.848131578584, 1.15570580676, 169.626315716772, 0.0], ['jeffreys-N-double', 6.358790248035, 1271.758049607048, 1273.758049607048, 0.911777087575, 0.911777087575, 1.167390285412, 182.355417514907, 0.0], ['V=V1-evenness-only', 1.361753290115, 0.435806719032, 0.0, 0.435806719032, 0.435806719032, 1.47066076234, 0.435806719032, 0.0], ['V=V-V1-evenness-only', 1.003823699487, 0.077877128404, 0.0, 0.077877128404, 0.077877128404, 1.084105423397, 0.077877128404, 0.0]], [[[0.1, 1269.161912896101, 6.345809564481, 179.75928080396, 0.89879640402, 1.165007202579, 5.471165118322, 0.078193297717, 0.0, 0.0], [0.5, 1187.163949708891, 5.935819748544, 97.76131761675, 0.488806588084, 1.089738462839, 5.549218497046, 0.071895424837, -81.99796318721, 0.935392039145], [1.0, 1167.591721372805, 5.837958606864, 78.189089280664, 0.390945446403, 1.071772443886, 5.618027527286, 0.065637065637, -19.572228336086, 0.983513457985], [2.0, 1158.169014038875, 5.790845070194, 68.766381946734, 0.343831909734, 1.063123017993, 5.703131691593, 0.056603773585, -9.42270733393, 0.991929792614], [0.016949152542, 1397.654433872714, 6.988272169364, 308.251801780573, 1.541259008903, 1.282954889863, 5.451265728246, 0.079686314192, 239.485419833839, 1.206779336117]], [[1, 5.882643049362, 5.882643049362, -0.761213140413, -0.761213140413], [2, 11.813380386925, 5.906690193462, -1.474331992625, -0.737165996312], [4, 23.813028123453, 5.953257030863, -1.440468540758, -0.36011713519], [8, 48.327213449074, 6.040901681134, 3.990145122093, 0.498768140262], [16, 89.659781721299, 5.603736357581, -2.073248621716, -0.129578038857], [32, 177.935685470812, 5.560490170963, 5.687219037615, 0.177725594925], [64, 319.783624503166, 4.996619132862, -2.098598519112, -0.032790601861], [128, 699.966606361356, 5.468489112198, 25.078276466093, 0.195924034891]]], [['V1+1-add-hapax', 5.465138229175, 0.018125068714, 1.003327524311, 5.465138229175, 0.018125068714, 5.475088477931, 0.01807531747, 1.003312309672, 99.001836383701, 1.240518766951, 1.012689259895], ['max(V1-1,0)-remove-hapax', 5.428742179022, -0.018270981439, 0.996645688031, 5.428742179022, -0.018270981439, 5.438792430278, -0.018220730182, 0.996661043386, 96.515323964401, -1.245993652349, 0.987254737531]], [5.495, 0.047986839539, 5.93, 6, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.906334699013, -0.294826203831, -0.699034018253, -0.319675368653, -0.40796644544, -0.488806588084, -0.390322122059, -0.789482273684, -0.215046162412, -0.67593364043, -0.471090787162, -0.557539445918, -0.660442720857, -0.277951347822, -0.279615807155, -0.297481777097, -0.243607128259, -0.238208442744, -0.195637548506, -0.201045531645, -0.898405786901, 0.847310946523, 0.950331004592, 0.882234628431, 0.946144697414, 0.931270412054, 0.917651376088, 0.934242928762, 0.86699692593, 0.963771446654, 0.886126319689, 0.920635934526, 0.906072038988, 0.888736055198, 0.953173890112, 0.952893480766, 0.949883623543, 0.95895981708, 0.959869326759, 0.967041191142, 0.966130115104, 0.848646720258, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -10.263434666788, -3.338644635772, -7.915938763042, -3.620039334613, -4.619857281833, -5.535300024328, -4.420051006679, -8.940184840511, -2.435206597153, -7.654347522168, -5.33468432957, -6.313638530633, -7.478926630591, -3.14755189449, -3.166400416603, -3.368716642006, -2.758634142523, -2.697498828902, -2.215421300375, -2.276661901327, -10.173646786526, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 24.216554642812, 23.073697499955, 30.993697499955, 33.043345741161, 23.432429322204, 20.204132282564, 27.482725976245, 65.35714820418, 31.340152649046, 16.073697499955, 16.073697499955, -32.979430882615, -39.754372491044, -43.631302500045, 1.55129963745, 1.525282033468, 1.705584029066, 1.752245098279, 1.533448708144, 1.459955223469, 1.625655345706, 2.487881849471, 1.713471220324, 1.365924209076, 1.365924209076, 0.249209949265, 0.094975669964, 0.006715794028], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.112264919722, 0.112264919722, 7.643856189775], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.170761450205, 0.283026369927, 6.643856189775], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.150164984722, 0.433191354649, 6.058893689054], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.186504802583, 0.619696157232, 5.643856189775], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.024425900664, 0.644122057896, 5.321928094887], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.083587173117, 0.727709231013, 5.058893689054], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.062154263037, 0.78986349405, 4.836501267717], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.068204075195, 0.858067569245, 4.643856189775], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.036960972471, 0.895028541716, 4.473931188332], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.895028541716, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.104971458284, 1.0, 3.69041089197]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.02, 0.04, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433002, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466526, -30.075195242365, 0.974666350634, 95.974230882749, -1.787086734001, 0.981719899265], ['__file__', 3, 0.015, 0.05, 0.065, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.16469066342, -1.596626953331, 0.983668111353], ['append', 9, 0.045, 0.07, 0.115, 4.473931188332, 0.139549175515, 0.036960972471, 5.451502606223, 0.004489445762, 1.000824203216, 1084.849018638363, -4.553613453778, 0.9958200822, 5.461552857479, 0.004539697019, 1.000831901424, 1182.415362195082, -4.748587513809, 0.996000057519, 97.56634355672, -0.194974060031, 0.998005611373, 5.426437828822, -0.020575331639, 0.996222639632, 1036.449625305005, -52.953006787136, 0.951392620848, 5.43690903301, -0.02010412745, 0.99631591003, 1131.440971280362, -55.72297842853, 0.953062103644, 94.991345975357, -2.769971641394, 0.971665974754], ['args', 4, 0.02, 0.115, 0.135, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433001, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466526, -30.075195242365, 0.974666350634, 95.974230882749, -1.787086734001, 0.981719899265], ['argv', 4, 0.02, 0.135, 0.155, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433001, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466526, -30.075195242365, 0.974666350634, 95.974230882749, -1.787086734001, 0.981719899265], ['check', 5, 0.025, 0.165, 0.19, 5.321928094887, 0.092221986353, 0.024425900664, 5.446881075878, -0.000132084582, 0.999975751007, 1083.929334099819, -5.473297992322, 0.994975872252, 5.456931327135, -8.1833326e-05, 0.999985004008, 1181.497824355275, -5.666125353617, 0.995227175358, 97.568490255456, -0.192827361295, 0.998027569943, 5.413694593809, -0.033318566651, 0.993883149229, 1055.670445792807, -33.732186299334, 0.969036070498, 5.423951004066, -0.033062156395, 0.993941345673, 1151.45132454591, -35.712625162981, 0.969917697407, 95.780878753103, -1.980438863647, 0.979742101355], ['cols', 3, 0.015, 0.19, 0.205, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['contract', 6, 0.03, 0.205, 0.235, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 1084.219828155272, -5.182803936869, 0.995242526698, 5.458391096258, 0.001377935797, 1.000252507325, 1181.787330972469, -5.376618736422, 0.995471039415, 97.567502817197, -0.193814799553, 0.998017469442, 5.415073507865, -0.031939652596, 0.99413629972, 1050.524260525826, -38.878371566315, 0.964312210728, 5.425382786216, -0.031630374245, 0.994203720366, 1146.109856264627, -41.054093444264, 0.965418345584, 95.585595738801, -2.175721877949, 0.977744552437], ['errors', 15, 0.075, 0.27, 0.345, 3.736965594166, 0.194270037408, 0.051454331265, 5.455377304777, 0.008364144317, 1.001535546926, 1085.620083650703, -3.782548441437, 0.996527869192, 5.465427556034, 0.008414395573, 1.001541941594, 1183.18588034896, -3.978069359931, 0.996649098584, 97.565796698256, -0.195520918494, 0.998000017561, 5.473190936578, 0.026177776117, 1.004805895515, 1012.540323266842, -76.862308825299, 0.929445453351, 5.484001747388, 0.026988586928, 1.004945670119, 1106.31243290473, -80.851516804162, 0.931895239218, 93.772109637888, -3.989207978862, 0.959194412718], ['freeze', 3, 0.015, 0.37, 0.385, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['get', 16, 0.08, 0.385, 0.465, 3.643856189775, 0.202058291545, 0.053517127019, 5.455860978348, 0.008847817887, 1.001624343035, 1085.716334691254, -3.686297400887, 0.99661622132, 5.465911229604, 0.008898069144, 1.001630574983, 1183.282095664219, -3.881854044672, 0.996730144943, 97.565760972965, -0.195556643785, 0.997999652127, 5.483515185064, 0.036502024603, 1.006701291796, 1008.966794051687, -80.435838040454, 0.926165188452, 5.494384750281, 0.03737158982, 1.006848359848, 1102.531919594891, -84.632030114, 0.928710747884, 93.565125543205, -4.196192073545, 0.95707717351], ['good', 4, 0.02, 0.465, 0.485, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433002, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466526, -30.075195242365, 0.974666350634, 95.974230882749, -1.787086734001, 0.981719899265], ['i', 4, 0.02, 0.485, 0.505, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433002, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466525, -30.075195242366, 0.974666350634, 95.974230882749, -1.787086734002, 0.981719899265], ['isinstance', 3, 0.015, 0.51, 0.525, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295577, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['items', 3, 0.015, 0.525, 0.54, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['json', 3, 0.015, 0.54, 0.555, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.64982744872, -6.514122260171, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735686, -24.068768973206, 0.979725825587, 96.16469066342, -1.59662695333, 0.983668111353], ['key', 8, 0.04, 0.565, 0.605, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 1084.668209170979, -4.734422921162, 0.995654110995, 5.460644267191, 0.00363110673, 1.000665401864, 1182.234789949441, -4.92915975945, 0.995847953637, 97.566580778462, -0.194736838288, 0.998008037913, 5.421584345186, -0.025428815275, 0.995331603849, 1040.944194275658, -48.458437816483, 0.955518339695, 5.432001011852, -0.025012148608, 0.99541651305, 1136.134868152636, -51.029081556255, 0.957015977811, 95.190673876978, -2.570643739772, 0.973704898804], ['limits', 7, 0.035, 0.61, 0.645, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 1084.461403075459, -4.941229016682, 0.995464276594, 5.45960504058, 0.002591880119, 1.000474963143, 1182.028339071973, -5.135610636918, 0.995674051054, 97.566935996515, -0.194381620235, 0.998011671436, 5.417756926344, -0.029256234117, 0.994628940071, 1045.627086784339, -43.775545307802, 0.959816927169, 5.428119620644, -0.028893539816, 0.994705246448, 1141.015880116418, -46.148069592473, 0.961127467184, 95.38879333208, -2.372524284671, 0.975731461661], ['missing', 3, 0.015, 0.675, 0.69, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['parent', 6, 0.03, 0.7, 0.73, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 1084.219828155272, -5.182803936869, 0.995242526698, 5.458391096258, 0.001377935797, 1.000252507325, 1181.787330972469, -5.376618736422, 0.995471039415, 97.567502817197, -0.193814799553, 0.998017469442, 5.415073507865, -0.031939652596, 0.99413629972, 1050.524260525826, -38.878371566315, 0.964312210728, 5.425382786216, -0.031630374245, 0.994203720366, 1146.109856264627, -41.054093444264, 0.965418345584, 95.585595738801, -2.175721877949, 0.977744552437], ['path', 8, 0.04, 0.73, 0.77, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 1084.668209170979, -4.734422921162, 0.995654110995, 5.460644267191, 0.00363110673, 1.000665401864, 1182.23478994944, -4.929159759451, 0.995847953637, 97.566580778461, -0.194736838289, 0.998008037913, 5.421584345186, -0.025428815275, 0.995331603849, 1040.944194275658, -48.458437816483, 0.955518339695, 5.432001011852, -0.025012148608, 0.99541651305, 1136.134868152635, -51.029081556256, 0.957015977811, 95.190673876977, -2.570643739773, 0.973704898804], ['print', 4, 0.02, 0.77, 0.79, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433001, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466526, -30.075195242365, 0.974666350634, 95.974230882749, -1.787086734001, 0.981719899265], ['resolve', 3, 0.015, 0.805, 0.82, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.649827448719, -6.514122260172, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.16469066342, -1.596626953331, 0.983668111353], ['suction', 4, 0.02, 0.85, 0.87, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433001, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466525, -30.075195242366, 0.974666350634, 95.974230882749, -1.787086734002, 0.981719899265], ['sys', 3, 0.015, 0.87, 0.885, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 1083.074581127546, -6.328050964595, 0.994191265214, 5.452636086068, -0.004377074393, 0.999197899242, 1180.64982744872, -6.514122260171, 0.994512870559, 97.575246321174, -0.186071295576, 0.998096677703, 5.41589081255, -0.031122347911, 0.994286346114, 1066.930490072266, -22.472142019875, 0.979372050922, 5.426043096814, -0.030970063647, 0.994324722566, 1163.095180735685, -24.068768973206, 0.979725825587, 96.164690663419, -1.596626953331, 0.983668111353], ['v', 7, 0.035, 0.895, 0.93, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 1084.461403075459, -4.941229016682, 0.995464276594, 5.45960504058, 0.002591880119, 1.000474963143, 1182.028339071973, -5.135610636918, 0.995674051054, 97.566935996515, -0.194381620236, 0.998011671436, 5.417756926344, -0.029256234117, 0.994628940071, 1045.627086784339, -43.775545307802, 0.959816927169, 5.428119620644, -0.028893539816, 0.994705246448, 1141.015880116419, -46.148069592472, 0.961127467184, 95.38879333208, -2.37252428467, 0.975731461661], ['walk', 4, 0.02, 0.93, 0.95, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433002, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466525, -30.075195242366, 0.974666350634, 95.974230882749, -1.787086734002, 0.981719899265], ['want', 6, 0.03, 0.95, 0.98, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 1084.219828155272, -5.182803936869, 0.995242526698, 5.458391096258, 0.001377935797, 1.000252507325, 1181.787330972469, -5.376618736422, 0.995471039415, 97.567502817197, -0.193814799553, 0.998017469442, 5.415073507865, -0.031939652596, 0.99413629972, 1050.524260525826, -38.878371566315, 0.964312210728, 5.425382786216, -0.031630374245, 0.994203720366, 1146.109856264627, -41.054093444264, 0.965418345584, 95.585595738801, -2.175721877949, 0.977744552437], ['x', 4, 0.02, 0.98, 1.0, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 1083.564806123219, -5.837825968922, 0.994641259533, 5.455099528257, -0.001913632203, 0.999649326079, 1181.13525427589, -6.028695433001, 0.994921766758, 97.570448152671, -0.190869464079, 0.998047597263, 5.413849610121, -0.033163550339, 0.993911608186, 1061.114523583777, -28.288108508364, 0.974033376022, 5.424053691754, -0.032959468707, 0.993960163236, 1157.088754466525, -30.075195242366, 0.974666350634, 95.974230882749, -1.787086734002, 0.981719899265]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-34.54926467772, -28.288108508364, -80.435838040454, -22.472142019875], [-5.582357426771, -5.837825968922, -6.328050964595, -3.686297400887]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], []])
        self.assertEqual(self.band_counts, [29, 0, 0, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, -80.435838040454, -3.686297400887], ['errors', 15, 3.736965594166, -76.862308825299, -3.782548441437], ['append', 9, 4.473931188332, -52.953006787136, -4.553613453778], ['key', 8, 4.643856189775, -48.458437816483, -4.734422921162], ['path', 8, 4.643856189775, -48.458437816483, -4.734422921162], ['limits', 7, 4.836501267717, -43.775545307802, -4.941229016682], ['v', 7, 4.836501267717, -43.775545307802, -4.941229016682], ['contract', 6, 5.058893689054, -38.878371566315, -5.182803936869], ['parent', 6, 5.058893689054, -38.878371566315, -5.182803936869], ['want', 6, 5.058893689054, -38.878371566315, -5.182803936869]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['cols', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['freeze', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['isinstance', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['items', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['json', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['missing', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['resolve', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['sys', 3, 6.058893689054, -22.472142019875, -6.328050964595], ['Path', 4, 5.643856189775, -28.288108508364, -5.837825968922]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-arithmetic-coding" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

