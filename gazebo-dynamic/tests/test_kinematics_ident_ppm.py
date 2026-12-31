"""Identifier-ppm parity for kinematics.py (Issue #6530, static, no sim).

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
Primary PPM: online, max order K=2, PPM-C escape, no exclusion.
Contexts tuples of previous K,K-1,...,0 symbols (order-0 empty);
counts start empty, updated with x_t in every context order 0..K
only after coding x_t (orders above t-1 unavailable at sequence
start, count as escapes with probability 1, and are not updated).
Coding x_t descends K..0: context total T>0, D distinct seen there,
x_t seen c>0 -> multiply c/(T+D), stop (coded at that order);
else multiply escape D/(T+D), descend; unseen context (T=0)
escape factor 1 (counted as escape). If no order codes it,
order -1 probability 1/V (V final distinct count; 1.0 if V==0).
B_ppm=-sum log2 p_t. PPM-A symbol c/(T+1), escape 1/(T+1).
PPM-B symbol (c-1/2)/T (c>=1), escape D/(2T) (already sums to 1
over seen symbols plus escape, no further renormalization).
PPM-D symbol (2c-1)/(2T), escape D/(2T) (likewise sums to 1).
Update-coding-lower variant updates orders 0..coded-order after
coding (order 0 when coded at -1, stated convention; orders above
t-1 never updated). Minus-1 variants replace V by V_1 / V+V_1 / 2V
(denominator floored at 1 if replacement is 0).
Indices [core,prefix,[variants,N/V rows],sens,comparators,
pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness H/lnV,redundancy,gap,
B_ppm,B_ppm/N,redundancy vs H_bits,ratio,efficiency
H_bits/(B_ppm/N),comparisons [[label,total,B_ppm-total,
B_ppm/total,total-B_ppm]...] vs fixed N*ceil(log2 V) (0 if V<=1),
8N,Huffman total,arithmetic L_ideal=N*H_bits,terminated +2,LZ78
bits,BWT MTF total (sentinel BWT, MTF order-0 arithmetic as
previously pinned),per-order coded [[order,count,share]...]
orders 2,1,0,-1,escape counts [[order,count]...] orders 2,1,0,
total escapes,escapes/token,per-token bits -log2 p_t
mean,median type-7,population std,min,max,p_t mean,median,
population std,min,max,codelength floor-bits distribution
[[floor,count]...],first-10 [symbol,coded order,bits],last-10,
max-bits symbol count,symbols sorted capped 10,min-bits count,
symbols capped 10,context inventory per order 0,1,2
[order,distinct contexts,total entries (context-symbol pairs),
total counts,mean distinct successors,max distinct successors,
contexts-seen-once (total==1) share,top-10 contexts
[[context,total,distinct]...] total desc context lexicographic],
lnV,Huffman L_huff (heap (weight,height,min-identifier,
creation-seq), V==1 length 1),Huffman total,Shannon expected
sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits,LZ78 c,B_lz78,
bits/token,normalized c*log2(N)/N,BWT MTF total,bits/token,
BWT run count R,R/M].
LZ78: dictionary empty, longest known prefix plus one symbol =
new phrase; trailing known remainder incomplete; bits complete
phrase ceil(log2(max(dict size before adding,1)))+
ceil(log2(max(V,1))), incomplete ceil(log2(max(dict size,1))).
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,cumulative bits,bits/token,successive cumulative
diff,ratio,bits/token diff,ratio] from primary per-token bits.
variants rows [label,N',B,bits/token,redundancy vs H_bits,
coded-at-max-order share,escapes/token,bits/token delta vs
primary,ratio,coded-at-max share delta,escapes/token delta]:
max order K=0,1,3,4 (coded-at-max uses that K),PPM-A,PPM-B,PPM-D,
update-coding-lower,reversed,hapax-merged (hapax types one
symbol),hapax-removed,dis-merged (f_i<=2 one symbol),cap
k=2,5,10 (occurrences beyond cap per type -> one overflow
symbol),order -1 V replaced by V_1 / V+V_1 / 2V. Transformed
sequences use their own final distinct count for order -1 unless
replacement stated.
N/V rows: B_ppm denominator N/2,2N [label,value,delta vs
B_ppm/N,ratio]; fixed-length total with V replaced by V_1 /
V-V_1 [label,total,delta vs fixed total,ratio].
sens rows same format as variants: adding appends one new hapax
occurrence; removing deletes sole occurrence of alphabetically
first hapax type (identity if V_1==0); PPM rebuilt.
comparators [BWT MTF bits/token,R/M,LZ78 bits/token,normalized
complexity,Huffman L_huff,redundancy L_huff-H_bits,Shannon
expected,fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive
arithmetic bits/token alpha=0.5 (known alphabet V, counts start
alpha, update after token),simple-good-turing H_sgt,H_full,
stupid-backoff H_sb K0=5 alpha0=0.4,Katz H_katz K0=5 d0=0.75,
Jelinek-Mercer lambda0=0.1,Kneser-Ney D=0.75,modified H_mkn,
Witten-Bell H_wb,H_full_wb,Perks a0=1/V,Laplace a0=1,Jeffreys
a0=1/2,Wolpert-Wolf beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,NSB alpha grid
10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,Grassberger,
Hausser-Strimmer,Chao-Shen,jackknife entropy,Renyi-2,Basharin
sd_b,Var_b,Simpson S2,Gini-Simpson,Berger-Parker,richness Chao1,
Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (formulas as previously defined; entropies
nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and vs
B_ppm/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_ppm/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,PPM codelength share (occurrences of types f_i==k),
cum,mean PPM bits those occurrences,mean self-information,
coded-at-order-2 share those occurrences] cumulative at >10
(0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,mean PPM bits over occurrences,loo H_bits,delta,ratio,
B_ppm/N',delta,ratio,coded-at-order-2 share,delta,ratio,
escapes/token,delta,ratio,lot same 12 fields] loo=remove first
occurrence rebuilt, lot=exclude all occurrences rebuilt
(N' = rebuilt length).
Agg count+mean/median/min/max lot B_ppm/N delta,lot
coded-at-order-2 share delta,loo B_ppm/N delta; lot B_ppm/N bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),[0.1,inf);
top/bottom-10 eligible incl f_i,self-information,mean PPM bits,
lot/loo B_ppm/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-ppm anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned.
"""
import ast
import collections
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
    SENT="\x00sentinel"
    def clog2(x):
        x=int(x)
        return 0 if x<=1 else (x-1).bit_length()
    def sortkey(v): return (0,v) if isinstance(v,int) else (1,str(v))
    def ppm(tokens,K=2,method="C",update_all=True,minus1_V=None):
        tokens=list(tokens); N=len(tokens)
        Vx=len(set(tokens))
        Vm=Vx if minus1_V is None else minus1_V
        contexts={o:{} for o in range(K+1)}
        bits_list=[]; orders=[]; esc={o:0 for o in range(K+1)}
        for t,x in enumerate(tokens):
            prob=1.0; coded=None
            for o in range(K,-1,-1):
                if o>t:
                    esc[o]+=1; continue
                ctx=tuple(tokens[t-o:t]) if o>0 else ()
                counter=contexts[o].get(ctx)
                if not counter:
                    esc[o]+=1; continue
                T=sum(counter.values()); D=len(counter); c=counter.get(x,0)
                if method=="A":
                    if c>0: prob*=c/(T+1); coded=o; break
                    prob*=1/(T+1); esc[o]+=1
                elif method=="B":
                    if c>0: prob*=(c-0.5)/T; coded=o; break
                    prob*=D/(2*T); esc[o]+=1
                elif method=="D":
                    if c>0: prob*=(2*c-1)/(2*T); coded=o; break
                    prob*=D/(2*T); esc[o]+=1
                else:
                    if c>0: prob*=c/(T+D); coded=o; break
                    prob*=D/(T+D); esc[o]+=1
            if coded is None:
                coded=-1; prob*=1.0/max(Vm,1)
            bits_list.append(-math.log(prob,2) if prob>0 else 0.0)
            orders.append(coded)
            hi=K if update_all else max(coded,0)
            for o in range(min(hi,t)+1):
                ctx=tuple(tokens[t-o:t]) if o>0 else ()
                contexts[o].setdefault(ctx,collections.Counter())[x]+=1
        B=sum(bits_list)
        return dict(N=N,V=Vx,B=B,bpt=div(B,N),bits=bits_list,orders=orders,
                    esc=esc,esc_total=sum(esc.values()),
                    esc_pt=div(sum(esc.values()),N),
                    coded_max_share=div(sum(1 for o in orders if o==K),N),
                    contexts=contexts,K=K)
    def cyc_order(ranks):
        m=len(ranks)
        if m==0: return []
        order=sorted(range(m),key=lambda i:ranks[i]); cls=[0]*m
        for i in range(1,m):
            cls[order[i]]=cls[order[i-1]]+(1 if ranks[order[i]]!=ranks[order[i-1]] else 0)
        k=1
        while k<m:
            order=sorted(order,key=lambda i:(cls[i],cls[(i+k)%m]))
            new=[0]*m
            for i in range(1,m):
                a,b=order[i-1],order[i]
                new[b]=new[a]+(1 if (cls[a],cls[(a+k)%m])!=(cls[b],cls[(b+k)%m]) else 0)
            cls=new
            if cls[order[-1]]==m-1: break
            k*=2
        return order
    def bwt_mtf(tokens):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens),key=sortkey)
        s=tokens+[SENT]
        rank={SENT:0}; rank.update({v:i+1 for i,v in enumerate(alpha)})
        ranks=[rank[t] for t in s]; M=len(s); order=cyc_order(ranks)
        L=[s[i-1] for i in order] if M else []
        runs=0; prev=None
        for sym in L:
            if sym!=prev: runs+=1; prev=sym
        lst=[SENT]+alpha; mtf=[]
        for sym in L:
            j=lst.index(sym); mtf.append(j)
            if j: lst.insert(0,lst.pop(j))
        H_mtf=entropy(collections.Counter(mtf))/LN2 if mtf else 0.0
        B=M*H_mtf
        return B,div(B,N),runs,div(runs,M)
    def lz78_bits(tokens):
        dictionary=set(); bits=0; i=0; N=len(tokens)
        lit=clog2(max(len(set(tokens)),1)); c=0
        while i<N:
            L=0
            while i+L<N and tuple(tokens[i:i+L+1]) in dictionary: L+=1
            if i+L>=N:
                bits+=clog2(max(len(dictionary),1)); c+=1; break
            bits+=clog2(max(len(dictionary),1))+lit
            dictionary.add(tuple(tokens[i:i+L+1])); c+=1; i+=L+1
        return c,bits
    z=ppm(seq); B_ppm=z["B"]; bpt0=z["bpt"]; coded2_0=z["coded_max_share"]
    esc_pt0=z["esc_pt"]; bits_list=z["bits"]; orders=z["orders"]
    probs=[2.0**(-b) for b in bits_list]
    bwt_total,bwt_bpt,bwt_R,bwt_RM=bwt_mtf(seq)
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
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
    fixed=math.ceil(math.log(n,2)) if n>1 else 0
    Lideal=total*Hbits; Lterm=Lideal+2 if total>0 else 0.0
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total))]
    comparisons=[[lab,r(tot),r(B_ppm-tot),r(div(B_ppm,tot)),r(tot-B_ppm)]
                 for lab,tot in comp_totals]
    order_counts={o:orders.count(o) for o in (2,1,0,-1)}
    esc_counts={o:z["esc"].get(o,0) for o in (2,1,0)}
    bit_dist=[[k,v] for k,v in sorted(collections.Counter(
        math.floor(b) for b in bits_list).items())]
    maxbits=max(bits_list) if bits_list else 0.0
    minbits=min(bits_list) if bits_list else 0.0
    max_syms=sorted({seq[i] for i,b in enumerate(bits_list) if b==maxbits})
    min_syms=sorted({seq[i] for i,b in enumerate(bits_list) if b==minbits})
    inv=[]
    for o in (0,1,2):
        ctxs=z["contexts"][o]
        succ=[len(c) for c in ctxs.values()]
        tots=[sum(c.values()) for c in ctxs.values()]
        entries=sum(succ); once=sum(1 for t in tots if t==1)
        top=sorted(([list(ctx),sum(c.values()),len(c)]
                    for ctx,c in ctxs.items()),
                   key=lambda x:(-x[1],x[0]))[:10]
        inv.append([o,len(ctxs),entries,sum(tots),r(mean(succ)),
                    max(succ) if succ else 0,r(div(once,len(ctxs))),top])
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(B_ppm),r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          r(div(Hbits,bpt0)),comparisons,
          [[o,order_counts[o],r(div(order_counts[o],total))]
           for o in (2,1,0,-1)],
          [[o,esc_counts[o]] for o in (2,1,0)],
          z["esc_total"],r(esc_pt0),
          r(mean(bits_list)),r(q(bits_list,0.5)),r(pstd(bits_list)),
          r(minbits),r(maxbits),
          r(mean(probs)),r(q(probs,0.5)),r(pstd(probs)),
          r(min(probs) if probs else 0.0),r(max(probs) if probs else 0.0),
          bit_dist,
          [[seq[i],orders[i],r(bits_list[i])] for i in range(min(10,total))],
          [[seq[i],orders[i],r(bits_list[i])]
           for i in range(max(0,total-10),total)],
          len(max_syms),max_syms[:10],len(min_syms),min_syms[:10],
          inv,r(lnV),r(Lhuff),huff_total,r(exp_sh),fixed,
          lz_c,lz_bits,r(lz_bpt),r(lz_norm),
          r(bwt_total),r(bwt_bpt),bwt_R,r(bwt_RM)]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0.0; cum_list=[]
    for b in bits_list:
        cum+=b; cum_list.append(cum)
    for k in ks:
        cb=cum_list[k-1]; bptk=div(cb,k)
        prefix.append([k,r(cb),r(bptk),
                       r(cb-prev[0]) if prev else 0.0,
                       r(div(cb,prev[0])) if prev else 0.0,
                       r(bptk-prev[1]) if prev else 0.0,
                       r(div(bptk,prev[1])) if prev else 0.0])
        prev=(cb,bptk)
    def variant_row(label,tokens,**kw):
        zk=ppm(tokens,**kw)
        return [label,zk["N"],r(zk["B"]),r(zk["bpt"]),r(zk["bpt"]-Hbits),
                r(zk["coded_max_share"]),r(zk["esc_pt"]),
                r(zk["bpt"]-bpt0),r(div(zk["bpt"],bpt0)),
                r(zk["coded_max_share"]-coded2_0),
                r(zk["esc_pt"]-esc_pt0)]
    variants=[]
    for K in (0,1,3,4):
        variants.append(variant_row(f"max-order-{K}",seq,K=K))
    for m in ("A","B","D"):
        variants.append(variant_row(f"ppm-{m}",seq,method=m))
    variants.append(variant_row("update-coding-lower",seq,update_all=False))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [("\x00hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",[t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [("\x00dis" if freq[t]<=2 else t) for t in seq]))
    for cap in (2,5,10):
        seen=collections.Counter(); toks=[]
        for t in seq:
            seen[t]+=1
            toks.append(t if seen[t]<=cap else "\x00overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    variants.append(variant_row("minus1-V=V1",seq,minus1_V=V1))
    variants.append(variant_row("minus1-V=V+V1",seq,minus1_V=n+V1))
    variants.append(variant_row("minus1-V=2V",seq,minus1_V=2*n))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ppm,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row("V1+1-add-hapax",seq+["\x00a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row("max(V1-1,0)-remove-hapax",rm))
    # comparators (entropy/richness as previously defined)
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
    Hmkn=mkn(freq)[9]
    def adaptive(tokens,alpha,Vx):
        if not tokens or Vx<=0: return 0.0
        counts={}; A=0.0
        for t,tok in enumerate(tokens):
            A+=-math.log((counts.get(tok,0)+alpha)/(t+alpha*Vx),2)
            counts[tok]=counts.get(tok,0)+1
        return A
    adapt_pt=div(adaptive(seq,0.5,n),total)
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
    Hwb,Hfull_wb=wb(freq); Hnsb=nsb_H(freq)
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
    Hpk=dirichlet_H(freq,div(1,n)); Hl=dirichlet_H(freq,1.0)
    Hj=dirichlet_H(freq,0.5)
    Hww=dirichlet_H(freq,div(1,math.sqrt(total)) if total>0 else 0.0)
    Hsb=sb(freq,5,0.4)[1]; Hkatz=katz(freq,5,0.75)[1]; Hjm=jm(freq,0.1)[1]
    ent_comp=[Hsgt,Hfull_sgt,Hsb,Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull_wb,Hpk,Hl,Hj,
              Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
                  r(div(Lideal,total)),r(div(Lterm,total)),r(adapt_pt)]
                 +[r(x) for x in ent_comp]
                 +[r(sd_b),r(Var),r(S2),r(1-S2),r(BP)]
                 +[r(x) for x in rich_all])
    ent_bits=[x/LN2 for x in ent_comp]; sd_bits=sd_b/LN2
    pairs_vs=([r(x-Hbits) for x in ent_bits]+[r(div(x,Hbits)) for x in ent_bits]
              +[r(x-bpt0) for x in ent_bits]
              +[r(div(x,bpt0)) for x in ent_bits]
              +[r(div(x-Hbits,sd_bits)) for x in ent_bits]
              +[r(div(x-bpt0,sd_bits)) for x in ent_bits]
              +[r(x-math.exp(H)) for x in rich_all]
              +[r(div(x,math.exp(H))) for x in rich_all]
              +[r(x-2.0**bpt0) for x in rich_all]
              +[r(div(x,2.0**bpt0)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
            r(div(2*V2,total))]

    indices=[core,prefix,[variants,nv_rows],sens,comparators,pairs_vs,shares]
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        occ=[i for i,t in enumerate(seq) if freq[t]==k]
        bsum=sum(bits_list[i] for i in occ)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=bsum
        sis=[-math.log(ps[x],2) for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(bsum,B_ppm)),r(div(cum[3],B_ppm)),
                         r(mean([bits_list[i] for i in occ])),r(mean(sis)),
                         r(div(sum(1 for i in occ if orders[i]==2),len(occ)))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    occ_gt=[i for i,t in enumerate(seq) if freq[t]>10]
    bsum_gt=sum(bits_list[i] for i in occ_gt)
    sis_gt=[-math.log(ps[x],2) for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(bsum_gt,B_ppm)),r(div(cum[3]+bsum_gt,B_ppm)),
                     r(mean([bits_list[i] for i in occ_gt])),r(mean(sis_gt)),
                     r(div(sum(1 for i in occ_gt if orders[i]==2),
                           len(occ_gt)))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        zk=ppm(tokens)
        return Hb,zk["bpt"],zk["coded_max_share"],zk["esc_pt"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        meanbits=mean([bits_list[i] for i,t in enumerate(seq) if t==v])
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,c2_1,esc1=seq_quantities(loo_tokens)
        Hb2,bpt2,c2_2,esc2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),r(meanbits),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(c2_1),r(c2_1-coded2_0),r(div(c2_1,coded2_0)),
                       r(esc1),r(esc1-esc_pt0),r(div(esc1,esc_pt0)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       r(c2_2),r(c2_2-coded2_0),r(div(c2_2,coded2_0)),
                       r(esc2),r(esc2-esc_pt0),r(div(esc2,esc_pt0))])
    agg=[len(per_id),agg4([p[23] for p in per_id]),
         agg4([p[26] for p in per_id]),agg4([p[11] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[23]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[23]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[23]<0),
           sorted(p[0] for p in per_id if 0<=p[23]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[23]<0.1),
           sorted(p[0] for p in per_id if p[23]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[23],p[11]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[23],p[11]]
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


class TestKinematicsIdentPpm(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1200.053111120161, 5.97041348816, 0.617256776992, 1.115307062785, 0.89661406564, [['fixed', 1206.0, -5.946888879839, 0.995068914693, 5.946888879839], ['bytes8', 1608.0, -407.946888879839, 0.74630168602, 407.946888879839], ['huffman', 1082.0, 118.053111120161, 1.109106387357, -118.053111120161], ['arithmetic-ideal', 1075.984498944821, 124.06861217534, 1.115307062785, -124.06861217534], ['arithmetic-terminated', 1077.984498944821, 122.06861217534, 1.1132378177, -122.06861217534], ['lz78', 1374.0, -173.946888879839, 0.873401099796, 173.946888879839], ['bwt-mtf', 1038.47432397921, 161.578787140951, 1.155592471966, -161.578787140951]], [[2, 19, 0.094527363184], [1, 28, 0.139303482587], [0, 96, 0.477611940299], [-1, 58, 0.28855721393]], [[2, 182], [1, 154], [0, 58]], 394, 1.960199004975, 5.97041348816, 6.857980995128, 2.924178761317, 0.169925001442, 10.539158811108, 0.11748436597, 0.008620689655, 0.223517616228, 0.000672043011, 0.888888888889, [[0, 14], [1, 18], [2, 9], [3, 14], [4, 7], [5, 12], [6, 33], [7, 32], [8, 43], [9, 17], [10, 2]], [['Rb', -1, 5.857980995128], ['Rp', -1, 6.857980995128], ['L1', -1, 6.857980995128], ['L2', -1, 6.857980995128], ['ZB', -1, 6.857980995128], ['PHIS', -1, 6.857980995128], ['deg2rad', -1, 6.857980995128], ['np', -1, 6.857980995128], ['ik', -1, 6.857980995128], ['p', -1, 6.857980995128]], [['u', 2, 1.0], ['print', 0, 10.539158811108], ['i', 0, 8.960001932068], ['round', 0, 8.965784284662], ['norm', -1, 9.022169627021], ['linalg', -1, 8.008084555657], ['np', 0, 3.350497247084], ['e', 0, 7.893084796083], ['i', 0, 8.005624549194], ['A', 0, 7.426264754702]], 1, ['print'], 1, ['np'], [[0, 1, 58, 201, 58.0, 58, 0.0, [[[], 201, 58]]], [1, 58, 153, 200, 2.637931034483, 15, 0.206896551724, [[['np'], 26, 15], [['p'], 15, 12], [['array'], 9, 1], [['phi'], 8, 7], [['u'], 7, 4], [['qs'], 6, 5], [['ValueError'], 5, 1], [['du'], 5, 2], [['dz'], 5, 4], [['h2'], 5, 5]]], [2, 152, 180, 199, 1.184210526316, 7, 0.828947368421, [[['array', 'np'], 9, 7], [['np', 'phi'], 6, 5], [['ValueError', 'p'], 5, 3], [['du', 'dz'], 4, 3], [['cos', 'np'], 3, 1], [['np', 'p'], 3, 3], [['np', 'qs'], 3, 3], [['sin', 'np'], 3, 1], [['u', 'array'], 3, 1], [['PHIS', 'u'], 2, 1]]]], 4.060443010546, 5.383084577114, 1082, 5.845771144279, 6, 116, 1374, 6.835820895522, 4.415532319287, 1038.47432397921, 5.16653892527, 167, 0.826732673267], [[1, 5.857980995128, 5.857980995128, 0.0, 0.0, 0.0, 0.0], [2, 12.715961990255, 6.357980995128, 6.857980995128, 2.170707279664, 0.5, 1.085353639832], [4, 26.43192398051, 6.607980995128, 13.715961990255, 2.07864131717, 0.25, 1.039320658585], [8, 53.863847961021, 6.732980995128, 27.43192398051, 2.037833038591, 0.125, 1.018916519296], [16, 104.008944388795, 6.5005590243, 50.145096427775, 1.930960158362, -0.232421970828, 0.965480079181], [32, 201.084836220858, 6.283901131902, 97.075891832063, 1.933341765966, -0.216657892398, 0.966670882983], [64, 373.206549438448, 5.831352334976, 172.12171321759, 1.855965653365, -0.452548796926, 0.927982826683], [128, 777.894951042052, 6.077304305016, 404.688401603603, 2.084355036675, 0.24595197004, 1.042177518337], [201, 1200.053111120161, 5.97041348816, 422.158160078109, 1.542693019813, -0.106890816856, 0.982411475304]], [[['max-order-0', 201, 1225.32874635809, 6.096162917204, 0.743006206036, 0.71144278607, 0.28855721393, 0.125749429044, 1.021062097172, 0.616915422886, -1.671641791045], ['max-order-1', 201, 1193.465820279111, 5.937640896911, 0.584484185743, 0.233830845771, 1.054726368159, -0.032772591249, 0.994510833912, 0.139303482587, -0.905472636816], ['max-order-3', 201, 1208.597783899857, 6.012924298009, 0.659767586841, 0.044776119403, 2.915422885572, 0.042510809849, 1.007120245513, -0.049751243781, 0.955223880597], ['max-order-4', 201, 1209.597783899857, 6.017899422387, 0.664742711219, 0.029850746269, 3.885572139303, 0.047485934227, 1.007953541965, -0.064676616915, 1.925373134328], ['ppm-A', 201, 1454.75591502035, 7.237591617017, 1.884434905848, 0.094527363184, 1.960199004975, 1.267178128857, 1.212242942866, 0.0, 0.0], ['ppm-B', 201, 1232.391575310766, 6.131301369705, 0.778144658537, 0.094527363184, 1.960199004975, 0.160887881545, 1.026947527481, 0.0, 0.0], ['ppm-D', 201, 1232.391575310766, 6.131301369705, 0.778144658537, 0.094527363184, 1.960199004975, 0.160887881545, 1.026947527481, 0.0, 0.0], ['update-coding-lower', 201, 1225.32874635809, 6.096162917204, 0.743006206036, 0.0, 2.28855721393, 0.125749429044, 1.021062097172, -0.094527363184, 0.328358208955], ['reversed', 201, 1197.829868105821, 5.959352577641, 0.606195866473, 0.094527363184, 1.960199004975, -0.011060910519, 0.998147379484, 0.0, 0.0], ['hapax-merged', 201, 1151.270096800807, 5.727711924382, 0.374555213214, 0.094527363184, 1.865671641791, -0.242701563778, 0.959349287238, 0.0, -0.094527363184], ['hapax-removed', 189, 1076.43552237375, 5.695426044306, 0.342269333137, 0.10582010582, 1.873015873016, -0.274987443854, 0.953941641664, 0.011292742636, -0.087183131959], ['dis-merged', 201, 987.751089307286, 4.914184523917, -0.438972187251, 0.174129353234, 1.572139303483, -1.056228964243, 0.823089478419, 0.07960199005, -0.388059701493], ['cap-2-overflow', 201, 1017.766348954258, 5.063514173902, -0.289642537266, 0.228855721393, 1.686567164179, -0.906899314258, 0.848101087796, 0.134328358209, -0.273631840796], ['cap-5-overflow', 201, 1260.016402630472, 6.268738321545, 0.915581610376, 0.034825870647, 2.049751243781, 0.298324833385, 1.04996719808, -0.059701492537, 0.089552238806], ['cap-10-overflow', 201, 1274.490887300849, 6.340750683089, 0.987593971921, 0.034825870647, 2.07960199005, 0.370337194929, 1.062028734804, -0.059701492537, 0.119402985075], ['minus1-V=V1', 201, 1068.218038444589, 5.314517604202, -0.038639106966, 0.094527363184, 1.960199004975, -0.655895883958, 0.890142301658, 0.0, 0.0], ['minus1-V=V+V1', 201, 1215.78862838557, 6.048699643709, 0.695542932541, 0.094527363184, 1.960199004975, 0.078286155549, 1.013112350711, 0.0, 0.0], ['minus1-V=2V', 201, 1258.053111120161, 6.25897070209, 0.905813990922, 0.094527363184, 1.960199004975, 0.28855721393, 1.04833119423, 0.0, 0.0]], [['N-half', 11.94082697632, 5.97041348816, 2.0], ['N-double', 2.98520674408, -2.98520674408, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['V1+1-add-hapax', 202, 1210.52498060767, 5.9926979238, 0.639541212632, 0.094059405941, 1.965346534653, 0.02228443564, 1.003732477773, -0.000467957243, 0.005147529678], ['max(V1-1,0)-remove-hapax', 200, 1190.573630157307, 5.952868150787, 0.599711439618, 0.095, 1.955, -0.017545337373, 0.997061286055, 0.000472636816, -0.005199004975]], [5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.994507812438, -0.537728606995, -0.923635352783, -0.466433685888, -0.529162845003, -0.617256776992, -0.477708830483, -0.839898264295, -0.404139975832, -0.800605844922, -0.582609888028, -0.675587152198, -0.784517359287, -0.398445465063, -0.412695539851, -0.429231377849, -0.33804317558, -0.425212034853, -0.299822897159, -0.345804544622, -1.248568673302, 0.833427313802, 0.909934444564, 0.845297925409, 0.921875815333, 0.911369146199, 0.89661406564, 0.919987312197, 0.85932326698, 0.932309549978, 0.865904455946, 0.9024171627, 0.886844160201, 0.868599158024, 0.933263338318, 0.930876556428, 0.928106926145, 0.943380274038, 0.928780136301, 0.949781887343, 0.942080302259, 0.790874002985, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -9.958718276968, -5.384661276212, -9.249021630577, -4.67073422104, -5.29888617275, -6.181033743255, -4.783640311013, -8.410502251283, -4.046942732306, -8.017039143137, -5.834089654888, -6.765137524448, -7.855933625474, -3.989919521673, -4.13261571617, -4.298200893114, -3.385068180415, -4.257952335941, -3.002341186714, -3.462788321734, -12.50281145241, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -0.200867050205, -0.818514109029, 7.239431457258, 3.358436432382, 2.682016391509, -1.018327367665, -0.369896068315, 49.767218056178, 12.263506847502, 7.299132949795, 7.299132949795, -51.952852182461, -58.609862478225, -62.412309836275, 0.996796423085, 0.986945729022, 1.115459830108, 1.053562838767, 1.042774789531, 0.983758958758, 0.994100622755, 1.793724559125, 1.195587516161, 1.116411993856, 1.116411993856, 0.171417324407, 0.065246379587, 0.004602124779], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.084068441646, 0.084068441646, 8.407216245382, 7.651051691179, 0.0], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.210456016979, 0.294524458625, 7.892449935301, 6.651051691179, 0.03125], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.275511939822, 0.570036398447, 7.347310234092, 6.066089190458, 0.066666666667], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.094406404693, 0.66444280314, 7.080793728828, 5.651051691179, 0.0], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.132796614457, 0.797239417597, 6.374519613026, 5.329123596292, 0.08], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029935729561, 0.827175147159, 5.987410898964, 5.066089190458, 0.333333333333], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.03053116031, 0.857706307468, 5.234144845114, 4.843696769121, 0.142857142857], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.021870202575, 0.879576510043, 3.280675580072, 4.651051691179, 0.5], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.038038026912, 0.917614536955, 5.071961392943, 4.481126689737, 0.111111111111], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.917614536955, 0.0, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.082385463045, 1.0, 2.411388566786, 3.347386534304, 0.121951219512]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 7.794772815333, 5.350697297353, -0.002459413815, 0.999540567566, 5.966453942993, -0.003959545167, 0.999336805537, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.31810821041, -0.035048500758, 0.993452741504, 5.921531059368, -0.048882428792, 0.991812555548, 0.096446700508, 0.001919337324, 1.020304568528, 1.954314720812, -0.005884284163, 0.996998118993], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6.891495096492, 5.350697297353, -0.002459413815, 0.999540567566, 5.962301805073, -0.008111683087, 0.998641353216, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.31810821041, -0.035048500758, 0.993452741504, 5.920992508573, -0.049420979587, 0.991722352282, 0.096446700508, 0.001919337324, 1.020304568528, 1.954314720812, -0.005884284163, 0.996998118993], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.761065632809, 5.348246172375, -0.004910538793, 0.999082683535, 5.959988125035, -0.010425363125, 0.998253828961, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.927864007302, -0.042549480858, 0.99287327738, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.413174648771, 5.348246172375, -0.004910538793, 0.999082683535, 5.958410400808, -0.012003087352, 0.997989571849, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.956084172517, -0.014329315643, 0.997599945854, 0.090909090909, -0.003618272275, 0.961722488038, 1.964646464646, 0.004447459671, 1.002268881711], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.562567910071, 5.348246172375, -0.004910538793, 0.999082683535, 5.956485149564, -0.013928338596, 0.997667106537, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.96163018775, -0.00878330041, 0.998528862293, 0.090909090909, -0.003618272275, 0.961722488038, 1.964646464646, 0.004447459671, 1.002268881711], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 8.013327977835, 5.348246172375, -0.004910538793, 0.999082683535, 5.963317160442, -0.007096327718, 0.998811417713, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.929816146446, -0.040597341714, 0.993200246215, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 7.581582517257, 5.352519937236, -0.000636773932, 0.999881047022, 5.998713998583, 0.028300510423, 1.004740125701, 0.09, -0.004527363184, 0.952105263158, 1.965, 0.004800995025, 1.002449238579, 5.31742795377, -0.035728757398, 0.99332566571, 6.017441777868, 0.047028289708, 1.007876889901, 0.086734693878, -0.007792669307, 0.917561761547, 1.979591836735, 0.01939283176, 1.00989329742], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 8.318890363934, 5.348246172375, -0.004910538793, 0.999082683535, 5.961077692081, -0.009335796079, 0.998436323364, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.929019158583, -0.041394329577, 0.993066756656, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 5.071961392943, 5.357118359929, 0.003961648761, 1.000740058432, 6.041538039228, 0.071124551067, 1.01191283505, 0.08, -0.014527363184, 0.846315789474, 1.985, 0.024800995025, 1.012652284264, 5.327943927965, -0.025212783203, 0.995290109264, 6.075680597134, 0.105267108974, 1.017631460398, 0.083333333333, -0.011194029851, 0.881578947368, 2.010416666667, 0.050217661692, 1.025618654822], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 8.589022280891, 5.348246172375, -0.004910538793, 0.999082683535, 5.961157681368, -0.009255806792, 0.998449720977, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.905381584676, -0.065031903484, 0.989107638254, 0.10101010101, 0.006482737826, 1.068580542265, 1.944444444444, -0.015754560531, 0.991962774958], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 7.797801555827, 5.348246172375, -0.004910538793, 0.999082683535, 5.956465027524, -0.013948460636, 0.997663736245, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.951115274228, -0.019298213932, 0.996767692226, 0.09595959596, 0.001432232776, 1.015151515152, 1.959595959596, -0.000603045379, 0.999692355022], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 7.582990556045, 5.348246172375, -0.004910538793, 0.999082683535, 5.961906706134, -0.008506782026, 0.998575177072, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.929721603528, -0.040691884632, 0.993184410977, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.860262842099, 5.348246172375, -0.004910538793, 0.999082683535, 6.015098202597, 0.044684714437, 1.007484358416, 0.08, -0.014527363184, 0.846315789474, 1.985, 0.024800995025, 1.012652284264, 5.320659632807, -0.032497078361, 0.993929361662, 5.98835399644, 0.01794050828, 1.003004902142, 0.085858585859, -0.008668777325, 0.908293460925, 1.974747474747, 0.014548469772, 1.007421935087], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.649440401225, 5.350697297353, -0.002459413815, 0.999540567566, 5.977030621028, 0.006617132868, 1.001108320702, 0.095, 0.000472636816, 1.005, 1.965, 0.004800995025, 1.002449238579, 5.31810821041, -0.035048500758, 0.993452741504, 5.961369490625, -0.009043997535, 0.998485197457, 0.096446700508, 0.001919337324, 1.020304568528, 1.964467005076, 0.004268000101, 1.002177330001], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 7.654310432513, 5.348246172375, -0.004910538793, 0.999082683535, 5.962845931391, -0.007567556769, 0.99873249034, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.930676706772, -0.039736781388, 0.99334438369, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 7.312541516123, 5.352519937236, -0.000636773932, 0.999881047022, 5.994787231166, 0.024373743006, 1.004082421269, 0.095, 0.000472636816, 1.005, 1.965, 0.004800995025, 1.002449238579, 5.31742795377, -0.035728757398, 0.99332566571, 5.957913413508, -0.012500074652, 0.99790633016, 0.102040816327, 0.007513453142, 1.079484425349, 1.954081632653, -0.006117372322, 0.996879208536], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 3.383663331671, 5.352519937236, -0.000636773932, 0.999881047022, 5.993906737321, 0.023493249161, 1.003934945077, 0.095, 0.000472636816, 1.005, 1.965, 0.004800995025, 1.002449238579, 5.31742795377, -0.035728757398, 0.99332566571, 5.957913413508, -0.012500074652, 0.99790633016, 0.102040816327, 0.007513453142, 1.079484425349, 1.954081632653, -0.006117372322, 0.996879208536], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 7.987466602263, 5.350697297353, -0.002459413815, 0.999540567566, 5.964191915811, -0.006221572349, 0.998957932753, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.31810821041, -0.035048500758, 0.993452741504, 5.921087979023, -0.049325509137, 0.991738342874, 0.096446700508, 0.001919337324, 1.020304568528, 1.954314720812, -0.005884284163, 0.996998118993], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.575026000292, 5.348246172375, -0.004910538793, 0.999082683535, 5.992112172574, 0.021698684414, 1.003634368785, 0.09, -0.004527363184, 0.952105263158, 1.97, 0.009800995025, 1.005, 5.320659632807, -0.032497078361, 0.993929361662, 5.960009822388, -0.010403665772, 0.998257463107, 0.090909090909, -0.003618272275, 0.961722488038, 1.964646464646, 0.004447459671, 1.002268881711], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 6.843146087819, 5.352519937236, -0.000636773932, 0.999881047022, 5.989520822904, 0.019107334744, 1.003200336925, 0.09, -0.004527363184, 0.952105263158, 1.97, 0.009800995025, 1.005, 5.31742795377, -0.035728757398, 0.99332566571, 5.943852099772, -0.026561388388, 0.995551164347, 0.091836734694, -0.00269062849, 0.971535982814, 1.964285714286, 0.004086709311, 1.00208484409], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 8.631756153839, 5.348246172375, -0.004910538793, 0.999082683535, 5.960509030974, -0.009904457186, 0.998341076844, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.927392622555, -0.043020865605, 0.992794323929, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 8.121151954007, 5.348246172375, -0.004910538793, 0.999082683535, 5.96160926778, -0.00880422038, 0.998525358353, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.929087322624, -0.041326165536, 0.993078173628, 0.09595959596, 0.001432232776, 1.015151515152, 1.954545454545, -0.00565355043, 0.997115828334], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 2.062130219668, 5.365046874501, 0.011890163332, 1.00222114987, 5.973658971434, 0.003245483274, 1.000543594389, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.510265635772, 0.157108924604, 1.029348837159, 6.328094915867, 0.357681427707, 1.059908987613, 0.057142857143, -0.037384506041, 0.604511278195, 2.108571428571, 0.148372423596, 1.075692530819], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 3.016769701791, 5.360973684991, 0.007816973822, 1.001460254994, 5.974074935852, 0.003661447692, 1.000613265346, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.371021542033, 0.017864830864, 1.003337251612, 6.082680814639, 0.112267326479, 1.018803944936, 0.086021505376, -0.008505857808, 0.910016977929, 2.010752688172, 0.050553683197, 1.025790076961], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.704558463872, 5.348246172375, -0.004910538793, 0.999082683535, 5.956420898645, -0.013992589515, 0.997656344985, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.320659632807, -0.032497078361, 0.993929361662, 5.951116670346, -0.019296817814, 0.996767926065, 0.09595959596, 0.001432232776, 1.015151515152, 1.959595959596, -0.000603045379, 0.999692355022], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 3.280675580072, 5.356214312592, 0.003057601424, 1.000571177268, 5.960926123519, -0.009487364641, 0.998410936753, 0.095, 0.000472636816, 1.005, 1.96, -0.000199004975, 0.999898477157, 5.323664856013, -0.029491855155, 0.994490754382, 5.985473098244, 0.015059610084, 1.002522373051, 0.088082901554, -0.00644446163, 0.931824379602, 1.979274611399, 0.019075606424, 1.009731464191], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5.987410898964, 5.353972407513, 0.000815696345, 1.000152376698, 6.012443114446, 0.042029626286, 1.007039650833, 0.085, -0.009527363184, 0.899210526316, 1.98, 0.019800995025, 1.010101522843, 5.31826818053, -0.034888530638, 0.993482624829, 5.967311027188, -0.003102460972, 0.999480360786, 0.087179487179, -0.007347876005, 0.922267206478, 1.979487179487, 0.019288174512, 1.009839906287], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 6.75166461226, 5.352519937236, -0.000636773932, 0.999881047022, 5.943609924407, -0.026803563753, 0.995510601769, 0.1, 0.005472636816, 1.057894736842, 1.95, -0.010199004975, 0.994796954315, 5.31742795377, -0.035728757398, 0.99332566571, 5.918685199638, -0.051728288522, 0.99133589514, 0.09693877551, 0.002411412326, 1.025510204082, 1.954081632653, -0.006117372322, 0.996879208536], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.623746738578, 5.348246172375, -0.004910538793, 0.999082683535, 6.019171497934, 0.048758009774, 1.008166605189, 0.08, -0.014527363184, 0.846315789474, 1.985, 0.024800995025, 1.012652284264, 5.320659632807, -0.032497078361, 0.993929361662, 5.991820935274, 0.021407447114, 1.003585588696, 0.085858585859, -0.008668777325, 0.908293460925, 1.974747474747, 0.014548469772, 1.007421935087], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5.234144845114, 5.355180282114, 0.002023570946, 1.000378014517, 6.027334037135, 0.056920548975, 1.009533769996, 0.085, -0.009527363184, 0.899210526316, 1.98, 0.019800995025, 1.010101522843, 5.320400437405, -0.032756273763, 0.993880942492, 6.013496553795, 0.043083065635, 1.007216094115, 0.082474226804, -0.01205313638, 0.872490504612, 1.989690721649, 0.029491716674, 1.015045266628]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.001006983846, -0.016813066728, -0.065031903484, 0.357681427707], [-0.002570567876, 0.001432232776, -0.037384506041, 0.007513453142], [0.007155417365, -0.006658950033, -0.026803563753, 0.071124551067]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'S', 'a', 'b', 'base', 'c', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'r2'], ['Rp', 'd', 'qs'], [], ['ValueError', 'cos', 'phi', 'sin', 'u'], ['array', 'np', 'p']])
        self.assertEqual(self.band_counts, [0, 19, 3, 0, 5, 3])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 2.062130219668, 0.357681427707, 0.003245483274], ['p', 15, 3.74416109557, 3.016769701791, 0.112267326479, 0.003661447692], ['array', 9, 4.481126689737, 5.071961392943, 0.105267108974, 0.071124551067], ['phi', 8, 4.651051691179, 3.280675580072, 0.015059610084, -0.009487364641], ['u', 7, 4.843696769121, 5.234144845114, 0.043083065635, 0.056920548975], ['qs', 6, 5.066089190458, 5.987410898964, -0.003102460972, 0.042029626286], ['ValueError', 5, 5.329123596292, 7.581582517257, 0.047028289708, 0.028300510423], ['du', 5, 5.329123596292, 7.312541516123, -0.012500074652, 0.024373743006], ['dz', 5, 5.329123596292, 3.383663331671, -0.012500074652, 0.023493249161], ['h2', 5, 5.329123596292, 6.843146087819, -0.026561388388, 0.019107334744]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 6.761065632809, -0.042549480858, -0.010425363125], ['PHIS', 3, 6.066089190458, 6.413174648771, -0.014329315643, -0.012003087352], ['Rp', 3, 6.066089190458, 6.562567910071, -0.00878330041, -0.013928338596], ['S', 3, 6.066089190458, 8.013327977835, -0.040597341714, -0.007096327718], ['a', 3, 6.066089190458, 8.318890363934, -0.041394329577, -0.009335796079], ['b', 3, 6.066089190458, 8.589022280891, -0.065031903484, -0.009255806792], ['base', 3, 6.066089190458, 7.797801555827, -0.019298213932, -0.013948460636], ['c', 3, 6.066089190458, 7.582990556045, -0.040691884632, -0.008506782026], ['cos', 3, 6.066089190458, 6.860262842099, 0.01794050828, 0.044684714437], ['dt', 3, 6.066089190458, 7.654310432513, -0.039736781388, -0.007567556769]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ppm" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

