"""Identifier-ppm parity for hw_interface_check.py (Issue #6529, static, no sim).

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


class TestHwInterfaceCheckIdentPpm(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 1153.608215267324, 5.768041076337, 0.321027915876, 1.058936504543, 0.944343684168, [['fixed', 1200.0, -46.391784732676, 0.961340179389, 46.391784732676], ['bytes8', 1600.0, -446.391784732676, 0.721005134542, 446.391784732676], ['huffman', 1099.0, 54.608215267324, 1.049689003883, -54.608215267324], ['arithmetic-ideal', 1089.402632092141, 64.205583175183, 1.058936504543, -64.205583175183], ['arithmetic-terminated', 1091.402632092141, 62.205583175183, 1.056995998861, -62.205583175183], ['lz78', 1426.0, -272.391784732676, 0.80898191814, 272.391784732676], ['bwt-mtf', 1025.936659513045, 127.67155575428, 1.124443896775, -127.67155575428]], [[2, 27, 0.135], [1, 28, 0.14], [0, 86, 0.43], [-1, 59, 0.295]], [[2, 173], [1, 145], [0, 59]], 377, 1.885, 5.768041076337, 6.784631136458, 3.034637832035, 0.169925001442, 10.862465167424, 0.129391095441, 0.009070341423, 0.226963732259, 0.000537121031, 0.888888888889, [[0, 14], [1, 22], [2, 14], [3, 5], [4, 13], [5, 17], [6, 27], [7, 33], [8, 28], [9, 16], [10, 11]], [['EXPECTED', -1, 5.882643049362], ['PID', -1, 6.882643049362], ['REQUIRED_SIGNALS', -1, 6.882643049362], ['check', -1, 6.882643049362], ['contract', -1, 6.882643049362], ['errors', -1, 6.882643049362], ['names', -1, 6.882643049362], ['get', -1, 6.882643049362], ['s', -1, 6.882643049362], ['s', 0, 4.169925001442]], [['errors', 0, 4.363404730864], ['print', 0, 8.018326647807], ['e', 0, 8.960001932068], ['print', 0, 7.380821783941], ['errors', 0, 5.27110383581], ['errors', 1, 4.643856189775], ['__name__', -1, 10.148223827311], ['exit', -1, 8.019015491093], ['sys', 0, 7.005624549194], ['main', 0, 9.011227255423]], 1, ['freeze'], 1, ['errors'], [[0, 1, 59, 200, 59.0, 59, 0.0, [[[], 200, 59]]], [1, 59, 144, 199, 2.440677966102, 13, 0.28813559322, [[['get'], 16, 5], [['errors'], 15, 13], [['append'], 9, 1], [['key'], 8, 2], [['path'], 8, 7], [['limits'], 7, 3], [['v'], 7, 6], [['contract'], 6, 6], [['parent'], 6, 2], [['want'], 6, 4]]], [2, 143, 171, 198, 1.195804195804, 8, 0.79020979021, [[['append', 'errors'], 9, 8], [['get', 'limits'], 6, 3], [['key', 'want'], 6, 4], [['limits', 'key'], 4, 1], [['Path', '__file__'], 3, 2], [['get', 'contract'], 3, 3], [['get', 'get'], 3, 1], [['get', 'suction'], 3, 2], [['isinstance', 'v'], 3, 3], [['parent', 'parent'], 3, 1]]]], 4.077537443906, 5.495, 1099, 5.93, 6, 120, 1426, 7.13, 4.586313713865, 1025.936659513045, 5.129683297565, 161, 0.800995024876], [[1, 5.882643049362, 5.882643049362, 0.0, 0.0, 0.0, 0.0], [2, 12.765286098724, 6.382643049362, 6.882643049362, 2.169991616287, 0.5, 1.084995808143], [4, 26.530572197447, 6.632643049362, 13.765286098724, 2.078337453016, 0.25, 1.039168726508], [8, 54.061144394895, 6.757643049362, 27.530572197447, 2.037692364588, 0.125, 1.018846182294], [16, 99.540984171281, 6.221311510705, 45.479839776386, 1.841266685814, -0.536331538657, 0.920633342907], [32, 195.264471752427, 6.102014742263, 95.723487581146, 1.961648996924, -0.119296768442, 0.980824498462], [64, 306.514250861338, 4.789285169708, 111.24977910891, 1.569738970487, -1.312729572555, 0.784869485243], [128, 690.514362617549, 5.39464345795, 384.000111756211, 2.252796927638, 0.605358288241, 1.126398463819], [200, 1153.608215267325, 5.768041076337, 463.093852649776, 1.670650572559, 0.373397618387, 1.069216366438]], [[['max-order-0', 200, 1220.683189720037, 6.1034159486, 0.656402788139, 0.705, 0.295, 0.335374872264, 1.058143634524, 0.57, -1.59], ['max-order-1', 200, 1137.724831872433, 5.688624159362, 0.241610998901, 0.275, 1.02, -0.079416916974, 0.986231561821, 0.14, -0.865], ['max-order-3', 200, 1165.292713441596, 5.826463567208, 0.379450406747, 0.075, 2.81, 0.058422490871, 1.010128653749, -0.06, 0.925], ['max-order-4', 200, 1173.199604037205, 5.865998020186, 0.418984859725, 0.04, 3.77, 0.097956943849, 1.016982705663, -0.095, 1.885], ['ppm-A', 200, 1411.283028666523, 7.056415143333, 1.609401982872, 0.135, 1.885, 1.288374066996, 1.223364232318, 0.0, 0.0], ['ppm-B', 200, 1199.76680751358, 5.998834037568, 0.551820877107, 0.135, 1.885, 0.230792961231, 1.040012364367, 0.0, 0.0], ['ppm-D', 200, 1199.76680751358, 5.998834037568, 0.551820877107, 0.135, 1.885, 0.230792961231, 1.040012364367, 0.0, 0.0], ['update-coding-lower', 200, 1220.683189720037, 6.1034159486, 0.656402788139, 0.0, 2.295, 0.335374872264, 1.058143634524, -0.135, 0.41], ['reversed', 200, 1150.43282324177, 5.752164116209, 0.305150955748, 0.135, 1.885, -0.015876960128, 0.99724742596, 0.0, 0.0], ['hapax-merged', 200, 1081.179606341895, 5.405898031709, -0.041115128751, 0.15, 1.745, -0.362143044627, 0.937215591943, 0.015, -0.14], ['hapax-removed', 184, 997.243387245371, 5.419801017638, -0.027212142823, 0.146739130435, 1.782608695652, -0.348240058699, 0.939625939883, 0.011739130435, -0.102391304348], ['dis-merged', 200, 933.932787452794, 4.669663937264, -0.777349223197, 0.2, 1.49, -1.098377139073, 0.809575361109, 0.065, -0.395], ['cap-2-overflow', 200, 974.561857416863, 4.872809287084, -0.574203873376, 0.26, 1.64, -0.895231789252, 0.8447944844, 0.125, -0.245], ['cap-5-overflow', 200, 1181.022751120445, 5.905113755602, 0.458100595142, 0.11, 1.935, 0.137072679266, 1.023764164896, -0.025, 0.05], ['cap-10-overflow', 200, 1171.274579708096, 5.85637289854, 0.40935973808, 0.135, 1.91, 0.088331822204, 1.015314007136, 0.0, 0.025], ['minus1-V=V1', 200, 1042.532275354976, 5.212661376775, -0.234351783686, 0.135, 1.885, -0.555379699562, 0.903714330011, 0.0, 0.0], ['minus1-V=V+V1', 200, 1174.032578094233, 5.870162890471, 0.42314973001, 0.135, 1.885, 0.102121814135, 1.01770476541, 0.0, 0.0], ['minus1-V=2V', 200, 1212.608215267324, 6.063041076337, 0.616027915876, 0.135, 1.885, 0.295, 1.051143879888, 0.0, 0.0]], [['N-half', 11.536082152673, 5.768041076337, 2.0], ['N-double', 2.884020538168, -2.884020538168, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['V1+1-add-hapax', 201, 1164.079876329812, 5.791442170795, 0.344429010334, 0.134328358209, 1.890547263682, 0.023401094458, 1.004057026319, -0.000671641791, 0.005547263682], ['max(V1-1,0)-remove-hapax', 199, 1144.136302262885, 5.749428654587, 0.302415494127, 0.13567839196, 1.879396984925, -0.018612421749, 0.996773181483, 0.00067839196, -0.005603015075]], [5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.738556026805, -0.127047531623, -0.531255346045, -0.151896696445, -0.240187773232, -0.321027915876, -0.222543449852, -0.621703601476, -0.047267490205, -0.508154968223, -0.303312114955, -0.38976077371, -0.492664048649, -0.110172675614, -0.111837134947, -0.129703104889, -0.075828456051, -0.070429770536, -0.027858876298, -0.033266859438, -0.730627114694, 0.871957217879, 0.977973885771, 0.907896747091, 0.973665808819, 0.958358865678, 0.944343684168, 0.961417845867, 0.892215815864, 0.991805278503, 0.911901638442, 0.947415056353, 0.932427531539, 0.914587284985, 0.980899464106, 0.980610898316, 0.977513491466, 0.986853690005, 0.98778965517, 0.995170132125, 0.99423255504, 0.873331846111, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -8.363490371859, -1.438700340843, -6.015994468113, -1.720095039683, -2.719912986904, -3.635355729398, -2.52010671175, -7.040240545582, -0.535262302223, -5.754403227238, -3.434740034641, -4.413694235704, -5.578982335662, -1.247607599561, -1.266456121673, -1.468772347077, -0.858689847594, -0.797554533972, -0.315477005446, -0.376717606397, -8.273702491597, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 13.648268301972, 12.505411159115, 20.425411159115, 22.475059400321, 12.864142981364, 9.635845941723, 16.914439635405, 54.78886186334, 20.771866308206, 5.505411159115, 5.505411159115, -43.547717223456, -50.322658831885, -54.199588840885, 1.25045180801, 1.22947986993, 1.374815400824, 1.412427359824, 1.236062758798, 1.176822068882, 1.310387508103, 2.005400041155, 1.381173007266, 1.101026749191, 1.101026749191, 0.200879974513, 0.076556775594, 0.005413381517], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.123422782887, 0.123422782887, 8.898846018096, 7.643856189775, 0.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.175640065071, 0.299062847958, 7.236422214155, 6.643856189775, 0.071428571429], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.141277482247, 0.440340330205, 6.036254227858, 6.058893689054, 0.185185185185], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.213261721808, 0.653602052013, 6.833902063321, 5.643856189775, 0.111111111111], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.027006360274, 0.680608412287, 6.230951815231, 5.321928094887, 0.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.063227250379, 0.743835662665, 4.052193081426, 5.058893689054, 0.166666666667], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.049135535179, 0.792971197844, 4.048796931688, 4.836501267717, 0.214285714286], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.074015378286, 0.866986576129, 5.336546777898, 4.643856189775, 0.3125], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.041681174711, 0.90866775084, 5.342638396491, 4.473931188332, 0.222222222222], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.90866775084, 0.0, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.09133224916, 1.0, 3.398762353208, 3.69041089197, 0.096774193548]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 4.382929888137, 5.445049277001, -0.00196388346, 0.999639456818, 5.845290430541, 0.077249354205, 1.013392649806, 0.120603015075, -0.014396984925, 0.893355667225, 1.909547738693, 0.024547738693, 1.013022673047, 5.413849610121, -0.033163550339, 0.993911608186, 5.783641080229, 0.015600003892, 1.002704558391, 0.127551020408, -0.007448979592, 0.944822373394, 1.897959183673, 0.012959183673, 1.006874898501], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3.166210815235, 5.442585834812, -0.004427325649, 0.99918720122, 5.829332097777, 0.061291021441, 1.010625968267, 0.125628140704, -0.009371859296, 0.930578820026, 1.904522613065, 0.019522613065, 1.010356823907, 5.41589081255, -0.031122347911, 0.994286346114, 5.794460222916, 0.02641914658, 1.004580263252, 0.126903553299, -0.008096446701, 0.940026320737, 1.89847715736, 0.01347715736, 1.007149685602], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 5.342638396491, 5.451502606223, 0.004489445762, 1.000824203216, 5.782434431212, 0.014393354875, 1.002495362756, 0.13567839196, 0.00067839196, 1.005025125628, 1.889447236181, 0.004447236181, 1.002359276489, 5.426437828822, -0.020575331639, 0.996222639632, 5.875683168317, 0.107642091981, 1.018661810926, 0.130890052356, -0.004109947644, 0.969555943378, 1.926701570681, 0.041701570681, 1.022122849167], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 7.823291416841, 5.445049277001, -0.00196388346, 0.999639456818, 5.727549512547, -0.04049156379, 0.992980014661, 0.140703517588, 0.005703517588, 1.042248278429, 1.874371859296, -0.010628140704, 0.99436172907, 5.413849610121, -0.033163550339, 0.993911608186, 5.680742429531, -0.087298646806, 0.984865113537, 0.142857142857, 0.007857142857, 1.058201058201, 1.867346938776, -0.017653061224, 0.990634980783], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 6.353530765262, 5.445049277001, -0.00196388346, 0.999639456818, 5.753528568982, -0.014512507355, 0.997483979888, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.733428294261, -0.034612782076, 0.993999213664, 0.137755102041, 0.002755102041, 1.020408163265, 1.882653061224, -0.002346938776, 0.998754939642], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 6.230951815231, 5.446881075878, -0.000132084582, 0.999975751007, 5.757460312145, -0.010580764192, 0.9981656226, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413694593809, -0.033318566651, 0.993883149229, 5.735456097417, -0.03258497892, 0.99435077204, 0.133333333333, -0.001666666667, 0.987654320988, 1.887179487179, 0.002179487179, 1.00115622662], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 7.958934365772, 5.442585834812, -0.004427325649, 0.99918720122, 5.761046542919, -0.006994533418, 0.998787364146, 0.140703517588, 0.005703517588, 1.042248278429, 1.874371859296, -0.010628140704, 0.99436172907, 5.41589081255, -0.031122347911, 0.994286346114, 5.727368169282, -0.040672907055, 0.992948575345, 0.142131979695, 0.007131979695, 1.052829479225, 1.868020304569, -0.016979695431, 0.990992204015], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 4.860104935372, 5.448340845001, 0.001327684541, 1.000243745426, 5.762861285438, -0.005179790899, 0.999101984395, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.415073507865, -0.031939652596, 0.99413629972, 5.74339365727, -0.024647419067, 0.995726899524, 0.139175257732, 0.004175257732, 1.030927835052, 1.886597938144, 0.001597938144, 1.000847712543], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 2.80097659646, 5.455377304777, 0.008364144317, 1.001535546926, 5.760655854174, -0.007385222163, 0.998719630796, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.473190936578, 0.026177776117, 1.004805895515, 5.860780010887, 0.092738934551, 1.016078064168, 0.135135135135, 0.000135135135, 1.001001001001, 1.924324324324, 0.039324324324, 1.020861710517], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9.168820746169, 5.442585834812, -0.004427325649, 0.99918720122, 5.760697410339, -0.007343665997, 0.99872683535, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.41589081255, -0.031122347911, 0.994286346114, 5.728303451434, -0.039737624903, 0.993110724356, 0.137055837563, 0.002055837563, 1.015228426396, 1.878172588832, -0.006827411168, 0.996378031211], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 3.95918650016, 5.455860978348, 0.008847817887, 1.001624343035, 5.763205593812, -0.004835482525, 0.999161676822, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.483515185064, 0.036502024603, 1.006701291796, 5.889465601329, 0.121424524993, 1.021051258718, 0.125, -0.01, 0.925925925926, 1.95652173913, 0.07152173913, 1.037942567178], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 6.330011514672, 5.445049277001, -0.00196388346, 0.999639456818, 5.753697051533, -0.014344024804, 0.997513189554, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.734585877284, -0.033455199053, 0.994199902773, 0.132653061224, -0.002346938776, 0.98261526833, 1.887755102041, 0.002755102041, 1.001461592595], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 7.531789177082, 5.445049277001, -0.00196388346, 0.999639456818, 5.762396750502, -0.005644325835, 0.999021448398, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.717760481077, -0.05028059526, 0.991282899238, 0.137755102041, 0.002755102041, 1.020408163265, 1.877551020408, -0.007448979592, 0.996048286689], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.411341343345, 5.442585834812, -0.004427325649, 0.99918720122, 5.810237484557, 0.042196408221, 1.007315552657, 0.130653266332, -0.004346733668, 0.967801972827, 1.899497487437, 0.014497487437, 1.007690974768, 5.41589081255, -0.031122347911, 0.994286346114, 5.781052283562, 0.013011207225, 1.002255741083, 0.131979695431, -0.003020304569, 0.977627373566, 1.893401015228, 0.008401015228, 1.004456772004], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.323368630204, 5.442585834812, -0.004427325649, 0.99918720122, 5.781481089982, 0.013440013646, 1.00233008286, 0.130653266332, -0.004346733668, 0.967801972827, 1.894472361809, 0.009472361809, 1.005025125628, 5.41589081255, -0.031122347911, 0.994286346114, 5.748067701217, -0.01997337512, 0.996537234244, 0.131979695431, -0.003020304569, 0.977627373566, 1.888324873096, 0.003324873096, 1.001763858407], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.506456119, 5.442585834812, -0.004427325649, 0.99918720122, 5.752707090382, -0.015333985954, 0.997341560895, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.41589081255, -0.031122347911, 0.994286346114, 5.757207539287, -0.01083353705, 0.998121799601, 0.131979695431, -0.003020304569, 0.977627373566, 1.888324873096, 0.003324873096, 1.001763858407], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 4.026697346909, 5.450594015935, 0.003580855474, 1.000657397985, 5.788897090964, 0.020856014627, 1.00361578816, 0.130653266332, -0.004346733668, 0.967801972827, 1.894472361809, 0.009472361809, 1.005025125628, 5.421584345186, -0.025428815275, 0.995331603849, 5.846814528366, 0.07877345203, 1.013656881251, 0.119791666667, -0.015208333333, 0.887345679012, 1.921875, 0.036875, 1.019562334218], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 3.339749754365, 5.449554789324, 0.002541628863, 1.000466609642, 5.76249723266, -0.005543843677, 0.999038868898, 0.13567839196, 0.00067839196, 1.005025125628, 1.889447236181, 0.004447236181, 1.002359276489, 5.417756926344, -0.029256234117, 0.994628940071, 5.822500637804, 0.054459561468, 1.009441604307, 0.119170984456, -0.015829015544, 0.882748033007, 1.922279792746, 0.037279792746, 1.01977707838], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.90102932362, 5.442585834812, -0.004427325649, 0.99918720122, 5.76402135579, -0.004019720547, 0.999303104729, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.41589081255, -0.031122347911, 0.994286346114, 5.735587883149, -0.032453193188, 0.994373619612, 0.137055837563, 0.002055837563, 1.015228426396, 1.878172588832, -0.006827411168, 0.996378031211], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.409271702114, 5.448340845001, 0.001327684541, 1.000243745426, 5.798747140039, 0.030706063702, 1.005323482149, 0.130653266332, -0.004346733668, 0.967801972827, 1.894472361809, 0.009472361809, 1.005025125628, 5.415073507865, -0.031939652596, 0.99413629972, 5.831549422229, 0.063508345892, 1.011010383777, 0.118556701031, -0.016443298969, 0.878197785414, 1.917525773196, 0.032525773196, 1.017255052093], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 6.646396208888, 5.450594015935, 0.003580855474, 1.000657397985, 5.792165736749, 0.024124660412, 1.004182470286, 0.130653266332, -0.004346733668, 0.967801972827, 1.894472361809, 0.009472361809, 1.005025125628, 5.421584345186, -0.025428815275, 0.995331603849, 5.758609190725, -0.009431885611, 0.998364802628, 0.130208333333, -0.004791666667, 0.96450617284, 1.895833333333, 0.010833333333, 1.005747126437], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 8.675854063909, 5.445049277001, -0.00196388346, 0.999639456818, 5.759810614877, -0.008230461459, 0.998573092433, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.696416955355, -0.071624120982, 0.987582591727, 0.137755102041, 0.002755102041, 1.020408163265, 1.872448979592, -0.012551020408, 0.993341633736], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3.510578629168, 5.442585834812, -0.004427325649, 0.99918720122, 5.847950774803, 0.079909698466, 1.013853871255, 0.120603015075, -0.014396984925, 0.893355667225, 1.909547738693, 0.024547738693, 1.013022673047, 5.41589081255, -0.031122347911, 0.994286346114, 5.797429575712, 0.029388499375, 1.005095057228, 0.126903553299, -0.008096446701, 0.940026320737, 1.89847715736, 0.01347715736, 1.007149685602], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 7.122168067562, 5.445049277001, -0.00196388346, 0.999639456818, 5.762277185854, -0.005763890483, 0.999000719585, 0.140703517588, 0.005703517588, 1.042248278429, 1.879396984925, -0.005603015075, 0.997027578209, 5.413849610121, -0.033163550339, 0.993911608186, 5.764608533468, -0.003432542869, 0.999404903186, 0.137755102041, 0.002755102041, 1.020408163265, 1.882653061224, -0.002346938776, 0.998754939642], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 8.379548078211, 5.442585834812, -0.004427325649, 0.99918720122, 5.727828474693, -0.040212601644, 0.993028378073, 0.13567839196, 0.00067839196, 1.005025125628, 1.879396984925, -0.005603015075, 0.997027578209, 5.41589081255, -0.031122347911, 0.994286346114, 5.692090064147, -0.07595101219, 0.98683244256, 0.137055837563, 0.002055837563, 1.015228426396, 1.873096446701, -0.011903553299, 0.993685117613], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 4.757844109012, 5.449554789324, 0.002541628863, 1.000466609642, 5.761148826409, -0.006892249928, 0.998805096941, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.417756926344, -0.029256234117, 0.994628940071, 5.782253691288, 0.014212614951, 1.002464028041, 0.129533678756, -0.005466321244, 0.959508731529, 1.901554404145, 0.016554404145, 1.008782177265], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 7.207256339681, 5.445049277001, -0.00196388346, 0.999639456818, 5.757612947329, -0.010428129008, 0.998192084822, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.746829990183, -0.021211086153, 0.996322653415, 0.132653061224, -0.002346938776, 0.98261526833, 1.887755102041, 0.002755102041, 1.001461592595], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 1.887202606791, 5.448340845001, 0.001327684541, 1.000243745426, 5.799156990386, 0.03111591405, 1.005394537528, 0.130653266332, -0.004346733668, 0.967801972827, 1.899497487437, 0.014497487437, 1.007690974768, 5.415073507865, -0.031939652596, 0.99413629972, 5.835839368916, 0.067798292579, 1.011754127906, 0.118556701031, -0.016443298969, 0.878197785414, 1.922680412371, 0.037680412371, 1.019989608685], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 6.078287336748, 5.445049277001, -0.00196388346, 0.999639456818, 5.758388127911, -0.009652948426, 0.99832647717, 0.13567839196, 0.00067839196, 1.005025125628, 1.884422110553, -0.000577889447, 0.999693427349, 5.413849610121, -0.033163550339, 0.993911608186, 5.745703089443, -0.022337986893, 0.996127283666, 0.132653061224, -0.002346938776, 0.98261526833, 1.887755102041, 0.002755102041, 1.001461592595]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.00256682008, -0.01083353705, -0.087298646806, 0.121424524993], [-0.003214300545, -0.002346938776, -0.016443298969, 0.007857142857], [0.005927337639, -0.005644325835, -0.04049156379, 0.079909698466]])
        self.assertEqual(self.bands, [[], ['args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'items', 'json', 'missing', 'print', 'sys', 'walk', 'x'], ['path', 'suction'], [], ['Path', '__file__', 'errors', 'isinstance', 'key', 'limits', 'parent', 'resolve', 'v', 'want'], ['append', 'get']])
        self.assertEqual(self.band_counts, [0, 15, 2, 0, 10, 2])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 3.95918650016, 0.121424524993, -0.004835482525], ['errors', 15, 3.736965594166, 2.80097659646, 0.092738934551, -0.007385222163], ['append', 9, 4.473931188332, 5.342638396491, 0.107642091981, 0.014393354875], ['key', 8, 4.643856189775, 4.026697346909, 0.07877345203, 0.020856014627], ['path', 8, 4.643856189775, 6.646396208888, -0.009431885611, 0.024124660412], ['limits', 7, 4.836501267717, 3.339749754365, 0.054459561468, -0.005543843677], ['v', 7, 4.836501267717, 4.757844109012, 0.014212614951, -0.006892249928], ['contract', 6, 5.058893689054, 4.860104935372, -0.024647419067, -0.005179790899], ['parent', 6, 5.058893689054, 5.409271702114, 0.063508345892, 0.030706063702], ['want', 6, 5.058893689054, 1.887202606791, 0.067798292579, 0.03111591405]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 3.166210815235, 0.02641914658, 0.061291021441], ['cols', 3, 6.058893689054, 7.958934365772, -0.040672907055, -0.006994533418], ['freeze', 3, 6.058893689054, 9.168820746169, -0.039737624903, -0.007343665997], ['isinstance', 3, 6.058893689054, 5.411341343345, 0.013011207225, 0.042196408221], ['items', 3, 6.058893689054, 5.323368630204, -0.01997337512, 0.013440013646], ['json', 3, 6.058893689054, 5.506456119, -0.01083353705, -0.015333985954], ['missing', 3, 6.058893689054, 5.90102932362, -0.032453193188, -0.004019720547], ['resolve', 3, 6.058893689054, 3.510578629168, 0.029388499375, 0.079909698466], ['sys', 3, 6.058893689054, 8.379548078211, -0.07595101219, -0.040212601644], ['Path', 4, 5.643856189775, 4.382929888137, 0.015600003892, 0.077249354205]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ppm" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

