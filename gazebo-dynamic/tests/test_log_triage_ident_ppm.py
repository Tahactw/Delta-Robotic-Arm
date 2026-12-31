"""Identifier-ppm parity for log_triage.py (Issue #6531, static, no sim).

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


class TestLogTriageIdentPpm(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 7843.040885569138, 7.378213438917, 0.250768814001, 1.035183551357, 0.966012258106, [['fixed', 8504.0, -660.959114430862, 0.922276679865, 660.959114430862], ['bytes8', 8504.0, -660.959114430862, 0.922276679865, 660.959114430862], ['huffman', 7606.0, 237.040885569138, 1.03116498627, -237.040885569138], ['arithmetic-ideal', 7576.473636285627, 266.567249283512, 1.035183551357, -266.567249283512], ['arithmetic-terminated', 7578.473636285627, 264.567249283512, 1.034910360843, -264.567249283512], ['lz78', 9533.0, -1689.959114430862, 0.822725363009, 1689.959114430862], ['bwt-mtf', 7236.36542113873, 606.675464430408, 1.08383704099, -606.675464430408]], [[2, 92, 0.086547507056], [1, 154, 0.144873000941], [0, 610, 0.573847601129], [-1, 207, 0.194731890875]], [[2, 971], [1, 817], [0, 207]], 1995, 1.876763875823, 7.378213438917, 8.430452551666, 3.432645968465, 0.169925001442, 13.860891966963, 0.083185279405, 0.002898550725, 0.179112770255, 6.7213382e-05, 0.888888888889, [[0, 36], [1, 85], [2, 72], [3, 43], [4, 29], [5, 33], [6, 66], [7, 107], [8, 149], [9, 177], [10, 144], [11, 91], [12, 27], [13, 4]], [['DEFAULT_TORQUE_CAP', -1, 7.693486957499], ['DEFAULT_CLOSURE_WARN_MM', -1, 8.693486957499], ['DEFAULT_CLOSURE_FAIL_MM', -1, 8.693486957499], ['DEFAULT_BURST_ROWS', -1, 8.693486957499], ['DEFAULT_MAX_SATURATION_PCT', -1, 8.693486957499], ['DEFAULT_STALE_GAP_FACTOR', -1, 8.693486957499], ['TORQUE_COLUMNS', -1, 8.693486957499], ['FROZEN_COLUMNS', -1, 8.693486957499], ['REQUIRED_COLUMNS', -1, 8.693486957499], ['TORQUE_COLUMNS', 0, 4.169925001442]], [['thresholds', 0, 7.773354250822], ['any', 0, 11.485689570895], ['anomalies', 0, 6.906890595609], ['r', 1, 3.169925001442], ['r', 1, 7.467605550083], ['results', 2, 1.0], ['__name__', -1, 12.317787606171], ['exit', -1, 10.313048119744], ['sys', 0, 10.308339030139], ['main', 0, 8.72451385312]], 1, ['action'], 1, ['parser'], [[0, 1, 207, 1063, 207.0, 207, 0.0, [[[], 1063, 207]]], [1, 207, 816, 1062, 3.942028985507, 28, 0.183574879227, [[['r'], 35, 26], [['triage'], 31, 13], [['int'], 29, 28], [['str'], 26, 21], [['thresholds'], 24, 19], [['anomalies'], 22, 15], [['float'], 20, 16], [['path'], 19, 12], [['DataError'], 16, 7], [['append'], 15, 8]]], [2, 815, 969, 1061, 1.188957055215, 8, 0.826993865031, [[['add_argument', 'parser'], 10, 4], [['DataError', 'path'], 9, 6], [['check', 'anomalies'], 8, 8], [['triage', 'sum'], 7, 6], [['parser', 'type'], 6, 2], [['thresholds', 'Thresholds'], 6, 5], [['_write_fixture', 'directory'], 5, 5], [['anomalies', 'r'], 5, 3], [['check', 'main'], 5, 1], [['float', 'default'], 5, 5]]]], 5.332718793265, 7.155221072437, 7606, 7.748824082785, 8, 587, 9533, 8.96801505174, 5.551885693752, 7236.36542113873, 6.807493340676, 914, 0.859022556391], [[1, 7.693486957499, 7.693486957499, 0.0, 0.0, 0.0, 0.0], [2, 16.386973914999, 8.193486957499, 8.693486957499, 2.129980073473, 0.5, 1.064990036737], [4, 33.773947829997, 8.443486957499, 17.386973914999, 2.061024079564, 0.25, 1.030512039782], [8, 68.547895659995, 8.568486957499, 34.773947829997, 2.029608620379, 0.125, 1.01480431019], [16, 134.94871908739, 8.434294942962, 66.400823427396, 1.968677780522, -0.134192014537, 0.984338890261], [32, 233.726336172475, 7.30394800539, 98.777617085084, 1.731964095347, -1.130346937572, 0.865982047674], [64, 465.037896242678, 7.266217128792, 231.311560070203, 1.989668361119, -0.037730876598, 0.99483418056], [128, 926.092826818978, 7.235100209523, 461.054930576299, 1.991435180448, -0.031116919269, 0.995717590224], [256, 1841.043884474297, 7.191577673728, 914.951057655319, 1.987969057916, -0.043522535796, 0.993984528958], [1063, 7843.040885569135, 7.378213438917, 6001.997001094838, 4.260105341166, 0.18663576519, 1.025951991852]], [[['max-order-0', 1063, 8193.737476541644, 7.708125565891, 0.580680940975, 0.805268109125, 0.194731890875, 0.329912126973, 1.044714364758, 0.71872060207, -1.682031984948], ['max-order-1', 1063, 7795.313274049602, 7.333314462888, 0.205869837972, 0.231420507996, 0.963311382879, -0.04489897603, 0.99391465476, 0.144873000941, -0.913452492944], ['max-order-3', 1063, 7897.321841882969, 7.429277367717, 0.301832742801, 0.038570084666, 2.838193791157, 0.051063928799, 1.006920906968, -0.047977422389, 0.961429915334], ['max-order-4', 1063, 7921.906804383691, 7.452405272233, 0.324960647317, 0.016933207902, 3.821260583255, 0.074191833316, 1.010055528202, -0.069614299153, 1.944496707432], ['ppm-A', 1063, 9486.495891028826, 8.924267065878, 1.796822440963, 0.086547507056, 1.876763875823, 1.546053626961, 1.209543087871, 0.0, 0.0], ['ppm-B', 1063, 8013.708304225655, 7.538766043486, 0.41132141857, 0.086547507056, 1.876763875823, 0.160552604569, 1.02176036325, 0.0, 0.0], ['ppm-D', 1063, 8013.708304225655, 7.538766043486, 0.41132141857, 0.086547507056, 1.876763875823, 0.160552604569, 1.02176036325, 0.0, 0.0], ['update-coding-lower', 1063, 8193.737476541644, 7.708125565891, 0.580680940975, 0.0, 2.194731890875, 0.329912126973, 1.044714364758, -0.086547507056, 0.317968015052], ['reversed', 1063, 7857.893797153815, 7.392186074463, 0.264741449547, 0.086547507056, 1.876763875823, 0.013972635545, 1.001893769496, 0.0, 0.0], ['hapax-merged', 1063, 7611.320923948535, 7.160226645295, 0.032782020379, 0.090310442145, 1.821260583255, -0.217986793622, 0.970455341876, 0.003762935089, -0.055503292568], ['hapax-removed', 1025, 7360.434213544435, 7.180911427848, 0.053466802932, 0.091707317073, 1.828292682927, -0.197302011069, 0.973258836614, 0.005159810018, -0.048471192896], ['dis-merged', 1063, 7070.433454714502, 6.65139553595, -0.476049088966, 0.11665098777, 1.69896519285, -0.726817902968, 0.901491342181, 0.030103480715, -0.177798682973], ['cap-2-overflow', 1063, 4771.897328704687, 4.489084975263, -2.638359649653, 0.432737535278, 1.187206020696, -2.889128463654, 0.608424385175, 0.346190028222, -0.689557855127], ['cap-5-overflow', 1063, 7007.798666296997, 6.592472875162, -0.534971749754, 0.170272812794, 1.64252116651, -0.785740563756, 0.893505308533, 0.083725305738, -0.234242709313], ['cap-10-overflow', 1063, 7779.919472857006, 7.318832994221, 0.191388369305, 0.084666039511, 1.850423330198, -0.059380444696, 0.991951920992, -0.001881467545, -0.026340545626], ['minus1-V=V1', 1063, 7336.8100806496, 6.901985024129, -0.225459600786, 0.086547507056, 1.876763875823, -0.476228414788, 0.9354547793, 0.0, 0.0], ['minus1-V=V+V1', 1063, 7893.37313874031, 7.425562689314, 0.298118064398, 0.086547507056, 1.876763875823, 0.047349250396, 1.006417441131, 0.0, 0.0], ['minus1-V=2V', 1063, 8050.040885569138, 7.572945329792, 0.445500704876, 0.086547507056, 1.876763875823, 0.194731890875, 1.026392824291, 0.0, 0.0]], [['N-half', 14.756426877835, 7.378213438917, 2.0], ['N-double', 3.689106719459, -3.689106719459, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['V1+1-add-hapax', 1064, 7856.797672564285, 7.384208338876, 0.25676371396, 0.086466165414, 1.877819548872, 0.005994899959, 1.000812513762, -8.1341642e-05, 0.001055673049], ['max(V1-1,0)-remove-hapax', 1062, 7831.236546770502, 7.37404571259, 0.246601087674, 0.086629001883, 1.875706214689, -0.004167726327, 0.999435130691, 8.1494828e-05, -0.001057661134]], [6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.4606716645, -0.101265094888, -0.308433258641, -0.104771274749, -0.145157926, -0.250768814001, -0.162411853701, -0.447842049946, -0.099091139288, -0.380393000565, -0.197325189923, -0.277344005826, -0.374263077454, -0.104416193978, -0.110978043341, -0.120372208231, -0.079508698829, -0.074088510984, -0.070181066903, -0.072535680279, -0.755562057811, 0.937563250465, 0.986275119888, 0.958196755733, 0.985799912727, 0.98032614166, 0.966012258106, 0.97798764497, 0.939302101565, 0.986569765146, 0.948443752175, 0.973255695087, 0.962410411664, 0.949274566187, 0.985848038303, 0.984958683527, 0.98368545323, 0.989223854868, 0.989958475504, 0.990488067676, 0.990168937117, 0.897595527147, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -11.213163054506, -2.464883578066, -7.507543196355, -2.550227152477, -3.53327460386, -6.103938698796, -3.953250737727, -10.900878685819, -2.411967541552, -9.259108099807, -4.803072773678, -6.75080279332, -9.109900252552, -2.541584166833, -2.701305487949, -2.929967918889, -1.935313310816, -1.803381058896, -1.708270352099, -1.765583761524, -18.39106071613, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 58.684388935202, 57.780730398616, 78.598641051853, 76.639997905302, 61.918473417713, 48.308535276665, 69.347448556111, 201.050138591323, 86.867558844154, 68.634388935202, 68.634388935202, -136.805498734045, -160.016634658235, -166.170879173924, 1.352743506062, 1.347311743267, 1.472445240028, 1.460672114957, 1.372183127399, 1.290375727096, 1.416837639175, 2.208483756376, 1.5221485275, 1.412551539323, 1.412551539323, 0.177681626278, 0.038162793175, 0.001170505669], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.050840549168, 0.050840549168, 10.493276467521, 10.053925881531, 0.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.10160197996, 0.152442529127, 9.960856035991, 9.053925881531, 0.0125], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.099318831684, 0.251761360811, 9.616810587705, 8.46896338081, 0.037037037037], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.103711215646, 0.355472576458, 8.841427223979, 8.053925881531, 0.076086956522], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.091793527492, 0.44726610395, 8.469886931212, 7.731997786644, 0.058823529412], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.049931503482, 0.497197607432, 8.158642151764, 7.46896338081, 0.104166666667], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.108735417867, 0.605933025298, 6.768383555855, 7.246570959473, 0.150793650794], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.040250493313, 0.646183518611, 7.892156617895, 7.053925881531, 0.125], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057395005766, 0.703578524377, 7.145259950061, 6.884000880089, 0.047619047619], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027490937383, 0.73106946176, 7.187084862474, 6.731997786644, 0.033333333333], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.26893053824, 1.0, 5.550613702091, 5.967496665756, 0.113157894737]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.028034008547, 7.125925218149, -0.001519406767, 0.99978682307, 7.376017579162, -0.002195859756, 0.999702385981, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367352563049, -0.010860875869, 0.998527980255, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.345514172109, 7.125925218149, -0.001519406767, 0.99978682307, 7.376049630205, -0.002163808713, 0.999706729992, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.3673658169, -0.010847622018, 0.998529776604, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.360620558685, 7.125925218149, -0.001519406767, 0.99978682307, 7.37608272237, -0.002130716547, 0.999711215111, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367381858115, -0.010831580802, 0.998531950737, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.351896453307, 7.125925218149, -0.001519406767, 0.99978682307, 7.375986505723, -0.002226933194, 0.999698174468, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367337264929, -0.010876173988, 0.998525906837, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.361217238115, 7.125925218149, -0.001519406767, 0.99978682307, 7.375956352013, -0.002257086905, 0.99969408761, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367322306852, -0.010891132066, 0.998523879506, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.763028942853, 7.125925218149, -0.001519406767, 0.99978682307, 7.376116925575, -0.002096513342, 0.999715850814, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367398306626, -0.010815132291, 0.998534180072, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 6.327051491168, 7.128412745045, 0.000968120129, 1.000135829905, 7.376236744838, -0.001976694079, 0.999732090418, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.121969723319, -0.005474901597, 0.999231856312, 7.405035126382, 0.026821687465, 1.003635255023, 0.084049665712, -0.002497841344, 0.971139072298, 1.888252148997, 0.011488273174, 1.006121320493], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 6.078730240562, 7.127596063263, 0.000151438347, 1.000021247215, 7.381246521271, 0.003033082354, 1.000411086285, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117256636676, -0.01018798824, 0.998570597349, 7.380417340571, 0.002203901654, 1.000298703971, 0.086337760911, -0.000209746145, 0.997576520089, 1.88045540797, 0.003691532146, 1.001966966753], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5.625193170731, 7.127596063263, 0.000151438347, 1.000021247215, 7.380986167367, 0.00277272845, 1.000375799436, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117256636676, -0.01018798824, 0.998570597349, 7.373898275978, -0.004315162939, 0.999415147993, 0.086337760911, -0.000209746145, 0.997576520089, 1.878557874763, 0.00179399894, 1.000955900187], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5.628795148362, 7.127596063263, 0.000151438347, 1.000021247215, 7.380022348706, 0.001808909789, 1.000245169078, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117256636676, -0.01018798824, 0.998570597349, 7.386255874742, 0.008042435824, 1.001090024827, 0.084440227704, -0.002107279352, 0.975651761406, 1.882352941176, 0.005589065353, 1.002978033319], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.33809393699, 7.127003605181, -0.000441019735, 0.999938123723, 7.375528027866, -0.002685411051, 0.999636035055, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117339793097, -0.010104831819, 0.998582264423, 7.371558192801, -0.006655246116, 0.999097986773, 0.086092715232, -0.000454791824, 0.99474517708, 1.877010406812, 0.000246530989, 1.000131359619], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.251731887387, 7.125925218149, -0.001519406767, 0.99978682307, 7.37765175295, -0.000561685968, 0.999923872361, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.368908244358, -0.00930519456, 0.998738828222, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4.001912465654, 7.127231076857, -0.000213548059, 0.999970038623, 7.379458218897, 0.00124477998, 1.000168710216, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.392069309009, 0.013855870091, 1.001877943788, 0.08428030303, -0.002267204025, 0.9738039361, 1.882575757576, 0.005811881753, 1.003096757044], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.35553634075, 7.126386823606, -0.00105780131, 0.999851587579, 7.37458138959, -0.003632049328, 0.999507733226, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.380127029965, 0.001913591047, 1.000259356965, 0.084985835694, -0.001561671361, 0.9819559059, 1.879131255902, 0.002367380079, 1.001261416052], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.886068090432, 7.125925218149, -0.001519406767, 0.99978682307, 7.375565331714, -0.002648107204, 0.999641091, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367781187039, -0.010432251878, 0.998586073449, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.844424115385, 7.126730070289, -0.000714554627, 0.999899746029, 7.383057844203, 0.004844405286, 1.000656582427, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117785598969, -0.009659025947, 0.998644812208, 7.390503221714, 0.012289782797, 1.001665685453, 0.086011342155, -0.0005361649, 0.993804964248, 1.879962192817, 0.003198316993, 1.001704165897], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.454892078407, 7.127747316486, 0.00030269157, 1.000042468456, 7.382503097606, 0.004289658688, 1.00058139531, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117563894973, -0.009880729943, 0.99861370653, 7.429717532104, 0.051504093187, 1.006980564281, 0.079772079772, -0.006775427283, 0.921714356497, 1.890788224122, 0.014024348298, 1.007472622677], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 4.969039843634, 7.128857367141, 0.001412742225, 1.000198211603, 7.382599371802, 0.004385932885, 1.000594443753, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.129669742183, 0.002225117267, 1.000312190046, 7.442248842986, 0.064035404069, 1.008678985041, 0.080691642651, -0.005855864404, 0.932339305851, 1.897214217099, 0.020450341276, 1.010896597883], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 6.380582348152, 7.12832211318, 0.000877488264, 1.000123114007, 7.388013137947, 0.00979969903, 1.001328194028, 0.083804143126, -0.002743363929, 0.968302218947, 1.880414312618, 0.003650436795, 1.001945069831, 7.120974321339, -0.006470303577, 0.999092198689, 7.400237621522, 0.022024182605, 1.002985029206, 0.082061068702, -0.004486438353, 0.948162130767, 1.886450381679, 0.009686505856, 1.005161281065], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 8.891623760227, 7.128007058734, 0.000562433818, 1.000078911005, 7.377247055481, -0.000966383436, 0.999869022028, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118584036956, -0.00886058796, 0.998756835244, 7.346309895517, -0.0319035434, 0.995675979874, 0.087535680304, 0.000988173249, 1.011417697431, 1.872502378687, -0.004261497136, 0.997729337616], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.793586981059, 7.125925218149, -0.001519406767, 0.99978682307, 7.374763315034, -0.003450123884, 0.999532390339, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.373139551401, -0.005073887516, 0.999312314891, 0.08679245283, 0.000244945775, 1.002830188679, 1.87641509434, -0.000348781484, 0.999814158037], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11.100247924577, 7.125925218149, -0.001519406767, 0.99978682307, 7.375475138023, -0.002738300895, 0.999628866674, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367618613313, -0.010594825604, 0.998564039155, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.210361034802, 7.126730070289, -0.000714554627, 0.999899746029, 7.376698587751, -0.001514851166, 0.999794685912, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.356339589516, -0.021873849401, 0.997035346079, 0.086956521739, 0.000409014684, 1.004725897921, 1.874291115312, -0.002472760511, 0.998682433873], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 9.578229250924, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.37395627384, -0.004257165077, 0.999423008685, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.117103515081, -0.010341109835, 0.99854911397, 7.351879151343, -0.026334287575, 0.996430804314, 0.087203791469, 0.000656284414, 1.007582938389, 1.872037914692, -0.004725961131, 0.9974818563], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 10.37766038733, 7.126730070289, -0.000714554627, 0.999899746029, 7.372795260343, -0.005418178574, 0.999265651689, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.117785598969, -0.009659025947, 0.998644812208, 7.354545670802, -0.023667768115, 0.996792208804, 0.086956521739, 0.000409014684, 1.004725897921, 1.872400756144, -0.004363119679, 0.997675189865], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.948786202195, 7.127231076857, -0.000213548059, 0.999970038623, 7.376873108838, -0.00134033008, 0.999818339481, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.370210872551, -0.008002566366, 0.998915378847, 0.086174242424, -0.000373264631, 0.995687170619, 1.877840909091, 0.001077033268, 1.000573877877], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 6.904719293241, 7.12812039595, 0.000675771034, 1.000094812527, 7.380387540235, 0.002174101318, 1.000294665007, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.119274698795, -0.008169926121, 0.998853736991, 7.349016890054, -0.029196548864, 0.99604287012, 0.089523809524, 0.002976302468, 1.034389233954, 1.871428571429, -0.005335304395, 0.997157178661], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6.508638047926, 7.128224996935, 0.000780372019, 1.000109488331, 7.374786876503, -0.003426562414, 0.999535583723, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.120073884529, -0.007370740387, 0.998965864938, 7.427261913751, 0.049048474833, 1.006647744097, 0.081029551954, -0.005517955101, 0.936243627471, 1.892278360343, 0.01551448452, 1.00826661506], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 9.564667040181, 7.127003605181, -0.000441019735, 0.999938123723, 7.376560180214, -0.001653258703, 0.999775926962, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117339793097, -0.010104831819, 0.998582264423, 7.34909103777, -0.029122401148, 0.996052919668, 0.087984862819, 0.001437355764, 1.016607708445, 1.872280037843, -0.00448383798, 0.997610867282], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.939994583237, 7.125925218149, -0.001519406767, 0.99978682307, 7.3746743808, -0.003539058117, 0.999520336712, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.366934967821, -0.011278471096, 0.998471381834, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.100768897589, 7.128224996935, 0.000780372019, 1.000109488331, 7.377457023469, -0.000756415449, 0.999897479864, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.120073884529, -0.007370740387, 0.998965864938, 7.375585556452, -0.002627882465, 0.999643832143, 0.085795996187, -0.000751510869, 0.991316782028, 1.879885605338, 0.003121729515, 1.001663357631], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.202911839825, 7.126386823606, -0.00105780131, 0.999851587579, 7.375043178573, -0.003170260344, 0.99957032141, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.370184291861, -0.008029147057, 0.998911776255, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.719453027124, 7.126730070289, -0.000714554627, 0.999899746029, 7.375370007414, -0.002843431503, 0.999614617885, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.363955169484, -0.014258269433, 0.998067517353, 0.086956521739, 0.000409014684, 1.004725897921, 1.875236294896, -0.001527580927, 0.999186055877], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.908962996242, 7.127231076857, -0.000213548059, 0.999970038623, 7.376972128659, -0.001241310258, 0.99983176005, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.370435230787, -0.00777820813, 0.998945787053, 0.086174242424, -0.000373264631, 0.995687170619, 1.877840909091, 0.001077033268, 1.000573877877], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.469863539582, 7.125925218149, -0.001519406767, 0.99978682307, 7.37501943881, -0.003194000108, 0.999567103861, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.364625118902, -0.013588320015, 0.998158318389, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 8.635190571386, 7.127231076857, -0.000213548059, 0.999970038623, 7.376968032081, -0.001245406837, 0.999831204824, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.370522651844, -0.007690787074, 0.998957635593, 0.086174242424, -0.000373264631, 0.995687170619, 1.877840909091, 0.001077033268, 1.000573877877], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.436686439121, 7.126386823606, -0.00105780131, 0.999851587579, 7.375587930032, -0.002625508886, 0.999644153845, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.365704032143, -0.012509406774, 0.998304547994, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 6.340568489386, 7.125925218149, -0.001519406767, 0.99978682307, 7.375354752693, -0.002858686224, 0.999612550349, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.37502444085, -0.003188998067, 0.999567781809, 0.085849056604, -0.000698450452, 0.991929860541, 1.877358490566, 0.000594614743, 1.00031682981], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.804297442695, 7.127231076857, -0.000213548059, 0.999970038623, 7.381222125318, 0.0030086864, 1.0004077798, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.383268191115, 0.005054752197, 1.00068509162, 0.085227272727, -0.001320234328, 0.98474555336, 1.880681818182, 0.003917942359, 1.002087605377], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5.994515924629, 7.127231076857, -0.000213548059, 0.999970038623, 7.376013189038, -0.002200249879, 0.999701790969, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.383339444171, 0.005126005254, 1.000694748844, 0.08428030303, -0.002267204025, 0.9738039361, 1.881628787879, 0.004864912056, 1.002592181211], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.270785824652, 7.127231076857, -0.000213548059, 0.999970038623, 7.39075055225, 0.012537113332, 1.001699207191, 0.083804143126, -0.002743363929, 0.968302218947, 1.881355932203, 0.00459205638, 1.002446794953, 7.117123199541, -0.010321425375, 0.998551875754, 7.389010707029, 0.010797268111, 1.001463398721, 0.083333333333, -0.003214173722, 0.962862318841, 1.882575757576, 0.005811881753, 1.003096757044], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5.45866195815, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.383889903584, 0.005676464666, 1.000769354901, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.117103515081, -0.010341109835, 0.99854911397, 7.376838555386, -0.001374883532, 0.999813656308, 0.082464454976, -0.004083052079, 0.952822996085, 1.878672985782, 0.001909109959, 1.001017235031], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 5.891780828502, 7.126386823606, -0.00105780131, 0.999851587579, 7.374884447368, -0.00332899155, 0.999548807909, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.376116957304, -0.002096481614, 0.999715855114, 0.084985835694, -0.001561671361, 0.9819559059, 1.878186968839, 0.001423093015, 1.000758269612], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 5.874682534315, 7.126386823606, -0.00105780131, 0.999851587579, 7.371438241446, -0.006775197471, 0.999081729266, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.118506160317, -0.008938464599, 0.998745908938, 7.378947239429, 0.000733800512, 1.00009945504, 0.084985835694, -0.001561671361, 0.9819559059, 1.878186968839, 0.001423093015, 1.000758269612], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.293576641225, 7.126386823606, -0.00105780131, 0.999851587579, 7.376596526087, -0.00161691283, 0.999780853069, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.366515687685, -0.011697751232, 0.998414555051, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 3.640117635162, 7.128224996935, 0.000780372019, 1.000109488331, 7.389142997586, 0.010929558669, 1.001481328611, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.878531073446, 0.001767197623, 1.000941619586, 7.120073884529, -0.007370740387, 0.998965864938, 7.426110754681, 0.047897315763, 1.006491722713, 0.081029551954, -0.005517955101, 0.936243627471, 1.89037178265, 0.013607906827, 1.007250729302], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.876367902793, 7.126386823606, -0.00105780131, 0.999851587579, 7.376473301896, -0.001740137021, 0.999764151981, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.365728057141, -0.012485381776, 0.998307804202, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 9.137414727284, 7.127231076857, -0.000213548059, 0.999970038623, 7.377250133253, -0.000963305664, 0.999869439171, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.358292380719, -0.019921058199, 0.997300016005, 0.088068181818, 0.001520674763, 1.017570405138, 1.874053030303, -0.00271084552, 0.998555574542], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.478948012878, 7.125925218149, -0.001519406767, 0.99978682307, 7.376061023237, -0.002152415681, 0.999708274137, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.36826519372, -0.009948245197, 0.998651672891, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.728483461244, 7.125925218149, -0.001519406767, 0.99978682307, 7.381828820017, 0.0036153811, 1.00049000766, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.119570541639, -0.007874083276, 0.998895244552, 7.3735270174, -0.004686421517, 0.999364829771, 0.085849056604, -0.000698450452, 0.991929860541, 1.877358490566, 0.000594614743, 1.00031682981], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11.866870780844, 7.125925218149, -0.001519406767, 0.99978682307, 7.375538619208, -0.00267481971, 0.999637470543, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.36772668083, -0.010486758087, 0.998578685996, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.959592102949, 7.126386823606, -0.00105780131, 0.999851587579, 7.376544787467, -0.00166865145, 0.999773840718, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.359305642628, -0.018907796289, 0.997437347612, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.412466688525, 7.125925218149, -0.001519406767, 0.99978682307, 7.376076992298, -0.002136446619, 0.999710438491, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.368268150803, -0.009945288115, 0.998652073677, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.830519621626, 7.126386823606, -0.00105780131, 0.999851587579, 7.375943415074, -0.002270023843, 0.999692334213, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.365863298133, -0.012350140784, 0.998326133977, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 4.618781968198, 7.128724701803, 0.001280076887, 1.000179598293, 7.379127054888, 0.000913615971, 1.000123826178, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.126800514539, -0.000644110377, 0.99990962955, 7.398651913839, 0.020438474922, 1.002770111639, 0.083413231064, -0.003134275991, 0.963785485014, 1.883988494727, 0.007224618904, 1.003849508719], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 9.43387861253, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.376624179357, -0.00158925956, 0.999784601032, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117103515081, -0.010341109835, 0.99854911397, 7.351974292059, -0.026239146858, 0.996443699132, 0.088151658768, 0.001604151712, 1.018534926849, 1.872037914692, -0.004725961131, 0.9974818563], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.32190047677, 7.125925218149, -0.001519406767, 0.99978682307, 7.381259656531, 0.003046217614, 1.000412866562, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.119570541639, -0.007874083276, 0.998895244552, 7.373373882854, -0.004839556064, 0.999344074808, 0.08679245283, 0.000244945775, 1.002830188679, 1.87641509434, -0.000348781484, 0.999814158037], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 6.792428327994, 7.127747316486, 0.00030269157, 1.000042468456, 7.379686147487, 0.00147270857, 1.000199602327, 0.085687382298, -0.000860124758, 0.990061819373, 1.877589453861, 0.000825578037, 1.000439894463, 7.117563894973, -0.009880729943, 0.99861370653, 7.391597253818, 0.013383814901, 1.001813964181, 0.082621082621, -0.003926424434, 0.954632726372, 1.884140550807, 0.007376674984, 1.003930529077], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 5.354027887176, 7.126386823606, -0.00105780131, 0.999851587579, 7.392172120003, 0.013958681086, 1.00189187819, 0.084745762712, -0.001801744344, 0.97918201916, 1.880414312618, 0.003650436795, 1.001945069831, 7.118506160317, -0.008938464599, 0.998745908938, 7.388799807489, 0.010586368572, 1.001434814628, 0.084041548631, -0.002505958425, 0.971045284723, 1.881019830028, 0.004255954205, 1.002267708932], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 5.022538602041, 7.12812039595, 0.000675771034, 1.000094812527, 7.384489398953, 0.006275960036, 1.000850607005, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.119274698795, -0.008169926121, 0.998853736991, 7.401335794985, 0.023122356068, 1.00313386923, 0.082857142857, -0.003690364198, 0.957360248447, 1.885714285714, 0.008950409891, 1.004769065521], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 3.62104546946, 7.129240306227, 0.001795681311, 1.000251939006, 7.381346552874, 0.003133113956, 1.000424643985, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.141710869809, 0.014266244893, 1.002001593228, 7.405825277533, 0.027611838616, 1.0037423475, 0.088007736944, 0.001460229888, 1.016872004037, 1.880077369439, 0.003313493616, 1.001765535696], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.586248284797, 7.126730070289, -0.000714554627, 0.999899746029, 7.376693506418, -0.001519932499, 0.999793997217, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.362201415417, -0.0160120235, 0.99782982376, 0.087901701323, 0.001354194268, 1.015646831594, 1.874291115312, -0.002472760511, 0.998682433873], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 10.368707482395, 7.126730070289, -0.000714554627, 0.999899746029, 7.369213338817, -0.0090001001, 0.998780178945, 0.087570621469, 0.001023114413, 1.011821419799, 1.874764595104, -0.00199928072, 0.998934719095, 7.117785598969, -0.009659025947, 0.998644812208, 7.353688472244, -0.024524966673, 0.996676029112, 0.087901701323, 0.001354194268, 1.015646831594, 1.872400756144, -0.004363119679, 0.997675189865], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8.668916015259, 7.127003605181, -0.000441019735, 0.999938123723, 7.376527602062, -0.001685836855, 0.999771511509, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117339793097, -0.010104831819, 0.998582264423, 7.37166725856, -0.006546180358, 0.999112768909, 0.087038789026, 0.00049128197, 1.005676442763, 1.877010406812, 0.000246530989, 1.000131359619], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.179505470957, 7.126730070289, -0.000714554627, 0.999899746029, 7.376722124664, -0.001491314254, 0.999797875967, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.370774964955, -0.007438473962, 0.99899183264, 0.086956521739, 0.000409014684, 1.004725897921, 1.87618147448, -0.000582401343, 0.999689677881], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 6.254800851668, 7.126386823606, -0.00105780131, 0.999851587579, 7.380773549343, 0.002560110425, 1.00034698243, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.118506160317, -0.008938464599, 0.998745908938, 7.373636914119, -0.004576524798, 0.999379724531, 0.084985835694, -0.001561671361, 0.9819559059, 1.878186968839, 0.001423093015, 1.000758269612], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8.274057030661, 7.127596063263, 0.000151438347, 1.000021247215, 7.375826671151, -0.002386767766, 0.999676511423, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117256636676, -0.01018798824, 0.998570597349, 7.370249517394, -0.007963921523, 0.998920616544, 0.086337760911, -0.000209746145, 0.997576520089, 1.877609108159, 0.000845232336, 1.000450366904], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.080820270388, 7.126386823606, -0.00105780131, 0.999851587579, 7.376100529872, -0.002112909046, 0.999713628636, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.373371775091, -0.004841663827, 0.999343789135, 0.085930122757, -0.000617384298, 0.992866527076, 1.877242681775, 0.000478805952, 1.000255123171], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 6.464471751399, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.375460168258, -0.002753270659, 0.999626837759, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117103515081, -0.010341109835, 0.99854911397, 7.380336091114, 0.002122652196, 1.000287691894, 0.086255924171, -0.000291582885, 0.996630949928, 1.879620853081, 0.002856977257, 1.001522289135], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 6.373268725969, 7.128007058734, 0.000562433818, 1.000078911005, 7.388799849202, 0.010586410285, 1.001434820282, 0.085687382298, -0.000860124758, 0.990061819373, 1.879472693032, 0.002708817209, 1.001443344708, 7.118584036956, -0.00886058796, 0.998756835244, 7.369818315445, -0.008395123472, 0.998862173947, 0.086584205519, 3.6698463e-05, 1.000424026807, 1.877259752617, 0.000495876793, 1.000264219063], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5.495520082039, 7.127231076857, -0.000213548059, 0.999970038623, 7.398977221737, 0.02076378282, 1.002814201973, 0.083804143126, -0.002743363929, 0.968302218947, 1.881355932203, 0.00459205638, 1.002446794953, 7.117123199541, -0.010321425375, 0.998551875754, 7.394829428021, 0.016615989103, 1.002252034214, 0.083333333333, -0.003214173722, 0.962862318841, 1.882575757576, 0.005811881753, 1.003096757044], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3.680169217916, 7.126730070289, -0.000714554627, 0.999899746029, 7.388470410266, 0.010256971349, 1.001390170051, 0.085687382298, -0.000860124758, 0.990061819373, 1.879472693032, 0.002708817209, 1.001443344708, 7.117785598969, -0.009659025947, 0.998644812208, 7.38745884668, 0.009245407762, 1.001253068624, 0.085066162571, -0.001481344485, 0.982884030575, 1.880907372401, 0.004143496578, 1.002207787901], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 9.667907549181, 7.127003605181, -0.000441019735, 0.999938123723, 7.377244802303, -0.000968636614, 0.999868716645, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117339793097, -0.010104831819, 0.998582264423, 7.362693272878, -0.01552016604, 0.99789648725, 0.087038789026, 0.00049128197, 1.005676442763, 1.875118259224, -0.001645616599, 0.999123162684], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 9.890488274808, 7.127231076857, -0.000213548059, 0.999970038623, 7.381110033204, 0.002896594287, 1.000392587489, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.35817473822, -0.020038700697, 0.997284071427, 0.087121212121, 0.000573705066, 1.006628787879, 1.874053030303, -0.00271084552, 0.998555574542], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.519794279969, 7.127231076857, -0.000213548059, 0.999970038623, 7.374929160895, -0.003284278022, 0.99955486812, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.378070510347, -0.00014292857, 0.999980628296, 0.087121212121, 0.000573705066, 1.006628787879, 1.878787878788, 0.002024002965, 1.00107845371], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.276249286607, 7.125925218149, -0.001519406767, 0.99978682307, 7.375973173029, -0.002240265888, 0.999696367433, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.368150475621, -0.010062963296, 0.998636124669, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.063061417801, 7.125925218149, -0.001519406767, 0.99978682307, 7.375332218832, -0.002881220086, 0.999609496241, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367899154523, -0.010314284395, 0.998602062074, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 9.115781494405, 7.127003605181, -0.000441019735, 0.999938123723, 7.380865154975, 0.002651716057, 1.000359398122, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117339793097, -0.010104831819, 0.998582264423, 7.382020913363, 0.003807474445, 1.000516042871, 0.085146641438, -0.001400865617, 0.983813911398, 1.879848628193, 0.00308475237, 1.001643655022], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.115720060443, 7.126730070289, -0.000714554627, 0.999899746029, 7.372603065421, -0.005610373496, 0.999239602711, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.117785598969, -0.009659025947, 0.998644812208, 7.377196976904, -0.001016462014, 0.999862234669, 0.085066162571, -0.001481344485, 0.982884030575, 1.878071833648, 0.001307957825, 1.000696921889], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8.655690939453, 7.127596063263, 0.000151438347, 1.000021247215, 7.376975902191, -0.001237536726, 0.999832271493, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117256636676, -0.01018798824, 0.998570597349, 7.373671601503, -0.004541837414, 0.999384425857, 0.085388994307, -0.001158512748, 0.986614140747, 1.878557874763, 0.00179399894, 1.000955900187], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 2.693051225974, 7.128007058734, 0.000562433818, 1.000078911005, 7.374999742445, -0.003213696472, 0.999564434331, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118584036956, -0.00886058796, 0.998756835244, 7.425958885343, 0.047745446425, 1.006471139229, 0.079923882017, -0.006623625038, 0.923468332437, 1.890580399619, 0.013816523796, 1.007361887116], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.481539812048, 7.125925218149, -0.001519406767, 0.99978682307, 7.375540009146, -0.002673429772, 0.999637658927, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367728077025, -0.010485361892, 0.998578875228, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 3.936905275253, 7.12865317034, 0.001208545425, 1.000169562233, 7.381684870463, 0.003471431546, 1.000470497577, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.125474049226, -0.001970575689, 0.999723522834, 7.411041240046, 0.032827801128, 1.004449288625, 0.083333333333, -0.003214173722, 0.962862318841, 1.889846743295, 0.013082867472, 1.00697097149], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12.015417204549, 7.125925218149, -0.001519406767, 0.99978682307, 7.375460826538, -0.00275261238, 0.999626926979, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367623652906, -0.010589786012, 0.998564722192, 0.08679245283, 0.000244945775, 1.002830188679, 1.875471698113, -0.00129217771, 0.999311486263], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.502277629393, 7.126730070289, -0.000714554627, 0.999899746029, 7.375434211144, -0.002779227773, 0.999623319683, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.369457167134, -0.008756271783, 0.998813226013, 0.086956521739, 0.000409014684, 1.004725897921, 1.87618147448, -0.000582401343, 0.999689677881], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 6.672383995283, 7.125925218149, -0.001519406767, 0.99978682307, 7.378968504449, 0.000755065531, 1.000102337177, 0.085687382298, -0.000860124758, 0.990061819373, 1.877589453861, 0.000825578037, 1.000439894463, 7.119570541639, -0.007874083276, 0.998895244552, 7.3628973007, -0.015316138217, 0.997924139991, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.604885777275, 7.126386823606, -0.00105780131, 0.999851587579, 7.381835850632, 0.003622411715, 1.000490960548, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.118506160317, -0.008938464599, 0.998745908938, 7.371693770071, -0.006519668846, 0.999116362125, 0.086874409821, 0.000326902765, 1.003777148253, 1.876298394712, -0.000465481111, 0.999751976731], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 10.474414694475, 7.126730070289, -0.000714554627, 0.999899746029, 7.376488023971, -0.001725414946, 0.999766147325, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.363618642764, -0.014594796153, 0.998021906485, 0.086956521739, 0.000409014684, 1.004725897921, 1.875236294896, -0.001527580927, 0.999186055877], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 6.17408713496, 7.129499871151, 0.002055246235, 1.000288356675, 7.378281265607, 6.7826689e-05, 1.000009192834, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.154141406987, 0.026696782071, 1.003745631636, 7.423457529094, 0.045244090177, 1.006132119998, 0.08560311284, -0.000944394215, 0.989088140755, 1.890077821012, 0.013313945189, 1.00709409711], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3.846227067691, 7.126730070289, -0.000714554627, 0.999899746029, 7.375485857206, -0.002727581711, 0.999630319489, 0.087570621469, 0.001023114413, 1.011821419799, 1.875706214689, -0.001057661134, 0.999436444218, 7.117785598969, -0.009659025947, 0.998644812208, 7.385040488121, 0.006827049204, 1.000925298415, 0.086011342155, -0.0005361649, 0.993804964248, 1.879017013233, 0.002253137409, 1.001200543893], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.579656808685, 7.127231076857, -0.000213548059, 0.999970038623, 7.377278650177, -0.00093478874, 0.999873304188, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.363572348811, -0.014641090106, 0.998015632073, 0.086174242424, -0.000373264631, 0.995687170619, 1.875946969697, -0.000816906126, 0.999564726209], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.332285939452, 7.125925218149, -0.001519406767, 0.99978682307, 7.375986899843, -0.002226539074, 0.999698227885, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.362206835942, -0.016006602976, 0.997830558426, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 5.506754530425, 7.127883390799, 0.000438765883, 1.000061560055, 7.377136914309, -0.001076524609, 0.999854094136, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118010407565, -0.009434217351, 0.998676353469, 7.379043462726, 0.000830023809, 1.000112496584, 0.085551330798, -0.000996176257, 0.98848983303, 1.880228136882, 0.003464261059, 1.001845869426], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.096784013819, 7.127231076857, -0.000213548059, 0.999970038623, 7.382205425867, 0.00399198695, 1.000541050619, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.373441621178, -0.004771817739, 0.999353255666, 0.086174242424, -0.000373264631, 0.995687170619, 1.877840909091, 0.001077033268, 1.000573877877], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8.525541516475, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.386239547098, 0.008026108181, 1.001087811873, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.878531073446, 0.001767197623, 1.000941619586, 7.117103515081, -0.010341109835, 0.99854911397, 7.378649831468, 0.000436392551, 1.0000591461, 0.086255924171, -0.000291582885, 0.996630949928, 1.879620853081, 0.002856977257, 1.001522289135], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5.705253540308, 7.127231076857, -0.000213548059, 0.999970038623, 7.376039802521, -0.002173636396, 0.999705398005, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.382211936142, 0.003998497224, 1.000541932984, 0.08428030303, -0.002267204025, 0.9738039361, 1.879734848485, 0.002970972662, 1.001583029544], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5.752759884918, 7.127231076857, -0.000213548059, 0.999970038623, 7.376588753327, -0.00162468559, 0.999779799595, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.117123199541, -0.010321425375, 0.998551875754, 7.37671934831, -0.001494090607, 0.999797499677, 0.085227272727, -0.001320234328, 0.98474555336, 1.878787878788, 0.002024002965, 1.00107845371], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.299623074147, 7.127596063263, 0.000151438347, 1.000021247215, 7.376586123289, -0.001627315629, 0.999779443135, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117256636676, -0.01018798824, 0.998570597349, 7.367203544642, -0.011009894275, 0.998507783169, 0.086337760911, -0.000209746145, 0.997576520089, 1.876660341556, -0.000103534267, 0.999944833621], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 10.297653535432, 7.126386823606, -0.00105780131, 0.999851587579, 7.37643704531, -0.001776393608, 0.999759237975, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.36621378875, -0.011999650167, 0.99837363743, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.601124028989, 7.126730070289, -0.000714554627, 0.999899746029, 7.375387819934, -0.002825618983, 0.99961703209, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.366977374119, -0.011236064798, 0.998477129336, 0.086956521739, 0.000409014684, 1.004725897921, 1.875236294896, -0.001527580927, 0.999186055877], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.700627355424, 7.126730070289, -0.000714554627, 0.999899746029, 7.375421172136, -0.002792266781, 0.999621552452, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.364665867288, -0.013547571629, 0.998163841187, 0.086956521739, 0.000409014684, 1.004725897921, 1.874291115312, -0.002472760511, 0.998682433873], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.789141461235, 7.126730070289, -0.000714554627, 0.999899746029, 7.376012699682, -0.002200739235, 0.999701724645, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.362602712616, -0.015610726302, 0.997884213241, 0.086956521739, 0.000409014684, 1.004725897921, 1.873345935728, -0.003417940095, 0.998178811869], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 10.354642032525, 7.126386823606, -0.00105780131, 0.999851587579, 7.37551479349, -0.002698645428, 0.999634241344, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.118506160317, -0.008938464599, 0.998745908938, 7.368826838425, -0.009386600492, 0.998727794937, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.907011632138, 7.126386823606, -0.00105780131, 0.999851587579, 7.376395653755, -0.001817785162, 0.999753628005, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.366942844721, -0.011270594197, 0.998472449423, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6.373174974864, 7.128224996935, 0.000780372019, 1.000109488331, 7.383176988832, 0.004963549915, 1.000672730595, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.878531073446, 0.001767197623, 1.000941619586, 7.120073884529, -0.007370740387, 0.998965864938, 7.379072031238, 0.000858592321, 1.000116368594, 0.085795996187, -0.000751510869, 0.991316782028, 1.881792183031, 0.005028307208, 1.00267924339], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11.015640376504, 7.126386823606, -0.00105780131, 0.999851587579, 7.376080680992, -0.002132757926, 0.999710938435, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.365521543562, -0.012691895356, 0.998279814557, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 5.139123812395, 7.128224996935, 0.000780372019, 1.000109488331, 7.378687013955, 0.000473575037, 1.000064185597, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.120073884529, -0.007370740387, 0.998965864938, 7.383051389436, 0.004837950519, 1.000655707585, 0.083889418494, -0.002658088562, 0.969287520206, 1.881792183031, 0.005028307208, 1.00267924339], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 10.838345426753, 7.125925218149, -0.001519406767, 0.99978682307, 7.375379682821, -0.002833756097, 0.999615929233, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.36291356809, -0.015299870827, 0.997926344778, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 10.694074731902, 7.126386823606, -0.00105780131, 0.999851587579, 7.372258614006, -0.005954824911, 0.999192917776, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.118506160317, -0.008938464599, 0.998745908938, 7.359989862482, -0.018223576435, 0.997530082779, 0.086874409821, 0.000326902765, 1.003777148253, 1.873465533522, -0.003298342301, 0.998242537411], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 9.00254232822, 7.126730070289, -0.000714554627, 0.999899746029, 7.377503393569, -0.000710045349, 0.999903764596, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.365128708941, -0.013084729977, 0.998226572044, 0.086956521739, 0.000409014684, 1.004725897921, 1.874291115312, -0.002472760511, 0.998682433873], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 9.165074419161, 7.127003605181, -0.000441019735, 0.999938123723, 7.377247355945, -0.000966082972, 0.999869062751, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117339793097, -0.010104831819, 0.998582264423, 7.365156007082, -0.013057431835, 0.998230271875, 0.087038789026, 0.00049128197, 1.005676442763, 1.876064333018, -0.000699542805, 0.999627261152], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.989474184033, 7.126730070289, -0.000714554627, 0.999899746029, 7.377512357285, -0.000701081632, 0.999904979486, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117785598969, -0.009659025947, 0.998644812208, 7.365122627547, -0.01309081137, 0.998225747808, 0.086956521739, 0.000409014684, 1.004725897921, 1.874291115312, -0.002472760511, 0.998682433873], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.277673112486, 7.126386823606, -0.00105780131, 0.999851587579, 7.37836362995, 0.000150191033, 1.000020356016, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.118506160317, -0.008938464599, 0.998745908938, 7.368062879294, -0.010150559623, 0.998624252374, 0.086874409821, 0.000326902765, 1.003777148253, 1.875354107649, -0.001409768174, 0.999248830291], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.927309028179, 7.126386823606, -0.00105780131, 0.999851587579, 7.375049590933, -0.003163847984, 0.999571190504, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.118506160317, -0.008938464599, 0.998745908938, 7.366474720111, -0.011738718806, 0.998409002545, 0.086874409821, 0.000326902765, 1.003777148253, 1.874409820585, -0.002354055238, 0.998745683851], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 6.126206254189, 7.129089192184, 0.001644567268, 1.000230737291, 7.386431528835, 0.008218089917, 1.001113831957, 0.085687382298, -0.000860124758, 0.990061819373, 1.878531073446, 0.001767197623, 1.000941619586, 7.136196183528, 0.008751558613, 1.00122786764, 7.386874400751, 0.008660961834, 1.001173856233, 0.084860173578, -0.001687333478, 0.980503962098, 1.880424300868, 0.003660425045, 1.001950391891], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3.67381361571, 7.127231076857, -0.000213548059, 0.999970038623, 7.382213906429, 0.004000467512, 1.000542200025, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.392912481328, 0.014699042411, 1.001992222444, 0.086174242424, -0.000373264631, 0.995687170619, 1.881628787879, 0.004864912056, 1.002592181211], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.758963859039, 7.127231076857, -0.000213548059, 0.999970038623, 7.375788972987, -0.002424465931, 0.999671402034, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117123199541, -0.010321425375, 0.998551875754, 7.364059389876, -0.014154049042, 0.998081642777, 0.087121212121, 0.000573705066, 1.006628787879, 1.875946969697, -0.000816906126, 0.999564726209], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 6.324859611537, 7.128978219586, 0.00153359467, 1.000215167532, 7.392219086696, 0.014005647779, 1.001898243781, 0.084745762712, -0.001801744344, 0.97918201916, 1.880414312618, 0.003650436795, 1.001945069831, 7.132808162422, 0.005363537506, 1.000752519001, 7.402671766622, 0.024458327705, 1.003314939031, 0.085659287777, -0.000888219279, 0.989737205507, 1.886429258903, 0.00966538308, 1.005150026172], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.31393418102, 7.127747316486, 0.00030269157, 1.000042468456, 7.376645255482, -0.001568183436, 0.999787457567, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117563894973, -0.009880729943, 0.99861370653, 7.37931381943, 0.001100380513, 1.000149139154, 0.086419753086, -0.000127753969, 0.998523886205, 1.879392212726, 0.002628336902, 1.001400462219], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8.378073547692, 7.127003605181, -0.000441019735, 0.999938123723, 7.381821605533, 0.003608166615, 1.000489029851, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117339793097, -0.010104831819, 0.998582264423, 7.370013025585, -0.008200413333, 0.998888563824, 0.087038789026, 0.00049128197, 1.005676442763, 1.877010406812, 0.000246530989, 1.000131359619], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 5.478227927925, 7.129332450024, 0.001887825108, 1.000264867033, 7.388845521498, 0.01063208258, 1.001441010438, 0.084745762712, -0.001801744344, 0.97918201916, 1.880414312618, 0.003650436795, 1.001945069831, 7.145656044028, 0.018211419112, 1.002555111975, 7.465029581363, 0.086816142446, 1.011766553403, 0.081395348837, -0.005152158218, 0.940470171891, 1.903100775194, 0.026336899371, 1.014033144878], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11.271982265773, 7.125925218149, -0.001519406767, 0.99978682307, 7.380571029721, 0.002357590804, 1.000319534102, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.119570541639, -0.007874083276, 0.998895244552, 7.372631452347, -0.00558198657, 0.999243450109, 0.08679245283, 0.000244945775, 1.002830188679, 1.87641509434, -0.000348781484, 0.999814158037], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.442630800484, 7.126386823606, -0.00105780131, 0.999851587579, 7.390488054998, 0.012274616081, 1.001663629845, 0.084745762712, -0.001801744344, 0.97918201916, 1.880414312618, 0.003650436795, 1.001945069831, 7.118506160317, -0.008938464599, 0.998745908938, 7.377285132043, -0.000928306874, 0.999874182703, 0.084985835694, -0.001561671361, 0.9819559059, 1.878186968839, 0.001423093015, 1.000758269612], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3.370623211246, 7.127003605181, -0.000441019735, 0.999938123723, 7.396091574769, 0.017878135852, 1.00242309822, 0.083804143126, -0.002743363929, 0.968302218947, 1.881355932203, 0.00459205638, 1.002446794953, 7.117339793097, -0.010104831819, 0.998582264423, 7.403104591138, 0.024891152221, 1.00337360154, 0.082308420057, -0.004239086999, 0.951020114352, 1.884578997162, 0.007815121339, 1.00416414736], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.901578230237, 7.125925218149, -0.001519406767, 0.99978682307, 7.37542210582, -0.002791333098, 0.999621678998, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.119570541639, -0.007874083276, 0.998895244552, 7.367944836541, -0.010268602377, 0.998608253548, 0.08679245283, 0.000244945775, 1.002830188679, 1.874528301887, -0.002235573936, 0.998808814489], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.534499828462, 7.126386823606, -0.00105780131, 0.999851587579, 7.380594168221, 0.002380729304, 1.000322670159, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.118506160317, -0.008938464599, 0.998745908938, 7.370457669302, -0.007755769616, 0.998948828239, 0.086874409821, 0.000326902765, 1.003777148253, 1.876298394712, -0.000465481111, 0.999751976731], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5.656003491366, 7.127231076857, -0.000213548059, 0.999970038623, 7.381294697649, 0.003081258731, 1.00041761583, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.877589453861, 0.000825578037, 1.000439894463, 7.117123199541, -0.010321425375, 0.998551875754, 7.371591924824, -0.006621514094, 0.999102558614, 0.087121212121, 0.000573705066, 1.006628787879, 1.876893939394, 0.000130063571, 1.000069302043], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8.454730046507, 7.127596063263, 0.000151438347, 1.000021247215, 7.376995960174, -0.001217478743, 0.999834990035, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.876647834275, -0.000116041548, 0.99993816934, 7.117256636676, -0.01018798824, 0.998570597349, 7.345968325194, -0.032245113723, 0.995629685426, 0.091081593928, 0.004534086872, 1.052388416797, 1.870967741935, -0.005796133888, 0.996911633924], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 10.885502035788, 7.126386823606, -0.00105780131, 0.999851587579, 7.369729894644, -0.008483544274, 0.998850189908, 0.086629001883, 8.1494828e-05, 1.000941619586, 1.875706214689, -0.001057661134, 0.999436444218, 7.118506160317, -0.008938464599, 0.998745908938, 7.35714539982, -0.021068039098, 0.997144560906, 0.086874409821, 0.000326902765, 1.003777148253, 1.873465533522, -0.003298342301, 0.998242537411]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.00231277514, -0.007963921523, -0.032245113723, 0.086816142446], [-0.000593033492, 0.000244945775, -0.006775427283, 0.004534086872], [0.000332543102, -0.00158925956, -0.0090001001, 0.02076378282]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', '_runs', 'args', 'beside_script', 'bool', 'breach', 'burst', 'c', 'checks', 'clean', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'dict', 'encoding', 'entry', 'failed', 'fieldnames', 'final_outside_box', 'frozen', 'isinstance', 'isolated', 'max_saturation_pct', 'missed', 'missing', 'missing_events', 'part', 'payload', 'positive', 'print', 'raw', 'reader', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'taus', 'unsorted', 'verified', 'warn_only'], ['Path', 'Sequence', 'TORQUE_COLUMNS', 'bad', 'burst_rows', 'closure', 'closure_breach_episodes', 'closure_fail_mm', 'closure_warn_mm', 'column', 'default', 'deltas', 'events', 'exc', 'final', 'frozen_rows', 'join', 'json', 'key', 'len', 'lengths', 'list', 'missed_pick', 'ok', 'outcome', 'pose', 'previous', 'results', 'row_number', 'saturation_pct', 'torque_cap', 'triage_seed', 'tuple', 'v', 'value'], ['Optional', 'SeedTriage', '_parse_finite', 'cubes', 'current', 'detail', 'lines', 'max', 'name', 'range', 'result', 'results_dir', 'row', 'seed', 'self', 'str', 'times'], ['DataError', 'Thresholds', '_write_fixture', 'add_argument', 'anomalies', 'append', 'check', 'd', 'directory', 'float', 'get', 'help', 'i', 'int', 'main', 'parser', 'path', 'r', 'sum', 'thresholds', 'triage', 'type'], []])
        self.assertEqual(self.band_counts, [0, 55, 35, 17, 22, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 6.17408713496, 0.045244090177, 6.7826689e-05], ['triage', 31, 5.099729571144, 5.478227927925, 0.086816142446, 0.01063208258], ['int', 29, 5.195944886404, 3.62104546946, 0.027611838616, 0.003133113956], ['str', 26, 5.35348616339, 6.126206254189, 0.008660961834, 0.008218089917], ['thresholds', 24, 5.46896338081, 6.324859611537, 0.024458327705, 0.014005647779], ['anomalies', 22, 5.594494262894, 4.969039843634, 0.064035404069, 0.004385932885], ['float', 20, 5.731997786644, 4.618781968198, 0.020438474922, 0.000913615971], ['path', 19, 5.805998368088, 3.936905275253, 0.032827801128, 0.003471431546], ['DataError', 16, 6.053925881531, 6.327051491168, 0.026821687465, -0.001976694079], ['append', 15, 6.147035285923, 6.380582348152, 0.022024182605, 0.00979969903]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 9.028034008547, -0.010860875869, -0.002195859756], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 9.345514172109, -0.010847622018, -0.002163808713], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 9.360620558685, -0.010831580802, -0.002130716547], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 9.351896453307, -0.010876173988, -0.002226933194], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 9.361217238115, -0.010891132066, -0.002257086905], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 8.763028942853, -0.010815132291, -0.002096513342], ['TORQUE_COLUMNS', 3, 8.46896338081, 7.251731887387, -0.00930519456, -0.000561685968], ['_runs', 3, 8.46896338081, 9.886068090432, -0.010432251878, -0.002648107204], ['bad', 3, 8.46896338081, 10.793586981059, -0.005073887516, -0.003450123884], ['beside_script', 3, 8.46896338081, 11.100247924577, -0.010594825604, -0.002738300895]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ppm" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

