"""Identifier-lempel-ziv parity for kinematics.py (Issue #6470, static, no sim).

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
Indices [core,prefix,variants,sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness H/lnV,redundancy_entropy,gap,
LZ78 phrase count c,complete count,incomplete flag,incomplete
length,dictionary size (added phrases, empty excluded),phrase-length
mean,median type-7,population std,min,max,length distribution
[[length,count]...],longest-phrase count,longest phrases sorted
capped 10 (identifier lists),first-10 phrases,last-10 phrases,
new-symbol (last symbol of complete phrases) frequency-of-
frequencies [[freq,count]...],prefix-reuse top-10,bottom-10
[[phrase,count]...] over dictionary phrases plus empty phrase
(count desc/asc then phrase asc),c/N,normalized complexity
c*log2(N)/N (0 if N<=1),c*log2(c)/N,B_lz78,bits/token,
redundancy bits/token-H_bits,ratio (B/N)/H_bits,comparisons
[[label,total,B-total,B/total,total-B]...] vs fixed N*ceil(log2 V)
(0 if V<=1),8N,Huffman total N*L_huff,arithmetic L_ideal=N*H_bits,
terminated L_ideal+2,lnV,Huffman L_huff (heap (weight,height,
min-identifier,creation-seq), V==1 length 1),Huffman total,
Shannon expected sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits].
LZ78 parse: dictionary starts empty (empty phrase index 0);
repeatedly longest prefix of remaining sequence already in
dictionary extended by one next symbol = new phrase added/emitted;
trailing remainder already in dictionary emitted final incomplete
(not added). B_lz78 convention: complete phrase charged
ceil(log2(max(dictionary size before adding,1)))+
ceil(log2(max(V,1))) bits (dictionary size excludes empty phrase;
ceil(log2 1)=0); incomplete charged
ceil(log2(max(dictionary size,1))) only.
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,c,B,bits/token,normalized,successive c diff,ratio,
bits/token diff,ratio].
variants [rows,LZ77 rows,LZW row,N/V rows]: rows [label,N',c,B,
bits/token,normalized,c delta vs primary,ratio,bits/token delta,
ratio,normalized delta,ratio] for reversed,first-occurrence
relabelling (c invariant identity),alphabet-ascending relabelling,
frequency-rank (f desc id asc) relabelling,hapax-merged (hapax
types one symbol),hapax-removed,dis-merged (f_i<=2 one symbol),
cap k=2,5,10 (occurrences beyond cap per type -> one overflow
symbol); V' = distinct symbols in variant sequence for literal
charge. LZ77 rows window 16,64,256,N: greedy longest previous
match (search starts in window, overlap allowed, longest wins,
min match 2, literal otherwise) [window,token count,literals,
matches,mean match length,max match length,bits,bits/token,delta
vs primary bits/token,ratio]; bits convention literals
ceil(log2 V)+1 each, matches ceil(log2 window)+
ceil(log2 max_match)+1 each (max_match = global max match length,
0 if none). LZW row [code count,final dictionary size,max code
(phrase) length,bits,bits/token,delta,ratio]: dictionary seeded
all V single symbols alphabet order, standard emit/add; bits
convention sum over emitted codes ceil(log2(max(dictionary size
at emission before adding triggered entry,1))) (final code uses
current size). N/V rows: normalized with N/2,2N [label,value,
delta,ratio]; literal charge V replaced by V_1 / V-V_1
[label,B,bits/token,delta,ratio].
sens rows [label,N',c,c delta,ratio,B,bits/token,delta,ratio,
normalized,delta,ratio]: adding appends one new hapax occurrence;
removing deletes sole occurrence of alphabetically first hapax
type (identity if V_1==0); parse rebuilt.
comparators [Huffman L_huff,redundancy L_huff-H_bits,Shannon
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
LZ78 bits/token, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_lz78/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,LZ78 new-symbol share (complete phrases whose last
symbol has f_i==k, over complete count),cum,mean self-information]
cumulative full at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,loo H_bits,delta,ratio,c,delta,ratio,bits/token,delta,
ratio,normalized,delta,ratio,lot same 12 fields] loo=remove first
occurrence rebuilt, lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot c delta,lot bits/token delta,
loo c delta; lot c bands (-inf,-5),[-5,-1),[-1,0),[0,1),[1,5),
[5,inf); top/bottom-10 eligible incl f_i,self-information,lot/loo
c delta. First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lempel-ziv anchors in repo Markdown (code search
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
    def clog2(x):
        x=int(x)
        return 0 if x<=1 else (x-1).bit_length()
    def lz78(tokens):
        # returns dict with phrases(list of tuples), complete flags, bits, reuse Counter
        dictionary=set(); phrases=[]; complete=[]; reuse=collections.Counter()
        bits=0; i=0; N=len(tokens); Vx=len(set(tokens))
        lit=clog2(max(Vx,1))
        while i<N:
            L=0
            while i+L<N and tuple(tokens[i:i+L+1]) in dictionary:
                L+=1
            if i+L>=N:
                # trailing remainder already in dictionary (or single? L==N-i means in dict)
                if L==0:
                    # cannot happen unless N==i; guard
                    break
                phrases.append(tuple(tokens[i:])); complete.append(False)
                reuse[tuple(tokens[i:])]+=0
                bits+=clog2(max(len(dictionary),1))
                i=N; break
            phrase=tuple(tokens[i:i+L+1]); prefix=tuple(tokens[i:i+L])
            reuse[prefix]+=1
            bits+=clog2(max(len(dictionary),1))+lit
            dictionary.add(phrase); phrases.append(phrase); complete.append(True)
            i+=L+1
        return dict(phrases=phrases,complete=complete,bits=bits,
                    dictionary=dictionary,reuse=reuse,V=Vx)
    def lz_summary(tokens):
        N=len(tokens); z=lz78(tokens); c=len(z["phrases"])
        norm=c*math.log(N,2)/N if N>1 else 0.0
        return c,z["bits"],div(z["bits"],N),norm,z
    c0,B0,bpt0,norm0,z0=lz_summary(seq)
    phrases=z0["phrases"]; complete=z0["complete"]
    comp_count=sum(1 for x in complete if x)
    incomplete=0 if (not phrases or complete[-1]) else 1
    incomplete_len=len(phrases[-1]) if incomplete else 0
    plens=[len(p) for p in phrases]
    len_dist=[[k,v] for k,v in sorted(collections.Counter(plens).items())]
    maxlen=max(plens) if plens else 0
    longest=sorted([list(p) for p in phrases if len(p)==maxlen]) if plens else []
    newsym=[p[-1] for p,ok in zip(phrases,complete) if ok]
    newsym_fof=[[k,v] for k,v in sorted(collections.Counter(
        collections.Counter(newsym).values()).items())]
    # prefix reuse over dictionary phrases plus empty phrase
    reuse_counts={p:z0["reuse"].get(p,0) for p in z0["dictionary"]}
    reuse_counts[()]=z0["reuse"].get((),0)
    reuse_items=[[list(p),cnt] for p,cnt in reuse_counts.items()]
    reuse_top=sorted(reuse_items,key=lambda x:(-x[1],x[0]))[:10]
    reuse_bot=sorted(reuse_items,key=lambda x:(x[1],x[0]))[:10]
    # Huffman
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
                 ("arithmetic-terminated",Lterm)]
    comparisons=[[lab,r(tot),r(B0-tot),r(div(B0,tot)),r(tot-B0)]
                 for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          c0,comp_count,incomplete,incomplete_len,len(z0["dictionary"]),
          r(mean(plens)),r(q(plens,0.5)),r(pstd(plens)),
          min(plens) if plens else 0,maxlen,len_dist,
          len(longest),longest[:10],
          [list(p) for p in phrases[:10]],[list(p) for p in phrases[-10:]],
          newsym_fof,reuse_top,reuse_bot,
          r(div(c0,total)),r(norm0),
          r(c0*math.log(c0,2)/total) if c0>1 and total>0 else 0.0,
          B0,r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          comparisons,r(lnV),r(Lhuff),huff_total,r(exp_sh),fixed]
    # prefix LZ78
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        ck,Bk,bptk,normk,_=lz_summary(seq[:k])
        prefix.append([k,ck,Bk,r(bptk),r(normk),
                       ck-prev[0] if prev else 0,
                       r(div(ck,prev[0])) if prev else 0.0,
                       r(bptk-prev[1]) if prev else 0.0,
                       r(div(bptk,prev[1])) if prev else 0.0])
        prev=(ck,bptk)
    # variants
    first_occ={}
    for i,tok in enumerate(seq):
        if tok not in first_occ: first_occ[tok]=i
    ranked_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))]
    alpha_ids=sorted(freq)
    def relabel(order):
        m={v:i for i,v in enumerate(order)}
        return [m[t] for t in seq]
    def variant_row(label,tokens):
        ck,Bk,bptk,normk,_=lz_summary(tokens)
        return [label,len(tokens),ck,Bk,r(bptk),r(normk),
                ck-c0,r(div(ck,c0)),r(bptk-bpt0),r(div(bptk,bpt0)),
                r(normk-norm0),r(div(normk,norm0))]
    variants=[]
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("first-occurrence-relabel",
        relabel(sorted(freq,key=lambda v:(first_occ[v],v)))))
    variants.append(variant_row("alphabet-relabel",relabel(alpha_ids)))
    variants.append(variant_row("frequency-rank-relabel",relabel(ranked_ids)))
    variants.append(variant_row("hapax-merged",
        [("\x00hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",
        [t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [("\x00dis" if freq[t]<=2 else t) for t in seq]))
    for cap in (2,5,10):
        seen=collections.Counter(); toks=[]
        for t in seq:
            seen[t]+=1
            toks.append(t if seen[t]<=cap else "\x00overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    # LZ77 greedy
    def lz77(tokens,window):
        N=len(tokens); Vx=len(set(tokens)); i=0
        literals=0; matches=0; match_lens=[]
        while i<N:
            best=0
            start=max(0,i-window)
            for s in range(start,i):
                l=0
                while i+l<N and tokens[s+l]==tokens[i+l]:
                    l+=1
                if l>best:
                    best=l
                    if i+best>=N: break
            if best>=2:
                matches+=1; match_lens.append(best); i+=best
            else:
                literals+=1; i+=1
        max_match=max(match_lens) if match_lens else 0
        bits=literals*(clog2(max(Vx,1))+1)+matches*(
            clog2(max(window,1))+clog2(max(max_match,1))+1)
        return [window,literals+matches,literals,matches,
                r(mean(match_lens)),max_match,bits,r(div(bits,N)),
                r(div(bits,N)-bpt0),r(div(div(bits,N),bpt0))]
    lz77_rows=[lz77(seq,w) for w in (16,64,256,total if total>0 else 1)]
    # LZW
    def lzw(tokens):
        N=len(tokens)
        if N==0: return [0,0,0,0,0.0,0.0,0.0]
        alphabet=sorted(set(tokens))
        dictionary={(s,):i for i,s in enumerate(alphabet)}
        w=(tokens[0],); codes=0; bits=0; maxlen=1
        for tok in tokens[1:]:
            wk=w+(tok,)
            if wk in dictionary:
                w=wk
            else:
                codes+=1; maxlen=max(maxlen,len(w))
                bits+=clog2(max(len(dictionary),1))
                dictionary[wk]=len(dictionary); w=(tok,)
        codes+=1; maxlen=max(maxlen,len(w))
        bits+=clog2(max(len(dictionary),1))
        return [codes,len(dictionary),maxlen,bits,r(div(bits,N)),
                r(div(bits,N)-bpt0),r(div(div(bits,N),bpt0))]
    lzw_row=lzw(seq)
    # N/V variants
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        normx=c0*math.log(Nx,2)/Nx if Nx>1 else 0.0
        nv_rows.append([lab,r(normx),r(normx-norm0),r(div(normx,norm0))])
    for lab,Vx in [("V=V1-literal",V1),("V=V-V1-literal",n-V1)]:
        # recompute bits with literal charge clog2(max(Vx,1))
        dictionary=set(); bits=0; i=0; lit=clog2(max(Vx,1))
        while i<total:
            L=0
            while i+L<total and tuple(seq[i:i+L+1]) in dictionary:
                L+=1
            if i+L>=total:
                bits+=clog2(max(len(dictionary),1)); break
            bits+=clog2(max(len(dictionary),1))+lit
            dictionary.add(tuple(seq[i:i+L+1])); i+=L+1
        nv_rows.append([lab,bits,r(div(bits,total)),
                        r(div(bits,total)-bpt0),r(div(div(bits,total),bpt0))])
    # hapax sensitivities
    def sens_row(label,tokens):
        ck,Bk,bptk,normk,_=lz_summary(tokens)
        return [label,len(tokens),ck,ck-c0,r(div(ck,c0)),Bk,
                r(bptk),r(bptk-bpt0),r(div(bptk,bpt0)),
                r(normk),r(normk-norm0),r(div(normk,norm0))]
    sens=[sens_row("V1+1-add-hapax",seq+["\x00a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(sens_row("max(V1-1,0)-remove-hapax",rm))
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
    comparators=([r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    indices=[core,prefix,[variants,lz77_rows,lzw_row,nv_rows],sens,
             comparators,pairs_vs,shares]
    # spectrum with LZ78 new-symbol share
    newsym_counts=collections.Counter(newsym)
    spectrum=[]; cum=[0,0,0.0,0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        ns_k=sum(newsym_counts.get(x,0) for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=ns_k
        sis=[-math.log(ps[x],2) for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(ns_k,comp_count)),r(div(cum[3],comp_count)),
                         r(mean(sis))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    ns_gt=sum(newsym_counts.get(x,0) for x in gt_ids)
    sis_gt=[-math.log(ps[x],2) for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(ns_gt,comp_count)),r(div(cum[3]+ns_gt,comp_count)),
                     r(mean(sis_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        ck,Bk,bptk,normk,_=lz_summary(tokens)
        return Hb,ck,bptk,normk
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,c1,bpt1,norm1=seq_quantities(loo_tokens)
        Hb2,c2,bpt2,norm2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       c1,c1-c0,r(div(c1,c0)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(norm1),r(norm1-norm0),r(div(norm1,norm0)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       c2,c2-c0,r(div(c2,c0)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       r(norm2),r(norm2-norm0),r(div(norm2,norm0))])
    agg=[len(per_id),agg4([p[22] for p in per_id]),
         agg4([p[25] for p in per_id]),agg4([p[10] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[22]<-5),
           sorted(p[0] for p in per_id if -5<=p[22]<-1),
           sorted(p[0] for p in per_id if -1<=p[22]<0),
           sorted(p[0] for p in per_id if 0<=p[22]<1),
           sorted(p[0] for p in per_id if 1<=p[22]<5),
           sorted(p[0] for p in per_id if p[22]>=5)]
    top_elig=[[p[0],p[1],p[3],p[22],p[10]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[22],p[10]]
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


class TestKinematicsIdentLempelZiv(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 116, 116, 0, 0, 116, 1.73275862069, 2.0, 0.69923306041, 1, 4, [[1, 47], [2, 54], [3, 14], [4, 1]], 1, [['array', 'np', 'qs', 'all']], [['Rb'], ['Rp'], ['L1'], ['L2'], ['ZB'], ['PHIS'], ['deg2rad'], ['np'], ['ik'], ['p']], [['phi', 'sin'], ['np', 'phi', 'A'], ['array', 'np', 'p'], ['Rp', 'u'], ['print'], ['i', 'round'], ['norm'], ['linalg'], ['np', 'e'], ['i', 'A']], [[1, 26], [2, 14], [3, 12], [4, 4], [5, 2]], [[[], 47], [['np'], 9], [['p'], 9], [['array', 'np'], 4], [['np', 'phi'], 4], [['L1'], 3], [['h2'], 3], [['L2'], 2], [['d'], 2], [['du'], 2]], [[['A'], 0], [['L1', 'a'], 0], [['L1', 'du'], 0], [['L1', 'r2'], 0], [['L2', 'ValueError'], 0], [['L2', 'dt'], 0], [['PHIS', 'u', 'array'], 0], [['Rb', 'u'], 0], [['Rp', 'u'], 0], [['S'], 0]], 0.577114427861, 4.415532319287, 3.957839778283, 1374, 6.835820895522, 1.482664184354, 1.27697006913, [['fixed', 1206.0, 168.0, 1.139303482587, -168.0], ['bytes8', 1608.0, -234.0, 0.85447761194, 234.0], ['huffman', 1082.0, 292.0, 1.269870609982, -292.0], ['arithmetic-ideal', 1075.984498944821, 298.015501055179, 1.27697006913, -298.015501055179], ['arithmetic-terminated', 1077.984498944821, 296.015501055179, 1.274600888366, -296.015501055179]], 4.060443010546, 5.383084577114, 1082, 5.845771144279, 6], [[1, 1, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0], [2, 2, 2, 1.0, 1.0, 1, 2.0, 1.0, 0.0], [4, 4, 11, 2.75, 2.0, 2, 2.0, 1.75, 2.75], [8, 8, 38, 4.75, 3.0, 4, 2.0, 2.0, 1.727272727273], [16, 14, 93, 5.8125, 3.5, 6, 1.75, 1.0625, 1.223684210526], [32, 23, 194, 6.0625, 3.59375, 9, 1.642857142857, 0.25, 1.043010752688], [64, 41, 377, 5.890625, 3.84375, 18, 1.782608695652, -0.171875, 0.971649484536], [128, 78, 874, 6.828125, 4.265625, 37, 1.90243902439, 0.9375, 1.159151193634], [201, 116, 1374, 6.835820895522, 4.415532319287, 38, 1.487179487179, 0.007695895522, 1.001127087674]], [[['reversed', 201, 114, 1348, 6.706467661692, 4.339402451713, -2, 0.98275862069, -0.129353233831, 0.981077147016, -0.076129867574, 0.98275862069], ['first-occurrence-relabel', 201, 116, 1374, 6.835820895522, 4.415532319287, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['alphabet-relabel', 201, 116, 1374, 6.835820895522, 4.415532319287, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 201, 116, 1374, 6.835820895522, 4.415532319287, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['hapax-merged', 201, 112, 1316, 6.547263681592, 4.26327258414, -4, 0.965517241379, -0.28855721393, 0.957787481805, -0.152259735148, 0.965517241379], ['hapax-removed', 189, 107, 1257, 6.650793650794, 4.281269520591, -9, 0.922413793103, -0.185027244729, 0.97293269564, -0.134262798697, 0.969593066252], ['dis-merged', 201, 101, 1073, 5.338308457711, 3.844558312483, -15, 0.870689655172, -1.497512437811, 0.780931586608, -0.570974006804, 0.870689655172], ['cap-2-overflow', 201, 102, 1186, 5.900497512438, 3.88262324627, -14, 0.879310344828, -0.935323383085, 0.863173216885, -0.532909073017, 0.879310344828], ['cap-5-overflow', 201, 118, 1400, 6.965174129353, 4.491662186861, 2, 1.01724137931, 0.129353233831, 1.018922852984, 0.076129867574, 1.01724137931], ['cap-10-overflow', 201, 120, 1426, 7.094527363184, 4.567792054435, 4, 1.034482758621, 0.258706467662, 1.037845705968, 0.152259735148, 1.034482758621]], [[16, 183, 168, 15, 2.2, 3, 1281, 6.373134328358, -0.462686567164, 0.93231441048], [64, 170, 145, 25, 2.24, 3, 1240, 6.169154228856, -0.666666666667, 0.902474526929], [256, 156, 130, 26, 2.730769230769, 10, 1248, 6.208955223881, -0.626865671642, 0.908296943231], [201, 156, 130, 26, 2.730769230769, 10, 1248, 6.208955223881, -0.626865671642, 0.908296943231]], [166, 223, 3, 1250, 6.218905472637, -0.616915422886, 0.909752547307], [['N-half', 7.676835782853, 3.261303463566, 1.738598027993], ['N-double', 2.496323373574, -1.919208945713, 0.565350493002], ['V=V1-literal', 1142, 5.681592039801, -1.154228855721, 0.83114992722], ['V=V-V1-literal', 1374, 6.835820895522, 0.0, 1.0]]], [['V1+1-add-hapax', 202, 117, 1, 1.008620689655, 1387, 6.866336633663, 0.030515738141, 1.004464092697, 4.435696749911, 0.020164430623, 1.004566704344], ['max(V1-1,0)-remove-hapax', 200, 115, -1, 0.991379310345, 1361, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416]], [5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -1.8599152198, -1.403136014357, -1.789042760146, -1.33184109325, -1.394570252365, -1.482664184354, -1.343116237845, -1.705305671657, -1.269547383194, -1.666013252284, -1.448017295391, -1.540994559561, -1.649924766649, -1.263852872426, -1.278102947213, -1.294638785211, -1.203450582943, -1.290619442216, -1.165230304521, -1.211211951984, -2.113976080664, 0.727916332475, 0.794737744625, 0.738284137708, 0.805167350987, 0.79599081461, 0.783103711022, 0.803517930272, 0.750533886461, 0.814280186301, 0.756281904142, 0.788172142377, 0.774570664868, 0.758635459901, 0.815113226086, 0.813028608159, 0.810609610024, 0.823949368871, 0.811197592514, 0.829540544972, 0.82281397209, 0.690750224008, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -18.624661829081, -14.050604828325, -17.91496518269, -13.336677773153, -13.964829724863, -14.846977295368, -13.449583863126, -17.076445803396, -12.712886284419, -16.68298269525, -14.500033207001, -15.431081076561, -16.521877177587, -12.655863073786, -12.798559268283, -12.964144445227, -12.051011732528, -12.923895888054, -11.668284738827, -12.128731873847, -21.168755004523, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -51.731830070443, -52.349477129267, -44.291531562981, -48.172526587856, -48.84894662873, -52.549290387904, -51.900859088553, -1.76374496406, -39.267456172736, -44.231830070443, -44.231830070443, -103.483815202699, -110.140825498464, -113.943272856513, 0.547132966017, 0.541726004941, 0.612266287464, 0.578291562359, 0.572370095107, 0.539976814208, 0.545653264449, 0.984559951784, 0.65624768378, 0.612788921939, 0.612788921939, 0.094089492054, 0.035813175447, 0.002526066629], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.103448275862, 0.103448275862, 7.651051691179], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.206896551724, 0.310344827586, 6.651051691179], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.284482758621, 0.594827586207, 6.066089190458], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.077586206897, 0.672413793103, 5.651051691179], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.137931034483, 0.810344827586, 5.329123596292], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.025862068966, 0.836206896552, 5.066089190458], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.043103448276, 0.879310344828, 4.843696769121], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.01724137931, 0.896551724138, 4.651051691179], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.025862068966, 0.922413793103, 4.481126689737], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.922413793103, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.077586206897, 1.0, 3.347386534304]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.31810821041, -0.035048500758, 0.993452741504, 115, -1, 0.991379310345, 6.878172588832, 0.04235169331, 1.006195553388, 4.449421112881, 0.033888793593, 1.00767490557], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.31810821041, -0.035048500758, 0.993452741504, 115, -1, 0.991379310345, 6.908629441624, 0.072808546102, 1.010651031853, 4.449421112881, 0.033888793593, 1.00767490557], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.320659632807, -0.032497078361, 0.993929361662, 114, -2, 0.98275862069, 6.808080808081, -0.027740087442, 0.995941952274, 4.392659872167, -0.02287244712, 0.994820002331], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.320659632807, -0.032497078361, 0.993929361662, 116, 0, 1.0, 6.939393939394, 0.103573043872, 1.015151515152, 4.469724080451, 0.054191761163, 1.012272984828], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.31742795377, -0.035728757398, 0.99332566571, 113, -3, 0.974137931034, 6.811224489796, -0.024596405726, 0.996401835844, 4.390113328495, -0.025418990792, 0.994243278283], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 117, 1, 1.008620689655, 6.935, 0.099179104478, 1.014508733624, 4.471655871018, 0.056123551731, 1.012710483736, 5.320659632807, -0.032497078361, 0.993929361662, 114, -2, 0.98275862069, 6.808080808081, -0.027740087442, 0.995941952274, 4.392659872167, -0.02287244712, 0.994820002331], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 5.357118359929, 0.003961648761, 1.000740058432, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.327943927965, -0.025212783203, 0.995290109264, 112, -4, 0.965517241379, 6.885416666667, 0.049595771144, 1.007255276565, 4.424561458754, 0.009029139467, 1.002044858652], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 113, -3, 0.974137931034, 6.742424242424, -0.093396653098, 0.986337170835, 4.354127768025, -0.061404551262, 0.986093511083], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 114, -2, 0.98275862069, 6.808080808081, -0.027740087442, 0.995941952274, 4.392659872167, -0.02287244712, 0.994820002331], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 117, 1, 1.008620689655, 6.935, 0.099179104478, 1.014508733624, 4.471655871018, 0.056123551731, 1.012710483736, 5.31810821041, -0.035048500758, 0.993452741504, 115, -1, 0.991379310345, 6.908629441624, 0.072808546102, 1.010651031853, 4.449421112881, 0.033888793593, 1.00767490557], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 117, 1, 1.008620689655, 6.935, 0.099179104478, 1.014508733624, 4.471655871018, 0.056123551731, 1.012710483736, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.31742795377, -0.035728757398, 0.99332566571, 113, -3, 0.974137931034, 6.811224489796, -0.024596405726, 0.996401835844, 4.390113328495, -0.025418990792, 0.994243278283], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.31742795377, -0.035728757398, 0.99332566571, 113, -3, 0.974137931034, 6.811224489796, -0.024596405726, 0.996401835844, 4.390113328495, -0.025418990792, 0.994243278283], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.31810821041, -0.035048500758, 0.993452741504, 114, -2, 0.98275862069, 6.812182741117, -0.023638154406, 0.996542016714, 4.410730494508, -0.00480182478, 0.998912515087], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 117, 1, 1.008620689655, 6.935, 0.099179104478, 1.014508733624, 4.471655871018, 0.056123551731, 1.012710483736, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.31742795377, -0.035728757398, 0.99332566571, 113, -3, 0.974137931034, 6.811224489796, -0.024596405726, 0.996401835844, 4.390113328495, -0.025418990792, 0.994243278283], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.843434343434, 0.007613447912, 1.001113757664, 4.431191976309, 0.015659657022, 1.00354649358], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 114, -2, 0.98275862069, 6.808080808081, -0.027740087442, 0.995941952274, 4.392659872167, -0.02287244712, 0.994820002331], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 5.365046874501, 0.011890163332, 1.00222114987, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.510265635772, 0.157108924604, 1.029348837159, 108, -8, 0.931034482759, 7.222857142857, 0.387036247335, 1.056618839676, 4.598461714731, 0.182929395443, 1.041428616578], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 5.360973684991, 0.007816973822, 1.001460254994, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.371021542033, 0.017864830864, 1.003337251612, 112, -4, 0.965517241379, 7.10752688172, 0.271705986198, 1.03974738226, 4.53970853142, 0.124176212133, 1.028122591605], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 114, -2, 0.98275862069, 6.808080808081, -0.027740087442, 0.995941952274, 4.392659872167, -0.02287244712, 0.994820002331], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 5.356214312592, 0.003057601424, 1.000571177268, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.323664856013, -0.029491855155, 0.994490754382, 113, -3, 0.974137931034, 6.917098445596, 0.081277550073, 1.011889947281, 4.445324586587, 0.0297922673, 1.006747151905], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5.353972407513, 0.000815696345, 1.000152376698, 117, 1, 1.008620689655, 6.935, 0.099179104478, 1.014508733624, 4.471655871018, 0.056123551731, 1.012710483736, 5.31826818053, -0.034888530638, 0.993482624829, 114, -2, 0.98275862069, 6.912820512821, 0.076999617298, 1.011264136155, 4.447362337269, 0.031830017982, 1.007208647945], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.31742795377, -0.035728757398, 0.99332566571, 112, -4, 0.965517241379, 6.744897959184, -0.090922936339, 0.986699046431, 4.351262768066, -0.064269551222, 0.985444665201], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 115, -1, 0.991379310345, 6.805, -0.030820895522, 0.995491266376, 4.39521730912, -0.020315010167, 0.995399193416, 5.320659632807, -0.032497078361, 0.993929361662, 115, -1, 0.991379310345, 6.873737373737, 0.037916478215, 1.005546733713, 4.431191976309, 0.015659657022, 1.00354649358], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5.355180282114, 0.002023570946, 1.000378014517, 116, 0, 1.0, 6.87, 0.034179104478, 1.005, 4.433436590069, 0.017904270782, 1.004054838576, 5.320400437405, -0.032756273763, 0.993880942492, 116, 0, 1.0, 7.082474226804, 0.246653331282, 1.036082474227, 4.544277781926, 0.128745462639, 1.029157404664]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-2.1, -2.0, -8.0, 0.0], [0.041093177473, 0.037916478215, -0.093396653098, 0.387036247335], [-0.233333333333, 0.0, -1.0, 1.0]])
        self.assertEqual(self.bands, [['np'], ['L2', 'ValueError', 'a', 'array', 'base', 'c', 'du', 'dz', 'e', 'h2', 'max', 'p', 'perp', 'phi', 'qs', 'r2'], ['A', 'L1', 'PHIS', 'Rp', 'b', 'cos', 'd', 'dt', 'elbows', 'i', 'sin'], ['S', 'u'], [], []])
        self.assertEqual(self.band_counts, [1, 16, 11, 2, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, -8, 0], ['p', 15, 3.74416109557, -4, 0], ['array', 9, 4.481126689737, -4, 0], ['phi', 8, 4.651051691179, -3, 0], ['u', 7, 4.843696769121, 0, 0], ['qs', 6, 5.066089190458, -2, 1], ['ValueError', 5, 5.329123596292, -3, -1], ['du', 5, 5.329123596292, -3, -1], ['dz', 5, 5.329123596292, -3, 0], ['h2', 5, 5.329123596292, -3, 0]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, -2, 0], ['PHIS', 3, 6.066089190458, -1, 0], ['Rp', 3, 6.066089190458, -1, -1], ['S', 3, 6.066089190458, 0, 0], ['a', 3, 6.066089190458, -2, 1], ['b', 3, 6.066089190458, -1, -1], ['base', 3, 6.066089190458, -3, -1], ['c', 3, 6.066089190458, -2, -1], ['cos', 3, 6.066089190458, -1, -1], ['dt', 3, 6.066089190458, -1, 1]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lempel-ziv" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

