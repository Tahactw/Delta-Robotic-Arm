"""Identifier-lempel-ziv parity for hw_interface_check.py (Issue #6469, static, no sim).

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


class TestHwInterfaceCheckIdentLempelZiv(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 120, 120, 0, 0, 120, 1.666666666667, 2.0, 0.649786289654, 1, 3, [[1, 52], [2, 56], [3, 12]], 12, [['Path', '__file__', 'exists'], ['append', 'errors', 'get'], ['append', 'errors', 'suction'], ['append', 'errors', 'walk'], ['get', 'contract', 'len'], ['get', 'get', 'limits'], ['get', 'limits', 'get'], ['good', 'check', 'good'], ['key', 'want', 'append'], ['limits', 'key', 'want']], [['EXPECTED'], ['PID'], ['REQUIRED_SIGNALS'], ['check'], ['contract'], ['errors'], ['names'], ['get'], ['s'], ['s', 'get']], [['errors', 'check'], ['loads', 'json'], ['read_text'], ['path', 'e'], ['errors', 'print'], ['e'], ['print', 'errors'], ['errors', '__name__'], ['exit'], ['sys', 'main']], [[1, 23], [2, 21], [3, 10], [4, 3], [5, 1], [8, 1]], [[[], 52], [['errors'], 8], [['get'], 4], [['path'], 4], [['v'], 4], [['append', 'errors'], 3], [['args'], 2], [['argv'], 2], [['contract'], 2], [['key'], 2]], [[['EXPECTED', 'get'], 0], [['PID', 'get'], 0], [['Path', '__file__', 'exists'], 0], [['REQUIRED_SIGNALS', 'names'], 0], [['__file__'], 0], [['append', 'errors', 'get'], 0], [['append', 'errors', 'suction'], 0], [['append', 'errors', 'walk'], 0], [['args', 'args'], 0], [['args', 'self_test'], 0]], 0.6, 4.586313713865, 4.144134357365, 1426, 7.13, 1.682986839539, 1.308974256159, [['fixed', 1200.0, 226.0, 1.188333333333, -226.0], ['bytes8', 1600.0, -174.0, 0.89125, 174.0], ['huffman', 1099.0, 327.0, 1.29754322111, -327.0], ['arithmetic-ideal', 1089.402632092141, 336.597367907859, 1.308974256159, -336.597367907859], ['arithmetic-terminated', 1091.402632092141, 334.597367907859, 1.306575555225, -334.597367907859]], 4.077537443906, 5.495, 1099, 5.93, 6], [[1, 1, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0], [2, 2, 2, 1.0, 1.0, 1, 2.0, 1.0, 0.0], [4, 4, 11, 2.75, 2.0, 2, 2.0, 1.75, 2.75], [8, 8, 38, 4.75, 3.0, 4, 2.0, 2.0, 1.727272727273], [16, 13, 85, 5.3125, 3.25, 5, 1.625, 0.5625, 1.118421052632], [32, 24, 176, 5.5, 3.75, 11, 1.846153846154, 0.1875, 1.035294117647], [64, 38, 349, 5.453125, 3.5625, 14, 1.583333333333, -0.046875, 0.991477272727], [128, 76, 854, 6.671875, 4.15625, 38, 2.0, 1.21875, 1.223495702006], [200, 120, 1426, 7.13, 4.586313713865, 44, 1.578947368421, 0.458125, 1.068665105386]], [[['reversed', 200, 118, 1400, 7.0, 4.509875151967, -2, 0.983333333333, -0.13, 0.981767180926, -0.076438561898, 0.983333333333], ['first-occurrence-relabel', 200, 120, 1426, 7.13, 4.586313713865, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['alphabet-relabel', 200, 120, 1426, 7.13, 4.586313713865, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 200, 120, 1426, 7.13, 4.586313713865, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['hapax-merged', 200, 115, 1355, 6.775, 4.39521730912, -5, 0.958333333333, -0.355, 0.950210378682, -0.191096404744, 0.958333333333], ['hapax-removed', 184, 107, 1251, 6.798913043478, 4.375114833142, -13, 0.891666666667, -0.331086956522, 0.953564241722, -0.211198880723, 0.953950188779], ['dis-merged', 200, 104, 1109, 5.545, 3.974805218683, -16, 0.866666666667, -1.585, 0.777699859748, -0.611508495182, 0.866666666667], ['cap-2-overflow', 200, 96, 1114, 5.57, 3.669050971092, -24, 0.8, -1.56, 0.781206171108, -0.917262742773, 0.8], ['cap-5-overflow', 200, 120, 1426, 7.13, 4.586313713865, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['cap-10-overflow', 200, 123, 1465, 7.325, 4.700971556711, 3, 1.025, 0.195, 1.027349228612, 0.114657842847, 1.025]], [[16, 158, 137, 21, 3.0, 8, 1127, 5.635, -1.495, 0.790322580645], [64, 148, 122, 26, 3.0, 8, 1114, 5.57, -1.56, 0.781206171108], [256, 148, 122, 26, 3.0, 8, 1166, 5.83, -1.3, 0.817671809257], [200, 148, 122, 26, 3.0, 8, 1166, 5.83, -1.3, 0.817671809257]], [164, 222, 3, 1236, 6.18, -0.95, 0.866760168303], [['N-half', 7.97262742773, 3.386313713865, 1.738351958704], ['N-double', 2.593156856932, -1.993156856932, 0.565412010324], ['V=V1-literal', 1186, 5.93, -1.2, 0.831697054698], ['V=V-V1-literal', 1426, 7.13, 0.0, 1.0]]], [['V1+1-add-hapax', 201, 121, 1, 1.008333333333, 1439, 7.1592039801, 0.0292039801, 1.004095929888, 4.605856988222, 0.019543274357, 1.004261216213], ['max(V1-1,0)-remove-hapax', 199, 119, -1, 0.991666666667, 1413, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676]], [5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -2.100514950468, -1.489006455286, -1.893214269709, -1.513855620108, -1.602146696895, -1.682986839539, -1.584502373515, -1.983662525139, -1.409226413868, -1.870113891886, -1.665271038618, -1.751719697373, -1.854622972313, -1.472131599278, -1.47379605861, -1.491662028552, -1.437787379715, -1.432388694199, -1.389817799962, -1.395225783101, -2.092586038357, 0.705397622655, 0.791163190002, 0.734472051934, 0.787678033645, 0.775294993423, 0.763956965002, 0.777769653083, 0.721786462112, 0.802352536624, 0.737711936622, 0.766441649563, 0.754317012991, 0.739884576113, 0.793529929975, 0.793296485468, 0.790790739333, 0.798346791064, 0.799103969958, 0.805074642362, 0.804316159453, 0.70650967204, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -23.786464298706, -16.86167426769, -21.43896839496, -17.143068966531, -18.142886913751, -19.058329656246, -17.943080638597, -22.463214472429, -15.958236229071, -21.177377154086, -18.857713961488, -19.836668162551, -21.001956262509, -16.670581526408, -16.689430048521, -16.891746273924, -16.281663774442, -16.22052846082, -15.738450932294, -15.799691533245, -23.696676418444, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, -71.926736618518, -73.069593761375, -65.149593761375, -63.099945520169, -72.710861939126, -75.939158978766, -68.660565285085, -30.786143057149, -64.803138612283, -80.069593761375, -80.069593761375, -129.122722143945, -135.897663752374, -139.774593761375, 0.486492859107, 0.478333649729, 0.534876970712, 0.549510041218, 0.480894746771, 0.457846939228, 0.509811062906, 0.780208236274, 0.537350420801, 0.428358492295, 0.428358492295, 0.078153090356, 0.029784694144, 0.00210609592], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.133333333333, 0.133333333333, 7.643856189775], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.175, 0.308333333333, 6.643856189775], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.158333333333, 0.466666666667, 6.058893689054], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.183333333333, 0.65, 5.643856189775], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.025, 0.675, 5.321928094887], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.066666666667, 0.741666666667, 5.058893689054], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.058333333333, 0.8, 4.836501267717], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.058333333333, 0.858333333333, 4.643856189775], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.041666666667, 0.9, 4.473931188332], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.9, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.1, 1.0, 3.69041089197]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.413849610121, -0.033163550339, 0.993911608186, 118, -2, 0.983333333333, 7.142857142857, 0.012857142857, 1.001803245843, 4.584366130641, -0.001947583224, 0.999575348887], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 5.451502606223, 0.004489445762, 1.000824203216, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.426437828822, -0.020575331639, 0.996222639632, 115, -5, 0.958333333333, 7.125654450262, -0.004345549738, 0.999390525983, 4.562326257718, -0.023987456147, 0.994769774236], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.413849610121, -0.033163550339, 0.993911608186, 118, -2, 0.983333333333, 7.142857142857, 0.012857142857, 1.001803245843, 4.584366130641, -0.001947583224, 0.999575348887], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 118, -2, 0.983333333333, 7.035175879397, -0.094824120603, 0.986700684347, 4.528249774996, -0.058063938869, 0.987339736771, 5.413849610121, -0.033163550339, 0.993911608186, 116, -4, 0.966666666667, 7.010204081633, -0.119795918367, 0.98319832842, 4.506665009782, -0.079648704082, 0.982633393821], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 5.446881075878, -0.000132084582, 0.999975751007, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413694593809, -0.033318566651, 0.993883149229, 116, -4, 0.966666666667, 7.046153846154, -0.083846153846, 0.98824037113, 4.525386237923, -0.060927475942, 0.986715371049], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.415073507865, -0.031939652596, 0.99413629972, 118, -2, 0.983333333333, 7.216494845361, 0.086494845361, 1.012131114356, 4.622627398856, 0.036313684991, 1.007917837125], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 5.455377304777, 0.008364144317, 1.001535546926, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.473190936578, 0.026177776117, 1.004805895515, 112, -8, 0.933333333333, 7.145945945946, 0.015945945946, 1.002236458057, 4.559539046367, -0.026774667498, 0.994162050577], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 5.455860978348, 0.008847817887, 1.001624343035, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.483515185064, 0.036502024603, 1.006701291796, 113, -7, 0.941666666667, 7.255434782609, 0.125434782609, 1.01759253613, 4.620448375187, 0.034134661322, 1.007442722729], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413849610121, -0.033163550339, 0.993911608186, 118, -2, 0.983333333333, 7.142857142857, 0.012857142857, 1.001803245843, 4.584366130641, -0.001947583224, 0.999575348887], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413849610121, -0.033163550339, 0.993911608186, 116, -4, 0.966666666667, 7.010204081633, -0.119795918367, 0.98319832842, 4.506665009782, -0.079648704082, 0.982633393821], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.41589081255, -0.031122347911, 0.994286346114, 116, -4, 0.966666666667, 6.97461928934, -0.15538071066, 0.978207473961, 4.488111731254, -0.098201982611, 0.978588036332], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.421584345186, -0.025428815275, 0.995331603849, 116, -4, 0.966666666667, 7.15625, 0.02625, 1.003681626928, 4.582581510852, -0.003732203012, 0.999186230327], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.417756926344, -0.029256234117, 0.994628940071, 117, -3, 0.975, 7.186528497409, 0.056528497409, 1.007928260506, 4.602681209121, 0.016367495256, 1.003568769229], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.415073507865, -0.031939652596, 0.99413629972, 117, -3, 0.975, 7.149484536082, 0.019484536082, 1.002732754009, 4.583452590391, -0.002861123474, 0.999376160539], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.421584345186, -0.025428815275, 0.995331603849, 116, -4, 0.966666666667, 7.15625, 0.02625, 1.003681626928, 4.582581510852, -0.003732203012, 0.999186230327], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413849610121, -0.033163550339, 0.993911608186, 117, -3, 0.975, 7.076530612245, -0.053469387755, 0.992500787131, 4.545515570212, -0.040798143653, 0.991104371354], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.41589081255, -0.031122347911, 0.994286346114, 118, -2, 0.983333333333, 7.106598984772, -0.023401015228, 0.996717950178, 4.565492967999, -0.020820745866, 0.995460243855], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413849610121, -0.033163550339, 0.993911608186, 118, -2, 0.983333333333, 7.142857142857, 0.012857142857, 1.001803245843, 4.584366130641, -0.001947583224, 0.999575348887], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.41589081255, -0.031122347911, 0.994286346114, 119, -1, 0.991666666667, 7.142131979695, 0.012131979695, 1.001701539929, 4.604183586372, 0.017869872507, 1.003896347616], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.417756926344, -0.029256234117, 0.994628940071, 116, -4, 0.966666666667, 7.119170984456, -0.010829015544, 0.998481203991, 4.563342053488, -0.022971660377, 0.994991258381], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 120, 0, 1.0, 7.165829145729, 0.035829145729, 1.005025125628, 4.604999771182, 0.018686057317, 1.004074308581, 5.413849610121, -0.033163550339, 0.993911608186, 118, -2, 0.983333333333, 7.142857142857, 0.012857142857, 1.001803245843, 4.584366130641, -0.001947583224, 0.999575348887], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.415073507865, -0.031939652596, 0.99413629972, 117, -3, 0.975, 7.149484536082, 0.019484536082, 1.002732754009, 4.583452590391, -0.002861123474, 0.999376160539], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 119, -1, 0.991666666667, 7.100502512563, -0.029497487437, 0.995862904988, 4.566624773089, -0.019688940776, 0.995707022676, 5.413849610121, -0.033163550339, 0.993911608186, 117, -3, 0.975, 7.076530612245, -0.053469387755, 0.992500787131, 4.545515570212, -0.040798143653, 0.991104371354]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-3.103448275862, -3.0, -8.0, -1.0], [-0.010774079695, -0.004345549738, -0.15538071066, 0.125434782609], [-0.586206896552, -1.0, -2.0, 0.0]])
        self.assertEqual(self.bands, [['errors', 'get'], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'v', 'walk', 'want', 'x'], ['sys'], [], [], []])
        self.assertEqual(self.band_counts, [2, 26, 1, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, -7, 0], ['errors', 15, 3.736965594166, -8, 0], ['append', 9, 4.473931188332, -5, -1], ['key', 8, 4.643856189775, -4, -1], ['path', 8, 4.643856189775, -4, 0], ['limits', 7, 4.836501267717, -3, 0], ['v', 7, 4.836501267717, -4, 0], ['contract', 6, 5.058893689054, -2, -1], ['parent', 6, 5.058893689054, -3, 0], ['want', 6, 5.058893689054, -3, -1]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, -2, -1], ['cols', 3, 6.058893689054, -2, 0], ['freeze', 3, 6.058893689054, -2, 0], ['isinstance', 3, 6.058893689054, -2, -1], ['items', 3, 6.058893689054, -4, -1], ['json', 3, 6.058893689054, -2, -1], ['missing', 3, 6.058893689054, -2, -1], ['resolve', 3, 6.058893689054, -2, 0], ['sys', 3, 6.058893689054, -1, 0], ['Path', 4, 5.643856189775, -2, 0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lempel-ziv" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

