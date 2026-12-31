"""Identifier-lempel-ziv parity for log_triage.py (Issue #6471, static, no sim).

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


class TestLogTriageIdentLempelZiv(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 587, 587, 0, 0, 587, 1.810902896082, 2.0, 0.665543061252, 1, 5, [[1, 187], [2, 332], [3, 61], [4, 6], [5, 1]], 1, [['add_argument', 'parser', 'type', 'float', 'default']], [['DEFAULT_TORQUE_CAP'], ['DEFAULT_CLOSURE_WARN_MM'], ['DEFAULT_CLOSURE_FAIL_MM'], ['DEFAULT_BURST_ROWS'], ['DEFAULT_MAX_SATURATION_PCT'], ['DEFAULT_STALE_GAP_FACTOR'], ['TORQUE_COLUMNS'], ['FROZEN_COLUMNS'], ['REQUIRED_COLUMNS'], ['TORQUE_COLUMNS', 'DataError']], [['entry', 'print'], ['dumps', 'json'], ['payload', 'indent'], ['print'], ['render_text', 'results'], ['thresholds', 'any'], ['anomalies', 'r', 'r'], ['results', '__name__'], ['exit'], ['sys', 'main']], [[1, 63], [2, 52], [3, 39], [4, 25], [5, 9], [6, 4], [7, 4], [8, 4], [9, 4], [10, 2], [18, 1]], [[[], 187], [['int'], 18], [['str'], 15], [['triage'], 11], [['path'], 10], [['thresholds'], 10], [['float'], 9], [['r'], 9], [['list'], 8], [['directory'], 7]], [[['ArgumentParser'], 0], [['DEFAULT_BURST_ROWS'], 0], [['DEFAULT_CLOSURE_FAIL_MM'], 0], [['DEFAULT_CLOSURE_WARN_MM'], 0], [['DEFAULT_MAX_SATURATION_PCT', 'add_argument'], 0], [['DEFAULT_STALE_GAP_FACTOR'], 0], [['DEFAULT_TORQUE_CAP', 'add_argument'], 0], [['DataError', 'burst_rows'], 0], [['DataError', 'path', 'join'], 0], [['DataError', 'path', 'key'], 0]], 0.552210724365, 5.551885693752, 5.078801692244, 9533, 8.96801505174, 1.840570426824, 1.258237071445, [['fixed', 8504.0, 1029.0, 1.121001881468, -1029.0], ['bytes8', 8504.0, 1029.0, 1.121001881468, -1029.0], ['huffman', 7606.0, 1927.0, 1.253352616356, -1927.0], ['arithmetic-ideal', 7576.473636285627, 1956.526363714373, 1.258237071445, -1956.526363714373], ['arithmetic-terminated', 7578.473636285627, 1954.526363714373, 1.257905015907, -1954.526363714373]], 5.332718793265, 7.155221072437, 7606, 7.748824082785, 8], [[1, 1, 0, 0.0, 0.0, 0, 0.0, 0.0, 0.0], [2, 2, 2, 1.0, 1.0, 1, 2.0, 1.0, 0.0], [4, 4, 11, 2.75, 2.0, 2, 2.0, 1.75, 2.75], [8, 8, 38, 4.75, 3.0, 4, 2.0, 2.0, 1.727272727273], [16, 15, 101, 6.3125, 3.75, 7, 1.875, 1.5625, 1.328947368421], [32, 24, 199, 6.21875, 3.75, 9, 1.6, -0.09375, 0.985148514851], [64, 44, 453, 7.078125, 4.125, 20, 1.833333333333, 0.859375, 1.138190954774], [128, 86, 978, 7.640625, 4.703125, 42, 1.954545454545, 0.5625, 1.079470198675], [256, 161, 2145, 8.37890625, 5.03125, 75, 1.872093023256, 0.73828125, 1.096625766871], [1063, 587, 9533, 8.96801505174, 5.551885693752, 426, 3.645962732919, 0.58910880174, 1.070308556292]], [[['reversed', 1063, 587, 9525, 8.960489181562, 5.551885693752, 0, 1.0, -0.007525870179, 0.999160809819, 0.0, 1.0], ['first-occurrence-relabel', 1063, 587, 9533, 8.96801505174, 5.551885693752, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['alphabet-relabel', 1063, 587, 9533, 8.96801505174, 5.551885693752, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 1063, 587, 9533, 8.96801505174, 5.551885693752, 0, 1.0, 0.0, 1.0, 0.0, 1.0], ['hapax-merged', 1063, 573, 9273, 8.723424270931, 5.419472747053, -14, 0.976149914821, -0.244590780809, 0.972726319102, -0.132412946699, 0.976149914821], ['hapax-removed', 1025, 553, 8913, 8.695609756098, 5.395881689268, -34, 0.942078364566, -0.272405295643, 0.969624795, -0.156004004485, 0.971900717506], ['dis-merged', 1063, 536, 8615, 8.10442144873, 5.069524245062, -51, 0.913117546848, -0.86359360301, 0.903702926676, -0.482361448691, 0.913117546848], ['cap-2-overflow', 1063, 369, 5753, 5.412041392286, 3.490026952291, -218, 0.628620102215, -3.555973659454, 0.603482639253, -2.061858741462, 0.628620102215], ['cap-5-overflow', 1063, 538, 8651, 8.138287864534, 5.088440380305, -49, 0.916524701874, -0.829727187206, 0.907479282492, -0.463445313448, 0.916524701874], ['cap-10-overflow', 1063, 584, 9479, 8.917215428034, 5.523511490888, -3, 0.994889267462, -0.050799623706, 0.994335466275, -0.028374202864, 0.994889267462]], [[16, 930, 856, 74, 2.797297297297, 8, 8296, 7.804327375353, -1.163687676388, 0.870240218189], [64, 888, 785, 103, 2.699029126214, 8, 8095, 7.615239887112, -1.352775164628, 0.84915556488], [256, 852, 721, 131, 2.610687022901, 8, 8061, 7.583254938852, -1.384760112888, 0.845589006609], [1063, 835, 689, 146, 2.561643835616, 8, 8391, 7.893697083725, -1.074317968015, 0.880205601594]], [875, 1081, 5, 8451, 7.950141110066, -1.017873941675, 0.886499527956], [['N-half', 9.999349938775, 4.447464245022, 1.801072732824], ['N-double', 3.052048209059, -2.499837484694, 0.549731816794], ['V=V1-literal', 8359, 7.86359360301, -1.10442144873, 0.876848840869], ['V=V-V1-literal', 9533, 8.96801505174, 0.0, 1.0]]], [['V1+1-add-hapax', 1064, 588, 1, 1.001703577513, 9551, 8.976503759398, 0.008488707658, 1.000946553681, 5.556866609093, 0.00498091534, 1.000897157401], ['max(V1-1,0)-remove-hapax', 1062, 586, -1, 0.998296422487, 9515, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296]], [7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -2.050473277323, -1.691066707711, -1.898234871464, -1.694572887572, -1.734959538823, -1.840570426824, -1.752213466524, -2.037643662769, -1.688892752111, -1.970194613388, -1.787126802746, -1.867145618649, -1.964064690277, -1.694217806801, -1.700779656164, -1.710173821054, -1.669310311652, -1.663890123807, -1.659982679726, -1.662337293102, -2.345363670634, 0.771357065583, 0.811433556037, 0.788332773695, 0.811042591053, 0.806539180765, 0.794762785722, 0.804615240227, 0.772787662486, 0.811675968164, 0.780308730302, 0.800722145042, 0.7917994553, 0.780992262062, 0.811082185185, 0.810350490454, 0.809302971595, 0.813859555094, 0.814463946123, 0.814899655035, 0.814637098231, 0.738474605908, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -49.910365601646, -41.162086125206, -46.204745743495, -41.247429699617, -42.230477151, -44.801141245936, -42.650453284867, -49.598081232959, -41.109170088692, -47.956310646948, -43.500275320818, -45.44800534046, -47.807102799692, -41.238786713974, -41.398508035089, -41.62717046603, -40.632515857956, -40.500583606037, -40.405472899239, -40.462786308664, -57.08826326327, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -275.723722985786, -276.627381522372, -255.809470869135, -257.768114015686, -272.489638503274, -286.099576644323, -265.060663364877, -133.357973329665, -247.540553076834, -265.773722985786, -265.773722985786, -471.213610655033, -494.424746579223, -500.578991094911, 0.449404570707, 0.447600046039, 0.489171537708, 0.485260303838, 0.455862745995, 0.428684925921, 0.47069773992, 0.73369614417, 0.505683821426, 0.469273824111, 0.469273824111, 0.059028880658, 0.012678333777, 0.000388862039], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.064735945486, 0.064735945486, 10.053925881531], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.105621805792, 0.170357751278, 9.053925881531], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.105621805792, 0.27597955707, 8.46896338081], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.103918228279, 0.379897785349, 8.053925881531], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.085178875639, 0.465076660988, 7.731997786644], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.045996592845, 0.511073253833, 7.46896338081], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.117546848382, 0.628620102215, 7.246570959473], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.035775127768, 0.664395229983, 7.053925881531], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.047700170358, 0.712095400341, 6.884000880089], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.023850085179, 0.73594548552, 6.731997786644], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.26405451448, 1.0, 5.967496665756]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.119570541639, -0.007874083276, 0.998895244552, 583, -4, 0.993185689949, 8.925471698113, -0.042543353627, 0.995256101447, 5.527416702198, -0.024468991555, 0.995592670148], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 583, -4, 0.993185689949, 8.925471698113, -0.042543353627, 0.995256101447, 5.527416702198, -0.024468991555, 0.995592670148], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 7.128412745045, 0.000968120129, 1.000135829905, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.121969723319, -0.005474901597, 0.999231856312, 580, -7, 0.988074957411, 8.984718242598, 0.016703190858, 1.001862529307, 5.557389227908, 0.005503534156, 1.00099129097], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117256636676, -0.01018798824, 0.998570597349, 583, -4, 0.993185689949, 8.976280834915, 0.008265783174, 1.000921695952, 5.554352263192, 0.00246656944, 1.000444275977], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117256636676, -0.01018798824, 0.998570597349, 583, -4, 0.993185689949, 8.976280834915, 0.008265783174, 1.000921695952, 5.554352263192, 0.00246656944, 1.000444275977], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117256636676, -0.01018798824, 0.998570597349, 583, -4, 0.993185689949, 8.976280834915, 0.008265783174, 1.000921695952, 5.554352263192, 0.00246656944, 1.000444275977], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117339793097, -0.010104831819, 0.998582264423, 584, -3, 0.994889267462, 8.967833491012, -0.000181560728, 0.999979754636, 5.550353493139, -0.001532200614, 0.999724021585], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.119570541639, -0.007874083276, 0.998895244552, 587, 0, 1.0, 8.993396226415, 0.025381174675, 1.002830188679, 5.565340658988, 0.013454965236, 1.002423494643], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 586, -1, 0.998296422487, 9.010416666667, 0.042401614926, 1.00472809364, 5.573877797296, 0.021992103543, 1.003961195305], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117563894973, -0.009880729943, 0.99861370653, 585, -2, 0.996592844974, 9.018993352327, 0.050978300586, 1.005684457518, 5.577938733903, 0.026053040151, 1.004692647073], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 7.128857367141, 0.001412742225, 1.000198211603, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.129669742183, 0.002225117267, 1.000312190046, 580, -7, 0.988074957411, 9.036503362152, 0.068488310411, 1.007636953107, 5.584800696363, 0.03291500261, 1.005928616767], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 7.12832211318, 0.000877488264, 1.000123114007, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.120974321339, -0.006470303577, 0.999092198689, 580, -7, 0.988074957411, 8.976145038168, 0.008129986428, 1.000906553611, 5.552848607721, 0.000962913969, 1.000173439084], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118584036956, -0.00886058796, 0.998756835244, 581, -6, 0.989778534923, 8.967649857279, -0.000365194462, 0.999959278117, 5.548824719555, -0.003060974198, 0.999448660443], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117103515081, -0.010341109835, 0.99854911397, 584, -3, 0.994889267462, 8.984834123223, 0.016819071482, 1.001875450853, 5.559362970255, 0.007477276503, 1.001346799433], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 581, -6, 0.989778534923, 8.925189393939, -0.042825657801, 0.995224622444, 5.526319113018, -0.025566580734, 0.995394973502], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119274698795, -0.008169926121, 0.998853736991, 581, -6, 0.989778534923, 8.97619047619, 0.00817542445, 1.000911620286, 5.553349398946, 0.001463705194, 1.00026364109], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.120073884529, -0.007370740387, 0.998965864938, 581, -6, 0.989778534923, 8.984747378456, 0.016732326715, 1.00186577817, 5.557881980226, 0.005996286474, 1.001080045016], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117339793097, -0.010104831819, 0.998582264423, 583, -4, 0.993185689949, 8.950804162725, -0.017210889016, 0.998080858594, 5.540849463185, -0.011036230568, 0.998012165384], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.120073884529, -0.007370740387, 0.998965864938, 578, -9, 0.984667802385, 8.933269780744, -0.034745270997, 0.99612564533, 5.529183794442, -0.02270189931, 0.995910957004], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 587, 0, 1.0, 9.001888574127, 0.033873522386, 1.003777148253, 5.569841166226, 0.017955472474, 1.003234121425], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117785598969, -0.009659025947, 0.998644812208, 586, -1, 0.998296422487, 8.993383742911, 0.025368691171, 1.002828796676, 5.564853130906, 0.012967437154, 1.002335681581], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 584, -3, 0.994889267462, 8.976325757576, 0.008310705835, 1.000926705161, 5.554854323585, 0.002968629832, 1.000534706584], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.119570541639, -0.007874083276, 0.998895244552, 584, -3, 0.994889267462, 8.942452830189, -0.025562221552, 0.997149623255, 5.536897691395, -0.014988002357, 0.997300376271], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.118506160317, -0.008938464599, 0.998745908938, 583, -4, 0.993185689949, 8.933899905571, -0.034115146169, 0.996195908908, 5.531886541584, -0.019999152168, 0.996397773068], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117103515081, -0.010341109835, 0.99854911397, 583, -4, 0.993185689949, 8.967772511848, -0.000242539892, 0.999972955008, 5.549843513114, -0.002042180638, 0.999632164502], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.118506160317, -0.008938464599, 0.998745908938, 587, 0, 1.0, 9.001888574127, 0.033873522386, 1.003777148253, 5.569841166226, 0.017955472474, 1.003234121425], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.120073884529, -0.007370740387, 0.998965864938, 580, -7, 0.988074957411, 8.967588179218, -0.000426872522, 0.999952400557, 5.548315918298, -0.003569775454, 0.999357015679], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 583, -4, 0.993185689949, 8.933899905571, -0.034115146169, 0.996195908908, 5.531886541584, -0.019999152168, 0.996397773068], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 584, -3, 0.994889267462, 8.976325757576, 0.008310705835, 1.000926705161, 5.554854323585, 0.002968629832, 1.000534706584], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 586, -1, 0.998296422487, 8.97641509434, 0.008400042599, 1.000936666871, 5.555859669791, 0.003973976038, 1.000715788519], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 586, -1, 0.998296422487, 8.97641509434, 0.008400042599, 1.000936666871, 5.555859669791, 0.003973976038, 1.000715788519], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 587, 0, 1.0, 9.001888574127, 0.033873522386, 1.003777148253, 5.569841166226, 0.017955472474, 1.003234121425], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 7.128724701803, 0.001280076887, 1.000179598293, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.126800514539, -0.000644110377, 0.99990962955, 573, -14, 0.976149914821, 8.89837008629, -0.069644965451, 0.992234071302, 5.508339340905, -0.043546352847, 0.99215647525], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117103515081, -0.010341109835, 0.99854911397, 580, -7, 0.988074957411, 8.916587677725, -0.051427374015, 0.994265467473, 5.521285141692, -0.030600552061, 0.994488259711], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119570541639, -0.007874083276, 0.998895244552, 583, -4, 0.993185689949, 8.925471698113, -0.042543353627, 0.995256101447, 5.527416702198, -0.024468991555, 0.995592670148], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117563894973, -0.009880729943, 0.99861370653, 584, -3, 0.994889267462, 9.001899335233, 0.033884283492, 1.003778348196, 5.568403795897, 0.016518102144, 1.002975223745], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.119274698795, -0.008169926121, 0.998853736991, 581, -6, 0.989778534923, 8.97619047619, 0.00817542445, 1.000911620286, 5.553349398946, 0.001463705194, 1.00026364109], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 7.129240306227, 0.001795681311, 1.000251939006, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.141710869809, 0.014266244893, 1.002001593228, 573, -14, 0.976149914821, 8.97582205029, 0.00780699855, 1.000870538074, 5.549355637805, -0.002530055947, 0.999544288898], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117785598969, -0.009659025947, 0.998644812208, 585, -2, 0.996592844974, 8.976370510397, 0.008355458657, 1.000931695432, 5.555356794505, 0.003471100753, 1.000625211134], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117339793097, -0.010104831819, 0.998582264423, 583, -4, 0.993185689949, 8.950804162725, -0.017210889016, 0.998080858594, 5.540849463185, -0.011036230568, 0.998012165384], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117256636676, -0.01018798824, 0.998570597349, 581, -6, 0.989778534923, 8.942125237192, -0.025889814549, 0.997113094213, 5.5352978815, -0.016587812252, 0.997012220142], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117103515081, -0.010341109835, 0.99854911397, 584, -3, 0.994889267462, 8.984834123223, 0.016819071482, 1.001875450853, 5.559362970255, 0.007477276503, 1.001346799433], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118584036956, -0.00886058796, 0.998756835244, 582, -5, 0.991482112436, 8.984776403425, 0.016761351685, 1.001869014669, 5.558375192394, 0.006489498642, 1.00116888189], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.951704545455, -0.016310506286, 0.998181257927, 5.545342586729, -0.006543107023, 0.998821462223], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117785598969, -0.009659025947, 0.998644812208, 585, -2, 0.996592844974, 8.976370510397, 0.008355458657, 1.000931695432, 5.555356794505, 0.003471100753, 1.000625211134], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117339793097, -0.010104831819, 0.998582264423, 583, -4, 0.993185689949, 8.950804162725, -0.017210889016, 0.998080858594, 5.540849463185, -0.011036230568, 0.998012165384], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 585, -2, 0.996592844974, 8.993371212121, 0.025356160381, 1.0028273994, 5.56436606044, 0.012480366688, 1.002247950944], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117123199541, -0.010321425375, 0.998551875754, 586, -1, 0.998296422487, 9.010416666667, 0.042401614926, 1.00472809364, 5.573877797296, 0.021992103543, 1.003961195305], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 586, -1, 0.998296422487, 8.97641509434, 0.008400042599, 1.000936666871, 5.555859669791, 0.003973976038, 1.000715788519], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 587, 0, 1.0, 8.993396226415, 0.025381174675, 1.002830188679, 5.565340658988, 0.013454965236, 1.002423494643], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117339793097, -0.010104831819, 0.998582264423, 584, -3, 0.994889267462, 8.967833491012, -0.000181560728, 0.999979754636, 5.550353493139, -0.001532200614, 0.999724021585], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117256636676, -0.01018798824, 0.998570597349, 581, -6, 0.989778534923, 8.942125237192, -0.025889814549, 0.997113094213, 5.5352978815, -0.016587812252, 0.997012220142], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118584036956, -0.00886058796, 0.998756835244, 584, -3, 0.994889267462, 9.019029495718, 0.051014443978, 1.005688487774, 5.577476138072, 0.02559044432, 1.004609324783], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 7.12865317034, 0.001208545425, 1.000169562233, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.125474049226, -0.001970575689, 0.999723522834, 583, -4, 0.993185689949, 9.062260536398, 0.094245484658, 1.010509068519, 5.599874708812, 0.04798901506, 1.008643732546], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 586, -1, 0.998296422487, 8.97641509434, 0.008400042599, 1.000936666871, 5.555859669791, 0.003973976038, 1.000715788519], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 586, -1, 0.998296422487, 8.984891406988, 0.016876355247, 1.001881838417, 5.560352510066, 0.008466816313, 1.001525034336], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 7.129499871151, 0.002055246235, 1.000288356675, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.154141406987, 0.026696782071, 1.003745631636, 573, -14, 0.976149914821, 9.028210116732, 0.060195064991, 1.006712194911, 5.577065045416, 0.025179351664, 1.004535279192], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 7.127883390799, 0.000438765883, 1.000061560055, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118010407565, -0.009434217351, 0.998676353469, 580, -7, 0.988074957411, 8.942015209125, -0.025999842615, 0.99710082527, 5.534765222233, -0.017120471519, 0.996916278097], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117123199541, -0.010321425375, 0.998551875754, 585, -2, 0.996592844974, 8.993371212121, 0.025356160381, 1.0028273994, 5.56436606044, 0.012480366688, 1.002247950944], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117103515081, -0.010341109835, 0.99854911397, 582, -5, 0.991482112436, 8.950710900474, -0.017304151266, 0.998070459163, 5.540324055973, -0.011561637779, 0.997917529572], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 582, -5, 0.991482112436, 8.942234848485, -0.025780203256, 0.997125316683, 5.535830849874, -0.016054843879, 0.997108217862], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117256636676, -0.01018798824, 0.998570597349, 581, -6, 0.989778534923, 8.942125237192, -0.025889814549, 0.997113094213, 5.5352978815, -0.016587812252, 0.997012220142], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117785598969, -0.009659025947, 0.998644812208, 587, 0, 1.0, 9.010396975425, 0.042381923685, 1.004725897921, 5.574349467307, 0.022463773555, 1.004046152027], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117785598969, -0.009659025947, 0.998644812208, 583, -4, 0.993185689949, 8.942344045369, -0.025671006372, 0.997137492943, 5.536364121704, -0.015521572049, 0.997204270242], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 584, -3, 0.994889267462, 8.925612052731, -0.04240299901, 0.995271752025, 5.527965858446, -0.023919835306, 0.995691583612, 7.118506160317, -0.008938464599, 0.998745908938, 583, -4, 0.993185689949, 8.933899905571, -0.034115146169, 0.996195908908, 5.531886541584, -0.019999152168, 0.996397773068], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.120073884529, -0.007370740387, 0.998965864938, 582, -5, 0.991482112436, 9.001906577693, 0.033891525953, 1.003779155784, 5.567448042154, 0.015562348402, 1.002803074354], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.120073884529, -0.007370740387, 0.998965864938, 578, -9, 0.984667802385, 8.933269780744, -0.034745270997, 0.99612564533, 5.529183794442, -0.02270189931, 0.995910957004], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.119570541639, -0.007874083276, 0.998895244552, 585, -2, 0.996592844974, 8.959433962264, -0.008581089476, 0.999043145063, 5.546378680593, -0.005507013159, 0.999008082395], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 582, -5, 0.991482112436, 8.916902738432, -0.051112313308, 0.994300599072, 5.522397885424, -0.029487808329, 0.994688685979], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117339793097, -0.010104831819, 0.998582264423, 582, -5, 0.991482112436, 8.933774834437, -0.034240217303, 0.996181962552, 5.531345433231, -0.020540260522, 0.996300309182], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117785598969, -0.009659025947, 0.998644812208, 584, -3, 0.994889267462, 8.959357277883, -0.008657773858, 0.999034594187, 5.545860458105, -0.006025235648, 0.998914740688], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 7.129089192184, 0.001644567268, 1.000230737291, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.136196183528, 0.008751558613, 1.00122786764, 576, -11, 0.981260647359, 9.001928640309, 0.033913588568, 1.003781615929, 5.56459334908, 0.012707655328, 1.002288889943], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 589, 2, 1.003407155026, 9.010357815443, 0.042342763702, 1.004721531293, 5.575294333261, 0.023408639509, 1.004216340321, 7.117123199541, -0.010321425375, 0.998551875754, 586, -1, 0.998296422487, 9.010416666667, 0.042401614926, 1.00472809364, 5.573877797296, 0.021992103543, 1.003961195305], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 583, -4, 0.993185689949, 8.95928030303, -0.00873474871, 0.999026010922, 5.545342586729, -0.006543107023, 0.998821462223], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 7.128978219586, 0.00153359467, 1.000215167532, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.132808162422, 0.005363537506, 1.000752519001, 575, -12, 0.979557069847, 8.967276227141, -0.000738824599, 0.999917615593, 5.545778118258, -0.006107575494, 0.998899909719], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117563894973, -0.009880729943, 0.99861370653, 581, -6, 0.989778534923, 8.950617283951, -0.01739776779, 0.998060020229, 5.539798981876, -0.012086711876, 0.99782295376], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 585, -2, 0.996592844974, 8.942561205273, -0.025453846467, 0.997161707878, 5.537431553409, -0.014454140343, 0.997396534954, 7.117339793097, -0.010104831819, 0.998582264423, 582, -5, 0.991482112436, 8.933774834437, -0.034240217303, 0.996181962552, 5.531345433231, -0.020540260522, 0.996300309182], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 7.129332450024, 0.001887825108, 1.000264867033, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.145656044028, 0.018211419112, 1.002555111975, 579, -8, 0.986371379898, 9.097868217054, 0.129853165314, 1.014479588244, 5.616764128769, 0.064878435017, 1.011685837677], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.119570541639, -0.007874083276, 0.998895244552, 586, -1, 0.998296422487, 8.97641509434, 0.008400042599, 1.000936666871, 5.555859669791, 0.003973976038, 1.000715788519], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 583, -4, 0.993185689949, 8.933899905571, -0.034115146169, 0.996195908908, 5.531886541584, -0.019999152168, 0.996397773068], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117339793097, -0.010104831819, 0.998582264423, 584, -3, 0.994889267462, 8.967833491012, -0.000181560728, 0.999979754636, 5.550353493139, -0.001532200614, 0.999724021585], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 588, 1, 1.001703577513, 8.9934086629, 0.02539361116, 1.002831575439, 5.565828638298, 0.013942944546, 1.002511388979, 7.119570541639, -0.007874083276, 0.998895244552, 588, 1, 1.001703577513, 9.010377358491, 0.04236230675, 1.004723710487, 5.574821648186, 0.022935954433, 1.004131200766], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 585, -2, 0.996592844974, 8.967894239849, -0.000120811891, 0.999986528581, 5.550863853905, -0.001021839847, 0.999815947247], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.117123199541, -0.010321425375, 0.998551875754, 582, -5, 0.991482112436, 8.942234848485, -0.025780203256, 0.997125316683, 5.535830849874, -0.016054843879, 0.997108217862], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 587, 0, 1.0, 8.976459510358, 0.008444458617, 1.000941619586, 5.556362943335, 0.004477249583, 1.000806437638, 7.117256636676, -0.01018798824, 0.998570597349, 579, -8, 0.986371379898, 8.907969639469, -0.060045412272, 0.993304492474, 5.516243499808, -0.035642193944, 0.993580164306], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 586, -1, 0.998296422487, 8.959510357815, -0.008504693925, 0.999051663732, 5.546897248372, -0.00498844538, 0.999101486296, 7.118506160317, -0.008938464599, 0.998745908938, 584, -3, 0.994889267462, 8.95089707271, -0.01711797903, 0.998091218744, 5.541375197745, -0.010510496008, 0.998106860158]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-3.759689922481, -3.0, -14.0, 1.0], [-0.00186845433, -0.008581089476, -0.069644965451, 0.129853165314], [-0.441860465116, 0.0, -3.0, 2.0]])
        self.assertEqual(self.bands, [['DataError', 'anomalies', 'append', 'args', 'burst_rows', 'c', 'check', 'closure', 'directory', 'float', 'frozen', 'i', 'int', 'len', 'outcome', 'r', 'result', 'rows', 'self', 'str', 'thresholds', 'times', 'triage', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'Sequence', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'checks', 'clean', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'encoding', 'entry', 'exc', 'failed', 'fieldnames', 'frozen_rows', 'get', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'name', 'ok', 'parser', 'part', 'path', 'pose', 'positive', 'print', 'range', 'raw', 'reader', 'results', 'results_dir', 'row', 'row_number', 'saturated', 'saturated_rows', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'taus', 'torque_cap', 'tuple', 'type', 'v', 'value', 'warn_only'], ['Thresholds', 'closure_breach_rows', 'events', 'final', 'missed_pick', 'missing', 'payload', 'previous', 'sum', 'triage_seed'], ['TORQUE_COLUMNS', 'closure_breach_episodes', 'dict', 'final_outside_box', 'missing_events', 'saturation_bursts'], ['unsorted'], []])
        self.assertEqual(self.band_counts, [24, 88, 10, 6, 1, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, -14, -1], ['triage', 31, 5.099729571144, -8, 1], ['int', 29, 5.195944886404, -14, -1], ['str', 26, 5.35348616339, -11, 0], ['thresholds', 24, 5.46896338081, -12, 0], ['anomalies', 22, 5.594494262894, -7, 0], ['float', 20, 5.731997786644, -14, -2], ['path', 19, 5.805998368088, -4, 0], ['DataError', 16, 6.053925881531, -7, -1], ['append', 15, 6.147035285923, -7, -1]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, -2, -1], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, -2, -1], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, -2, -1], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, -4, -2], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, -2, -1], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, -4, -1], ['TORQUE_COLUMNS', 3, 8.46896338081, 0, 1], ['_runs', 3, 8.46896338081, -2, -1], ['bad', 3, 8.46896338081, -2, 0], ['beside_script', 3, 8.46896338081, -2, 0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lempel-ziv" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

