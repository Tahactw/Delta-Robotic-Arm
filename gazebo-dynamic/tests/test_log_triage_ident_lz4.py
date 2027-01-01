"""Identifier-lz4 parity for log_triage.py (Issue #7011, static, no sim).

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
Plugin H=-sum p_i ln p_i (nats), H_bits=H/ln2, H_log10=H/ln10,
effective exp(H), evenness H/lnV, redundancy 1-evenness, gap lnV-H.
Primary LZ4 block model: greedy LZ77 parse, window W=256 previous
positions, Lmax=64, min-match 4, overlapping matches allowed
(source start < current position; match may extend into current
positions), longest match, tie-break smallest distance. Parse
grouped into sequences: literal run (LL>=0) + one match
(ML 4..64, offset OF=distance 1..256), except a final
literals-only tail (LL>=1, no match/offset). No entropy coding:
literal index width Wlit=max(1,ceil(log2 V)) bits per literal
(sorted distinct identifiers); per sequence token 8 bits (LL
nibble capped 15, ML-4 nibble capped 15; final tail ML nibble 0);
literal-length extension bytes 0 if LL<15 else
floor((LL-15)/255)+1 bytes at 8 bits each; match-length extension
likewise on ML-4 (0 for final tail); offset 16 bits per match.
Frame header 32 bits + EndMark 32 bits. Payload = sum of sequence
charges (token+extensions+offset+literals).
B_lz4 = header + EndMark + payload.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_lz4,
B_lz4/N,redundancy B_lz4/N-H_bits,ratio,efficiency
H_bits/(B_lz4/N),excess B_lz4-N*H_bits,header,EndMark,payload,
header share,EndMark share,payload share,payload/N,Wlit,
token bits total,extension bits total,offset bits total,
literal bits total,token share,extension share,offset share,
literal share,sequence count,literal count,match count,
match-sequence share,final literals-only count,covered by
literals,covered by matches,covered literal share,covered match
share,LL distribution [LL,count,share of sequences],ML
distribution,OF distribution,token-nibble saturation
[LL>=15 count,ML-4>=15 count,shares],extension-byte counts
[LL bytes,ML bytes,total bytes,sequences with LL ext,sequences
with ML ext],literal top-10,bottom-10 [id,literal count,share
of literals,Wlit],first10,last10 sequences [index,start
position,LL,ML,OF or 0,[token,LL ext,ML ext,offset,literal,
total charge],cumulative payload],prefix,savings,decode,
comparisons,LL stats,ML stats,OF stats] stats
[mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,sequences fully within first k positions (sequence
end<=k; crossing sequence counted in first prefix >= its end),
payload bits,payload/k,(header+EndMark+payload)/k, successive
diff/ratio of payload, of payload/k, of
(header+EndMark+payload)/k] (first diffs/ratios 0.0;
header/EndMark charged once, labelled separately).
savings [[label,total,saving total-B_lz4,saving/total,
B_lz4/total]] vs fixed-length N*ceil(log2 V), literal-only
(no matches, same LZ4 rule), stored 8+32+8N, 8N.
decode [ok,covered,bits consumed,B_lz4,trailing]: sequence
expansion (literals, then copy OF back overlapping one symbol
at a time) equals original, covered==N, consumed==B_lz4,
no trailing, pinned True.
comparisons [[label,total,B_lz4-total,B_lz4/total,
total-B_lz4]] vs ZSTD, BROTLI, DEFLATE, LZSS, LZW, LZ77,
adaptive-Huffman, Elias delta/gamma/omega, package-merge
L=10, Golomb m* (1..64), static Huffman, Shannon-length,
fixed, 8N, arithmetic ideal/+2, tANS L=4096, rANS M=4096,
DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C, BWT-MTF, LZ78 as
previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,delta vs
primary B_lz4/N,ratio,decode ok,sequence count,literal
count,match count]: W 64/128/1024; Lmax 16/24/255;
min-match 2/3/5; no-overlap (length capped at distance); lazy
(defer if next match >=min-match and longer by >=1 -- labelled
rule); tie-break largest distance; offset widths 8/12 bits;
literal Huffman instead of fixed width (package-merge max 15
over V, literal frequencies); token 4 bits; header/EndMark
excluded; reversed; hapax-merged; hapax-removed; dis-merged
(f_i<2 merged, literally); cap k=2,3,5 overflow symbol;
first-half, second-half, even positions, odd positions.
N/V rows: B_lz4 denominator N/2,2N [label,value,delta,ratio];
literal width recomputed at V replaced V_1 / V-V_1:
header+EndMark+token+extension+offset+Wlit(Vx)*literal count
[label,total,delta,ratio].
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [ZSTD bits/token,BROTLI,DEFLATE,LZSS,LZW,LZ77,
adaptive-Huffman,Elias delta/gamma/omega,package-merge
L=10,Golomb,m*,tANS,E,rANS,E,DMC,states,Re-Pair B_rep/N,G/N,
CTW D=2,PPM K=2 PPM-C,escapes/token,BWT-MTF,R/M,LZ78,
normalized complexity,Huffman L_huff,redundancy,Shannon
expected,fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,
adaptive arithmetic alpha=0.5,simple-good-turing H_sgt,
H_full,stupid-backoff,Katz,Jelinek-Mercer,Kneser-Ney,modified,
Witten-Bell H_wb,H_full_wb,Perks,Laplace,Jeffreys,
Wolpert-Wolf,NSB,Miller-Madow,Panzeri-Treves,Grassberger,
Hausser-Strimmer,Chao-Shen,jackknife,Renyi-2,Basharin sd_b,
Var_b,Simpson,Gini-Simpson,Berger-Parker,Chao1,Chao1_bc,
jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,Chao-Bunge,
Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),Margalef,
Menhinick,TTR] (as previously defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_lz4/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_lz4/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,LZ4 bits share (each position
attributed its payload charge share: literal Wlit, or sequence
token+extension+offset charge divided by ML; header/EndMark
unattributed, labelled; allocated bits summed over
f_i==k / B_lz4),cum,mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,sequences covering type (sequence span contains type
at least once),covered occurrences inside matches,allocated
LZ4 bits,share B_lz4,loo H_bits,delta,ratio,B_lz4/N',delta,
ratio,B' loo,lot H_bits,delta,ratio,B_lz4/N',delta,ratio,
B' lot] loo=remove first occurrence full LZ4 rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_lz4/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
sequences covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lz4 anchors in repo Markdown
(code search total_count=0) -- code-only divergence pinned.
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

    def ctw(tokens,D=2,alpha=0.5,w=0.5,Vx=None):
        tokens=list(tokens); N=len(tokens)
        V=len(set(tokens)) if Vx is None else Vx
        nodes={}
        def logaddexp(a,b):
            m=max(a,b); return m+math.log(math.exp(a-m)+math.exp(b-m))
        bits_list=[]; probs=[]
        for t,x in enumerate(tokens):
            maxd=min(D,t)
            path=[tuple(tokens[t-d:t]) for d in range(maxd+1)]
            old=[nodes.get(ctx) for ctx in path]
            root_old=old[0][3] if old[0] else 0.0
            newPe=[]; newPw=[0.0]*(maxd+1); newCS=[0.0]*(maxd+1)
            for d,ctx in enumerate(path):
                nd=old[d]; c=nd[0].get(x,0) if nd else 0; T=nd[1] if nd else 0
                inc=math.log((c+alpha)/(T+alpha*V)) if V>0 else 0.0
                newPe.append((nd[2] if nd else 0.0)+inc)
            for d in range(maxd,-1,-1):
                nd=old[d]; cs=nd[4] if nd else 0.0
                if d==D:
                    newPw[d]=newPe[d]; newCS[d]=cs
                else:
                    if d<maxd:
                        child_old=old[d+1][3] if old[d+1] else 0.0
                        cs=cs+(newPw[d+1]-child_old)
                    newCS[d]=cs
                    newPw[d]=logaddexp(math.log(w)+newPe[d],math.log(1-w)+cs) if 0<w<1 else newPe[d]
            pt=math.exp(newPw[0]-root_old) if N else 1.0
            probs.append(pt); bits_list.append(-math.log(pt,2) if pt>0 else 0.0)
            for d,ctx in enumerate(path):
                nd=nodes.get(ctx)
                if nd is None:
                    nd=[{},0,0.0,0.0,0.0]; nodes[ctx]=nd
                nd[0][x]=nd[0].get(x,0)+1; nd[1]+=1
                nd[2]=newPe[d]; nd[3]=newPw[d]; nd[4]=newCS[d]
        B=sum(bits_list)
        root=nodes.get((),[{},0,0.0,0.0,0.0])
        we=math.exp(math.log(w)+root[2]-root[3]) if (root[3]!=0 or root[2]!=0) else w
        return dict(N=N,V=V,B=B,bpt=div(B,N),bits=bits_list,probs=probs,
                    nodes=nodes,root_logPw=root[3],root_logPe=root[2],w_e=we,D=D)
    def kt_depth(tokens,depth,alpha=0.5,Vx=None):
        tokens=list(tokens); V=len(set(tokens)) if Vx is None else Vx
        contexts={}; bits=0.0
        for t,x in enumerate(tokens):
            d=min(depth,t); ctx=tuple(tokens[t-d:t]) if d>0 else ()
            counter=contexts.get(ctx,{}); T=sum(counter.values())
            qq=(counter.get(x,0)+alpha)/(T+alpha*V) if V>0 else 1.0
            bits+=-math.log(qq,2)
            counter[x]=counter.get(x,0)+1; contexts[ctx]=counter
        return bits,div(bits,len(tokens))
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
    def sym_key(sym):
        return (0,str(sym[1])+')') if sym[0]=='R' else (1,str(sym[1])+"'")
    def repair(tokens,tie="small",mode="overlap",thresh=2,cap=None):
        S=[('T',t) for t in tokens]; rules=[]; rounds=[]
        yield_len={}; depth={}
        while len(S)>1:
            if cap is not None and len(rounds)>=cap: break
            counts={}; first={}
            for i in range(len(S)-1):
                pr=(S[i],S[i+1])
                counts[pr]=counts.get(pr,0)+1
                if pr not in first: first[pr]=i
            if mode=="nonoverlap":
                pos={}
                for i in range(len(S)-1):
                    pos.setdefault((S[i],S[i+1]),[]).append(i)
                eff={}
                for pr,ps_ in pos.items():
                    c=0; nxt=-1
                    for p in ps_:
                        if p>=nxt: c+=1; nxt=p+2
                    eff[pr]=c
            else:
                eff=counts
            mx=max(eff.values()) if eff else 0
            if mx<thresh: break
            cand=[pr for pr,c in eff.items() if c==mx]
            if tie=="large":
                pr=max(cand,key=lambda pr:(sym_key(pr[0]),sym_key(pr[1])))
            elif tie=="earliest":
                pr=min(cand,key=lambda pr:(first[pr],sym_key(pr[0]),sym_key(pr[1])))
            else:
                pr=min(cand,key=lambda pr:(sym_key(pr[0]),sym_key(pr[1])))
            k=len(rules)+1; R=('R',k); rules.append(pr)
            ya=yield_len.get(pr[0],1); yb=yield_len.get(pr[1],1)
            yield_len[R]=ya+yb
            depth[R]=1+max(depth.get(pr[0],0),depth.get(pr[1],0))
            before=len(S); newS=[]; i=0; repl=0
            while i<len(S):
                if i<len(S)-1 and S[i]==pr[0] and S[i+1]==pr[1]:
                    newS.append(R); i+=2; repl+=1
                else:
                    newS.append(S[i]); i+=1
            S=newS
            rounds.append([k,repr(pr),counts[pr],repl,before,len(S),yield_len[R]])
        return dict(S=S,rules=rules,rounds=rounds,yield_len=yield_len,depth=depth)
    def expand(S,rules):
        out=[]
        for sym in S:
            if sym[0]=='T': out.append(sym[1])
            else:
                stack=[sym]
                while stack:
                    x=stack.pop()
                    if x[0]=='T': out.append(x[1])
                    else:
                        a,b=rules[x[1]-1]; stack.append(b); stack.append(a)
        return out
    def rep_metrics(tokens,**kw):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        res=repair(tokens,**kw); Rc=len(res["rules"]); M=len(res["S"])
        Gsz=M+2*Rc; A=V+Rc
        B=Gsz*clog2(A) if A>1 else 0
        return dict(res=res,N=N,V=V,Rc=Rc,M=M,G=Gsz,A=A,B=B,bpt=div(B,N),
                    Gn=div(Gsz,N),redundancy=div(B,N)-Hbits)

    zc=ctw(seq); ctw_total=zc["B"]; ctw_bpt=zc["bpt"]
    zp=ppm(seq); ppm_total=zp["B"]; ppm_bpt=zp["bpt"]; ppm_esc_pt=zp["esc_pt"]
    bwt_total,bwt_bpt,bwt_R,bwt_RM=bwt_mtf(seq)
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
    prim_rep=rep_metrics(seq); rep_total=float(prim_rep["B"])
    rep_bpt=prim_rep["bpt"]; rep_Gn=prim_rep["Gn"]
    def dmc_full(tokens,**kw):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        alpha0=kw.get("alpha0",0.5); T=kw.get("T",4); beta=kw.get("beta",0.5)
        guard=kw.get("guard",True); reset=kw.get("reset",True)
        def new_state(b,e,C,nxt,default):
            return dict(b=b,e=dict(e),C=C,next=dict(nxt),default=default,tc={},visits=0)
        states=[new_state(alpha0,{},V*alpha0,{},0)]
        cur=0; clones=0; B=0.0; rows=[]; snaps=[]
        for x in tokens:
            coded=cur; st=states[cur]
            c=st["e"].get(x,st["b"])
            p=div(1,V) if st["C"]<=0 else c/st["C"]
            bits=-math.log(p,2) if p>0 else 0.0
            B+=bits; before=st["visits"]; st["visits"]+=1
            st["e"][x]=c+1; st["C"]+=1; st["tc"][x]=st["tc"].get(x,0)+1
            tcx=st["tc"][x]; dest=st["next"].get(x,st["default"])
            dvb=before if dest==cur else states[dest]["visits"]
            cloned=False
            if tcx>=T and (not guard or dvb>tcx):
                ds=states[dest]; nd=len(states)
                states.append(new_state(beta*ds["b"],
                    {a:beta*v for a,v in ds["e"].items()},beta*ds["C"],
                    ds["next"],nd if ds["default"]==dest else ds["default"]))
                st["next"][x]=nd
                if reset: st["tc"][x]=0
                cur=nd; clones+=1; cloned=True
            else:
                cur=dest
            rows.append([x,coded,r(p),r(bits),cloned])
            snaps.append((B,len(states),clones))
        return dict(B=B,bpt=div(B,N),states=states,clones=clones,rows=rows,
                    snaps=snaps,cur=cur,N=N,V=V)

    _dmc=dmc_full(seq); dmc_total=_dmc["B"]; dmc_bpt=_dmc["bpt"]
    dmc_states=len(_dmc["states"])
    def rans_full(tokens,M=None,alloc="primary",alpha_order="asc",
                  forward=False,L=1<<23,flush=4):
        tokens=list(tokens); N=len(tokens); fr=collections.Counter(tokens)
        V=len(fr)
        if V==0 or N==0:
            return dict(N=N,V=V,M=0,Mbits=0,replaced=False,q={},C={},
                        cross=0.0,Hq=0.0,x_final=L,E=0,B=0.0,bpt=0.0,
                        rows=[],emitted=[],decode_ok=True,decode_final=L,
                        consumed=0,emit_counts=[0,0,0])
        if M is None:
            M=4096 if V<=4096 else 1<<math.ceil(math.log(2*V,2))
            replaced=False
        elif M<V:
            M=1<<math.ceil(math.log(2*V,2)); replaced=True
        else:
            replaced=False
        Mbits=int(round(math.log(M,2)))
        if alpha_order=="freq":
            alpha=sorted(fr,key=lambda a:(-fr[a],a))
        else:
            alpha=sorted(fr)
        if alloc=="pure":
            raw={a:M*fr[a]/N for a in alpha}
            q={a:max(1,math.floor(raw[a])) for a in alpha}
            while sum(q.values())>M:
                cand=[a for a in alpha if q[a]>1]
                if not cand: break
                a=max(cand,key=lambda a:(q[a],a)); q[a]-=1
            order=sorted(alpha,key=lambda a:(-(raw[a]-math.floor(raw[a])),
                                             -fr[a],a))
            i=0
            while sum(q.values())<M:
                q[order[i%len(order)]]+=1; i+=1
        else:
            R=M-V; q={a:1 for a in alpha}
            raw={a:R*fr[a]/N for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=M-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-fr[a],a))
            for a in order[:rem]: q[a]+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=-sum((fr[a]/N)*math.log(q[a]/M,2) for a in alpha)
        Hq=-sum((q[a]/M)*math.log(q[a]/M,2) for a in alpha)
        x=L; emitted=[]; rows=[]
        enc=list(enumerate(tokens,1))
        if not forward: enc=list(reversed(enc))
        for pos,s in enc:
            qq,cc=q[s],C[s]; before=x; cnt=0
            x_max=((L>>Mbits)<<8)*qq
            while x>=x_max:
                emitted.append(x&255); x>>=8; cnt+=1
            x=((x//qq)<<Mbits)+(x%qq)+cc
            rows.append([pos,s,qq,cc,before,cnt,x])
        x_final=x; E=len(emitted)
        if flush==0:
            B=8*E+(math.log(x_final,2) if x_final>0 else 0.0)
        else:
            B=float(8*(E+flush))
        inv=[None]*M
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        stack=list(emitted); xx=x_final; dec=[]; ok=True
        for step in range(N):
            slot=xx&(M-1); s=inv[slot]; dec.append(s)
            xx=q[s]*(xx>>Mbits)+(slot-C[s])
            while xx<L:
                if not stack: ok=False; break
                xx=(xx<<8)|stack.pop()
            if not ok: break
        expect=list(reversed(tokens)) if forward else list(tokens)
        decode_ok=bool(ok and dec==expect)
        emit_counts=[sum(1 for row in rows if row[5]==0),
                     sum(1 for row in rows if row[5]==1),
                     sum(1 for row in rows if row[5]>=2)]
        return dict(N=N,V=V,M=M,Mbits=Mbits,replaced=replaced,q=q,C=C,
                    cross=cross,Hq=Hq,x_final=x_final,E=E,B=B,
                    bpt=div(B,N),rows=rows,emitted=emitted,
                    decode_ok=decode_ok,decode_final=xx,
                    consumed=E-len(stack),emit_counts=emit_counts)
    def tans_full(tokens,L=None,alloc="primary",spread="mult",
                  alpha_order="asc",forward=False,end_state=None,
                  state_charge=None):
        tokens=list(tokens); N=len(tokens); fr=collections.Counter(tokens)
        V=len(fr)
        if V==0 or N==0:
            return dict(N=N,V=V,L=0,R=0,replaced=False,q={},C={},cross=0.0,
                        Hq=0.0,initial=0,E=0,B=0.0,bpt=0.0,rows=[],
                        emitted=[],decode_ok=True,decode_final=0,consumed=0,
                        slot_symbol=[],ranks=[],slots_of={},nb_slot=[],
                        nb_by_pos=[],emit_tot={},visits=[])
        if L is None:
            L=4096 if V<=4096 else 1<<math.ceil(math.log(2*V,2))
            replaced=False
        elif L<V:
            L=1<<math.ceil(math.log(2*V,2)); replaced=True
        else:
            replaced=False
        R=int(round(math.log(L,2)))
        if alpha_order=="freq":
            alpha=sorted(fr,key=lambda a:(-fr[a],a))
        else:
            alpha=sorted(fr)
        if alloc=="pure":
            raw={a:L*fr[a]/N for a in alpha}
            q={a:max(1,math.floor(raw[a])) for a in alpha}
            while sum(q.values())>L:
                cand=[a for a in alpha if q[a]>1]
                if not cand: break
                a=max(cand,key=lambda a:(q[a],a)); q[a]-=1
            order=sorted(alpha,key=lambda a:(-(raw[a]-math.floor(raw[a])),
                                             -fr[a],a))
            i=0
            while sum(q.values())<L:
                q[order[i%len(order)]]+=1; i+=1
        else:
            Rr=L-V; q={a:1 for a in alpha}
            raw={a:Rr*fr[a]/N for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=L-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-fr[a],a))
            for a in order[:rem]: q[a]+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=-sum((fr[a]/N)*math.log(q[a]/L,2) for a in alpha)
        Hq=-sum((q[a]/L)*math.log(q[a]/L,2) for a in alpha)
        def rank_of(s):
            if spread=="mult1": return s%L
            if spread=="mult1531": return (s*1531)%L
            if spread=="mult40503": return (s*40503)%L
            if spread=="bitrev":
                rr=0; x=s
                for _ in range(R):
                    rr=(rr<<1)|(x&1); x>>=1
                return rr
            return (s*2654435761)%L
        inv=[None]*L
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        ranks=[rank_of(s) for s in range(L)]
        slot_symbol=[inv[rk] for rk in ranks]
        slots_of={a:[] for a in alpha}
        for s,a in enumerate(slot_symbol): slots_of[a].append(s)
        nb_slot=[0]*L; j_slot=[0]*L; t_slot=[0]*L
        intervals={}
        for a in alpha:
            rows_a=[]
            for j,s in enumerate(slots_of[a]):
                t=q[a]+j; nb=R-(t.bit_length()-1)
                nb_slot[s]=nb; j_slot[s]=j; t_slot[s]=t
                rows_a.append((t<<nb,(t+1)<<nb,j,s,nb,t))
            intervals[a]=sorted(rows_a)
        end=L if end_state is None else end_state
        cur=end; emitted=[]; rows=[]
        enc=list(enumerate(tokens,1))
        if not forward: enc=list(reversed(enc))
        for pos,a in enc:
            before=cur; found=None
            for lo,hi,j,s,nb,t in intervals[a]:
                if lo<=cur<hi:
                    found=(j,s,nb,cur-lo); break
            j,s,nb,val=found
            emitted.append([nb,val]); cur=L+s
            rows.append([pos,a,q[a],j,s,nb,val,before,cur])
        initial=cur; E=sum(nb for nb,val in emitted)
        charge=R if state_charge is None else state_charge
        B=float(E+charge)
        stack=list(reversed(emitted)); xx=initial; dec=[]; visits=[xx]
        ok=True
        for step in range(N):
            s=xx-L
            if s<0 or s>=L: ok=False; break
            a=slot_symbol[s]; dec.append(a)
            nb=nb_slot[s]; t=t_slot[s]
            if step>=len(stack): ok=False; break
            nb2,val=stack[step]
            if nb2!=nb or val>=(1<<nb): ok=False; break
            xx=(t<<nb)+val; visits.append(xx)
        expect=list(reversed(tokens)) if forward else list(tokens)
        decode_ok=bool(ok and dec==expect and xx==end)
        nb_by_pos=[0]*N; emit_tot={a:0 for a in alpha}
        for row in rows:
            nb_by_pos[row[0]-1]=row[5]; emit_tot[row[1]]+=row[5]
        return dict(N=N,V=V,L=L,R=R,replaced=replaced,q=q,C=C,cross=cross,
                    Hq=Hq,initial=initial,E=E,B=B,bpt=div(B,N),rows=rows,
                    emitted=emitted,decode_ok=decode_ok,decode_final=xx,
                    consumed=E,slot_symbol=slot_symbol,ranks=ranks,
                    slots_of=slots_of,nb_slot=nb_slot,nb_by_pos=nb_by_pos,
                    emit_tot=emit_tot,visits=visits,alpha=alpha)
    _rans=rans_full(seq); rans_total=_rans["B"]; rans_bpt=_rans["bpt"]
    _tans=tans_full(seq); tans_total=_tans["B"]; tans_bpt=_tans["bpt"]
    def golomb_total(tokens):
        fr=collections.Counter(tokens)
        order=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i for i,a in enumerate(order)}
        def gl(n,m):
            qq,rem=divmod(n,m)
            if m==1: return qq+1
            b=(m-1).bit_length(); cutoff=(1<<b)-m
            return qq+1+(b-1 if rem<cutoff else b)
        cand=[(sum(gl(rank[t],m) for t in tokens),m)
              for m in range(1,65)] if tokens else [(0,1)]
        B,m=min(cand)
        return B,m
    golomb_B,golomb_m=golomb_total(seq)
    golomb_bpt=div(golomb_B,total)
    def pm_lengths(fr,L,kind_desc=False,key_desc=False,init_desc=False):
        V=len(fr)
        if V==0: return {}
        if V==1: return {next(iter(fr)):1}
        def sym_item(a):
            return [fr[a],0,a,a,None]
        def skey(it):
            if it[1]==0:
                if key_desc:
                    return tuple(-ord(c) for c in it[2])
                return it[2]
            return it[2]
        def merge_sort(items):
            # symbols (kind0) key identifier (or desc), packages
            # (kind1) key creation seq; kind separates key types
            return sorted(items,key=lambda it:(it[0],
                -it[1] if kind_desc else it[1],
                (0,skey(it)) if it[1]==0 else (1,it[2])))
        symbols=[sym_item(a) for a in fr]
        if init_desc:
            q=sorted(symbols,key=lambda it:(-it[0],it[2]))
        elif key_desc:
            q=sorted(symbols,key=lambda it:(it[0],
                tuple(-ord(c) for c in it[2])))
        else:
            q=sorted(symbols,key=lambda it:(it[0],it[2]))
        for level in range(L,1,-1):
            packages=[]
            for i in range(0,len(q)-1,2):
                a,b=q[i],q[i+1]
                packages.append([a[0]+b[0],1,len(packages),None,(a,b)])
            q=merge_sort(symbols+packages)
        take=q[:2*V-2]
        lens={a:0 for a in fr}
        stack=list(take)
        while stack:
            it=stack.pop()
            if it[1]==0:
                lens[it[3]]+=1
            else:
                stack.append(it[4][0]); stack.append(it[4][1])
        return lens
    def canonical(lens):
        order=sorted(lens,key=lambda a:(lens[a],a))
        cw={}; code=0; prev=0
        for a in order:
            l=lens[a]
            code<<=(l-prev); prev=l
            cw[a]=format(code,f"0{l}b") if l>0 else ""
            code+=1
        return cw
    def pm_full(tokens,Lreq=10,kind_desc=False,key_desc=False,
                init_desc=False):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        feasible=(V<=2**Lreq) if V>0 else True
        L=Lreq if feasible else math.ceil(math.log(V,2))
        lens=pm_lengths(fr,L,kind_desc,key_desc,init_desc)
        B=sum(fr[a]*lens[a] for a in fr)
        cw=canonical(lens) if V>0 else {}
        kraft=sum(2.0**(-lens[a]) for a in fr) if V>0 else 0.0
        bits="".join(cw[t] for t in tokens)
        rev={c:a for a,c in cw.items()}
        dec=[]; pos=0; ok=True
        if V==1:
            # length-1 codeword "0"
            ok=all(bits[i]=="0" for i in range(len(bits)))
            dec=list(tokens) if ok else []
            pos=len(bits)
        else:
            while pos<len(bits):
                cur=""; found=None
                while pos<len(bits):
                    cur+=bits[pos]; pos+=1
                    if cur in rev:
                        found=rev[cur]; break
                    if len(cur)>max(lens.values(),default=0):
                        break
                if found is None:
                    ok=False; break
                dec.append(found)
        decode_ok=bool(ok and dec==tokens and pos==len(bits)==B)
        return dict(N=N,V=V,fr=fr,feasible=feasible,L=L,lens=lens,
                    B=B,bpt=div(B,N),cw=cw,kraft=kraft,
                    slack=1-kraft,decode_ok=decode_ok,consumed=pos)
    prim=pm_full(seq); B_pm=prim["B"]; bpt0=prim["bpt"]
    lenmap=prim["lens"]; cwmap=prim["cw"]; L_used=prim["L"]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    dist_rows=[]
    for l in sorted(set(lenmap.values())):
        ids=[a for a in freq if lenmap[a]==l]
        toks=sum(freq[a] for a in ids)
        dist_rows.append([l,len(ids),r(div(len(ids),n)),toks,
                          r(div(toks,total))])
    def stats_u(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),
                min(vals),max(vals)]
    def stats_w():
        if total==0: return [0.0,0.0,0.0,0,0]
        m=bpt0
        var=sum(freq[a]*(lenmap[a]-m)**2 for a in freq)/total
        cum=0; med=0
        for l in sorted(set(lenmap.values())):
            cum+=sum(freq[a] for a in freq if lenmap[a]==l)
            if cum>=total/2:
                med=l; break
        return [r(m),r(float(med)),r(math.sqrt(var)),
                min(lenmap.values()),max(lenmap.values())]
    def cap_row(target):
        ids=[a for a in freq if lenmap[a]==target]
        toks=sum(freq[a] for a in ids)
        return [len(ids),r(div(len(ids),n)),toks,r(div(toks,total))]
    def sym_row(a):
        return [a,freq[a],r(div(freq[a],total)),lenmap[a],cwmap[a],
                freq[a]*lenmap[a],r(div(freq[a]*lenmap[a],B_pm))]
    top10=[sym_row(a) for a in ranked_ids[:10]]
    bot10=[sym_row(a) for a in bottom_ids[:10]]
    def occ_row(i):
        t=seq[i]
        return [i+1,t,freq[t],lenmap[t],cwmap[t]]
    first10=[occ_row(i) for i in range(min(10,total))]
    last10=[occ_row(i) for i in range(max(0,total-10),total)]
    lengths_tok=[lenmap[t] for t in seq]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    limit_rows=[]; smallest_huff=None
    for L in (4,5,6,7,8,9,10,11,12,16):
        feas=(n<=2**L) if n>0 else True
        if not feas:
            limit_rows.append([L,False,0,0.0,0.0,0.0,0.0,0])
            continue
        vm=pm_full(seq,Lreq=L)
        capc=sum(1 for a in freq if vm["lens"][a]==L)
        limit_rows.append([L,True,vm["B"],r(vm["bpt"]),
                           r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0)),
                           r(vm["slack"]),capc])
        if smallest_huff is None and vm["B"]==huff_total:
            smallest_huff=L
    limit_summary=[smallest_huff,B_pm-huff_total,
                   r(div(B_pm-huff_total,total))]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("golomb",float(golomb_B)),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_pm-tot),r(div(B_pm,tot)),
                  r(tot-B_pm)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          prim["feasible"],L_used,B_pm,r(bpt0),r(bpt0-Hbits),
          r(div(bpt0,Hbits)),r(div(Hbits,bpt0)),
          r(prim["kraft"]),r(prim["slack"]),dist_rows,
          stats_u(list(lenmap.values())),stats_w(),
          cap_row(L_used),cap_row(1),
          top10,bot10,first10,last10,prefix,
          prim["decode_ok"],prim["consumed"],
          limit_rows,limit_summary,comparisons]
    def variant_row(label,tokens,**kw):
        vm=pm_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["L"],vm["B"],r(vm["bpt"]),
                vm["decode_ok"],r(vm["slack"]),
                r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0))]
    variants=[]
    for L in (6,8,9,11,12,16):
        if n<=2**L:
            variants.append(variant_row(f"L-{L}",seq,Lreq=L))
    variants.append(variant_row("tie-packages-first",seq,
                                kind_desc=True))
    variants.append(variant_row("symbol-key-id-desc",seq,
                                key_desc=True))
    variants.append(variant_row("initial-f-desc",seq,init_desc=True))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",
                                [t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_pm,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row("remove-first-hapax",rm))
    pm_B=B_pm; pm_bpt=bpt0
    def gamma_cw(nn):
        fl=nn.bit_length()-1
        return "0"*fl+format(nn,f"0{fl+1}b")
    def delta_cw(nn):
        fl=nn.bit_length()-1
        return gamma_cw(fl+1)+(format(nn-(1<<fl),f"0{fl}b") if fl else "")
    def omega_cw(nn):
        if nn==1: return "0"
        groups=[]
        while nn>1:
            b=format(nn,"b"); groups.append(b); nn=len(b)-1
        return "".join(reversed(groups))+"0"
    def fib_cw(nn):
        fibs=[1,2]
        while fibs[-1]<=nn: fibs.append(fibs[-1]+fibs[-2])
        bits=[]; rem=nn
        for f in reversed(fibs[:-1]):
            if f<=rem: bits.append("1"); rem-=f
            else: bits.append("0")
        # bits high-to-low; reversed (F2 first) + terminating 1
        return "".join(reversed(bits))+"1"
    def unary_cw(nn): return "0"*(nn-1)+"1"
    CW={"delta":delta_cw,"gamma":gamma_cw,"omega":omega_cw,
        "fib":fib_cw,"unary":unary_cw}
    def decode_bits(bits,kind,rank2id):
        pos=0; out=[]
        while pos<len(bits):
            if kind=="gamma":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                val=(1<<z)+(int(bits[pos:pos+z],2) if z else 0); pos+=z
            elif kind=="delta":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                fl=(1<<z)+(int(bits[pos:pos+z],2) if z else 0)-1; pos+=z
                if pos+fl>len(bits): return out,pos,False
                val=(1<<fl)+(int(bits[pos:pos+fl],2) if fl else 0); pos+=fl
            else:  # omega
                val=1
                while True:
                    if pos>=len(bits): return out,pos,False
                    if bits[pos]=="0": pos+=1; break
                    take=val+1
                    if pos+take>len(bits): return out,pos,False
                    val=int(bits[pos:pos+take],2); pos+=take
            if val not in rank2id: return out,pos,False
            out.append(rank2id[val])
        return out,pos,True
    def elias_full(tokens,order="primary",shift=0):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        if order=="id-asc": ids=sorted(fr)
        elif order=="freq-asc": ids=sorted(fr,key=lambda a:(fr[a],a))
        elif order=="first-occ":
            seen=[]
            for t in tokens:
                if t not in seen: seen.append(t)
            ids=seen
        else: ids=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i+1+shift for i,a in enumerate(ids)}
        totals={}; cws={}
        for kind,fn in CW.items():
            cw={a:fn(rank[a]) for a in fr}; cws[kind]=cw
            totals[kind]=sum(fr[a]*len(cw[a]) for a in fr)
        dec={}
        for kind in ("delta","gamma","omega"):
            bits="".join(cws[kind][t] for t in tokens)
            rank2id={rank[a]:a for a in fr}
            out,pos,ok=decode_bits(bits,kind,rank2id)
            dec[kind]=[bool(ok and out==tokens and pos==len(bits)==totals[kind]),pos]
        return dict(N=N,V=V,fr=fr,rank=rank,totals=totals,cws=cws,
                    B=totals["delta"],bpt=div(totals["delta"],N),
                    dec=dec,
                    bpts={k:div(v,N) for k,v in totals.items()})
    prim_e=elias_full(seq)
    B_elias=prim_e["B"]; bpt_e=prim_e["bpt"]
    rankmap=prim_e["rank"]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    lenmap={a:len(prim_e["cws"]["delta"][a]) for a in freq}
    cwmap=prim_e["cws"]["delta"]
    dist_rows=[]
    for l in sorted(set(lenmap.values())):
        ids=[a for a in freq if lenmap[a]==l]
        toks=sum(freq[a] for a in ids)
        dist_rows.append([l,len(ids),r(div(len(ids),n)),toks,
                          r(div(toks,total))])
    def stats_u2(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),
                min(vals),max(vals)]
    def stats_w2():
        if total==0: return [0.0,0.0,0.0,0,0]
        m=bpt_e
        var=sum(freq[a]*(lenmap[a]-m)**2 for a in freq)/total
        cum=0; med=0
        for l in sorted(set(lenmap.values())):
            cum+=sum(freq[a] for a in freq if lenmap[a]==l)
            if cum>=total/2:
                med=l; break
        return [r(m),r(float(med)),r(math.sqrt(var)),
                min(lenmap.values()),max(lenmap.values())]
    # unary-prefix vs suffix shares gamma/delta (token-weighted)
    g_pre=g_suf=d_pre=d_suf=0
    for a in freq:
        fl=rankmap[a].bit_length()-1
        g_pre+=freq[a]*(fl+1); g_suf+=freq[a]*fl
        d_pre+=freq[a]*len(gamma_cw(fl+1)); d_suf+=freq[a]*fl
    prefix_share=[g_pre,r(div(g_pre,prim_e["totals"]["gamma"])),
                  g_suf,r(div(g_suf,prim_e["totals"]["gamma"])),
                  d_pre,r(div(d_pre,B_elias)),
                  d_suf,r(div(d_suf,B_elias))]
    def sym_row_e(a):
        row=[a,freq[a],r(div(freq[a],total)),rankmap[a]]
        for kind in ("gamma","delta","omega","fib","unary"):
            cw=prim_e["cws"][kind][a]; row+=[cw,len(cw)]
        row+=[freq[a]*lenmap[a],r(div(freq[a]*lenmap[a],B_elias))]
        return row
    top10=[sym_row_e(a) for a in ranked_ids[:10]]
    bot10=[sym_row_e(a) for a in bottom_ids[:10]]
    def occ_row_e(i):
        t=seq[i]
        return [i+1,t,freq[t],rankmap[t],cwmap[t],lenmap[t]]
    first10=[occ_row_e(i) for i in range(min(10,total))]
    last10=[occ_row_e(i) for i in range(max(0,total-10),total)]
    lengths_tok=[lenmap[t] for t in seq]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    bands_r=[]
    for lo,hi in [(1,1),(2,3),(4,7),(8,15),(16,31),(32,63),
                  (64,127),(128,None)]:
        ids=[a for a in freq if rankmap[a]>=lo
             and (hi is None or rankmap[a]<=hi)]
        toks=sum(freq[a] for a in ids)
        bits=sum(freq[a]*lenmap[a] for a in ids)
        bands_r.append([lo,hi,len(ids),r(div(len(ids),n)),toks,
                        r(div(toks,total)),bits,r(div(bits,B_elias)),
                        r(div(toks,len(ids)))])
    smallest_rank=[]
    for l in sorted(set(lenmap.values())):
        smallest_rank.append([l,min(rankmap[a] for a in freq
                                    if lenmap[a]==l)])
    mean_rank_tok=div(sum(freq[a]*rankmap[a] for a in freq),total)
    mean_rank_typ=div(sum(rankmap.values()),n)
    geom=[r(mean_rank_tok),r(mean_rank_typ),
          r(div(1,mean_rank_tok))]
    kinds=["delta","gamma","omega","fib","unary"]
    pairwise=[]
    for i in range(len(kinds)):
        for j in range(i+1,len(kinds)):
            a,b=kinds[i],kinds[j]
            pairwise.append([a,b,
                r(prim_e["bpts"][a]-prim_e["bpts"][b]),
                r(div(prim_e["totals"][a],prim_e["totals"][b]))])
    best=min(kinds,key=lambda k:prim_e["totals"][k])
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_elias-tot),r(div(B_elias,tot)),
                  r(tot-B_elias)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_elias,r(bpt_e),
          prim_e["totals"]["gamma"],r(prim_e["bpts"]["gamma"]),
          prim_e["totals"]["omega"],r(prim_e["bpts"]["omega"]),
          prim_e["totals"]["fib"],r(prim_e["bpts"]["fib"]),
          prim_e["totals"]["unary"],r(prim_e["bpts"]["unary"]),
          r(bpt_e-Hbits),r(div(bpt_e,Hbits)),r(div(Hbits,bpt_e)),
          pairwise,best,dist_rows,
          stats_u2(list(lenmap.values())),stats_w2(),prefix_share,
          top10,bot10,first10,last10,prefix,
          [prim_e["dec"]["delta"],prim_e["dec"]["gamma"],
           prim_e["dec"]["omega"]],
          bands_r,smallest_rank,geom,comparisons]
    def variant_row_e(label,tokens,**kw):
        vm=elias_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpts"]["gamma"]),r(vm["bpts"]["omega"]),
                vm["dec"]["delta"][0],vm["dec"]["gamma"][0],
                vm["dec"]["omega"][0],
                r(vm["bpt"]-bpt_e),r(div(vm["bpt"],bpt_e))]
    variants=[
        variant_row_e("rank-id-asc",seq,order="id-asc"),
        variant_row_e("rank-freq-asc-id-asc",seq,order="freq-asc"),
        variant_row_e("zero-based-r-plus-1",seq,shift=0),
        variant_row_e("zero-based-r-plus-2",seq,shift=1),
        variant_row_e("first-occurrence",seq,order="first-occ"),
        variant_row_e("reversed",list(reversed(seq))),
        variant_row_e("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_e("hapax-removed",
            [t for t in seq if freq[t]>=2]),
        variant_row_e("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_e(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_elias,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_e),r(div(val,bpt_e))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_e("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_e("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_elias; bpt0=bpt_e
    # ---- identifier-adaptive-huffman primary (overrides elias) ----
    import bisect as _bisect
    def _ah_tree(counts, seen_list, V, nyt_present, nyt_weight,
                 init_alpha=None):
        # leaves: seen symbols (or all symbols if init_alpha) with
        # weight count (+init_alpha), plus NYT leaf index V.
        # heap key (weight,height,min-index NYT last,creation-seq);
        # creation-seq = symbol index for leaves, V for NYT, then
        # increasing for internal nodes (leaves before internal).
        heap=[]
        if init_alpha is not None:
            for i in range(V):
                heap.append((counts[i]+init_alpha,0,i,i,i,None,None))
        else:
            for i in seen_list:
                heap.append((float(counts[i]),0,i,i,i,None,None))
        if nyt_present:
            heap.append((float(nyt_weight),0,V,V,V,None,None))
        if not heap:
            return {}
        if len(heap)==1:
            return {heap[0][4]:""}
        heapq.heapify(heap); seqn=V+1
        while len(heap)>1:
            a=heapq.heappop(heap); b=heapq.heappop(heap)
            node=(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),seqn,-1,a,b)
            seqn+=1; heapq.heappush(heap,node)
        paths={}; stack=[(heap[0],"")]
        while stack:
            node,p=stack.pop()
            if node[4]>=0:
                paths[node[4]]=p
            else:
                stack.append((node[6],p+"1"))
                stack.append((node[5],p+"0"))
        return paths
    def ah_full(tokens, nyt_weight=1.0, retain_nyt=False,
                index_order="id-asc", width_plus1=False,
                update_before=False, init_alpha=None):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens)); V=len(alpha)
        idx={a:i for i,a in enumerate(alpha)}
        if index_order=="first-occ":
            order=[]
            for t in tokens:
                if t not in order: order.append(t)
        else:
            order=list(alpha)
        pos_in_order={a:i for i,a in enumerate(order)}
        if width_plus1:
            width=clog2(V+1)
        else:
            width=clog2(V)
        counts=[0]*V; seen_list=[]; records=[]; bits_parts=[]
        B=0; nyt_bits=0; fixed_bits=0; repeat_bits=0
        new_count=0; repeat_count=0
        first_pos={}; first_bits={}; attr={}
        for pos,tok in enumerate(tokens,1):
            x=idx[tok]; count_before=counts[x]
            is_new=(count_before==0)
            if update_before:
                counts[x]+=1
                if is_new: _bisect.insort(seen_list,x)
                nyt_present=(len(seen_list)<V)
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                kind="repeat"
            elif init_alpha is not None:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight,init_alpha=init_alpha)
                code=paths.get(x,"")
                kind="new" if is_new else "repeat"
            elif is_new:
                nyt_present=True
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                nyt_path=paths.get(V,"")
                fixed=(format(pos_in_order[tok],f"0{width}b")
                       if width>0 else "")
                code=nyt_path+fixed
                nyt_bits+=len(nyt_path); fixed_bits+=width
                kind="new"
            else:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                repeat_bits+=len(code)
                kind="repeat"
            if init_alpha is not None or update_before:
                # split not pinned for these variants; attribute all
                # to repeat bucket for internal consistency
                repeat_bits+=len(code)
            if is_new:
                new_count+=1; first_pos[tok]=pos
                first_bits[tok]=len(code)
            else:
                repeat_count+=1
            B+=len(code); bits_parts.append(code)
            attr[tok]=attr.get(tok,0)+len(code)
            records.append([pos,tok,bool(not is_new),count_before,
                            code,len(code),B])
            if not update_before:
                if is_new: _bisect.insort(seen_list,x)
                counts[x]+=1
        bitstring="".join(bits_parts)
        # decode simulation (not applicable update-before: non-causal)
        if update_before:
            dec=[False,0]
        elif N==0:
            dec=[True,0]
        else:
            dcounts=[0]*V; dseen=[]; dpos=0; dout=[]; ok=True
            for _ in range(N):
                if init_alpha is not None:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight,init_alpha=init_alpha)
                else:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight)
                rev={p:s for s,p in paths.items()}
                cur=""
                while cur not in rev:
                    if dpos>=len(bitstring):
                        ok=False; break
                    cur+=bitstring[dpos]; dpos+=1
                    if len(cur)>64:
                        ok=False; break
                if not ok:
                    break
                sym=rev[cur]
                if sym==V:
                    if width>0:
                        if dpos+width>len(bitstring):
                            ok=False; break
                        ix=int(bitstring[dpos:dpos+width],2)
                        dpos+=width
                    else:
                        ix=0
                    if ix>=len(order):
                        ok=False; break
                    tok=order[ix]
                else:
                    tok=alpha[sym]
                dout.append(tok)
                xi=idx[tok]
                if dcounts[xi]==0: _bisect.insort(dseen,xi)
                dcounts[xi]+=1
            dec=[bool(ok and dout==tokens and dpos==len(bitstring)==B),
                 dpos]
        return dict(N=N,V=V,alpha=alpha,B=B,bpt=div(B,N),
                    records=records,bitstring=bitstring,dec=dec,
                    new_count=new_count,repeat_count=repeat_count,
                    nyt_bits=nyt_bits,fixed_bits=fixed_bits,
                    repeat_bits=repeat_bits,first_pos=first_pos,
                    first_bits=first_bits,attr=attr,width=width)
    def ah_total_fast(tokens):
        # primary-rule total only: depth of target leaf (NYT if new)
        # tracked through merges; exact same heap key as ah_full.
        alpha=sorted(set(tokens)); idx={a:i for i,a in enumerate(alpha)}
        V=len(alpha); width=clog2(V)
        counts=[0]*V; seen_list=[]; B=0
        hp=heapq.heappop; hpush=heapq.heappush; heapify=heapq.heapify
        for tok in tokens:
            x=idx[tok]; is_new=(counts[x]==0)
            target=V if is_new else x
            heap=[(counts[i],0,i,i,1 if i==target else 0,0)
                  for i in seen_list]
            if len(seen_list)<V:
                heap.append((1,0,V,V,1 if target==V else 0,0))
            if len(heap)<=1:
                d=0
            else:
                heapify(heap); seqn=V+1
                while len(heap)>1:
                    a=hp(heap); b=hp(heap)
                    cont=a[4] or b[4]
                    dep=((a[5] if a[4] else b[5])+1) if cont else 0
                    hpush(heap,(a[0]+b[0],max(a[1],b[1])+1,
                                a[2] if a[2]<b[2] else b[2],
                                seqn,cont,dep))
                    seqn+=1
                d=heap[0][5]
            B+=d+(width if is_new else 0)
            if is_new: _bisect.insort(seen_list,x)
            counts[x]+=1
        return B
    prim_ah=ah_full(seq)
    B_ah=prim_ah["B"]; bpt_ah=prim_ah["bpt"]
    attr_bits={a:prim_ah["attr"].get(a,0) for a in freq}
    first_pos_map={a:prim_ah["first_pos"].get(a,0) for a in freq}
    first_bits_map={a:prim_ah["first_bits"].get(a,0) for a in freq}
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    # final tree (all seen, NYT omitted)
    _alpha_sorted=sorted(freq); _aidx={a:i for i,a in enumerate(_alpha_sorted)}
    _fcounts=[freq[a] for a in _alpha_sorted]
    _fpaths=_ah_tree(_fcounts,list(range(n)),n,False,1.0) if n else {}
    final_path={a:_fpaths.get(_aidx[a],"") for a in freq}
    final_depth={a:len(final_path[a]) for a in freq}
    def sym_row_ah(a):
        return [a,freq[a],r(div(freq[a],total)),first_pos_map[a],
                first_bits_map[a],attr_bits[a],
                r(div(attr_bits[a],B_ah)),freq[a],
                final_path[a],final_depth[a]]
    top10=[sym_row_ah(a) for a in ranked_ids[:10]]
    bot10=[sym_row_ah(a) for a in bottom_ids[:10]]
    first10=prim_ah["records"][:10]
    last10=prim_ah["records"][-10:] if total else []
    lengths_tok=[rec[5] for rec in prim_ah["records"]]
    dist_c=collections.Counter(lengths_tok)
    length_dist=[[l,dist_c[l],r(div(dist_c[l],total))]
                 for l in sorted(dist_c)]
    emitted_stats=[r(mean(lengths_tok)),r(q(lengths_tok,0.5)),
                   r(pstd(lengths_tok)),
                   min(lengths_tok) if lengths_tok else 0,
                   max(lengths_tok) if lengths_tok else 0]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    # final-tree profile
    depths=[final_depth[a] for a in freq]
    wmean=div(sum(freq[a]*final_depth[a] for a in freq),total)
    kraft=sum(2.0**(-final_depth[a]) for a in freq) if freq else 0.0
    depth_dist=[]
    for d in sorted(set(depths)):
        ids=[a for a in freq if final_depth[a]==d]
        toks=sum(freq[a] for a in ids)
        depth_dist.append([d,len(ids),r(div(len(ids),n)),toks,
                           r(div(toks,total))])
    diffs=[abs(final_depth[a]-lengths[a]) for a in freq]
    if freq and pstd(depths)>0 and pstd([lengths[a] for a in freq])>0:
        md=mean(depths); ml=mean([lengths[a] for a in freq])
        corr=div(sum((final_depth[a]-md)*(lengths[a]-ml)
                     for a in freq)/len(freq),
                 pstd(depths)*pstd([lengths[a] for a in freq]))
    else:
        corr=0.0
    final_profile=[r(wmean),r(mean(depths)),
                   min(depths) if depths else 0,
                   max(depths) if depths else 0,
                   r(q(depths,0.5)),r(pstd(depths)),r(kraft),
                   depth_dist,r(mean(diffs)),
                   max(diffs) if diffs else 0,r(corr)]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("elias-delta",float(prim_e["totals"]["delta"])),
                 ("elias-gamma",float(prim_e["totals"]["gamma"])),
                 ("elias-omega",float(prim_e["totals"]["omega"])),
                 ("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_ah-tot),r(div(B_ah,tot)),
                  r(tot-B_ah)] for lab,tot in comp_totals]
    split=[prim_ah["nyt_bits"],r(div(prim_ah["nyt_bits"],B_ah)),
           prim_ah["fixed_bits"],r(div(prim_ah["fixed_bits"],B_ah)),
           prim_ah["repeat_bits"],r(div(prim_ah["repeat_bits"],B_ah))]
    new_bits_total=prim_ah["nyt_bits"]+prim_ah["fixed_bits"]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_ah,r(bpt_ah),r(bpt_ah-Hbits),r(div(bpt_ah,Hbits)),
          r(div(Hbits,bpt_ah)),r(B_ah-total*Hbits),
          prim_ah["new_count"],prim_ah["repeat_count"],split,
          r(div(new_bits_total,prim_ah["new_count"])),
          r(div(prim_ah["repeat_bits"],prim_ah["repeat_count"])),
          length_dist,emitted_stats,top10,bot10,first10,last10,
          prefix,prim_ah["dec"],final_profile,comparisons]
    def variant_row_ah(label,tokens,**kw):
        vm=ah_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpt"]-bpt_ah),r(div(vm["bpt"],bpt_ah)),
                vm["dec"][0]]
    variants=[
        variant_row_ah("nyt-weight-0.5",seq,nyt_weight=0.5),
        variant_row_ah("nyt-weight-2",seq,nyt_weight=2.0),
        variant_row_ah("nyt-weight-4",seq,nyt_weight=4.0),
        variant_row_ah("nyt-retained",seq,retain_nyt=True),
        variant_row_ah("index-first-occurrence",seq,
                       index_order="first-occ"),
        variant_row_ah("width-ceil-log2-V-plus-1",seq,
                       width_plus1=True),
        variant_row_ah("update-before-coding-noncausal",seq,
                       update_before=True),
        variant_row_ah("init-alpha-0.5",seq,init_alpha=0.5),
        variant_row_ah("reversed",list(reversed(seq))),
        variant_row_ah("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_ah("hapax-removed",
                       [t for t in seq if freq[t]>=2]),
        variant_row_ah("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_ah(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ah,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_ah),r(div(val,bpt_ah))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_ah("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_ah("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_ah; bpt0=bpt_ah
    # ---- identifier-zstd primary (overrides brotli) ----
    import bisect as _bisect4
    def _lz77_total(tokens):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        lit=1+clog2(V); pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        B=0; i=0
        while i<N:
            best_ell=0
            if i>0 and i+1<N:
                cand=pair_pos.get((tokens[i],tokens[i+1]),[])
                lo=_bisect4.bisect_left(cand,max(0,i-64))
                hi=_bisect4.bisect_left(cand,i)
                maxell=min(16,N-i)
                for ci in range(hi-1,lo-1,-1):
                    s=cand[ci]; ell=2
                    while ell<maxell and tokens[i+ell]==tokens[s+ell]:
                        ell+=1
                    if ell>best_ell:
                        best_ell=ell
                        if best_ell>=maxell: break
            if best_ell>=2:
                B+=11; i+=best_ell
            else:
                B+=lit; i+=1
        return B
    def _lzss_total(tokens):
        return _lz77_total(tokens)
    def _lzw_total(tokens):
        tokens=list(tokens); N=len(tokens)
        if N==0: return 0
        init=sorted(set(tokens)); V=len(init)
        d={(a,):i for i,a in enumerate(init)}; next_code=V; B=0
        w=(tokens[0],)
        for c in tokens[1:]:
            if w+(c,) in d:
                w=w+(c,)
            else:
                B+=1 if V<=1 else max(1,clog2(next_code))
                d[w+(c,)]=next_code; next_code+=1; w=(c,)
        B+=1 if V<=1 else max(1,clog2(next_code))
        return B
    def _pm_lengths_alpha(alphabet,freqmap,L):
        alpha_index={s:i for i,s in enumerate(alphabet)}
        used=[s for s in alphabet if freqmap.get(s,0)>0]
        lens={s:0 for s in alphabet}
        if not used:
            return lens
        if len(used)==1:
            lens[used[0]]=1
            return lens
        symbols=[[freqmap[s],0,alpha_index[s],s,None] for s in used]
        symbols.sort(key=lambda it:(it[0],it[2]))
        q=list(symbols)
        for _level in range(L,1,-1):
            packages=[]
            for i in range(0,len(q)-1,2):
                a,b=q[i],q[i+1]
                packages.append([a[0]+b[0],1,len(packages),None,(a,b)])
            q=sorted(symbols+packages,
                     key=lambda it:(it[0],it[1],it[2]))
        take=q[:2*len(used)-2]
        stack=list(take)
        while stack:
            it=stack.pop()
            if it[1]==0:
                lens[it[3]]+=1
            else:
                stack.append(it[4][0]); stack.append(it[4][1])
        return lens
    def _canonical_alpha(alphabet,lens):
        alpha_index={s:i for i,s in enumerate(alphabet)}
        order=sorted([s for s in alphabet if lens.get(s,0)>0],
                     key=lambda s:(lens[s],alpha_index[s]))
        cw={}; code=0; prev=0
        for s in order:
            l=lens[s]
            code<<=(l-prev); prev=l
            cw[s]=format(code,"0%db"%l)
            code+=1
        return cw
    def _deflate_total(tokens):
        # DEFLATE comparator as previously pinned: W=64 Lmax=16
        # min-match 2 overlap, litlen alphabet V+16, dist 1..64,
        # package-merge max 15, header 3+4*((V+16)+64).
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        parse=[]; i=0
        while i<N:
            best_ell=0; best_dist=0
            if i>0 and i+1<N:
                cand=pair_pos.get((tokens[i],tokens[i+1]),[])
                lo=_bisect4.bisect_left(cand,max(0,i-64))
                hi=_bisect4.bisect_left(cand,i)
                maxell=min(16,N-i)
                for ci in range(hi-1,lo-1,-1):
                    s=cand[ci]; ell=2
                    while ell<maxell and tokens[i+ell]==tokens[s+ell]:
                        ell+=1
                    if ell>best_ell:
                        best_ell=ell; best_dist=i-s
                        if best_ell>=maxell: break
            if best_ell>=2:
                parse.append(("match",(best_ell,best_dist))); i+=best_ell
            else:
                parse.append(("literal",tokens[i])); i+=1
        litlen_alpha=([("L",a) for a in sorted(fr)]
                      +[("len",l) for l in range(2,17)]+[("EOB",)])
        dist_alpha=list(range(1,65))
        ll_freq={s:0 for s in litlen_alpha}
        d_freq={d:0 for d in dist_alpha}
        for kind,val in parse:
            if kind=="literal": ll_freq[("L",val)]+=1
            else: ll_freq[("len",val[0])]+=1; d_freq[val[1]]+=1
        ll_freq[("EOB",)]=1
        ll_lens=_pm_lengths_alpha(litlen_alpha,ll_freq,15)
        d_lens=_pm_lengths_alpha(dist_alpha,d_freq,15)
        header=3+4*(len(litlen_alpha)+64)
        payload=ll_lens[("EOB",)]
        for kind,val in parse:
            if kind=="literal": payload+=ll_lens[("L",val)]
            else: payload+=ll_lens[("len",val[0])]+d_lens[val[1]]
        return header+payload
    def _ctx_of(prev,first_literal,pos,mode):
        if mode=="single":
            return 0
        if mode=="two":
            if first_literal: return 0
            return 1 if (prev.startswith("_")
                         or prev[:1].isupper()) else 2
        if first_literal:
            base=0
        elif prev.startswith("_"):
            base=1
        elif prev[:1].isupper():
            base=2
        else:
            base=3
        if mode=="eight":
            return 2*base+(pos%2)
        return base
    def _brotli_encode(tokens,W=128,Lmax=24,min_match=2,overlap=True,
                       lazy=False,tie_largest=False,ctx_mode="primary",
                       ring_size=4,entry_width=4,header_mode="primary",
                       max_len=15,no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        # group into insert-and-copy commands
        commands=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                commands.append(dict(start=(pending[0][0] if pending
                                            else st),
                                     literals=list(pending),
                                     copy=(val[0],val[1]),
                                     copy_start=st))
                pending=[]
        if pending:
            commands.append(dict(start=pending[0][0],
                                 literals=list(pending),
                                 copy=None,copy_start=None))
        nctx={"primary":4,"single":1,"two":3,"eight":8}[ctx_mode]
        lit_ids=sorted(fr)
        lit_alpha=lit_ids
        lit_freq=[{a:0 for a in lit_alpha} for _ in range(nctx)]
        first_lit=True
        for cmd in commands:
            cmd["ctxs"]=[]
            for pos,a in cmd["literals"]:
                prev=tokens[pos-1] if pos>0 else ""
                ctx=_ctx_of(prev,first_lit,pos,ctx_mode)
                first_lit=False
                cmd["ctxs"].append(ctx)
                lit_freq[ctx][a]+=1
        pairs=sorted({(len(c["literals"]),
                       c["copy"][0] if c["copy"] else 0)
                      for c in commands})
        cmd_alpha=[("cmd",p[0],p[1]) for p in pairs]+[("EOB",)]
        cmd_freq={s:0 for s in cmd_alpha}
        for c in commands:
            cmd_freq[("cmd",len(c["literals"]),
                      c["copy"][0] if c["copy"] else 0)]+=1
        cmd_freq[("EOB",)]=1
        dist_alpha=([("S",k) for k in range(ring_size)]
                    +[("D",d) for d in range(1,W+1)])
        dist_freq={s:0 for s in dist_alpha}
        ring=[]; ring_hist=[]
        for c in commands:
            if c["copy"] is None:
                c["dist_sym"]=None; continue
            D=c["copy"][1]
            if D in ring:
                sym=("S",ring.index(D))
            else:
                sym=("D",D)
            c["dist_sym"]=sym
            dist_freq[sym]+=1
            ring=[D]+[x for x in ring if x!=D]
            ring=ring[:ring_size] if ring_size>0 else []
            ring_hist.append(list(ring))
        lit_lens=[_pm_lengths_alpha(lit_alpha,lit_freq[ctx],max_len)
                  for ctx in range(nctx)]
        cmd_lens=_pm_lengths_alpha(cmd_alpha,cmd_freq,max_len)
        dist_lens=_pm_lengths_alpha(dist_alpha,dist_freq,max_len)
        if header_mode=="none":
            header=0
        else:
            header=(6+2+entry_width*(nctx*V+len(cmd_alpha)
                                     +len(dist_alpha))
                    +10*(len(cmd_alpha)-1))
        cmds_out=[]; payload=0
        for idx,c in enumerate(commands):
            I=len(c["literals"])
            L=c["copy"][0] if c["copy"] else 0
            D=c["copy"][1] if c["copy"] else 0
            cmd_charge=cmd_lens[("cmd",I,L)]
            dist_charge=(dist_lens[c["dist_sym"]]
                         if c["dist_sym"] is not None else 0)
            lit_charge=sum(lit_lens[ctx][a]
                           for ctx,(_p,a) in zip(c["ctxs"],
                                                 c["literals"]))
            charge=cmd_charge+dist_charge+lit_charge
            payload+=charge
            if collect:
                cmds_out.append([idx+1,c["start"]+1,I,L,D,
                                 list(c["ctxs"]),cmd_charge,
                                 dist_charge,lit_charge,charge,
                                 payload])
        eob_len=cmd_lens[("EOB",)]
        payload+=eob_len
        B=header+payload
        dec_ok=True; covered=0; consumed=payload
        if collect:
            cw_cmd=_canonical_alpha(cmd_alpha,cmd_lens)
            cw_dist=_canonical_alpha(dist_alpha,dist_lens)
            cw_lit=[_canonical_alpha(lit_alpha,lit_lens[ctx])
                    for ctx in range(nctx)]
            bits=[]
            for c in commands:
                I=len(c["literals"])
                L=c["copy"][0] if c["copy"] else 0
                bits.append(cw_cmd[("cmd",I,L)])
                for ctx,(_p,a) in zip(c["ctxs"],c["literals"]):
                    bits.append(cw_lit[ctx][a])
                if c["dist_sym"] is not None:
                    bits.append(cw_dist[c["dist_sym"]])
            bits.append(cw_cmd[("EOB",)])
            bitstr="".join(bits)
            rev_cmd={c:s for s,c in cw_cmd.items()}
            rev_dist={c:s for s,c in cw_dist.items()}
            rev_lit=[{c:s for s,c in cw.items()} for cw in cw_lit]
            max_cmd=max(cmd_lens.values(),default=0)
            max_dist=max(dist_lens.values(),default=0)
            max_lit=[max(ll.values(),default=0) for ll in lit_lens]
            out=[]; pos=0; seen_eob=False; dec_first_lit=True
            dec_ring=[]
            def read_code(rev,maxl):
                nonlocal pos
                cur=""
                while pos<len(bitstr):
                    cur+=bitstr[pos]; pos+=1
                    if cur in rev:
                        return rev[cur]
                    if len(cur)>maxl:
                        return None
                return None
            while pos<len(bitstr):
                sym=read_code(rev_cmd,max_cmd)
                if sym is None:
                    dec_ok=False; break
                if sym[0]=="EOB":
                    seen_eob=True; break
                I,L=sym[1],sym[2]
                ok=True
                for _ in range(I):
                    prev=out[-1] if out else ""
                    ctx=_ctx_of(prev,dec_first_lit,len(out),ctx_mode)
                    dec_first_lit=False
                    a=read_code(rev_lit[ctx],max_lit[ctx])
                    if a is None:
                        ok=False; break
                    out.append(a); covered+=1
                if not ok:
                    dec_ok=False; break
                if L>0:
                    dsym=read_code(rev_dist,max_dist)
                    if dsym is None:
                        dec_ok=False; break
                    if dsym[0]=="S":
                        if dsym[1]>=len(dec_ring):
                            dec_ok=False; break
                        D=dec_ring[dsym[1]]
                    else:
                        D=dsym[1]
                    if D>len(out):
                        dec_ok=False; break
                    for _ in range(L):
                        out.append(out[-D]); covered+=1
                    dec_ring=[D]+[x for x in dec_ring if x!=D]
                    dec_ring=(dec_ring[:ring_size]
                              if ring_size>0 else [])
            consumed=pos
            dec_ok=bool(dec_ok and seen_eob and out==tokens
                        and covered==N
                        and consumed==payload==len(bitstr))
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter()
        ctx_counts=collections.Counter()
        if collect:
            for c in commands:
                span=[]
                for (p,a),ctx in zip(c["literals"],c["ctxs"]):
                    lit_counts[a]+=1; ctx_counts[ctx]+=1
                    span.append(a)
                    cl=lit_lens[ctx][a]
                    attr[a]=attr.get(a,0.0)+cl
                if c["copy"] is not None:
                    L,D=c["copy"]
                    cspan=tokens[c["copy_start"]:c["copy_start"]+L]
                    span+=cspan
                    share=(cmd_lens[("cmd",len(c["literals"]),L)]
                           +dist_lens[c["dist_sym"]])/L
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_copy=sum(1 for c in commands if c["copy"] is not None)
        n_lit=sum(len(c["literals"]) for c in commands)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,commands=cmds_out,
                    raw_commands=commands,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    ctx_counts=ctx_counts,nctx=nctx,
                    n_cmd=len(commands),n_lit=n_lit,n_copy=n_copy,
                    lit_alpha=lit_alpha,lit_freq=lit_freq,
                    lit_lens=lit_lens,cmd_alpha=cmd_alpha,
                    cmd_freq=cmd_freq,cmd_lens=cmd_lens,
                    dist_alpha=dist_alpha,dist_freq=dist_freq,
                    dist_lens=dist_lens,eob_len=eob_len,
                    ring=ring,ring_hist=ring_hist)
    def brotli_total_fast(tokens):
        return _brotli_encode(tokens,collect=False)["B"]
    def _fse_literals(lit_tokens,alpha,L):
        # tANS/FSE as previously pinned: q_i>=1, remaining L-V slots
        # by largest remainder of (L-V)*lf_i/Nlit (ties: larger lf,
        # then identifier asc); C_i cumulative in alpha order; slot s
        # rank r=(s*2654435761)%L, symbol whose [C,C+q) holds r;
        # encode reverse from state L, renorm bits nb=R-floor(log2 t),
        # t=q_i+j; literal bits=E+R final-state bits.
        lf={a:0 for a in alpha}
        for a in lit_tokens: lf[a]+=1
        V=len(alpha); Nlit=len(lit_tokens)
        R=int(round(math.log(L,2))) if L>1 else 0
        if V==0:
            return dict(q={},C={},lf=lf,E=0,bits=0,nb_by_pos=[],
                        decode_ok=True,initial=L,final=L,cross=0.0)
        Rr=L-V; q={a:1 for a in alpha}
        if Nlit>0:
            raw={a:Rr*lf[a]/Nlit for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=L-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-lf[a],a))
            for a in order[:rem]: q[a]+=1
        else:
            i=0
            while sum(q.values())<L:
                q[alpha[i%V]]+=1; i+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=(div(-sum(lf[a]*math.log(q[a]/L,2) for a in alpha
                        if lf[a]>0),Nlit) if Nlit else 0.0)
        inv=[None]*L
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        slot_symbol=[inv[(s*2654435761)%L] for s in range(L)]
        slots_of={a:[] for a in alpha}
        for s,a in enumerate(slot_symbol): slots_of[a].append(s)
        nb_slot=[0]*L; t_slot=[0]*L; intervals={}
        for a in alpha:
            rows_a=[]
            for j,s in enumerate(slots_of[a]):
                t=q[a]+j; nb=R-(t.bit_length()-1)
                nb_slot[s]=nb; t_slot[s]=t
                rows_a.append((t<<nb,(t+1)<<nb,j,s,nb))
            intervals[a]=sorted(rows_a)
        cur=L; emitted=[]; nb_by_pos=[0]*Nlit
        for pos in range(Nlit-1,-1,-1):
            a=lit_tokens[pos]; found=None
            for lo,hi,j,s,nb in intervals[a]:
                if lo<=cur<hi:
                    found=(s,nb,cur-lo); break
            s,nb,val=found
            emitted.append((nb,val)); nb_by_pos[pos]=nb; cur=L+s
        initial=cur; E=sum(nb for nb,_v in emitted)
        stack=list(reversed(emitted)); xx=initial; dec=[]; ok=True
        for step in range(Nlit):
            s=xx-L
            if s<0 or s>=L: ok=False; break
            dec.append(slot_symbol[s])
            nb=nb_slot[s]
            if step>=len(stack): ok=False; break
            nb2,val=stack[step]
            if nb2!=nb or val>=(1<<nb): ok=False; break
            xx=(t_slot[s]<<nb)+val
        decode_ok=bool(ok and dec==list(lit_tokens) and xx==L)
        bits=(E+R) if Nlit>0 else 0
        return dict(q=q,C=C,lf=lf,E=E,bits=bits,nb_by_pos=nb_by_pos,
                    decode_ok=decode_ok,initial=initial,final=xx,
                    cross=cross)
    def _zstd_encode(tokens,W=128,Lmax=24,min_match=3,overlap=True,
                     lazy=False,tie_largest=False,ring_size=3,
                     fse_L=4096,lit_mode="fse",entry_width=4,
                     header_mode="primary",max_len=15,
                     no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        seqs=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                seqs.append(dict(start=(pending[0][0] if pending
                                        else st),
                                 literals=list(pending),
                                 match=(val[0],val[1]),
                                 match_start=st))
                pending=[]
        if pending:
            seqs.append(dict(start=pending[0][0],
                             literals=list(pending),
                             match=None,match_start=None))
        lit_tokens=[a for s in seqs for _p,a in s["literals"]]
        alpha=sorted(fr)
        fse=_fse_literals(lit_tokens,alpha,fse_L)
        lit_lens_huff=_pm_lengths_alpha(alpha,fse["lf"],max_len)
        if lit_mode=="huffman":
            lit_bits=sum(lit_lens_huff[a] for a in lit_tokens)
            nb_by_pos=[lit_lens_huff[a] for a in lit_tokens]
        else:
            lit_bits=fse["bits"]; nb_by_pos=fse["nb_by_pos"]
        # per-sequence literal renorm charge
        k=0
        for s in seqs:
            s["lit_charge"]=sum(nb_by_pos[k:k+len(s["literals"])])
            k+=len(s["literals"])
        ll_vals=sorted({len(s["literals"]) for s in seqs})
        ll_alpha=[("LL",v) for v in ll_vals]+[("EOB",)]
        ml_vals=sorted({s["match"][0] for s in seqs
                        if s["match"] is not None})
        ml_alpha=[("ML",v) for v in ml_vals]
        ring=[]; ring_hist=[]
        for s in seqs:
            if s["match"] is None:
                s["of_sym"]=None; continue
            D=s["match"][1]
            if ring_size>0 and D in ring:
                sym=("R",ring.index(D)+1)
            else:
                sym=("OF",D)
            s["of_sym"]=sym
            ring=[D]+[x for x in ring if x!=D]
            ring=ring[:ring_size] if ring_size>0 else []
            ring_hist.append(list(ring))
        explicit_vals=sorted({s["of_sym"][1] for s in seqs
                              if s["of_sym"] is not None
                              and s["of_sym"][0]=="OF"})
        of_alpha=([("R",j+1) for j in range(ring_size)]
                  +[("OF",d) for d in explicit_vals])
        ll_freq={s:0 for s in ll_alpha}
        ml_freq={s:0 for s in ml_alpha}
        of_freq={s:0 for s in of_alpha}
        for s in seqs:
            ll_freq[("LL",len(s["literals"]))]+=1
            if s["match"] is not None:
                ml_freq[("ML",s["match"][0])]+=1
                of_freq[s["of_sym"]]+=1
        ll_freq[("EOB",)]=1
        ll_lens=_pm_lengths_alpha(ll_alpha,ll_freq,max_len)
        ml_lens=_pm_lengths_alpha(ml_alpha,ml_freq,max_len)
        of_lens=_pm_lengths_alpha(of_alpha,of_freq,max_len)
        if header_mode=="none":
            header=0
        else:
            header=(8+entry_width*(V+len(ll_alpha)+len(ml_alpha)
                                   +len(of_alpha))
                    +6*(len(ll_alpha)+len(ml_alpha))
                    +8*len(explicit_vals))
        seqs_out=[]; seq_payload=0
        for idx,s in enumerate(seqs):
            LL=len(s["literals"])
            ML=s["match"][0] if s["match"] else 0
            OF=s["match"][1] if s["match"] else 0
            ll_c=ll_lens[("LL",LL)]
            ml_c=ml_lens[("ML",ML)] if s["match"] else 0
            of_c=of_lens[s["of_sym"]] if s["match"] else 0
            seq_charge=ll_c+ml_c+of_c
            charge=seq_charge+s["lit_charge"]
            seq_payload+=charge
            s["seq_charge"]=seq_charge; s["charge"]=charge
            if collect:
                seqs_out.append([idx+1,s["start"]+1,LL,ML,OF,
                                 [ll_c,ml_c,of_c,s["lit_charge"],
                                  charge],
                                 seq_payload])
        eob_len=ll_lens[("EOB",)]
        final_bits=(int(round(math.log(fse_L,2)))
                    if lit_mode=="fse" and lit_tokens else 0)
        payload=seq_payload+final_bits+eob_len
        B=header+payload
        dec_ok=True; covered=0; consumed=payload
        if collect:
            # sequence Huffman bitstring decode
            cw_ll=_canonical_alpha(ll_alpha,ll_lens)
            cw_ml=_canonical_alpha(ml_alpha,ml_lens)
            cw_of=_canonical_alpha(of_alpha,of_lens)
            bits=[]
            for s in seqs:
                bits.append(cw_ll[("LL",len(s["literals"]))])
                if s["match"] is not None:
                    bits.append(cw_ml[("ML",s["match"][0])])
                    bits.append(cw_of[s["of_sym"]])
            bits.append(cw_ll[("EOB",)])
            bitstr="".join(bits)
            rev_ll={c:s for s,c in cw_ll.items()}
            rev_ml={c:s for s,c in cw_ml.items()}
            rev_of={c:s for s,c in cw_of.items()}
            max_ll=max(ll_lens.values(),default=0)
            max_ml=max(ml_lens.values(),default=0)
            max_of=max(of_lens.values(),default=0)
            # literal decode
            if lit_mode=="huffman":
                cw_lit=_canonical_alpha(alpha,lit_lens_huff)
                lit_bitstr="".join(cw_lit[a] for a in lit_tokens)
                rev_lit={c:s for s,c in cw_lit.items()}
                max_lit=max(lit_lens_huff.values(),default=0)
                dec_lits=[]; p2=0
                while p2<len(lit_bitstr):
                    cur=""
                    while p2<len(lit_bitstr):
                        cur+=lit_bitstr[p2]; p2+=1
                        if cur in rev_lit:
                            dec_lits.append(rev_lit[cur]); break
                        if len(cur)>max_lit:
                            dec_lits.append(None); break
                lit_ok=(dec_lits==lit_tokens
                        and p2==len(lit_bitstr)==lit_bits)
            else:
                lit_ok=fse["decode_ok"]
            out=[]; pos=0; seen_eob=False; dec_ring=[]
            lit_idx=0
            def read_code(rev,maxl):
                nonlocal pos
                cur=""
                while pos<len(bitstr):
                    cur+=bitstr[pos]; pos+=1
                    if cur in rev:
                        return rev[cur]
                    if len(cur)>maxl:
                        return None
                return None
            while pos<len(bitstr):
                sym=read_code(rev_ll,max_ll)
                if sym is None:
                    dec_ok=False; break
                if sym[0]=="EOB":
                    seen_eob=True; break
                LL=sym[1]
                for _ in range(LL):
                    if lit_idx>=len(lit_tokens):
                        dec_ok=False; break
                    out.append(lit_tokens[lit_idx]); lit_idx+=1
                    covered+=1
                if not dec_ok: break
                # match present iff not final tail: determined by
                # remaining sequences; use original structure count
                # via position: a sequence has a match unless it is
                # the literals-only tail (last, covering to N).
                if len(out)>=N:
                    continue
                msym=read_code(rev_ml,max_ml)
                osym=read_code(rev_of,max_of)
                if msym is None or osym is None:
                    dec_ok=False; break
                ML=msym[1]
                if osym[0]=="R":
                    if osym[1]-1>=len(dec_ring):
                        dec_ok=False; break
                    D=dec_ring[osym[1]-1]
                else:
                    D=osym[1]
                if D>len(out) or D<=0:
                    dec_ok=False; break
                for _ in range(ML):
                    out.append(out[-D]); covered+=1
                dec_ring=[D]+[x for x in dec_ring if x!=D]
                dec_ring=(dec_ring[:ring_size]
                          if ring_size>0 else [])
            consumed=pos+lit_bits
            dec_ok=bool(dec_ok and lit_ok and seen_eob
                        and out==tokens and covered==N
                        and lit_idx==len(lit_tokens)
                        and pos==len(bitstr)
                        and consumed==payload)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for s in seqs:
                span=[]
                # literal charges: renorm nb per literal
                span+=[a for _p,a in s["literals"]]
                if s["match"] is not None:
                    ML,D=s["match"]
                    cspan=tokens[s["match_start"]:s["match_start"]+ML]
                    span+=cspan
                    share=s["seq_charge"]/ML
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
            k=0
            for s in seqs:
                for _p,a in s["literals"]:
                    attr[a]=attr.get(a,0.0)+nb_by_pos[k]; k+=1
        n_match=sum(1 for s in seqs if s["match"] is not None)
        n_lit=len(lit_tokens)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,seqs=seqs_out,raw_seqs=seqs,
                    parse=parse,dec_ok=dec_ok,covered=covered,
                    consumed=consumed,attr=attr,
                    tok_contains=tok_contains,match_cov=match_cov,
                    lit_counts=lit_counts,n_seq=len(seqs),
                    n_lit=n_lit,n_match=n_match,alpha=alpha,
                    fse=fse,lit_bits=lit_bits,lit_lens_huff=lit_lens_huff,
                    ll_alpha=ll_alpha,ll_freq=ll_freq,ll_lens=ll_lens,
                    ml_alpha=ml_alpha,ml_freq=ml_freq,ml_lens=ml_lens,
                    of_alpha=of_alpha,of_freq=of_freq,of_lens=of_lens,
                    eob_len=eob_len,final_bits=final_bits,
                    explicit_vals=explicit_vals,
                    ring=ring,ring_hist=ring_hist)
    def zstd_total_fast(tokens):
        return _zstd_encode(tokens,collect=False)["B"]
    def _lz4_encode(tokens,W=256,Lmax=64,min_match=4,overlap=True,
                    lazy=False,tie_largest=False,offset_width=16,
                    lit_mode="fixed",token_bits=8,
                    header_mode="full",no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        seqs=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                seqs.append(dict(start=(pending[0][0] if pending
                                        else st),
                                 literals=list(pending),
                                 match=(val[0],val[1]),
                                 match_start=st))
                pending=[]
        if pending:
            seqs.append(dict(start=pending[0][0],
                             literals=list(pending),
                             match=None,match_start=None))
        lit_tokens=[a for s in seqs for _p,a in s["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        def ext_bytes(x):
            return 0 if x<15 else (x-15)//255+1
        header=32 if header_mode=="full" else 0
        endmark=32 if header_mode=="full" else 0
        seqs_out=[]; payload=0
        token_total=0; ext_total=0; offset_total=0; literal_total=0
        for idx,s in enumerate(seqs):
            LL=len(s["literals"])
            ML=s["match"][0] if s["match"] else 0
            OF=s["match"][1] if s["match"] else 0
            lit_c=sum(lit_charge_of(a) for _p,a in s["literals"])
            ll_ext=ext_bytes(LL)*8
            ml_ext=(ext_bytes(ML-4)*8 if s["match"] else 0)
            off_c=offset_width if s["match"] else 0
            charge=token_bits+ll_ext+ml_ext+off_c+lit_c
            s["lit_charge"]=lit_c; s["ll_ext"]=ll_ext
            s["ml_ext"]=ml_ext; s["off_charge"]=off_c
            s["seq_charge"]=token_bits+ll_ext+ml_ext+off_c
            s["charge"]=charge
            token_total+=token_bits; ext_total+=ll_ext+ml_ext
            offset_total+=off_c; literal_total+=lit_c
            payload+=charge
            if collect:
                seqs_out.append([idx+1,s["start"]+1,LL,ML,OF,
                                 [token_bits,ll_ext,ml_ext,off_c,
                                  lit_c,charge],payload])
        B=header+endmark+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for s in seqs:
                for _p,a in s["literals"]:
                    out.append(a); covered+=1
                if s["match"] is not None:
                    ML,D=s["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for s in seqs:
                span=[a for _p,a in s["literals"]]
                for a in span:
                    attr[a]=attr.get(a,0.0)+lit_charge_of(a)
                if s["match"] is not None:
                    ML,D=s["match"]
                    cspan=tokens[s["match_start"]:s["match_start"]+ML]
                    span+=cspan
                    share=s["seq_charge"]/ML
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for s in seqs if s["match"] is not None)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    endmark=endmark,payload=payload,Wlit=Wlit,
                    token_total=token_total,ext_total=ext_total,
                    offset_total=offset_total,
                    literal_total=literal_total,
                    seqs=seqs_out,raw_seqs=seqs,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_seq=len(seqs),n_lit=len(lit_tokens),
                    n_match=n_match,alpha=alpha,lit_lens=lit_lens)
    def lz4_total_fast(tokens):
        return _lz4_encode(tokens,collect=False)["B"]
    prim_z=_zstd_encode(seq,collect=False)
    B_z=prim_z["B"]; bpt_z=prim_z["bpt"]
    prim=_lz4_encode(seq)
    B_lz4=prim["B"]; bpt_lz4=prim["bpt"]
    header_lz4=prim["header"]; endmark_lz4=prim["endmark"]
    payload_lz4=prim["payload"]
    B_brotli_tot=brotli_total_fast(seq); bpt_brotli=div(B_brotli_tot,total)
    B_deflate_tot=_deflate_total(seq); bpt_deflate=div(B_deflate_tot,total)
    B_lzss_tot=_lzss_total(seq); bpt_lzss=div(B_lzss_tot,total)
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim["match_cov"].get(a,0) for a in freq}
    _seqs=prim["seqs"]; _raw=prim["raw_seqs"]
    _matches=[s for s in _raw if s["match"] is not None]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _llens=[len(s["literals"]) for s in _raw]
    _mlens=[s["match"][0] for s in _matches]
    _odists=[s["match"][1] for s in _matches]
    def _dist_rows(vals,denom):
        cnt=collections.Counter(vals)
        return [[v,cnt[v],r(div(cnt[v],denom))] for v in sorted(cnt)]
    ll_dist=_dist_rows(_llens,len(_raw))
    ml_dist=_dist_rows(_mlens,len(_matches))
    of_dist=_dist_rows(_odists,len(_matches))
    _ll_sat=sum(1 for x in _llens if x>=15)
    _ml_sat=sum(1 for x in _mlens if x-4>=15)
    nibble_sat=[_ll_sat,_ml_sat,r(div(_ll_sat,len(_raw))),
                r(div(_ml_sat,len(_matches)))]
    _ll_ext_b=sum(s["ll_ext"]//8 for s in _raw)
    _ml_ext_b=sum(s["ml_ext"]//8 for s in _raw)
    ext_counts=[_ll_ext_b,_ml_ext_b,_ll_ext_b+_ml_ext_b,
                sum(1 for s in _raw if s["ll_ext"]>0),
                sum(1 for s in _raw if s["ml_ext"]>0)]
    _used_lit={a:c for a,c in prim["lit_counts"].items() if c>0}
    lit_top=[[a,_used_lit[a],r(div(_used_lit[a],prim["n_lit"])),
              prim["Wlit"]]
             for a in sorted(_used_lit,
                             key=lambda a:(-_used_lit[a],a))[:10]]
    lit_bot=[[a,_used_lit[a],r(div(_used_lit[a],prim["n_lit"])),
              prim["Wlit"]]
             for a in sorted(_used_lit,
                             key=lambda a:(_used_lit[a],a))[:10]]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[row for row,s in zip(_seqs,_raw)
                 if s["start"]+len(s["literals"])
                 +(s["match"][0] if s["match"] else 0)<=k]
        bits=sum(row[5][5] for row in in_pref)
        if k==total:
            bits=payload_lz4
        cur=[float(bits),div(bits,k),
             div(header_lz4+endmark_lz4+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only=_lz4_encode(seq,no_matches=True,collect=False)["B"]
    savings=[[lab,tot,tot-B_lz4,r(div(tot-B_lz4,tot)),
              r(div(B_lz4,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("stored",8+32+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("zstd",float(B_z)),
                 ("brotli",float(B_brotli_tot)),
                 ("deflate",float(B_deflate_tot)),
                 ("lzss",float(B_lzss_tot)),("lzw",float(B_lzwtot)),
                 ("lz77",float(B_lz77tot)),
                 ("adaptive-huffman",float(B_ah)),
                 ("elias-delta",float(prim_e["totals"]["delta"])),
                 ("elias-gamma",float(prim_e["totals"]["gamma"])),
                 ("elias-omega",float(prim_e["totals"]["omega"])),
                 ("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_lz4-tot),r(div(B_lz4,tot)),
                  r(tot-B_lz4)] for lab,tot in comp_totals]
    _cov_lit=prim["n_lit"]; _cov_match=sum(_mlens)
    _final_only=1 if _raw and _raw[-1]["match"] is None else 0
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_lz4,r(bpt_lz4),r(bpt_lz4-Hbits),r(div(bpt_lz4,Hbits)),
          r(div(Hbits,bpt_lz4)),r(B_lz4-total*Hbits),
          header_lz4,endmark_lz4,payload_lz4,
          r(div(header_lz4,B_lz4)),r(div(endmark_lz4,B_lz4)),
          r(div(payload_lz4,B_lz4)),r(div(payload_lz4,total)),
          prim["Wlit"],prim["token_total"],prim["ext_total"],
          prim["offset_total"],prim["literal_total"],
          r(div(prim["token_total"],B_lz4)),
          r(div(prim["ext_total"],B_lz4)),
          r(div(prim["offset_total"],B_lz4)),
          r(div(prim["literal_total"],B_lz4)),
          prim["n_seq"],prim["n_lit"],prim["n_match"],
          r(div(prim["n_match"],prim["n_seq"])),_final_only,
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          ll_dist,ml_dist,of_dist,nibble_sat,ext_counts,
          lit_top,lit_bot,
          _seqs[:10],_seqs[-10:] if total else [],
          prefix,savings,
          [prim["dec_ok"],prim["covered"],prim["consumed"],
           B_lz4,0],comparisons,
          _stats5(_llens),_stats5(_mlens),_stats5(_odists)]
    def variant_row_lz4(label,tokens,**kw):
        vm=_lz4_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_lz4),r(div(vm["bpt"],bpt_lz4)),
                vm["dec_ok"],vm["n_seq"],vm["n_lit"],vm["n_match"]]
    variants=[]
    for Wx in (64,128,1024):
        variants.append(variant_row_lz4(f"W-{Wx}",seq,W=Wx))
    for Lx in (16,24,255):
        variants.append(variant_row_lz4(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (2,3,5):
        variants.append(variant_row_lz4(f"min-match-{mm}",seq,
                                        min_match=mm))
    variants.append(variant_row_lz4("no-overlap",seq,overlap=False))
    variants.append(variant_row_lz4("lazy",seq,lazy=True))
    variants.append(variant_row_lz4("tie-largest-distance",seq,
                                    tie_largest=True))
    for ow in (8,12):
        variants.append(variant_row_lz4(f"offset-width-{ow}",seq,
                                        offset_width=ow))
    variants.append(variant_row_lz4("literal-huffman",seq,
                                    lit_mode="huffman"))
    variants.append(variant_row_lz4("token-4-bits",seq,token_bits=4))
    variants.append(variant_row_lz4("header-endmark-excluded",seq,
                                    header_mode="none"))
    variants.append(variant_row_lz4("reversed",list(reversed(seq))))
    variants.append(variant_row_lz4("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_lz4("hapax-removed",
                                    [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_lz4("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_lz4(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_lz4("first-half",seq[:half]))
    variants.append(variant_row_lz4("second-half",seq[half:]))
    variants.append(variant_row_lz4("even-positions",seq[0::2]))
    variants.append(variant_row_lz4("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_lz4,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_lz4),
                        r(div(val,bpt_lz4))])
    for lab,Vx in [("V=V1-literal-width",V1),
                   ("V=V-V1-literal-width",n-V1)]:
        Wx=max(1,clog2(Vx))
        tot=(header_lz4+endmark_lz4+prim["token_total"]
             +prim["ext_total"]+prim["offset_total"]
             +Wx*prim["n_lit"])
        nv_rows.append([lab,r(float(tot)),r(tot-B_lz4),
                        r(div(tot,B_lz4))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_lz4(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_lz4("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_lz4("duplicate-hapax-occurrences",dup))
    B_pm=B_lz4; bpt0=bpt_lz4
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
    comparators=([r(bpt_z),r(bpt_brotli),r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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

    indices=[core,[variants,nv_rows],sens,comparators,pairs_vs,shares]
    total_ideal=B_pm
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        db=sum(attr_bits[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(first_pos_map[x] for x in vs),v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(attr_bits[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(first_pos_map[x] for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        Bx=lz4_total_fast(tokens)
        return Hb,div(Bx,len(tokens)),Bx
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        tot=attr_bits[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,L1=seq_quantities(loo_tokens)
        Hb2,bpt2,L2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       lit_count_map[v],cov_count_map[v],r(tot),r(div(tot,B_pm)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),L1,
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),L2])
    agg=[len(per_id),agg4([p[21] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[21]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[21]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[21]<0),
           sorted(p[0] for p in per_id if 0<=p[21]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[21]<0.1),
           sorted(p[0] for p in per_id if p[21]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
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


class TestLogTriageIdentLz4(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 8368, 7.872060206961, 0.744615582046, 1.104471605355, 0.905410329384, 791.526363714373, 32, 32, 8304, 0.003824091778, 0.003824091778, 0.992351816444, 7.811853245532, 8, 192, 96, 368, 7648, 0.022944550669, 0.011472275335, 0.043977055449, 0.91395793499, 24, 956, 23, 0.958333333333, 1, 956, 107, 0.899341486359, 0.100658513641, [[0, 2, 0.083333333333], [1, 2, 0.083333333333], [2, 1, 0.041666666667], [4, 2, 0.083333333333], [5, 2, 0.083333333333], [7, 2, 0.083333333333], [9, 1, 0.041666666667], [19, 1, 0.041666666667], [21, 1, 0.041666666667], [25, 1, 0.041666666667], [26, 1, 0.041666666667], [60, 1, 0.041666666667], [72, 1, 0.041666666667], [84, 1, 0.041666666667], [96, 1, 0.041666666667], [102, 1, 0.041666666667], [111, 1, 0.041666666667], [135, 1, 0.041666666667], [160, 1, 0.041666666667]], [[4, 12, 0.521739130435], [5, 9, 0.391304347826], [6, 1, 0.04347826087], [8, 1, 0.04347826087]], [[3, 1, 0.04347826087], [4, 4, 0.173913043478], [5, 2, 0.086956521739], [6, 3, 0.130434782609], [7, 2, 0.086956521739], [8, 2, 0.086956521739], [12, 1, 0.04347826087], [13, 1, 0.04347826087], [15, 1, 0.04347826087], [18, 1, 0.04347826087], [22, 1, 0.04347826087], [51, 1, 0.04347826087], [82, 1, 0.04347826087], [142, 1, 0.04347826087], [203, 1, 0.04347826087]], [12, 0, 0.5, 0.0], [12, 0, 12, 12, 0], [['r', 34, 0.035564853556, 8], ['int', 29, 0.030334728033, 8], ['triage', 28, 0.029288702929, 8], ['thresholds', 23, 0.024058577406, 8], ['str', 22, 0.023012552301, 8], ['anomalies', 19, 0.019874476987, 8], ['float', 16, 0.016736401674, 8], ['path', 16, 0.016736401674, 8], ['DataError', 14, 0.014644351464, 8], ['seed', 14, 0.014644351464, 8]], [['ArgumentParser', 1, 0.001046025105, 8], ['DictReader', 1, 0.001046025105, 8], ['Error', 1, 0.001046025105, 8], ['Exception', 1, 0.001046025105, 8], ['JSONDecodeError', 1, 0.001046025105, 8], ['TemporaryDirectory', 1, 0.001046025105, 8], ['TypeError', 1, 0.001046025105, 8], ['__doc__', 1, 0.001046025105, 8], ['__file__', 1, 0.001046025105, 8], ['__name__', 1, 0.001046025105, 8]], [[1, 1, 111, 4, 15, [8, 8, 0, 16, 888, 920], 920], [2, 116, 2, 4, 3, [8, 0, 0, 16, 16, 40], 960], [3, 122, 25, 5, 8, [8, 8, 0, 16, 200, 232], 1192], [4, 152, 19, 5, 5, [8, 8, 0, 16, 152, 184], 1376], [5, 176, 84, 4, 82, [8, 8, 0, 16, 672, 704], 2080], [6, 264, 72, 6, 7, [8, 8, 0, 16, 576, 608], 2688], [7, 342, 102, 4, 5, [8, 8, 0, 16, 816, 848], 3536], [8, 448, 7, 5, 18, [8, 0, 0, 16, 56, 80], 3616], [9, 460, 5, 4, 203, [8, 0, 0, 16, 40, 64], 3680], [10, 469, 135, 4, 51, [8, 8, 0, 16, 1080, 1112], 4792]], [[15, 816, 26, 4, 7, [8, 8, 0, 16, 208, 240], 6664], [16, 846, 0, 8, 4, [8, 0, 0, 16, 0, 24], 6688], [17, 854, 4, 4, 8, [8, 0, 0, 16, 32, 56], 6744], [18, 862, 60, 4, 4, [8, 8, 0, 16, 480, 512], 7256], [19, 926, 4, 5, 6, [8, 0, 0, 16, 32, 56], 7312], [20, 935, 1, 5, 6, [8, 0, 0, 16, 8, 32], 7344], [21, 941, 7, 5, 12, [8, 0, 0, 16, 56, 80], 7424], [22, 953, 1, 5, 6, [8, 0, 0, 16, 8, 32], 7456], [23, 959, 5, 4, 4, [8, 0, 0, 16, 40, 64], 7520], [24, 968, 96, 0, 0, [8, 8, 0, 0, 768, 784], 8304]], [[1, 0, 0, 0.0, 64.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 0, 0.0, 32.0, 0.0, 0.0, 0.0, 0.0, -32.0, 0.5], [4, 0, 0, 0.0, 16.0, 0.0, 0.0, 0.0, 0.0, -16.0, 0.5], [8, 0, 0, 0.0, 8.0, 0.0, 0.0, 0.0, 0.0, -8.0, 0.5], [16, 0, 0, 0.0, 4.0, 0.0, 0.0, 0.0, 0.0, -4.0, 0.5], [32, 0, 0, 0.0, 2.0, 0.0, 0.0, 0.0, 0.0, -2.0, 0.5], [64, 0, 0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.5], [128, 2, 960, 7.5, 8.0, 960.0, 0.0, 7.5, 0.0, 7.0, 8.0], [256, 4, 1376, 5.375, 5.625, 416.0, 1.433333333333, -2.125, 0.716666666667, -2.375, 0.703125], [1063, 24, 8304, 7.811853245532, 7.872060206961, 6928.0, 6.03488372093, 2.436853245532, 1.45336804568, 2.247060206961, 1.399477370126]], [['fixed-length', 8504, 136, 0.01599247413, 0.98400752587], ['literal-only', 8616, 248, 0.02878365831, 0.97121634169], ['stored', 8544, 176, 0.020599250936, 0.979400749064], ['bytes8', 8504, 136, 0.01599247413, 0.98400752587]], [True, 1063, 8368, 8368, 0], [['zstd', 8464.0, -96.0, 0.988657844991, 96.0], ['brotli', 11085.0, -2717.0, 0.754894000902, 2717.0], ['deflate', 7977.0, 391.0, 1.049015920772, -391.0], ['lzss', 8198.0, 170.0, 1.020736765065, -170.0], ['lzw', 8451.0, -83.0, 0.99017867708, 83.0], ['lz77', 8198.0, 170.0, 1.020736765065, -170.0], ['adaptive-huffman', 9051.0, -683.0, 0.924538725003, 683.0], ['elias-delta', 9832.0, -1464.0, 0.851098454028, 1464.0], ['elias-gamma', 10489.0, -2121.0, 0.797788159024, 2121.0], ['elias-omega', 11008.0, -2640.0, 0.760174418605, 2640.0], ['package-merge', 7606.0, 762.0, 1.100184065212, -762.0], ['golomb', 7701.0, 667.0, 1.086612128295, -667.0], ['huffman', 7606.0, 762.0, 1.100184065212, -762.0], ['shannon-length', 8237.0, 131.0, 1.015903848489, -131.0], ['fixed', 8504.0, -136.0, 0.98400752587, 136.0], ['bytes8', 8504.0, -136.0, 0.98400752587, 136.0], ['arithmetic-ideal', 7576.473636285627, 791.526363714373, 1.104471605355, -791.526363714373], ['arithmetic-terminated', 7578.473636285627, 789.526363714373, 1.104180129351, -789.526363714373], ['tans', 7594.0, 774.0, 1.10192257045, -774.0], ['rans', 7608.0, 760.0, 1.099894847529, -760.0], ['dmc', 11801.153584620093, -3433.153584620093, 0.709083221398, 3433.153584620093], ['repair', 8748.0, -380.0, 0.956561499771, 380.0], ['ctw', 7756.550548993906, 611.449451006094, 1.078830073645, -611.449451006094], ['ppm', 7843.040885569138, 524.959114430862, 1.066933109503, -524.959114430862], ['bwt-mtf', 7236.36542113873, 1131.63457886127, 1.156381624338, -1131.63457886127], ['lz78', 9533.0, -1165.0, 0.877792929823, 1165.0]], [39.833333333333, 14.0, 0, 160, 48.259426252518], [4.652173913043, 4.0, 4, 8, 0.914078088766], [27.608695652174, 7.0, 3, 203, 48.887394241154]], [[['W-64', 1063, 207, 8392, 7.894637817498, 32, 8328, 0.022577610536, 1.002868068834, True, 21, 969, 20], ['W-128', 1063, 207, 8392, 7.894637817498, 32, 8328, 0.022577610536, 1.002868068834, True, 22, 965, 21], ['W-1024', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['Lmax-16', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['Lmax-24', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['Lmax-255', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['min-match-2', 1063, 207, 9072, 8.53433678269, 32, 9008, 0.662276575729, 1.08413001912, True, 132, 721, 131], ['min-match-3', 1063, 207, 8416, 7.917215428034, 32, 8352, 0.045155221072, 1.005736137667, True, 48, 885, 47], ['min-match-5', 1063, 207, 8440, 7.93979303857, 32, 8376, 0.067732831609, 1.008604206501, True, 13, 1001, 12], ['no-overlap', 1063, 207, 8384, 7.887111947319, 32, 8320, 0.015051740357, 1.001912045889, True, 24, 958, 23], ['lazy', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['tie-largest-distance', 1063, 207, 8368, 7.872060206961, 32, 8304, 0.0, 1.0, True, 24, 956, 23], ['offset-width-8', 1063, 207, 8184, 7.69896519285, 32, 8120, -0.173095014111, 0.978011472275, True, 24, 956, 23], ['offset-width-12', 1063, 207, 8276, 7.785512699906, 32, 8212, -0.086547507056, 0.989005736138, True, 24, 956, 23], ['literal-huffman', 1063, 207, 7579, 7.129821260583, 32, 7515, -0.742238946378, 0.905712237094, True, 24, 956, 23], ['token-4-bits', 1063, 207, 8272, 7.781749764817, 32, 8208, -0.090310442145, 0.988527724665, True, 24, 956, 23], ['header-endmark-excluded', 1063, 207, 8304, 7.811853245532, 0, 8304, -0.06020696143, 0.992351816444, True, 24, 956, 23], ['reversed', 1063, 207, 8376, 7.87958607714, 32, 8312, 0.007525870179, 1.000956022945, True, 23, 958, 22], ['hapax-merged', 1063, 170, 8360, 7.864534336783, 32, 8296, -0.007525870179, 0.999043977055, True, 25, 952, 24], ['hapax-removed', 1025, 169, 8048, 7.851707317073, 32, 7984, -0.020352889888, 0.997414540876, True, 24, 916, 23], ['dis-merged', 1063, 170, 8360, 7.864534336783, 32, 8296, -0.007525870179, 0.999043977055, True, 25, 952, 24], ['cap-2-overflow', 1063, 208, 6224, 5.855126999059, 32, 6160, -2.016933207902, 0.74378585086, True, 71, 545, 70], ['cap-3-overflow', 1063, 208, 7368, 6.931326434619, 32, 7304, -0.940733772342, 0.880497131931, True, 61, 717, 60], ['cap-5-overflow', 1063, 208, 8256, 7.766698024459, 32, 8192, -0.105362182502, 0.986615678776, True, 40, 892, 39], ['first-half', 531, 141, 4264, 8.030131826742, 32, 4200, 0.158071619781, 1.020080082675, True, 10, 490, 9], ['second-half', 532, 138, 4184, 7.864661654135, 32, 4120, -0.007398552826, 0.999060150376, True, 15, 466, 14], ['even-positions', 532, 168, 4336, 8.15037593985, 32, 4272, 0.278315732888, 1.035354878592, True, 3, 523, 2], ['odd-positions', 531, 170, 4144, 7.804143126177, 32, 4080, -0.067917080784, 0.991372388041, True, 7, 484, 6]], [['N-half', 15.744120413923, 7.872060206961, 2.0], ['N-double', 3.936030103481, -3.936030103481, 0.5], ['V=V1-literal-width', 6456.0, -1912.0, 0.771510516252], ['V=V-V1-literal-width', 8368.0, 0.0, 1.0]]], [['drop-one-hapax-type', 1062, 206, 8360, 7.871939736347, 32, 8296, -0.000120470615, 0.999984696431, True, 24, 955, 23], ['duplicate-hapax-occurrences', 1101, 207, 8672, 7.876475930972, 32, 8608, 0.00441572401, 1.00056093626, True, 24, 994, 23]], [7.962370649106, 10.428033866416, 7.504233301976, 7.712135465663, 7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.954518432545, -0.595111862932, -0.802280026685, -0.598618042793, -0.639004694045, -0.744615582046, -0.656258621745, -0.941688817991, -0.592937907332, -0.874239768609, -0.691171957967, -0.77119077387, -0.868109845498, -0.598262962022, -0.604824811386, -0.614218976275, -0.573355466873, -0.567935279028, -0.564027834947, -0.566382448323, -1.249408825855, 0.878746045197, 0.924402018368, 0.898085125673, 0.92395662291, 0.918826244052, 0.905410329384, 0.916634450894, 0.880375811003, 0.924678179315, 0.888943968208, 0.912199355722, 0.902034441608, 0.889722661835, 0.92400172937, 0.923168167483, 0.921974812168, 0.927165767055, 0.927854301911, 0.928350670585, 0.928051560401, 0.841285661821, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -23.233837996657, -14.485558520216, -19.528218138505, -14.570902094627, -15.553949546011, -18.124613640947, -15.973925679878, -22.92155362797, -14.432642483703, -21.279783041958, -16.823747715828, -18.771477735471, -21.130575194703, -14.562259108984, -14.7219804301, -14.95064286104, -13.955988252967, -13.824056001047, -13.728945294249, -13.786258703674, -30.411735658281, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -9.225163674779, -10.128822211364, 10.689088441872, 8.730445295321, -5.991079192267, -19.601017333315, 1.437895946131, 133.140585981342, 18.958006234174, 0.724836325221, 0.724836325221, -204.715051344026, -227.926187268215, -234.080431783904, 0.960622528099, 0.956765275275, 1.045626212673, 1.037265773966, 0.974427168897, 0.91633335337, 1.006137637142, 1.568308581639, 1.080921963459, 1.003093952914, 1.003093952914, 0.126176893304, 0.02710050996, 0.000831210137], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.036328871893, 0.036328871893, 8.0, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.076242829828, 0.112571701721, 7.975, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.07724665392, 0.189818355641, 7.98024691358, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.086201402167, 0.276019757808, 7.840579710145, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.080640535373, 0.35666029318, 7.938823529412, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044359464627, 0.401019757808, 7.733333333333, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115615041428, 0.516634799235, 7.678306878307, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036711281071, 0.553346080306, 7.68, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.059799235182, 0.613145315488, 7.942857142857, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026210962396, 0.639356277884, 7.311111111111, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.35108349267, 0.990439770554, 7.731228070175, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 7, 2, 124.4, 0.014866156788, 7.128412745045, 0.000968120129, 1.000135829905, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.121969723319, -0.005474901597, 0.999231856312, 7.885386819484, 0.013326612523, 1.001692900228, 8256], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 0, 72.0, 0.008604206501, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.870967741935, -0.001092465026, 0.999861222476, 8296], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 1, 72.0, 0.008604206501, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.870967741935, -0.001092465026, 0.999861222476, 8296], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 2, 70.0, 0.008365200765, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.878557874763, 0.006497667801, 1.000825408804, 8304], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 1, 54.0, 0.006453154876, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 29.333333333333, 0.003505417463, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.879131255902, 0.00707104894, 1.000898246298, 8344], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 6, 6, 65.2, 0.007791586998, 7.127747316486, 0.00030269157, 1.000042468456, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117563894973, -0.009880729943, 0.99861370653, 7.916429249763, 0.044369042801, 1.005636268224, 8336], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 6, 3, 174.4, 0.020841300191, 7.128857367141, 0.001412742225, 1.000198211603, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.129669742183, 0.002225117267, 1.000312190046, 7.884726224784, 0.012666017822, 1.001608983861, 8208], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 5, 3, 115.733333333333, 0.013830465264, 7.12832211318, 0.000877488264, 1.000123114007, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.120974321339, -0.006470303577, 0.999092198689, 7.893129770992, 0.021069564031, 1.00267649935, 8272], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 1, 0, 96.0, 0.011472275335, 7.128007058734, 0.000562433818, 1.000078911005, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118584036956, -0.00886058796, 0.998756835244, 7.870599429115, -0.001460777846, 0.999814435128, 8272], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 3, 0, 64.0, 0.007648183556, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117103515081, -0.010341109835, 0.99854911397, 7.871090047393, -0.000970159568, 0.999876759128, 8304], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 1, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 1, 54.0, 0.006453154876, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 3, 0, 104.0, 0.012428298279, 7.12812039595, 0.000675771034, 1.000094812527, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119274698795, -0.008169926121, 0.998853736991, 7.847619047619, -0.024441159342, 0.996895201675, 8240], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 5, 6, 98.4, 0.011759082218, 7.128224996935, 0.000780372019, 1.000109488331, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.120073884529, -0.007370740387, 0.998965864938, 7.908484270734, 0.036424063773, 1.004627005233, 8296], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.863765373699, -0.008294833262, 0.998946294484, 8312], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 5, 2, 110.4, 0.013193116635, 7.128224996935, 0.000780372019, 1.000109488331, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.120073884529, -0.007370740387, 0.998965864938, 7.877979027645, 0.005918820684, 1.000751876958, 8264], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 1, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 1, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 1, 22.4, 0.002676864245, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.879245283019, 0.007185076057, 1.00091273134, 8352], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 1, 3, 51.2, 0.006118546845, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 4, 49.6, 0.005927342256, 7.127231076857, -0.000213548059, 0.999970038623, 7.894538606403, 0.022478399442, 1.002855465895, 8384, 7.117123199541, -0.010321425375, 0.998551875754, 7.893939393939, 0.021879186978, 1.002779347007, 8336], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 5, 51.2, 0.006118546845, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.117103515081, -0.010341109835, 0.99854911397, 7.909004739336, 0.036944532375, 1.004693121166, 8344], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 28.8, 0.0034416826, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.886685552408, 0.014625345447, 1.001857880283, 8352], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 4, 4, 100.0, 0.011950286807, 7.128224996935, 0.000780372019, 1.000109488331, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.120073884529, -0.007370740387, 0.998965864938, 7.900857959962, 0.028797753, 1.003658223164, 8288], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 9, 4, 147.2, 0.01759082218, 7.128724701803, 0.001280076887, 1.000179598293, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.126800514539, -0.000644110377, 0.99990962955, 7.900287631831, 0.02822742487, 1.003585773499, 8240], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 3, 0, 64.0, 0.007648183556, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117103515081, -0.010341109835, 0.99854911397, 7.871090047393, -0.000970159568, 0.999876759128, 8304], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 3, 1, 77.333333333333, 0.009241555131, 7.127747316486, 0.00030269157, 1.000042468456, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117563894973, -0.009880729943, 0.99861370653, 7.878442545109, 0.006382338148, 1.0008107583, 8296], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 30.0, 0.003585086042, 7.126386823606, -0.00105780131, 0.999851587579, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.118506160317, -0.008938464599, 0.998745908938, 7.886685552408, 0.014625345447, 1.001857880283, 8352], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 3, 4, 93.6, 0.011185468451, 7.12812039595, 0.000675771034, 1.000094812527, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119274698795, -0.008169926121, 0.998853736991, 7.893333333333, 0.021273126372, 1.00270235819, 8288], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 8, 0, 232.0, 0.027724665392, 7.129240306227, 0.001795681311, 1.000251939006, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.141710869809, 0.014266244893, 1.002001593228, 7.868471953578, -0.003588253383, 0.999544178615, 8136], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 1, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.856332703214, -0.015727503748, 0.998002110841, 8312], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.864406779661, -0.0076534273, 0.999027773277, 8352, 7.117785598969, -0.009659025947, 0.998644812208, 7.863894139887, -0.008166067075, 0.998962651852, 8320], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 0, 72.0, 0.008604206501, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.870967741935, -0.001092465026, 0.999861222476, 8296], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 1, 30.4, 0.003632887189, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.879131255902, 0.00707104894, 1.000898246298, 8344], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 2, 1, 64.0, 0.007648183556, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117103515081, -0.010341109835, 0.99854911397, 7.878672985782, 0.006612778821, 1.000840031535, 8312], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, 0, 96.0, 0.011472275335, 7.128007058734, 0.000562433818, 1.000078911005, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118584036956, -0.00886058796, 0.998756835244, 7.870599429115, -0.001460777846, 0.999814435128, 8272], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 44.0, 0.005258126195, 7.127231076857, -0.000213548059, 0.999970038623, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.117123199541, -0.010321425375, 0.998551875754, 7.901515151515, 0.029454944554, 1.003741707225, 8344], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 2, 70.4, 0.008413001912, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.878557874763, 0.006497667801, 1.000825408804, 8304], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, 6, 81.2, 0.009703632887, 7.128007058734, 0.000562433818, 1.000078911005, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118584036956, -0.00886058796, 0.998756835244, 7.916270218839, 0.044210011878, 1.005616066279, 8320], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 4, 3, 147.733333333333, 0.017654557043, 7.12865317034, 0.001208545425, 1.000169562233, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.125474049226, -0.001970575689, 0.999723522834, 7.885057471264, 0.012997264303, 1.001651062614, 8232], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 1, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.119570541639, -0.007874083276, 0.998895244552, 7.879245283019, 0.007185076057, 1.00091273134, 8352], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 3, 1, 280.0, 0.033460803059, 7.129499871151, 0.002055246235, 1.000288356675, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.154141406987, 0.026696782071, 1.003745631636, 7.875486381323, 0.003426174362, 1.000435232235, 8096], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 2, 34.8, 0.004158699809, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.886578449905, 0.014518242944, 1.001844274886, 8344], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 1, 54.4, 0.006500956023, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 2, 0, 88.0, 0.01051625239, 7.127883390799, 0.000438765883, 1.000061560055, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118010407565, -0.009434217351, 0.998676353469, 7.87072243346, -0.001337773501, 0.99983006056, 8280], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 2, 0, 64.0, 0.007648183556, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117103515081, -0.010341109835, 0.99854911397, 7.871090047393, -0.000970159568, 0.999876759128, 8304], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 1, 53.333333333333, 0.006373486297, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 2, 51.733333333333, 0.006182281708, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.886363636364, 0.014303429402, 1.00181698679, 8328], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 0, 72.0, 0.008604206501, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.870967741935, -0.001092465026, 0.999861222476, 8296], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 4, 0, 112.0, 0.013384321224, 7.128224996935, 0.000780372019, 1.000109488331, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.120073884529, -0.007370740387, 0.998965864938, 7.870352716873, -0.001707490088, 0.99978309489, 8256], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 2, 4, 108.0, 0.012906309751, 7.128224996935, 0.000780372019, 1.000109488331, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.120073884529, -0.007370740387, 0.998965864938, 7.877979027645, 0.005918820684, 1.000751876958, 8264], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 40.0, 0.004780114723, 7.126730070289, -0.000714554627, 0.999899746029, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117785598969, -0.009659025947, 0.998644812208, 7.87145557656, -0.000604630402, 0.999923192864, 8328], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 10, 4, 196.0, 0.023422562141, 7.129089192184, 0.001644567268, 1.000230737291, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.136196183528, 0.008751558613, 1.00122786764, 7.899710703954, 0.027650496992, 1.003512485457, 8192], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 1, 52.8, 0.006309751434, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.878787878788, 0.006727671826, 1.000854626572, 8320], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 1, 54.4, 0.006500956023, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.863636363636, -0.008423843325, 0.998929906136, 8304], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 7, 1, 190.0, 0.022705544933, 7.128978219586, 0.00153359467, 1.000215167532, 7.879472693032, 0.007412486071, 1.000941619586, 8368, 7.132808162422, 0.005363537506, 1.000752519001, 7.876804619827, 0.004744412865, 1.000602690114, 8184], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 4, 1, 76.8, 0.009177820268, 7.127747316486, 0.00030269157, 1.000042468456, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117563894973, -0.009880729943, 0.99861370653, 7.878442545109, 0.006382338148, 1.0008107583, 8296], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 48.0, 0.005736137667, 7.127003605181, -0.000441019735, 0.999938123723, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117339793097, -0.010104831819, 0.998582264423, 7.871333964049, -0.000726242912, 0.999907744238, 8320], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 5, 3, 242.8, 0.029015296367, 7.129332450024, 0.001887825108, 1.000264867033, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.145656044028, 0.018211419112, 1.002555111975, 7.883720930233, 0.011660723271, 1.001481279737, 8136], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 2, 26.8, 0.003202676864, 7.126386823606, -0.00105780131, 0.999851587579, 7.887005649718, 0.014945442756, 1.00189854274, 8376, 7.118506160317, -0.008938464599, 0.998745908938, 7.886685552408, 0.014625345447, 1.001857880283, 8352], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 4, 35.2, 0.004206500956, 7.127003605181, -0.000441019735, 0.999938123723, 7.887005649718, 0.014945442756, 1.00189854274, 8376, 7.117339793097, -0.010104831819, 0.998582264423, 7.901608325449, 0.029548118488, 1.003753543254, 8352], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002868068834, 7.125925218149, -0.001519406767, 0.99978682307, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.119570541639, -0.007874083276, 0.998895244552, 7.871698113208, -0.000362093754, 0.99995400267, 8344], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 0, 56.0, 0.006692160612, 7.127231076857, -0.000213548059, 0.999970038623, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117123199541, -0.010321425375, 0.998551875754, 7.871212121212, -0.000848085749, 0.999892266354, 8312], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 3, 0, 72.0, 0.008604206501, 7.127596063263, 0.000151438347, 1.000021247215, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.117256636676, -0.01018798824, 0.998570597349, 7.855787476281, -0.016272730681, 0.997932849819, 8280], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003824091778, 7.126386823606, -0.00105780131, 0.999851587579, 7.871939736347, -0.000120470615, 0.999984696431, 8360, 7.118506160317, -0.008938464599, 0.998745908938, 7.871576959396, -0.000483247566, 0.999938612313, 8336]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.003830140233, -0.000362093754, -0.024441159342, 0.044369042801], [0.000580269542, -0.000120470615, -0.0076534273, 0.022478399442]])
        self.assertEqual(self.bands, [[], ['c', 'isinstance', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'Sequence', 'TORQUE_COLUMNS', '_runs', '_write_fixture', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'cubes', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'int', 'isolated', 'join', 'json', 'key', 'len', 'list', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'part', 'payload', 'pose', 'previous', 'print', 'reader', 'result', 'results', 'results_dir', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'taus', 'torque_cap', 'triage_seed', 'unsorted', 'v', 'value', 'warn_only'], ['SeedTriage', 'Thresholds', '_parse_finite', 'burst_rows', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'column', 'current', 'get', 'lengths', 'lines', 'outcome', 'positive', 'r', 'raw', 'row', 'self', 'sum', 'thresholds', 'times'], ['DataError', 'add_argument', 'anomalies', 'append', 'check', 'd', 'default', 'deltas', 'directory', 'float', 'help', 'i', 'main', 'parser', 'path', 'range', 'row_number', 'str', 'triage', 'tuple', 'type'], []])
        self.assertEqual(self.band_counts, [0, 3, 84, 21, 21, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 3, 1, 0.003426174362, -0.000120470615], ['triage', 31, 5.099729571144, 5, 3, 0.011660723271, -0.000120470615], ['int', 29, 5.195944886404, 8, 0, -0.003588253383, -0.000120470615], ['str', 26, 5.35348616339, 10, 4, 0.027650496992, -0.000120470615], ['thresholds', 24, 5.46896338081, 7, 1, 0.004744412865, 0.007412486071], ['anomalies', 22, 5.594494262894, 6, 3, 0.012666017822, -0.000120470615], ['float', 20, 5.731997786644, 9, 4, 0.02822742487, -0.000120470615], ['path', 19, 5.805998368088, 4, 3, 0.012997264303, -0.000120470615], ['DataError', 16, 6.053925881531, 7, 2, 0.013326612523, -0.000120470615], ['append', 15, 6.147035285923, 5, 3, 0.021069564031, 0.007412486071]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['TORQUE_COLUMNS', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['_runs', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['bad', 3, 8.46896338081, 2, 0, -0.000362093754, -0.000120470615], ['beside_script', 3, 8.46896338081, 1, 0, -0.000362093754, -0.000120470615]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lz4" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

