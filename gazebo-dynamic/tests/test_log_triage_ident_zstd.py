"""Identifier-zstd parity for log_triage.py (Issue #6981, static, no sim).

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
Primary ZSTD model: greedy LZ77 parse, window W=128 previous
positions, Lmax=24, min-match 3, overlapping matches allowed
(source start < current position; match may extend into current
positions), longest match, tie-break smallest distance. Parse
grouped into sequences: literal run (LL>=0) + one match
(ML 3..24, offset OF=distance 1..128), except a final
literals-only tail (LL>=1, no match), then EOB. Repeat offsets:
ring of last 3 distinct offsets most-recent-first; offset code
R1/R2/R3 if OF equals ring[0]/[1]/[2] before coding, else
explicit OF; after each match insert OF front, dedupe,
truncate 3. Literal section: tANS/FSE over sorted distinct
identifiers (V entries, literal frequencies lf_i), table
L=4096, q_i>=1 with remaining L-V slots by largest remainder of
(L-V)*lf_i/Nlit (ties larger lf_i, then identifier asc -- as
previously pinned for tANS), cumulative C_i in sorted order,
slot s rank r=(s*2654435761)%L, slot symbol whose [C_i,C_i+q_i)
holds r; encode literals in reverse from initial state L,
renormalization nb=R-floor(log2 t), t=q_i+j, R=12; literal
bits = renormalized bits E + 12 final-state bits (0 if no
literals). Sequence section: three separate deterministic
package-merge length-limited Huffman codes (max 15; symbol
items sorted weight then alphabet order, consecutive-pair
packaging level by level, merge sort (weight,kind,key) kind
symbol=0 package=1 key alphabet index / package creation seq,
first 2M-2 items of Q_1 for M used symbols, recursive counts =
lengths; zero-frequency length 0 excluded; single used symbol
length 1; empty alphabet no codes): LL alphabet exact LL
values present sorted plus EOB marker (freq 1), ML alphabet
exact ML values present, OF alphabet R1,R2,R3 then explicit
OF values present ascending. Header = 8 frame/window + 4 bits
per literal-table entry (V) + 4 bits per sequence code-length
entry (LL+ML+OF alphabet sizes) + 6 bits per LL/ML symbol
definition (LL alphabet incl EOB, ML alphabet) + 8 bits per
explicit OF symbol definition. Payload = literal FSE bits +
LL/ML/OF code lengths incl EOB. B_zstd = header + payload.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_zstd,
B_zstd/N,redundancy B_zstd/N-H_bits,ratio,efficiency
H_bits/(B_zstd/N),excess B_zstd-N*H_bits,header,payload,
header share,payload share,payload/N,sequence count excl EOB,
literal count,match count,match-sequence share,final
literals-only count,covered by literals,covered by matches,
covered literal share,covered match share,LL distribution
[LL,count,share of sequences],ML distribution,OF distribution,
repeat/explicit [[label,count,share of matches]],ring summary
[final ring,distinct offsets,max ring size,repeat hits by
R1/R2/R3,explicit distinct offsets],FSE summary [L,R,E,
literal bits,literal bits/literal,cross-entropy
-sum lf_i/Nlit log2(q_i/L),initial state,final decode state,
max |q_i/L-lf_i/Nlit|,argmax id,mean abs distance,zero-literal
entries,min q,max q],FSE quantization table [id,lf_i,q_i,C_i,
q_i/L,lf_i/Nlit,difference] sorted id,literal FSE ideal-length
distribution [-log2(q_i/L) 12dp,count,share of V],LL/ML/OF
code-length distributions [length,entry count,share of
alphabet,Kraft contribution],Kraft LL/ML/OF,weighted mean
LL/ML/OF code length,literal top-10,bottom-10 [id,lf_i,share
of literals,q_i,ideal length],LL symbol table [LL or EOB,
frequency,code length],ML table,OF table [R/OF,value,
frequency,code length],first10,last10 sequences [index,start
position,LL,ML,OF or 0,[LL charge,ML charge,OF charge,
literal renorm charge,total charge],cumulative payload bits
excl final-state/EOB except full prefix],prefix,savings,
decode,comparisons,LL stats,ML stats,OF stats] stats
[mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,sequences fully within first k positions (sequence
end<=k; crossing sequence counted in first prefix >= its end),
payload bits (at k=N full payload incl final-state+EOB; before
that sequence+literal renorm charges only, labelled),payload/k,
(header+payload)/k, successive diff/ratio of payload, of
payload/k, of (header+payload)/k] (first diffs/ratios 0.0;
header charged once, labelled separately).
savings [[label,total,saving total-B_zstd,saving/total,
B_zstd/total]] vs fixed-length N*ceil(log2 V), literal-only
(no matches, same FSE/header rule), stored 8+32+8N, 8N.
decode [ok,covered,payload consumed,payload,trailing]: FSE
decoding yields literals; sequence Huffman decoding (canonical
codes length,alphabet order) yields LL/ML/OF plus EOB;
expanding literals and copying OF back overlapping one symbol
at a time, repeat codes resolved through the ring, equals
original, covered==N, consumed==payload, no trailing, pinned
True.
comparisons [[label,total,B_zstd-total,B_zstd/total,
total-B_zstd]] vs BROTLI, DEFLATE, LZSS, LZW, LZ77,
adaptive-Huffman, Elias delta/gamma/omega, package-merge
L=10, Golomb m* (1..64), static Huffman, Shannon-length,
fixed, 8N, arithmetic ideal/+2, tANS L=4096, rANS M=4096,
DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C, BWT-MTF, LZ78 as
previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,delta vs
primary B_zstd/N,ratio,decode ok,sequence count,literal
count,match count]: W 32/64/256; Lmax 8/16/32; min-match 2/4;
no-overlap (length capped at distance); lazy (defer if next
match >=min-match and longer by >=1 -- labelled rule);
tie-break largest distance; no repeat offsets (explicit only,
OF alphabet explicit values); ring size 2/4; FSE L 1024/8192
(final-state bits log2 L); literal Huffman instead of FSE
(package-merge over V, same header); header entry width 3/5
(applies to 4-bit entries); header excluded; max code length
10; unlimited Huffman (cap 64, labelled); reversed;
hapax-merged; hapax-removed; dis-merged (f_i<2 merged,
literally); cap k=2,3,5 overflow symbol; first-half,
second-half, even positions, odd positions.
N/V rows: B_zstd denominator N/2,2N [label,value,delta,ratio];
header literal entries V replaced V_1 / V-V_1: recomputed total
payload+8+4*(Vx+LL+ML+OF alphabet sizes)+6*(LL+ML alphabet
sizes)+8*explicit OF definitions [label,total,delta,ratio].
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [BROTLI bits/token,DEFLATE,LZSS,LZW,LZ77,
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
vs B_zstd/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_zstd/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,ZSTD bits share (each position
attributed its payload charge share: literal renorm bits, or
sequence LL+ML+OF charge divided by ML; final-state/EOB and
header unattributed, labelled; allocated bits summed over
f_i==k / B_zstd),cum,mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,sequences covering type (sequence span contains type
at least once),covered occurrences inside matches,allocated
ZSTD bits,share B_zstd,loo H_bits,delta,ratio,B_zstd/N',delta,
ratio,B' loo,lot H_bits,delta,ratio,B_zstd/N',delta,ratio,
B' lot] loo=remove first occurrence full ZSTD rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_zstd/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
sequences covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-zstd anchors in repo Markdown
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
    prim_z=_zstd_encode(seq)
    B_z=prim_z["B"]; bpt_z=prim_z["bpt"]
    header_z=prim_z["header"]; payload_z=prim_z["payload"]
    B_brotli_tot=brotli_total_fast(seq); bpt_brotli=div(B_brotli_tot,total)
    B_deflate_tot=_deflate_total(seq); bpt_deflate=div(B_deflate_tot,total)
    B_lzss_tot=_lzss_total(seq); bpt_lzss=div(B_lzss_tot,total)
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim_z["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim_z["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim_z["match_cov"].get(a,0) for a in freq}
    _seqs=prim_z["seqs"]; _raw=prim_z["raw_seqs"]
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
    _rep=sum(1 for s in _matches if s["of_sym"][0]=="R")
    _explicit=len(_matches)-_rep
    rep_explicit=[["repeat",_rep,r(div(_rep,len(_matches)))],
                  ["explicit",_explicit,
                   r(div(_explicit,len(_matches)))]]
    _rep_by_idx=collections.Counter(
        s["of_sym"][1] for s in _matches if s["of_sym"][0]=="R")
    ring_summary=[list(prim_z["ring"]),len(set(_odists)),
                  max((len(h) for h in prim_z["ring_hist"]),default=0),
                  [[k,_rep_by_idx.get(k,0)] for k in (1,2,3)],
                  len(prim_z["explicit_vals"])]
    _fse=prim_z["fse"]; _alpha=prim_z["alpha"]
    _qdist=sorted((abs(_fse["q"][a]/4096-div(_fse["lf"][a],
                                               prim_z["n_lit"])),a)
                  for a in _alpha)
    fse_quant=[[a,_fse["lf"][a],_fse["q"][a],_fse["C"][a],
                r(_fse["q"][a]/4096),
                r(div(_fse["lf"][a],prim_z["n_lit"])),
                r(_fse["q"][a]/4096-div(_fse["lf"][a],
                                         prim_z["n_lit"]))]
               for a in _alpha]
    fse_summary=[4096,12,_fse["E"],prim_z["lit_bits"],
                 r(div(prim_z["lit_bits"],prim_z["n_lit"])),
                 r(_fse["cross"]),_fse["initial"],_fse["final"],
                 r(_qdist[-1][0]) if _qdist else 0.0,
                 _qdist[-1][1] if _qdist else "",
                 r(mean([d for d,_a in _qdist])) if _qdist else 0.0,
                 sum(1 for a in _alpha if _fse["lf"][a]==0),
                 min(_fse["q"].values()) if _fse["q"] else 0,
                 max(_fse["q"].values()) if _fse["q"] else 0]
    def _cl_dist(alphabet,lens):
        cnt=collections.Counter(lens[s] for s in alphabet)
        return [[l,cnt[l],r(div(cnt[l],len(alphabet))),
                 r(cnt[l]*(2.0**(-l)) if l>0 else 0.0)]
                for l in sorted(cnt)]
    def _kraft(alphabet,lens):
        return sum(2.0**(-lens[s]) for s in alphabet if lens[s]>0)
    def _mean_cl(alphabet,freqmap,lens):
        return div(sum(freqmap[s]*lens[s] for s in alphabet),
                   sum(freqmap.values()))
    # literal FSE ideal lengths distribution (q-based, 12dp bins)
    _ideal={a:-math.log(_fse["q"][a]/4096,2) for a in _alpha}
    lit_cl_dist=[[r(v),c,r(div(c,len(_alpha)))]
                 for v,c in sorted(collections.Counter(
                     r(_ideal[a]) for a in _alpha).items())]
    ll_cl_dist=_cl_dist(prim_z["ll_alpha"],prim_z["ll_lens"])
    ml_cl_dist=_cl_dist(prim_z["ml_alpha"],prim_z["ml_lens"])
    of_cl_dist=_cl_dist(prim_z["of_alpha"],prim_z["of_lens"])
    kraft_ll=_kraft(prim_z["ll_alpha"],prim_z["ll_lens"])
    kraft_ml=_kraft(prim_z["ml_alpha"],prim_z["ml_lens"])
    kraft_of=_kraft(prim_z["of_alpha"],prim_z["of_lens"])
    mean_ll=_mean_cl(prim_z["ll_alpha"],prim_z["ll_freq"],
                     prim_z["ll_lens"])
    mean_ml=_mean_cl(prim_z["ml_alpha"],prim_z["ml_freq"],
                     prim_z["ml_lens"])
    mean_of=_mean_cl(prim_z["of_alpha"],prim_z["of_freq"],
                     prim_z["of_lens"])
    _used_lit={a:c for a,c in _fse["lf"].items() if c>0}
    lit_top=[[a,_used_lit[a],r(div(_used_lit[a],prim_z["n_lit"])),
              _fse["q"][a],r(_ideal[a])]
             for a in sorted(_used_lit,
                             key=lambda a:(-_used_lit[a],a))[:10]]
    lit_bot=[[a,_used_lit[a],r(div(_used_lit[a],prim_z["n_lit"])),
              _fse["q"][a],r(_ideal[a])]
             for a in sorted(_used_lit,
                             key=lambda a:(_used_lit[a],a))[:10]]
    ll_table=[[s[1] if s[0]=="LL" else "EOB",prim_z["ll_freq"][s],
               prim_z["ll_lens"][s]] for s in prim_z["ll_alpha"]]
    ml_table=[[s[1],prim_z["ml_freq"][s],prim_z["ml_lens"][s]]
              for s in prim_z["ml_alpha"]]
    of_table=[[s[0],s[1],prim_z["of_freq"][s],prim_z["of_lens"][s]]
              for s in prim_z["of_alpha"]]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[row for row,s in zip(_seqs,_raw)
                 if s["start"]+len(s["literals"])
                 +(s["match"][0] if s["match"] else 0)<=k]
        bits=sum(row[5][4] for row in in_pref)
        if k==total:
            bits=payload_z
        cur=[float(bits),div(bits,k),div(header_z+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only_z=_zstd_encode(seq,no_matches=True,
                             collect=False)["B"]
    savings=[[lab,tot,tot-B_z,r(div(tot-B_z,tot)),r(div(B_z,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only_z),
                             ("stored",8+32+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("brotli",float(B_brotli_tot)),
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
    comparisons=[[lab,r(tot),r(B_z-tot),r(div(B_z,tot)),
                  r(tot-B_z)] for lab,tot in comp_totals]
    _cov_lit=prim_z["n_lit"]; _cov_match=sum(_mlens)
    _final_only=1 if _raw and _raw[-1]["match"] is None else 0
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_z,r(bpt_z),r(bpt_z-Hbits),r(div(bpt_z,Hbits)),
          r(div(Hbits,bpt_z)),r(B_z-total*Hbits),
          header_z,payload_z,r(div(header_z,B_z)),
          r(div(payload_z,B_z)),r(div(payload_z,total)),
          prim_z["n_seq"],prim_z["n_lit"],prim_z["n_match"],
          r(div(prim_z["n_match"],prim_z["n_seq"])),_final_only,
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          ll_dist,ml_dist,of_dist,rep_explicit,
          ring_summary,fse_summary,fse_quant,lit_cl_dist,
          ll_cl_dist,ml_cl_dist,of_cl_dist,
          r(kraft_ll),r(kraft_ml),r(kraft_of),
          r(mean_ll),r(mean_ml),r(mean_of),
          lit_top,lit_bot,ll_table,ml_table,of_table,
          _seqs[:10],_seqs[-10:] if total else [],
          prefix,savings,
          [prim_z["dec_ok"],prim_z["covered"],
           prim_z["consumed"],payload_z,0],comparisons,
          _stats5(_llens),_stats5(_mlens),_stats5(_odists)]
    def variant_row_z(label,tokens,**kw):
        vm=_zstd_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_z),r(div(vm["bpt"],bpt_z)),
                vm["dec_ok"],vm["n_seq"],vm["n_lit"],vm["n_match"]]
    variants=[]
    for Wx in (32,64,256):
        variants.append(variant_row_z(f"W-{Wx}",seq,W=Wx))
    for Lx in (8,16,32):
        variants.append(variant_row_z(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (2,4):
        variants.append(variant_row_z(f"min-match-{mm}",seq,
                                      min_match=mm))
    variants.append(variant_row_z("no-overlap",seq,overlap=False))
    variants.append(variant_row_z("lazy",seq,lazy=True))
    variants.append(variant_row_z("tie-largest-distance",seq,
                                  tie_largest=True))
    variants.append(variant_row_z("no-repeat-offsets",seq,
                                  ring_size=0))
    for rs in (2,4):
        variants.append(variant_row_z(f"ring-{rs}",seq,ring_size=rs))
    for fl in (1024,8192):
        variants.append(variant_row_z(f"fse-L-{fl}",seq,fse_L=fl))
    variants.append(variant_row_z("literal-huffman",seq,
                                  lit_mode="huffman"))
    for ew in (3,5):
        variants.append(variant_row_z(f"header-entry-width-{ew}",seq,
                                      entry_width=ew))
    variants.append(variant_row_z("header-excluded",seq,
                                  header_mode="none"))
    variants.append(variant_row_z("max-code-length-10",seq,
                                  max_len=10))
    variants.append(variant_row_z("unlimited-huffman",seq,
                                  max_len=64))
    variants.append(variant_row_z("reversed",list(reversed(seq))))
    variants.append(variant_row_z("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_z("hapax-removed",
                                  [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_z("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_z(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_z("first-half",seq[:half]))
    variants.append(variant_row_z("second-half",seq[half:]))
    variants.append(variant_row_z("even-positions",seq[0::2]))
    variants.append(variant_row_z("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_z,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_z),r(div(val,bpt_z))])
    _seq_alpha_n=(len(prim_z["ll_alpha"])+len(prim_z["ml_alpha"])
                  +len(prim_z["of_alpha"]))
    for lab,Vx in [("V=V1-header-literal-entries",V1),
                   ("V=V-V1-header-literal-entries",n-V1)]:
        tot=(payload_z+8+4*(Vx+_seq_alpha_n)
             +6*(len(prim_z["ll_alpha"])+len(prim_z["ml_alpha"]))
             +8*len(prim_z["explicit_vals"]))
        nv_rows.append([lab,r(float(tot)),r(tot-B_z),r(div(tot,B_z))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_z(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_z("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_z("duplicate-hapax-occurrences",dup))
    B_pm=B_z; bpt0=bpt_z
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
    comparators=([r(bpt_brotli),r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=zstd_total_fast(tokens)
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


class TestLogTriageIdentZstd(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 8464, 7.962370649106, 0.83492602419, 1.117142407711, 0.895141025081, 887.526363714373, 1510, 6954, 0.178402646503, 0.821597353497, 6.541862652869, 45, 897, 44, 0.977777777778, 1, 897, 166, 0.843838193791, 0.156161806209, [[0, 3, 0.066666666667], [1, 3, 0.066666666667], [2, 1, 0.022222222222], [3, 4, 0.088888888889], [4, 3, 0.066666666667], [7, 2, 0.044444444444], [8, 1, 0.022222222222], [9, 4, 0.088888888889], [10, 2, 0.044444444444], [11, 1, 0.022222222222], [12, 2, 0.044444444444], [14, 1, 0.022222222222], [18, 1, 0.022222222222], [19, 2, 0.044444444444], [22, 1, 0.022222222222], [23, 1, 0.022222222222], [24, 1, 0.022222222222], [26, 1, 0.022222222222], [29, 1, 0.022222222222], [31, 1, 0.022222222222], [32, 1, 0.022222222222], [34, 1, 0.022222222222], [38, 1, 0.022222222222], [46, 1, 0.022222222222], [49, 1, 0.022222222222], [51, 1, 0.022222222222], [71, 1, 0.022222222222], [98, 1, 0.022222222222], [111, 1, 0.022222222222]], [[3, 24, 0.545454545455], [4, 10, 0.227272727273], [5, 8, 0.181818181818], [6, 1, 0.022727272727], [8, 1, 0.022727272727]], [[3, 1, 0.022727272727], [4, 6, 0.136363636364], [5, 3, 0.068181818182], [6, 5, 0.113636363636], [7, 3, 0.068181818182], [8, 3, 0.068181818182], [9, 1, 0.022727272727], [12, 2, 0.045454545455], [13, 2, 0.045454545455], [14, 1, 0.022727272727], [15, 1, 0.022727272727], [17, 1, 0.022727272727], [18, 1, 0.022727272727], [20, 1, 0.022727272727], [22, 1, 0.022727272727], [26, 1, 0.022727272727], [28, 1, 0.022727272727], [35, 1, 0.022727272727], [39, 1, 0.022727272727], [40, 2, 0.045454545455], [43, 1, 0.022727272727], [51, 1, 0.022727272727], [58, 1, 0.022727272727], [82, 1, 0.022727272727], [108, 1, 0.022727272727], [118, 1, 0.022727272727]], [['repeat', 10, 0.227272727273], ['explicit', 34, 0.772727272727]], [[40, 6, 12], 26, 3, [[1, 3], [2, 4], [3, 3]], 26], [4096, 12, 6439, 6451, 7.191750278707, 7.17484858802, 5605, 4096, 0.001494782957, 'r', 0.000164356648, 0, 5, 140], [['ArgumentParser', 1, 5, 0, 0.001220703125, 0.001114827202, 0.000105875923], ['DEFAULT_BURST_ROWS', 3, 14, 5, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DEFAULT_CLOSURE_FAIL_MM', 3, 14, 19, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DEFAULT_CLOSURE_WARN_MM', 3, 14, 33, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DEFAULT_MAX_SATURATION_PCT', 3, 14, 47, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DEFAULT_STALE_GAP_FACTOR', 3, 14, 61, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DEFAULT_TORQUE_CAP', 3, 14, 75, 0.00341796875, 0.003344481605, 7.3487145e-05], ['DataError', 12, 53, 89, 0.012939453125, 0.013377926421, -0.000438473296], ['DictReader', 1, 5, 142, 0.001220703125, 0.001114827202, 0.000105875923], ['Error', 1, 5, 147, 0.001220703125, 0.001114827202, 0.000105875923], ['Exception', 1, 5, 152, 0.001220703125, 0.001114827202, 0.000105875923], ['FROZEN_COLUMNS', 2, 10, 157, 0.00244140625, 0.002229654404, 0.000211751846], ['JSONDecodeError', 1, 5, 167, 0.001220703125, 0.001114827202, 0.000105875923], ['OSError', 2, 10, 172, 0.00244140625, 0.002229654404, 0.000211751846], ['Optional', 8, 36, 182, 0.0087890625, 0.008918617614, -0.000129555114], ['Path', 7, 31, 218, 0.007568359375, 0.007803790412, -0.000235431037], ['REQUIRED_COLUMNS', 2, 10, 249, 0.00244140625, 0.002229654404, 0.000211751846], ['SeedTriage', 6, 27, 259, 0.006591796875, 0.006688963211, -9.7166336e-05], ['Sequence', 5, 23, 286, 0.005615234375, 0.005574136009, 4.1098366e-05], ['TORQUE_COLUMNS', 3, 14, 309, 0.00341796875, 0.003344481605, 7.3487145e-05], ['TemporaryDirectory', 1, 5, 323, 0.001220703125, 0.001114827202, 0.000105875923], ['Thresholds', 5, 23, 328, 0.005615234375, 0.005574136009, 4.1098366e-05], ['TypeError', 1, 5, 351, 0.001220703125, 0.001114827202, 0.000105875923], ['UnicodeDecodeError', 2, 10, 356, 0.00244140625, 0.002229654404, 0.000211751846], ['ValueError', 2, 10, 366, 0.00244140625, 0.002229654404, 0.000211751846], ['__doc__', 1, 5, 376, 0.001220703125, 0.001114827202, 0.000105875923], ['__file__', 1, 5, 381, 0.001220703125, 0.001114827202, 0.000105875923], ['__name__', 1, 5, 386, 0.001220703125, 0.001114827202, 0.000105875923], ['_parse_finite', 2, 10, 391, 0.00244140625, 0.002229654404, 0.000211751846], ['_runs', 3, 14, 401, 0.00341796875, 0.003344481605, 7.3487145e-05], ['_write_fixture', 5, 23, 415, 0.005615234375, 0.005574136009, 4.1098366e-05], ['a', 2, 10, 438, 0.00244140625, 0.002229654404, 0.000211751846], ['abs', 1, 5, 448, 0.001220703125, 0.001114827202, 0.000105875923], ['action', 2, 10, 453, 0.00244140625, 0.002229654404, 0.000211751846], ['add_argument', 3, 14, 463, 0.00341796875, 0.003344481605, 7.3487145e-05], ['all', 1, 5, 477, 0.001220703125, 0.001114827202, 0.000105875923], ['anomalies', 16, 71, 482, 0.017333984375, 0.017837235229, -0.000503250854], ['any', 2, 10, 553, 0.00244140625, 0.002229654404, 0.000211751846], ['append', 10, 44, 563, 0.0107421875, 0.011148272018, -0.000406084518], ['argparse', 1, 5, 607, 0.001220703125, 0.001114827202, 0.000105875923], ['args', 12, 53, 612, 0.012939453125, 0.013377926421, -0.000438473296], ['argv', 2, 10, 665, 0.00244140625, 0.002229654404, 0.000211751846], ['asdict', 1, 5, 675, 0.001220703125, 0.001114827202, 0.000105875923], ['b', 2, 10, 680, 0.00244140625, 0.002229654404, 0.000211751846], ['bad', 3, 14, 690, 0.00341796875, 0.003344481605, 7.3487145e-05], ['beside_script', 3, 14, 704, 0.00341796875, 0.003344481605, 7.3487145e-05], ['bool', 5, 23, 718, 0.005615234375, 0.005574136009, 4.1098366e-05], ['breach', 8, 36, 741, 0.0087890625, 0.008918617614, -0.000129555114], ['burst', 5, 23, 777, 0.005615234375, 0.005574136009, 4.1098366e-05], ['burst_rows', 6, 27, 800, 0.006591796875, 0.006688963211, -9.7166336e-05], ['c', 12, 53, 827, 0.012939453125, 0.013377926421, -0.000438473296], ['check', 7, 31, 880, 0.007568359375, 0.007803790412, -0.000235431037], ['checks', 6, 27, 911, 0.006591796875, 0.006688963211, -9.7166336e-05], ['cl', 2, 10, 938, 0.00244140625, 0.002229654404, 0.000211751846], ['classify', 2, 10, 948, 0.00244140625, 0.002229654404, 0.000211751846], ['clean', 3, 14, 958, 0.00341796875, 0.003344481605, 7.3487145e-05], ['closure', 11, 49, 972, 0.011962890625, 0.01226309922, -0.000300208595], ['closure_breach_episodes', 4, 18, 1021, 0.00439453125, 0.004459308807, -6.4777557e-05], ['closure_breach_rows', 5, 23, 1039, 0.005615234375, 0.005574136009, 4.1098366e-05], ['closure_fail_mm', 6, 27, 1062, 0.006591796875, 0.006688963211, -9.7166336e-05], ['closure_max_mm', 3, 14, 1089, 0.00341796875, 0.003344481605, 7.3487145e-05], ['closure_warn_mm', 6, 27, 1103, 0.006591796875, 0.006688963211, -9.7166336e-05], ['closure_warn_rows', 4, 18, 1130, 0.00439453125, 0.004459308807, -6.4777557e-05], ['column', 2, 10, 1148, 0.00244140625, 0.002229654404, 0.000211751846], ['csv', 2, 10, 1158, 0.00244140625, 0.002229654404, 0.000211751846], ['cubes', 5, 23, 1168, 0.005615234375, 0.005574136009, 4.1098366e-05], ['current', 4, 18, 1191, 0.00439453125, 0.004459308807, -6.4777557e-05], ['d', 3, 14, 1209, 0.00341796875, 0.003344481605, 7.3487145e-05], ['dataclass', 2, 10, 1223, 0.00244140625, 0.002229654404, 0.000211751846], ['default', 3, 14, 1233, 0.00341796875, 0.003344481605, 7.3487145e-05], ['default_factory', 1, 5, 1247, 0.001220703125, 0.001114827202, 0.000105875923], ['deltas', 2, 10, 1252, 0.00244140625, 0.002229654404, 0.000211751846], ['description', 1, 5, 1262, 0.001220703125, 0.001114827202, 0.000105875923], ['detail', 3, 14, 1267, 0.00341796875, 0.003344481605, 7.3487145e-05], ['dict', 4, 18, 1281, 0.00439453125, 0.004459308807, -6.4777557e-05], ['directory', 9, 40, 1299, 0.009765625, 0.010033444816, -0.000267819816], ['dumps', 2, 10, 1339, 0.00244140625, 0.002229654404, 0.000211751846], ['encoding', 4, 18, 1349, 0.00439453125, 0.004459308807, -6.4777557e-05], ['entry', 7, 31, 1367, 0.007568359375, 0.007803790412, -0.000235431037], ['enumerate', 2, 10, 1398, 0.00244140625, 0.002229654404, 0.000211751846], ['events', 3, 14, 1408, 0.00341796875, 0.003344481605, 7.3487145e-05], ['exc', 2, 10, 1422, 0.00244140625, 0.002229654404, 0.000211751846], ['exists', 2, 10, 1432, 0.00244140625, 0.002229654404, 0.000211751846], ['exit', 1, 5, 1442, 0.001220703125, 0.001114827202, 0.000105875923], ['failed', 3, 14, 1447, 0.00341796875, 0.003344481605, 7.3487145e-05], ['field', 1, 5, 1461, 0.001220703125, 0.001114827202, 0.000105875923], ['fieldnames', 4, 18, 1466, 0.00439453125, 0.004459308807, -6.4777557e-05], ['file', 1, 5, 1484, 0.001220703125, 0.001114827202, 0.000105875923], ['final', 3, 14, 1489, 0.00341796875, 0.003344481605, 7.3487145e-05], ['final_outside_box', 4, 18, 1503, 0.00439453125, 0.004459308807, -6.4777557e-05], ['flag', 2, 10, 1521, 0.00244140625, 0.002229654404, 0.000211751846], ['flags', 2, 10, 1531, 0.00244140625, 0.002229654404, 0.000211751846], ['float', 15, 66, 1541, 0.01611328125, 0.016722408027, -0.000609126777], ['frozen', 8, 36, 1607, 0.0087890625, 0.008918617614, -0.000129555114], ['frozen_rows', 3, 14, 1643, 0.00341796875, 0.003344481605, 7.3487145e-05], ['gap_limit', 2, 10, 1657, 0.00244140625, 0.002229654404, 0.000211751846], ['get', 5, 23, 1667, 0.005615234375, 0.005574136009, 4.1098366e-05], ['handle', 2, 10, 1690, 0.00244140625, 0.002229654404, 0.000211751846], ['help', 2, 10, 1700, 0.00244140625, 0.002229654404, 0.000211751846], ['i', 9, 40, 1710, 0.009765625, 0.010033444816, -0.000267819816], ['indent', 1, 5, 1750, 0.001220703125, 0.001114827202, 0.000105875923], ['index', 2, 10, 1755, 0.00244140625, 0.002229654404, 0.000211751846], ['int', 28, 123, 1765, 0.030029296875, 0.03121516165, -0.001185864775], ['is_dir', 1, 5, 1888, 0.001220703125, 0.001114827202, 0.000105875923], ['isfinite', 1, 5, 1893, 0.001220703125, 0.001114827202, 0.000105875923], ['isinstance', 4, 18, 1898, 0.00439453125, 0.004459308807, -6.4777557e-05], ['isolated', 5, 23, 1916, 0.005615234375, 0.005574136009, 4.1098366e-05], ['join', 6, 27, 1939, 0.006591796875, 0.006688963211, -9.7166336e-05], ['json', 5, 23, 1966, 0.005615234375, 0.005574136009, 4.1098366e-05], ['key', 2, 10, 1989, 0.00244140625, 0.002229654404, 0.000211751846], ['kwargs', 2, 10, 1999, 0.00244140625, 0.002229654404, 0.000211751846], ['len', 8, 36, 2009, 0.0087890625, 0.008918617614, -0.000129555114], ['lengths', 3, 14, 2045, 0.00341796875, 0.003344481605, 7.3487145e-05], ['lines', 7, 31, 2059, 0.007568359375, 0.007803790412, -0.000235431037], ['list', 12, 53, 2090, 0.012939453125, 0.013377926421, -0.000438473296], ['loads', 1, 5, 2143, 0.001220703125, 0.001114827202, 0.000105875923], ['main', 3, 14, 2148, 0.00341796875, 0.003344481605, 7.3487145e-05], ['map', 1, 5, 2162, 0.001220703125, 0.001114827202, 0.000105875923], ['math', 1, 5, 2167, 0.001220703125, 0.001114827202, 0.000105875923], ['max', 3, 14, 2172, 0.00341796875, 0.003344481605, 7.3487145e-05], ['max_saturation_pct', 6, 27, 2186, 0.006591796875, 0.006688963211, -9.7166336e-05], ['median', 1, 5, 2213, 0.001220703125, 0.001114827202, 0.000105875923], ['missed', 7, 31, 2218, 0.007568359375, 0.007803790412, -0.000235431037], ['missed_pick', 7, 31, 2249, 0.007568359375, 0.007803790412, -0.000235431037], ['missing', 3, 14, 2280, 0.00341796875, 0.003344481605, 7.3487145e-05], ['missing_events', 3, 14, 2294, 0.00341796875, 0.003344481605, 7.3487145e-05], ['name', 5, 23, 2308, 0.005615234375, 0.005574136009, 4.1098366e-05], ['nargs', 1, 5, 2331, 0.001220703125, 0.001114827202, 0.000105875923], ['newline', 1, 5, 2336, 0.001220703125, 0.001114827202, 0.000105875923], ['object', 1, 5, 2341, 0.001220703125, 0.001114827202, 0.000105875923], ['ok', 4, 18, 2346, 0.00439453125, 0.004459308807, -6.4777557e-05], ['open', 1, 5, 2364, 0.001220703125, 0.001114827202, 0.000105875923], ['outcome', 7, 31, 2369, 0.007568359375, 0.007803790412, -0.000235431037], ['parent', 2, 10, 2400, 0.00244140625, 0.002229654404, 0.000211751846], ['parse_args', 1, 5, 2410, 0.001220703125, 0.001114827202, 0.000105875923], ['parse_seeds', 2, 10, 2415, 0.00244140625, 0.002229654404, 0.000211751846], ['parser', 5, 23, 2425, 0.005615234375, 0.005574136009, 4.1098366e-05], ['part', 3, 14, 2448, 0.00341796875, 0.003344481605, 7.3487145e-05], ['path', 14, 62, 2462, 0.01513671875, 0.015607580825, -0.000470862075], ['payload', 3, 14, 2524, 0.00341796875, 0.003344481605, 7.3487145e-05], ['pose', 5, 23, 2538, 0.005615234375, 0.005574136009, 4.1098366e-05], ['positive', 2, 10, 2561, 0.00244140625, 0.002229654404, 0.000211751846], ['previous', 4, 18, 2571, 0.00439453125, 0.004459308807, -6.4777557e-05], ['print', 5, 23, 2589, 0.005615234375, 0.005574136009, 4.1098366e-05], ['property', 1, 5, 2612, 0.001220703125, 0.001114827202, 0.000105875923], ['r', 32, 140, 2617, 0.0341796875, 0.035674470457, -0.001494782957], ['range', 3, 14, 2757, 0.00341796875, 0.003344481605, 7.3487145e-05], ['raw', 6, 27, 2771, 0.006591796875, 0.006688963211, -9.7166336e-05], ['read_text', 1, 5, 2798, 0.001220703125, 0.001114827202, 0.000105875923], ['reader', 3, 14, 2803, 0.00341796875, 0.003344481605, 7.3487145e-05], ['render_text', 2, 10, 2817, 0.00244140625, 0.002229654404, 0.000211751846], ['resolve', 1, 5, 2827, 0.001220703125, 0.001114827202, 0.000105875923], ['result', 9, 40, 2832, 0.009765625, 0.010033444816, -0.000267819816], ['results', 7, 31, 2872, 0.007568359375, 0.007803790412, -0.000235431037], ['results_dir', 7, 31, 2903, 0.007568359375, 0.007803790412, -0.000235431037], ['row', 4, 18, 2934, 0.00439453125, 0.004459308807, -6.4777557e-05], ['row_number', 5, 23, 2952, 0.005615234375, 0.005574136009, 4.1098366e-05], ['rows', 7, 31, 2975, 0.007568359375, 0.007803790412, -0.000235431037], ['saturated', 4, 18, 3006, 0.00439453125, 0.004459308807, -6.4777557e-05], ['saturated_rows', 5, 23, 3024, 0.005615234375, 0.005574136009, 4.1098366e-05], ['saturation_bursts', 5, 23, 3047, 0.005615234375, 0.005574136009, 4.1098366e-05], ['saturation_max_run', 5, 23, 3070, 0.005615234375, 0.005574136009, 4.1098366e-05], ['saturation_pct', 4, 18, 3093, 0.00439453125, 0.004459308807, -6.4777557e-05], ['saturation_runs', 4, 18, 3111, 0.00439453125, 0.004459308807, -6.4777557e-05], ['seed', 11, 49, 3129, 0.011962890625, 0.01226309922, -0.000300208595], ['seeds', 4, 18, 3178, 0.00439453125, 0.004459308807, -6.4777557e-05], ['self', 10, 44, 3196, 0.0107421875, 0.011148272018, -0.000406084518], ['self_test', 3, 14, 3240, 0.00341796875, 0.003344481605, 7.3487145e-05], ['sorted_count', 2, 10, 3254, 0.00244140625, 0.002229654404, 0.000211751846], ['split', 1, 5, 3264, 0.001220703125, 0.001114827202, 0.000105875923], ['splitlines', 1, 5, 3269, 0.001220703125, 0.001114827202, 0.000105875923], ['stale', 4, 18, 3274, 0.00439453125, 0.004459308807, -6.4777557e-05], ['stale_frozen_rows', 5, 23, 3292, 0.005615234375, 0.005574136009, 4.1098366e-05], ['stale_gap_factor', 6, 27, 3315, 0.006591796875, 0.006688963211, -9.7166336e-05], ['stale_gaps', 5, 23, 3342, 0.005615234375, 0.005574136009, 4.1098366e-05], ['stale_nonincreasing_t', 4, 18, 3365, 0.00439453125, 0.004459308807, -6.4777557e-05], ['stale_rows', 4, 18, 3383, 0.00439453125, 0.004459308807, -6.4777557e-05], ['statistics', 1, 5, 3401, 0.001220703125, 0.001114827202, 0.000105875923], ['stderr', 1, 5, 3406, 0.001220703125, 0.001114827202, 0.000105875923], ['str', 22, 97, 3411, 0.023681640625, 0.024526198439, -0.000844557814], ['strip', 2, 10, 3508, 0.00244140625, 0.002229654404, 0.000211751846], ['sum', 6, 27, 3518, 0.006591796875, 0.006688963211, -9.7166336e-05], ['sys', 2, 10, 3545, 0.00244140625, 0.002229654404, 0.000211751846], ['t', 2, 10, 3555, 0.00244140625, 0.002229654404, 0.000211751846], ['tau', 2, 10, 3565, 0.00244140625, 0.002229654404, 0.000211751846], ['taus', 6, 27, 3575, 0.006591796875, 0.006688963211, -9.7166336e-05], ['tempfile', 1, 5, 3602, 0.001220703125, 0.001114827202, 0.000105875923], ['thresholds', 22, 97, 3607, 0.023681640625, 0.024526198439, -0.000844557814], ['times', 10, 44, 3704, 0.0107421875, 0.011148272018, -0.000406084518], ['tmp', 2, 10, 3748, 0.00244140625, 0.002229654404, 0.000211751846], ['torque_cap', 6, 27, 3758, 0.006591796875, 0.006688963211, -9.7166336e-05], ['triage', 23, 101, 3785, 0.024658203125, 0.025641025641, -0.000982822516], ['triage_control_log', 2, 10, 3886, 0.00244140625, 0.002229654404, 0.000211751846], ['triage_result_json', 2, 10, 3896, 0.00244140625, 0.002229654404, 0.000211751846], ['triage_seed', 3, 14, 3906, 0.00341796875, 0.003344481605, 7.3487145e-05], ['tuple', 3, 14, 3920, 0.00341796875, 0.003344481605, 7.3487145e-05], ['type', 1, 5, 3934, 0.001220703125, 0.001114827202, 0.000105875923], ['unsorted', 3, 14, 3939, 0.00341796875, 0.003344481605, 7.3487145e-05], ['v', 4, 18, 3953, 0.00439453125, 0.004459308807, -6.4777557e-05], ['validate', 2, 10, 3971, 0.00244140625, 0.002229654404, 0.000211751846], ['value', 6, 27, 3981, 0.006591796875, 0.006688963211, -9.7166336e-05], ['values', 1, 5, 4008, 0.001220703125, 0.001114827202, 0.000105875923], ['verdict', 2, 10, 4013, 0.00244140625, 0.002229654404, 0.000211751846], ['verified', 9, 40, 4023, 0.009765625, 0.010033444816, -0.000267819816], ['warn_only', 4, 18, 4063, 0.00439453125, 0.004459308807, -6.4777557e-05], ['write_text', 1, 5, 4081, 0.001220703125, 0.001114827202, 0.000105875923], ['zip', 2, 10, 4086, 0.00244140625, 0.002229654404, 0.000211751846]], [[4.870716983055, 1, 0.004830917874], [5.057485494661, 1, 0.004830917874], [5.341788517248, 1, 0.004830917874], [5.400087157813, 2, 0.009661835749], [5.850252880495, 1, 0.004830917874], [5.955605880642, 1, 0.004830917874], [6.045803689613, 1, 0.004830917874], [6.272079545437, 4, 0.019323671498], [6.385290155885, 2, 0.009661835749], [6.540568381363, 3, 0.014492753623], [6.678071905113, 4, 0.019323671498], [6.830074998558, 4, 0.019323671498], [7.045803689613, 10, 0.048309178744], [7.245112497837, 13, 0.062801932367], [7.476438043943, 20, 0.096618357488], [7.830074998558, 20, 0.096618357488], [8.192645077942, 33, 0.159420289855], [8.678071905113, 44, 0.212560386473], [9.678071905113, 42, 0.202898550725]], [[4, 5, 0.166666666667, 0.3125], [5, 19, 0.633333333333, 0.59375], [6, 6, 0.2, 0.09375]], [[1, 1, 0.2, 0.5], [2, 1, 0.2, 0.25], [3, 1, 0.2, 0.125], [4, 2, 0.4, 0.125]], [[4, 5, 0.172413793103, 0.3125], [5, 20, 0.689655172414, 0.625], [6, 4, 0.137931034483, 0.0625]], 1.0, 1.0, 1.0, 4.760869565217, 1.727272727273, 4.727272727273, [['r', 32, 0.035674470457, 140, 4.870716983055], ['int', 28, 0.03121516165, 123, 5.057485494661], ['triage', 23, 0.025641025641, 101, 5.341788517248], ['str', 22, 0.024526198439, 97, 5.400087157813], ['thresholds', 22, 0.024526198439, 97, 5.400087157813], ['anomalies', 16, 0.017837235229, 71, 5.850252880495], ['float', 15, 0.016722408027, 66, 5.955605880642], ['path', 14, 0.015607580825, 62, 6.045803689613], ['DataError', 12, 0.013377926421, 53, 6.272079545437], ['args', 12, 0.013377926421, 53, 6.272079545437]], [['ArgumentParser', 1, 0.001114827202, 5, 9.678071905113], ['DictReader', 1, 0.001114827202, 5, 9.678071905113], ['Error', 1, 0.001114827202, 5, 9.678071905113], ['Exception', 1, 0.001114827202, 5, 9.678071905113], ['JSONDecodeError', 1, 0.001114827202, 5, 9.678071905113], ['TemporaryDirectory', 1, 0.001114827202, 5, 9.678071905113], ['TypeError', 1, 0.001114827202, 5, 9.678071905113], ['__doc__', 1, 0.001114827202, 5, 9.678071905113], ['__file__', 1, 0.001114827202, 5, 9.678071905113], ['__name__', 1, 0.001114827202, 5, 9.678071905113]], [[0, 3, 4], [1, 3, 4], [2, 1, 6], [3, 4, 4], [4, 3, 4], [7, 2, 5], [8, 1, 6], [9, 4, 4], [10, 2, 5], [11, 1, 6], [12, 2, 5], [14, 1, 6], [18, 1, 6], [19, 2, 5], [22, 1, 6], [23, 1, 5], [24, 1, 5], [26, 1, 5], [29, 1, 5], [31, 1, 5], [32, 1, 5], [34, 1, 5], [38, 1, 5], [46, 1, 5], [49, 1, 5], [51, 1, 5], [71, 1, 5], [98, 1, 5], [111, 1, 5], ['EOB', 1, 5]], [[3, 24, 1], [4, 10, 2], [5, 8, 3], [6, 1, 4], [8, 1, 4]], [['R', 1, 3, 4], ['R', 2, 4, 4], ['R', 3, 3, 4], ['OF', 3, 1, 6], ['OF', 4, 3, 4], ['OF', 5, 2, 5], ['OF', 6, 1, 6], ['OF', 7, 3, 4], ['OF', 8, 2, 5], ['OF', 9, 1, 6], ['OF', 12, 2, 5], ['OF', 13, 1, 6], ['OF', 14, 1, 5], ['OF', 15, 1, 5], ['OF', 17, 1, 5], ['OF', 18, 1, 5], ['OF', 20, 1, 5], ['OF', 22, 1, 5], ['OF', 26, 1, 5], ['OF', 28, 1, 5], ['OF', 35, 1, 5], ['OF', 39, 1, 5], ['OF', 40, 2, 5], ['OF', 43, 1, 5], ['OF', 51, 1, 5], ['OF', 58, 1, 5], ['OF', 82, 1, 5], ['OF', 108, 1, 5], ['OF', 118, 1, 5]], [[1, 1, 111, 4, 15, [5, 2, 5, 785, 797], 797], [2, 116, 2, 4, 3, [6, 2, 6, 14, 28], 825], [3, 122, 22, 3, 39, [6, 1, 5, 161, 173], 998], [4, 147, 0, 5, 8, [4, 3, 5, 0, 12], 1010], [5, 152, 19, 5, 5, [5, 3, 5, 142, 155], 1165], [6, 176, 32, 3, 8, [5, 1, 4, 239, 249], 1414], [7, 211, 0, 3, 7, [4, 1, 4, 0, 9], 1423], [8, 214, 12, 3, 5, [5, 1, 4, 87, 97], 1520], [9, 229, 19, 3, 17, [5, 1, 5, 145, 156], 1676], [10, 251, 3, 3, 28, [4, 1, 5, 23, 33], 1709]], [[36, 854, 4, 4, 8, [4, 2, 5, 27, 38], 5578], [37, 862, 11, 3, 6, [6, 1, 6, 80, 93], 5671], [38, 876, 46, 4, 4, [5, 2, 4, 354, 365], 6036], [39, 926, 4, 5, 6, [4, 3, 4, 32, 43], 6079], [40, 935, 1, 5, 6, [4, 3, 4, 8, 19], 6098], [41, 941, 1, 3, 6, [4, 1, 4, 8, 17], 6115], [42, 945, 3, 5, 12, [4, 3, 5, 22, 34], 6149], [43, 953, 1, 5, 6, [4, 3, 4, 8, 19], 6168], [44, 959, 4, 3, 40, [4, 1, 5, 33, 43], 6211], [45, 966, 98, 0, 0, [5, 0, 0, 721, 726], 6937]], [[1, 0, 0, 0.0, 1510.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 0, 0.0, 755.0, 0.0, 0.0, 0.0, 0.0, -755.0, 0.5], [4, 0, 0, 0.0, 377.5, 0.0, 0.0, 0.0, 0.0, -377.5, 0.5], [8, 0, 0, 0.0, 188.75, 0.0, 0.0, 0.0, 0.0, -188.75, 0.5], [16, 0, 0, 0.0, 94.375, 0.0, 0.0, 0.0, 0.0, -94.375, 0.5], [32, 0, 0, 0.0, 47.1875, 0.0, 0.0, 0.0, 0.0, -47.1875, 0.5], [64, 0, 0, 0.0, 23.59375, 0.0, 0.0, 0.0, 0.0, -23.59375, 0.5], [128, 2, 825, 6.4453125, 18.2421875, 825.0, 0.0, 6.4453125, 0.0, -5.3515625, 0.773178807947], [256, 10, 1709, 6.67578125, 12.57421875, 884.0, 2.071515151515, 0.23046875, 1.035757575758, -5.66796875, 0.689293361884], [1063, 45, 6954, 6.541862652869, 7.962370649106, 5245.0, 4.069046225863, -0.133918597131, 0.979939636708, -4.611848100894, 0.633229849696]], [['fixed-length', 8504, 40, 0.004703668862, 0.995296331138], ['literal-only', 8464, 0, 0.0, 1.0], ['stored', 8544, 80, 0.00936329588, 0.99063670412], ['bytes8', 8504, 40, 0.004703668862, 0.995296331138]], [True, 1063, 6954, 6954, 0], [['brotli', 11085.0, -2621.0, 0.763554352729, 2621.0], ['deflate', 7977.0, 487.0, 1.061050520246, -487.0], ['lzss', 8198.0, 266.0, 1.032446938278, -266.0], ['lzw', 8451.0, 13.0, 1.001538279494, -13.0], ['lz77', 8198.0, 266.0, 1.032446938278, -266.0], ['adaptive-huffman', 9051.0, -587.0, 0.935145287814, 587.0], ['elias-delta', 9832.0, -1368.0, 0.860862489829, 1368.0], ['elias-gamma', 10489.0, -2025.0, 0.806940604443, 2025.0], ['elias-omega', 11008.0, -2544.0, 0.768895348837, 2544.0], ['package-merge', 7606.0, 858.0, 1.112805679727, -858.0], ['golomb', 7701.0, 763.0, 1.099078041813, -763.0], ['huffman', 7606.0, 858.0, 1.112805679727, -858.0], ['shannon-length', 8237.0, 227.0, 1.027558577152, -227.0], ['fixed', 8504.0, -40.0, 0.995296331138, 40.0], ['bytes8', 8504.0, -40.0, 0.995296331138, 40.0], ['arithmetic-ideal', 7576.473636285627, 887.526363714373, 1.117142407711, -887.526363714373], ['arithmetic-terminated', 7578.473636285627, 885.526363714373, 1.116847587814, -885.526363714373], ['tans', 7594.0, 870.0, 1.114564129576, -870.0], ['rans', 7608.0, 856.0, 1.112513144059, -856.0], ['dmc', 11801.153584620093, -3337.153584620093, 0.717218019349, 3337.153584620093], ['repair', 8748.0, -284.0, 0.967535436671, 284.0], ['ctw', 7756.550548993906, 707.449451006094, 1.091206709289, -707.449451006094], ['ppm', 7843.040885569138, 620.959114430862, 1.079173259899, -620.959114430862], ['bwt-mtf', 7236.36542113873, 1227.63457886127, 1.169647952724, -1227.63457886127], ['lz78', 9533.0, -1069.0, 0.887863212, 1069.0]], [19.933333333333, 10.0, 0, 111, 24.185762570387], [3.772727272727, 3.0, 3, 8, 1.063092323957], [21.590909090909, 10.5, 3, 118, 26.261203827058]], [[['W-32', 1063, 207, 8411, 7.912511759172, 1392, 7019, -0.049858889934, 0.993738185255, True, 36, 925, 35], ['W-64', 1063, 207, 8441, 7.940733772342, 1464, 6977, -0.021636876764, 0.997282608696, True, 42, 907, 41], ['W-256', 1063, 207, 8424, 7.924741298213, 1526, 6898, -0.037629350894, 0.995274102079, True, 48, 885, 47], ['Lmax-8', 1063, 207, 8464, 7.962370649106, 1510, 6954, 0.0, 1.0, True, 45, 897, 44], ['Lmax-16', 1063, 207, 8464, 7.962370649106, 1510, 6954, 0.0, 1.0, True, 45, 897, 44], ['Lmax-32', 1063, 207, 8464, 7.962370649106, 1510, 6954, 0.0, 1.0, True, 45, 897, 44], ['min-match-2', 1063, 207, 8445, 7.944496707432, 1700, 6745, -0.017873941675, 0.997755198488, True, 120, 751, 119], ['min-match-4', 1063, 207, 8375, 7.878645343368, 1244, 7131, -0.083725305738, 0.989484877127, True, 22, 965, 21], ['no-overlap', 1063, 207, 8442, 7.941674506115, 1490, 6952, -0.020696142992, 0.997400756144, True, 46, 896, 45], ['lazy', 1063, 207, 8473, 7.970837253057, 1520, 6953, 0.008466603951, 1.001063327032, True, 45, 896, 44], ['tie-largest-distance', 1063, 207, 8520, 8.015051740357, 1558, 6962, 0.052681091251, 1.006616257089, True, 45, 897, 44], ['no-repeat-offsets', 1063, 207, 8439, 7.938852304798, 1498, 6941, -0.023518344309, 0.9970463138, True, 45, 897, 44], ['ring-2', 1063, 207, 8455, 7.953904045155, 1506, 6949, -0.008466603951, 0.998936672968, True, 45, 897, 44], ['ring-4', 1063, 207, 8468, 7.966133584196, 1514, 6954, 0.003762935089, 1.000472589792, True, 45, 897, 44], ['fse-L-1024', 1063, 207, 8487, 7.98400752587, 1510, 6977, 0.021636876764, 1.002717391304, True, 45, 897, 44], ['fse-L-8192', 1063, 207, 8462, 7.960489181562, 1510, 6952, -0.001881467545, 0.999763705104, True, 45, 897, 44], ['literal-huffman', 1063, 207, 8472, 7.969896519285, 1510, 6962, 0.007525870179, 1.000945179584, True, 45, 897, 44], ['header-entry-width-3', 1063, 207, 8193, 7.707431796802, 1239, 6954, -0.254938852305, 0.967982041588, True, 45, 897, 44], ['header-entry-width-5', 1063, 207, 8735, 8.217309501411, 1781, 6954, 0.254938852305, 1.032017958412, True, 45, 897, 44], ['header-excluded', 1063, 207, 6954, 6.541862652869, 0, 6954, -1.420507996237, 0.821597353497, True, 45, 897, 44], ['max-code-length-10', 1063, 207, 8464, 7.962370649106, 1510, 6954, 0.0, 1.0, True, 45, 897, 44], ['unlimited-huffman', 1063, 207, 8464, 7.962370649106, 1510, 6954, 0.0, 1.0, True, 45, 897, 44], ['reversed', 1063, 207, 8354, 7.858889934149, 1436, 6918, -0.103480714958, 0.987003780718, True, 44, 898, 43], ['hapax-merged', 1063, 170, 8102, 7.621825023518, 1376, 6726, -0.340545625588, 0.957230623819, True, 48, 887, 47], ['hapax-removed', 1025, 169, 7818, 7.627317073171, 1312, 6506, -0.335053575936, 0.957920374383, True, 45, 857, 44], ['dis-merged', 1063, 170, 8102, 7.621825023518, 1376, 6726, -0.340545625588, 0.957230623819, True, 48, 887, 47], ['cap-2-overflow', 1063, 208, 5789, 5.44590780809, 1660, 4129, -2.516462841016, 0.68395557656, True, 98, 470, 97], ['cap-3-overflow', 1063, 208, 6741, 6.34148635936, 1664, 5077, -1.620884289746, 0.79643194707, True, 98, 619, 97], ['cap-5-overflow', 1063, 208, 7692, 7.236124176858, 1650, 6042, -0.726246472248, 0.908790170132, True, 77, 791, 76], ['first-half', 531, 141, 4259, 8.020715630885, 1010, 3249, 0.058344981779, 1.007327589276, True, 24, 449, 23], ['second-half', 532, 138, 4123, 7.75, 926, 3197, -0.212370649106, 0.973328213611, True, 21, 451, 20], ['even-positions', 532, 168, 4510, 8.477443609023, 916, 3594, 0.515072959916, 1.064688392768, True, 10, 502, 9], ['odd-positions', 531, 170, 4339, 8.171374764595, 994, 3345, 0.209004115489, 1.02624898095, True, 16, 458, 15]], [['N-half', 15.924741298213, 7.962370649106, 2.0], ['N-double', 3.981185324553, -3.981185324553, 0.5], ['V=V1-header-literal-entries', 7788.0, -676.0, 0.920132325142], ['V=V-V1-header-literal-entries', 8312.0, -152.0, 0.982041587902]]], [['drop-one-hapax-type', 1062, 206, 8454, 7.960451977401, 1506, 6948, -0.001918671705, 0.999759032606, True, 45, 896, 44], ['duplicate-hapax-occurrences', 1101, 207, 8802, 7.994550408719, 1496, 7306, 0.032179759613, 1.004041479734, True, 45, 935, 44]], [10.428033866416, 7.504233301976, 7.712135465663, 7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -1.044828874689, -0.685422305077, -0.89259046883, -0.688928484938, -0.729315136189, -0.83492602419, -0.74656906389, -1.031999260135, -0.683248349476, -0.964550210754, -0.781482400112, -0.861501216015, -0.958420287643, -0.688573404167, -0.69513525353, -0.70452941842, -0.663665909018, -0.658245721173, -0.654338277092, -0.656692890468, -1.339719268, 0.868779171338, 0.913917307385, 0.887898904966, 0.913476963671, 0.908404774366, 0.895141025081, 0.906237840865, 0.870390452088, 0.914190336071, 0.878861427926, 0.90185304923, 0.891803427148, 0.879631289489, 0.913521558527, 0.912697451028, 0.911517630933, 0.916649709205, 0.917330434593, 0.917821173376, 0.917525455746, 0.831743669437, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -25.432075464536, -16.683795988095, -21.726455606384, -16.769139562506, -17.75218701389, -20.322851108826, -18.172163147757, -25.119791095849, -16.630879951582, -23.478020509837, -19.021985183707, -20.96971520335, -23.328812662582, -16.760496576863, -16.920217897979, -17.148880328919, -16.154225720846, -16.022293468926, -15.927182762128, -15.984496171553, -32.60997312616, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -24.359161317446, -25.262819854031, -4.444909200795, -6.403552347346, -21.125076834934, -34.735014975982, -13.696101696536, 118.006588338675, 3.824008591507, -14.409161317446, -14.409161317446, -219.849048986693, -243.060184910882, -249.214429426571, 0.902332531857, 0.898709334811, 0.982178244066, 0.974325111742, 0.915299515369, 0.860730797568, 0.945085811507, 1.473144561793, 1.015332269959, 0.942226816203, 0.942226816203, 0.118520555438, 0.025456067343, 0.000780772807], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.043360113422, 0.043360113422, 9.657894736842, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.080891619408, 0.124251732829, 8.558333333333, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.076685570258, 0.200937303088, 8.01316872428, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.079960223693, 0.28089752678, 7.35634057971, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.073290800252, 0.354188327032, 7.298039215686, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.038122243226, 0.392310570258, 6.722222222222, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.095266225583, 0.487576795841, 6.399470899471, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.029743620038, 0.517320415879, 6.29375, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.046404379332, 0.563724795211, 6.234391534392, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.019051275992, 0.582776071204, 5.375, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.236222038437, 0.818998109641, 5.261535087719, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.119570541639, -0.007874083276, 0.998895244552, 7.971698113208, 0.009327464101, 1.001171443093, 8450], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.119570541639, -0.007874083276, 0.998895244552, 7.970754716981, 0.008384067875, 1.001052961265, 8449], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.119570541639, -0.007874083276, 0.998895244552, 7.955660377358, -0.006710271748, 0.999157252024, 8433], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.119570541639, -0.007874083276, 0.998895244552, 7.958490566038, -0.003880083069, 0.999512697507, 8436], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.119570541639, -0.007874083276, 0.998895244552, 7.957547169811, -0.004823479295, 0.999394215679, 8435], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.119570541639, -0.007874083276, 0.998895244552, 7.956603773585, -0.005766875521, 0.999275733852, 8434], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 9, 4, 87.9, 0.010385160681, 7.128412745045, 0.000968120129, 1.000135829905, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.121969723319, -0.005474901597, 0.999231856312, 7.932187201528, -0.030183447578, 0.996209238566, 8305], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 1, 58.333333333333, 0.006891934468, 7.127596063263, 0.000151438347, 1.000021247215, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.117256636676, -0.01018798824, 0.998570597349, 7.952561669829, -0.009808979277, 0.998768083061, 8382], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, 2, 55.083333333333, 0.006507955261, 7.127596063263, 0.000151438347, 1.000021247215, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117256636676, -0.01018798824, 0.998570597349, 7.944971537002, -0.017399112104, 0.997814832683, 8374], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8, 3, 54.75, 0.006468572779, 7.127596063263, 0.000151438347, 1.000021247215, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117256636676, -0.01018798824, 0.998570597349, 7.946869070209, -0.015501578898, 0.998053145278, 8376], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 1, 40.333333333333, 0.004765280403, 7.127003605181, -0.000441019735, 0.999938123723, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117339793097, -0.010104831819, 0.998582264423, 7.981078524125, 0.018707875019, 1.002349535816, 8436], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.119570541639, -0.007874083276, 0.998895244552, 7.946226415094, -0.016144234012, 0.997972433748, 8423], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 45.0, 0.005316635161, 7.127231076857, -0.000213548059, 0.999970038623, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117123199541, -0.010321425375, 0.998551875754, 7.962121212121, -0.000249436985, 0.999968673025, 8408], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 2, 22.833333333333, 0.002697700063, 7.126386823606, -0.00105780131, 0.999851587579, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.118506160317, -0.008938464599, 0.998745908938, 7.962228517469, -0.000142131637, 0.999982149583, 8432], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.119570541639, -0.007874083276, 0.998895244552, 7.971698113208, 0.009327464101, 1.001171443093, 8450], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 38.0, 0.004489603025, 7.126730070289, -0.000714554627, 0.999899746029, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117785598969, -0.009659025947, 0.998644812208, 7.944234404537, -0.018136244569, 0.997722255674, 8405], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, 7, 44.083333333333, 0.005208333333, 7.127747316486, 0.00030269157, 1.000042468456, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117563894973, -0.009880729943, 0.99861370653, 8.029439696106, 0.067069047, 1.008423251059, 8455], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 11, 6, 112.6, 0.013303402647, 7.128857367141, 0.001412742225, 1.000198211603, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.129669742183, 0.002225117267, 1.000312190046, 7.956772334294, -0.005598314812, 0.999296903515, 8283], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 9, 5, 79.766666666667, 0.009424228103, 7.12832211318, 0.000877488264, 1.000123114007, 7.987758945386, 0.02538829628, 1.003188534847, 8483, 7.120974321339, -0.006470303577, 0.999092198689, 7.940839694656, -0.02153095445, 0.997295911557, 8322], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 1, 0, 76.0, 0.008979206049, 7.128007058734, 0.000562433818, 1.000078911005, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.118584036956, -0.00886058796, 0.998756835244, 7.964795432921, 0.002424783815, 1.000304530387, 8371], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.954802259887, -0.007568389219, 0.999049480418, 8448, 7.119570541639, -0.007874083276, 0.998895244552, 7.947169811321, -0.015200837786, 0.998090915576, 8424], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.119570541639, -0.007874083276, 0.998895244552, 7.958490566038, -0.003880083069, 0.999512697507, 8436], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 39.0, 0.004607750473, 7.126730070289, -0.000714554627, 0.999899746029, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117785598969, -0.009659025947, 0.998644812208, 7.953686200378, -0.008684448728, 0.998909313682, 8415], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 3, 0, 55.0, 0.006498109641, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.117103515081, -0.010341109835, 0.99854911397, 7.972511848341, 0.010141199235, 1.001273640688, 8411], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 36.0, 0.004253308129, 7.126730070289, -0.000714554627, 0.999899746029, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117785598969, -0.009659025947, 0.998644812208, 7.928166351607, -0.034204297499, 0.99570425706, 8388], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 1, 48.5, 0.005730151229, 7.127231076857, -0.000213548059, 0.999970038623, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117123199541, -0.010321425375, 0.998551875754, 7.950757575758, -0.011613073349, 0.998541505557, 8396], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 4, 1, 76.666666666667, 0.009057971014, 7.12812039595, 0.000675771034, 1.000094812527, 7.969868173258, 0.007497524152, 1.000941619586, 8464, 7.119274698795, -0.008169926121, 0.998853736991, 7.94, -0.022370649106, 0.997190453686, 8337], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, 7, 67.1, 0.007927693762, 7.128224996935, 0.000780372019, 1.000109488331, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.120073884529, -0.007370740387, 0.998965864938, 7.959961868446, -0.00240878066, 0.999697479461, 8350], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 0, 47.0, 0.005552930057, 7.127003605181, -0.000441019735, 0.999938123723, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.117339793097, -0.010104831819, 0.998582264423, 7.937559129612, -0.024811519494, 0.996883902975, 8390], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.119570541639, -0.007874083276, 0.998895244552, 7.955660377358, -0.006710271748, 0.999157252024, 8433], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 9, 3, 80.6, 0.00952268431, 7.128224996935, 0.000780372019, 1.000109488331, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.120073884529, -0.007370740387, 0.998965864938, 7.913250714967, -0.04911993414, 0.993830991258, 8301], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.118506160317, -0.008938464599, 0.998745908938, 7.955618508026, -0.00675214108, 0.999151993624, 8425], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 37.0, 0.004371455577, 7.126730070289, -0.000714554627, 0.999899746029, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.117785598969, -0.009659025947, 0.998644812208, 7.955576559546, -0.00679408956, 0.999146725283, 8417], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 1, 48.0, 0.005671077505, 7.127231076857, -0.000213548059, 0.999970038623, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117123199541, -0.010321425375, 0.998551875754, 7.964015151515, 0.001644502409, 1.00020653427, 8410], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.119570541639, -0.007874083276, 0.998895244552, 7.958490566038, -0.003880083069, 0.999512697507, 8436], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 1, 46.0, 0.005434782609, 7.127231076857, -0.000213548059, 0.999970038623, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117123199541, -0.010321425375, 0.998551875754, 7.964015151515, 0.001644502409, 1.00020653427, 8410], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 30.0, 0.00354442344, 7.126386823606, -0.00105780131, 0.999851587579, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.118506160317, -0.008938464599, 0.998745908938, 7.958451369216, -0.00391927989, 0.999507774749, 8428], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 19.4, 0.002292060491, 7.125925218149, -0.001519406767, 0.99978682307, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.119570541639, -0.007874083276, 0.998895244552, 7.96320754717, 0.000836898064, 1.000105106645, 8441], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 2, 44.666666666667, 0.005277252678, 7.127231076857, -0.000213548059, 0.999970038623, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117123199541, -0.010321425375, 0.998551875754, 7.952651515152, -0.009719133955, 0.998779366801, 8398], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 1, 3, 38.8, 0.004584120983, 7.127231076857, -0.000213548059, 0.999970038623, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117123199541, -0.010321425375, 0.998551875754, 7.967803030303, 0.005432381197, 1.000682256759, 8414], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 4, 36.2, 0.004276937618, 7.127231076857, -0.000213548059, 0.999970038623, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117123199541, -0.010321425375, 0.998551875754, 7.974431818182, 0.012061169076, 1.001514771116, 8421], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 5, 36.75, 0.004341918715, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.968926553672, 0.006555904566, 1.000823360888, 8463, 7.117103515081, -0.010341109835, 0.99854911397, 8.020853080569, 0.058482431462, 1.007344851683, 8462], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 23.6, 0.002788279773, 7.126386823606, -0.00105780131, 0.999851587579, 7.96516007533, 0.002789426223, 1.000350326096, 8459, 7.118506160317, -0.008938464599, 0.998745908938, 7.966005665722, 0.003635016616, 1.000456524417, 8436], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 1, 29.333333333333, 0.003465658475, 7.126386823606, -0.00105780131, 0.999851587579, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.118506160317, -0.008938464599, 0.998745908938, 7.955618508026, -0.00675214108, 0.999151993624, 8425], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 31.0, 0.003662570888, 7.126386823606, -0.00105780131, 0.999851587579, 7.952919020716, -0.009451628391, 0.998812963022, 8446, 7.118506160317, -0.008938464599, 0.998745908938, 7.940509915014, -0.021860734092, 0.997254494289, 8409], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7, 5, 70.166666666667, 0.008290012602, 7.128224996935, 0.000780372019, 1.000109488331, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.120073884529, -0.007370740387, 0.998965864938, 7.954242135367, -0.008128513739, 0.998979133967, 8344], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.953860640301, -0.008510008805, 0.99893122172, 8447, 7.118506160317, -0.008938464599, 0.998745908938, 7.943342776204, -0.019027872902, 0.997610275414, 8412], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 49.0, 0.005789224953, 7.127231076857, -0.000213548059, 0.999970038623, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117123199541, -0.010321425375, 0.998551875754, 7.955492424242, -0.006878224864, 0.999136158668, 8401], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.119570541639, -0.007874083276, 0.998895244552, 7.944339622642, -0.018031026465, 0.997735470093, 8421], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 21.666666666667, 0.002559861374, 7.125925218149, -0.001519406767, 0.99978682307, 7.949152542373, -0.013218106733, 0.99833992823, 8442, 7.119570541639, -0.007874083276, 0.998895244552, 7.925471698113, -0.036898950993, 0.995365833541, 8401], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.950094161959, -0.012276487148, 0.998458186928, 8443, 7.119570541639, -0.007874083276, 0.998895244552, 7.944339622642, -0.018031026465, 0.997735470093, 8421], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.118506160317, -0.008938464599, 0.998745908938, 7.943342776204, -0.019027872902, 0.997610275414, 8412], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 26.0, 0.003071833648, 7.125925218149, -0.001519406767, 0.99978682307, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.119570541639, -0.007874083276, 0.998895244552, 7.955660377358, -0.006710271748, 0.999157252024, 8433], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.118506160317, -0.008938464599, 0.998745908938, 7.945231350331, -0.017139298776, 0.997847462831, 8414], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 9, 5, 101.333333333333, 0.011972274732, 7.128724701803, 0.001280076887, 1.000179598293, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.126800514539, -0.000644110377, 0.99990962955, 8.002876318313, 0.040505669206, 1.005087136858, 8347], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 4, 0, 56.0, 0.006616257089, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.117103515081, -0.010341109835, 0.99854911397, 7.938388625592, -0.023982023514, 0.996988079986, 8375], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.119570541639, -0.007874083276, 0.998895244552, 7.957547169811, -0.004823479295, 0.999394215679, 8435], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, 5, 55.166666666667, 0.006517800882, 7.127747316486, 0.00030269157, 1.000042468456, 7.977401129944, 0.015030480837, 1.001887689169, 8472, 7.117563894973, -0.009880729943, 0.99861370653, 7.948717948718, -0.013652700388, 0.998285347293, 8370], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 2, 22.083333333333, 0.002609089477, 7.126386823606, -0.00105780131, 0.999851587579, 7.983992467043, 0.021621817937, 1.002715500055, 8479, 7.118506160317, -0.008938464599, 0.998745908938, 7.963172804533, 0.000802155426, 1.000100743291, 8433], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 3, 4, 75.333333333333, 0.008900441084, 7.12812039595, 0.000675771034, 1.000094812527, 7.949152542373, -0.013218106733, 0.99833992823, 8442, 7.119274698795, -0.008169926121, 0.998853736991, 7.940952380952, -0.021418268154, 0.997310063912, 8338], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 10, 1, 146.333333333333, 0.017288909893, 7.129240306227, 0.001795681311, 1.000251939006, 7.967984934087, 0.00561428498, 1.00070510219, 8462, 7.141710869809, 0.014266244893, 1.002001593228, 8.040618955513, 0.078248306406, 1.009827262489, 8314], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 1, 33.666666666667, 0.00397763075, 7.126730070289, -0.000714554627, 0.999899746029, 7.951035781544, -0.011334867562, 0.998576445626, 8444, 7.117785598969, -0.009659025947, 0.998644812208, 7.949905482042, -0.012465167065, 0.998434490479, 8411], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 39.0, 0.004607750473, 7.126730070289, -0.000714554627, 0.999899746029, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.117785598969, -0.009659025947, 0.998644812208, 7.93572778828, -0.026642860827, 0.996653903467, 8396], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 43.0, 0.005080340265, 7.127003605181, -0.000441019735, 0.999938123723, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117339793097, -0.010104831819, 0.998582264423, 7.956480605487, -0.005890043619, 0.99926026508, 8410], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 0, 38.0, 0.004489603025, 7.126730070289, -0.000714554627, 0.999899746029, 7.950094161959, -0.012276487148, 0.998458186928, 8443, 7.117785598969, -0.009659025947, 0.998644812208, 7.95652173913, -0.005848909976, 0.999265431084, 8418], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 23.333333333333, 0.002756773787, 7.126386823606, -0.00105780131, 0.999851587579, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.118506160317, -0.008938464599, 0.998745908938, 7.968838526912, 0.006467877806, 1.000812305542, 8439], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 1, 54.666666666667, 0.006458727158, 7.127596063263, 0.000151438347, 1.000021247215, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.117256636676, -0.01018798824, 0.998570597349, 7.947817836812, -0.014552812294, 0.998172301575, 8377], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 1, 26.6, 0.003142722117, 7.126386823606, -0.00105780131, 0.999851587579, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.118506160317, -0.008938464599, 0.998745908938, 7.961284230406, -0.0010864187, 0.999863555874, 8431], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 1, 52.0, 0.006143667297, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117103515081, -0.010341109835, 0.99854911397, 7.952606635071, -0.009764014035, 0.998773730279, 8390], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 8, 0, 78.0, 0.009215500945, 7.128007058734, 0.000562433818, 1.000078911005, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.118584036956, -0.00886058796, 0.998756835244, 7.963843958135, 0.001473309029, 1.000185033967, 8370], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 32.5, 0.00383979206, 7.127231076857, -0.000213548059, 0.999970038623, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117123199541, -0.010321425375, 0.998551875754, 7.971590909091, 0.009220259985, 1.001157979249, 8418], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 2, 30.666666666667, 0.003623188406, 7.126730070289, -0.000714554627, 0.999899746029, 7.983050847458, 0.020680198351, 1.002597241357, 8478, 7.117785598969, -0.009659025947, 0.998644812208, 7.961247637051, -0.001123012055, 0.999858960088, 8423], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 44.0, 0.005198487713, 7.127003605181, -0.000441019735, 0.999938123723, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117339793097, -0.010104831819, 0.998582264423, 7.9545884579, -0.007782191207, 0.999022628869, 8408], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 0, 49.0, 0.005789224953, 7.127231076857, -0.000213548059, 0.999970038623, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117123199541, -0.010321425375, 0.998551875754, 7.933712121212, -0.028658527894, 0.996400754354, 8378], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 0, 49.0, 0.005789224953, 7.127231076857, -0.000213548059, 0.999970038623, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117123199541, -0.010321425375, 0.998551875754, 7.936553030303, -0.025817618803, 0.996757546221, 8381], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.119570541639, -0.007874083276, 0.998895244552, 7.955660377358, -0.006710271748, 0.999157252024, 8433], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.119570541639, -0.007874083276, 0.998895244552, 7.944339622642, -0.018031026465, 0.997735470093, 8421], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 1, 40.333333333333, 0.004765280403, 7.127003605181, -0.000441019735, 0.999938123723, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.117339793097, -0.010104831819, 0.998582264423, 7.945127719962, -0.017242929144, 0.997834447817, 8398], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 1, 36.333333333333, 0.004292690611, 7.126730070289, -0.000714554627, 0.999899746029, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117785598969, -0.009659025947, 0.998644812208, 7.955576559546, -0.00679408956, 0.999146725283, 8417], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 2, 54.6, 0.006450850662, 7.127596063263, 0.000151438347, 1.000021247215, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117256636676, -0.01018798824, 0.998570597349, 7.944022770398, -0.018347878708, 0.997695676386, 8373], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 8, 7, 55.083333333333, 0.006507955261, 7.128007058734, 0.000562433818, 1.000078911005, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.118584036956, -0.00886058796, 0.998756835244, 8.029495718363, 0.067125069257, 1.008430286935, 8439], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.119570541639, -0.007874083276, 0.998895244552, 7.958490566038, -0.003880083069, 0.999512697507, 8436], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 7, 5, 99.316666666667, 0.011734010712, 7.12865317034, 0.001208545425, 1.000169562233, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.125474049226, -0.001970575689, 0.999723522834, 7.933908045977, -0.028462603129, 0.996425360689, 8283], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.119570541639, -0.007874083276, 0.998895244552, 7.960377358491, -0.001993290616, 0.999749661162, 8438], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 1, 0, 37.0, 0.004371455577, 7.126730070289, -0.000714554627, 0.999899746029, 7.950094161959, -0.012276487148, 0.998458186928, 8443, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.019081424154, 0.997603549873, 8404], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 20.0, 0.00236294896, 7.125925218149, -0.001519406767, 0.99978682307, 7.952919020716, -0.009451628391, 0.998812963022, 8446, 7.119570541639, -0.007874083276, 0.998895244552, 7.960377358491, -0.001993290616, 0.999749661162, 8438], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.118506160317, -0.008938464599, 0.998745908938, 7.941454202077, -0.020916447029, 0.997373087997, 8410], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 0, 37.0, 0.004371455577, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.015101345905, 0.998103410834, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.944234404537, -0.018136244569, 0.997722255674, 8405], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 4, 3, 167.333333333333, 0.019770006301, 7.129499871151, 0.002055246235, 1.000288356675, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.154141406987, 0.026696782071, 1.003745631636, 8.008754863813, 0.046384214707, 1.005825427721, 8233], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 2, 30.666666666667, 0.003623188406, 7.126730070289, -0.000714554627, 0.999899746029, 7.935028248588, -0.027342400519, 0.996566047761, 8427, 7.117785598969, -0.009659025947, 0.998644812208, 7.931947069943, -0.030423579163, 0.996179080263, 8392], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 1, 49.4, 0.005836483932, 7.127231076857, -0.000213548059, 0.999970038623, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117123199541, -0.010321425375, 0.998551875754, 7.950757575758, -0.011613073349, 0.998541505557, 8396], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.119570541639, -0.007874083276, 0.998895244552, 7.959433962264, -0.002936686842, 0.999631179334, 8437], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 5, 2, 65.666666666667, 0.007758349086, 7.127883390799, 0.000438765883, 1.000061560055, 7.949152542373, -0.013218106733, 0.99833992823, 8442, 7.118010407565, -0.009434217351, 0.998676353469, 7.961977186312, -0.000393462795, 0.999950584718, 8376], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 0, 49.0, 0.005789224953, 7.127231076857, -0.000213548059, 0.999970038623, 7.971751412429, 0.009380763323, 1.001178136982, 8466, 7.117123199541, -0.010321425375, 0.998551875754, 7.954545454545, -0.007825194561, 0.999017228046, 8400], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 3, 1, 52.0, 0.006143667297, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117103515081, -0.010341109835, 0.99854911397, 7.978199052133, 0.015828403026, 1.001987900805, 8417], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 39.5, 0.004666824197, 7.127231076857, -0.000213548059, 0.999970038623, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.117123199541, -0.010321425375, 0.998551875754, 7.941287878788, -0.021082770318, 0.997352199333, 8386], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 2, 43.566666666667, 0.005147290485, 7.127231076857, -0.000213548059, 0.999970038623, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.117123199541, -0.010321425375, 0.998551875754, 7.920454545455, -0.041916103652, 0.99473572564, 8364], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 2, 56.333333333333, 0.006655639572, 7.127596063263, 0.000151438347, 1.000021247215, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117256636676, -0.01018798824, 0.998570597349, 7.931688804554, -0.030681844552, 0.996146644523, 8360], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.95856873823, -0.003801910877, 0.99952251521, 8452, 7.118506160317, -0.008938464599, 0.998745908938, 7.954674220963, -0.007696428143, 0.999033399915, 8424], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 39.0, 0.004607750473, 7.126730070289, -0.000714554627, 0.999899746029, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.117785598969, -0.009659025947, 0.998644812208, 7.965973534972, 0.003602885865, 1.000452489092, 8428], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 38.0, 0.004489603025, 7.126730070289, -0.000714554627, 0.999899746029, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.117785598969, -0.009659025947, 0.998644812208, 7.96786389414, 0.005493245034, 1.000689900694, 8430], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 38.0, 0.004489603025, 7.126730070289, -0.000714554627, 0.999899746029, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.117785598969, -0.009659025947, 0.998644812208, 7.930056710775, -0.032313938331, 0.995941668662, 8390], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 31.0, 0.003662570888, 7.126386823606, -0.00105780131, 0.999851587579, 7.95856873823, -0.003801910877, 0.99952251521, 8452, 7.118506160317, -0.008938464599, 0.998745908938, 7.957507082153, -0.004863566953, 0.999389181041, 8427], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, -0.004743530462, 0.999404256512, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.942398489141, -0.019972159966, 0.997491681706, 8411], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 9, 3, 79.0, 0.009333648393, 7.128224996935, 0.000780372019, 1.000109488331, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.120073884529, -0.007370740387, 0.998965864938, 7.945662535748, -0.016708113358, 0.997901615725, 8335], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 29.0, 0.003426275992, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, -0.004743530462, 0.999404256512, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.955618508026, -0.00675214108, 0.999151993624, 8425], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 2, 4, 80.0, 0.009451795841, 7.128224996935, 0.000780372019, 1.000109488331, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.120073884529, -0.007370740387, 0.998965864938, 7.935176358437, -0.02719429067, 0.996584648986, 8324], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002835538752, 7.125925218149, -0.001519406767, 0.99978682307, 7.957627118644, -0.004743530462, 0.999404256512, 8451, 7.119570541639, -0.007874083276, 0.998895244552, 7.957547169811, -0.004823479295, 0.999394215679, 8435], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 31.0, 0.003662570888, 7.126386823606, -0.00105780131, 0.999851587579, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.118506160317, -0.008938464599, 0.998745908938, 7.944287063267, -0.018083585839, 0.997728869123, 8413], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 36.0, 0.004253308129, 7.126730070289, -0.000714554627, 0.999899746029, 7.95856873823, -0.003801910877, 0.99952251521, 8452, 7.117785598969, -0.009659025947, 0.998644812208, 7.942344045369, -0.020026603738, 0.997484844072, 8403], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 43.0, 0.005080340265, 7.127003605181, -0.000441019735, 0.999938123723, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.117339793097, -0.010104831819, 0.998582264423, 7.9394512772, -0.022919371907, 0.997121539185, 8392], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 37.0, 0.004371455577, 7.126730070289, -0.000714554627, 0.999899746029, 7.95856873823, -0.003801910877, 0.99952251521, 8452, 7.117785598969, -0.009659025947, 0.998644812208, 7.9404536862, -0.021916962906, 0.997247432471, 8401], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.118506160317, -0.008938464599, 0.998745908938, 7.945231350331, -0.017139298776, 0.997847462831, 8414], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 29.0, 0.003426275992, 7.126386823606, -0.00105780131, 0.999851587579, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.118506160317, -0.008938464599, 0.998745908938, 7.970727101039, 0.008356451932, 1.001049492959, 8441], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 13, 4, 127.5, 0.015063799622, 7.129089192184, 0.001644567268, 1.000230737291, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.136196183528, 0.008751558613, 1.00122786764, 7.960462873674, -0.001907775432, 0.999760401077, 8255], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 1, 45.6, 0.005387523629, 7.127231076857, -0.000213548059, 0.999970038623, 7.960451977401, -0.001918671705, 0.999759032606, 8454, 7.117123199541, -0.010321425375, 0.998551875754, 7.963068181818, 0.000697532712, 1.000087603648, 8409], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 1, 46.6, 0.005505671078, 7.127231076857, -0.000213548059, 0.999970038623, 7.959510357815, -0.002860291291, 0.999640773908, 8453, 7.117123199541, -0.010321425375, 0.998551875754, 7.892045454545, -0.070325194561, 0.991167806969, 8334], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 12, 2, 123.0, 0.014532136106, 7.128978219586, 0.00153359467, 1.000215167532, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.132808162422, 0.005363537506, 1.000752519001, 7.992300288739, 0.029929639633, 1.003758885507, 8304], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 6, 0, 62.0, 0.007325141777, 7.127747316486, 0.00030269157, 1.000042468456, 7.962335216573, -3.5432534e-05, 0.999995550002, 8456, 7.117563894973, -0.009880729943, 0.99861370653, 7.936372269706, -0.025998379401, 0.996734844364, 8357], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 43.0, 0.005080340265, 7.127003605181, -0.000441019735, 0.999938123723, 7.961393596987, -0.000977052119, 0.999877291304, 8455, 7.117339793097, -0.010104831819, 0.998582264423, 7.938505203406, -0.0238654457, 0.99700272108, 8391], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 13, 8, 150.683333333333, 0.017802851292, 7.129332450024, 0.001887825108, 1.000264867033, 7.955743879473, -0.006626769634, 0.999167739116, 8449, 7.145656044028, 0.018211419112, 1.002555111975, 8.038759689922, 0.076389040816, 1.009593755953, 8296], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 26.0, 0.003071833648, 7.125925218149, -0.001519406767, 0.99978682307, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.119570541639, -0.007874083276, 0.998895244552, 7.959433962264, -0.002936686842, 0.999631179334, 8437], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 28.0, 0.003308128544, 7.126386823606, -0.00105780131, 0.999851587579, 7.963276836158, 0.000906187052, 1.0001138087, 8457, 7.118506160317, -0.008938464599, 0.998745908938, 7.965061378659, 0.002690729553, 1.000337930708, 8435], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 5, 5, 22.0, 0.002599243856, 7.127003605181, -0.000441019735, 0.999938123723, 7.991525423729, 0.029154774623, 1.003661569639, 8487, 7.117339793097, -0.010104831819, 0.998582264423, 8.039735099338, 0.077364450231, 1.009716258341, 8498], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 25.0, 0.0029536862, 7.125925218149, -0.001519406767, 0.99978682307, 7.964218455744, 0.001847806638, 1.000232067398, 8458, 7.119570541639, -0.007874083276, 0.998895244552, 7.947169811321, -0.015200837786, 0.998090915576, 8424], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.96516007533, 0.002789426223, 1.000350326096, 8459, 7.118506160317, -0.008938464599, 0.998745908938, 7.971671388102, 0.009300738996, 1.001168086667, 8442], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 1, 46.0, 0.005434782609, 7.127231076857, -0.000213548059, 0.999970038623, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.117123199541, -0.010321425375, 0.998551875754, 7.931818181818, -0.030552467288, 0.996162893109, 8376], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 0, 59.0, 0.006970699433, 7.127596063263, 0.000151438347, 1.000021247215, 7.967043314501, 0.004672665395, 1.000586843492, 8461, 7.117256636676, -0.01018798824, 0.998570597349, 7.897533206831, -0.064837442275, 0.991857017824, 8324], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 0, 32.0, 0.003780718336, 7.126386823606, -0.00105780131, 0.999851587579, 7.966101694915, 0.003731045809, 1.000468584794, 8460, 7.118506160317, -0.008938464599, 0.998745908938, 7.958451369216, -0.00391927989, 0.999507774749, 8428]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.006413602412, -0.00679408956, -0.070325194561, 0.078248306406], [0.001001078948, 0.000906187052, -0.027342400519, 0.029154774623]])
        self.assertEqual(self.bands, [[], ['DataError', 'Path', 'SeedTriage', 'TORQUE_COLUMNS', '_write_fixture', 'append', 'bad', 'burst', 'burst_rows', 'c', 'checks', 'closure', 'dict', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final_outside_box', 'frozen', 'get', 'i', 'isinstance', 'isolated', 'len', 'missed', 'missed_pick', 'missing_events', 'name', 'outcome', 'path', 'pose', 'previous', 'print', 'range', 'raw', 'row', 'row_number', 'rows', 'saturation_max_run', 'saturation_runs', 'seed', 'self', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'taus', 'times', 'torque_cap', 'unsorted', 'value', 'verified'], ['DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Thresholds', '_parse_finite', 'anomalies', 'beside_script', 'bool', 'check', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'cubes', 'detail', 'directory', 'entry', 'final', 'frozen_rows', 'join', 'json', 'lengths', 'lines', 'max', 'max_saturation_pct', 'missing', 'ok', 'part', 'payload', 'positive', 'reader', 'result', 'results', 'saturated', 'saturation_pct', 'seeds', 'self_test', 'str', 'triage_seed', 'warn_only'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', '_runs', 'args', 'closure_fail_mm', 'closure_warn_mm', 'column', 'current', 'deltas', 'help', 'key', 'list', 'main', 'saturated_rows', 'saturation_bursts', 'stale_rows', 'sum', 'tuple', 'v'], ['Sequence', 'add_argument', 'breach', 'd', 'default', 'float', 'int', 'parser', 'r', 'results_dir', 'thresholds', 'triage', 'type'], []])
        self.assertEqual(self.band_counts, [0, 54, 43, 19, 13, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 4, 3, 0.046384214707, 0.001847806638], ['triage', 31, 5.099729571144, 13, 8, 0.076389040816, -0.006626769634], ['int', 29, 5.195944886404, 10, 1, 0.078248306406, 0.00561428498], ['str', 26, 5.35348616339, 13, 4, -0.001907775432, 0.001847806638], ['thresholds', 24, 5.46896338081, 12, 2, 0.029929639633, -3.5432534e-05], ['anomalies', 22, 5.594494262894, 11, 6, -0.005598314812, 0.00561428498], ['float', 20, 5.731997786644, 9, 5, 0.040505669206, 0.001847806638], ['path', 19, 5.805998368088, 7, 5, -0.028462603129, 0.000906187052], ['DataError', 16, 6.053925881531, 9, 4, -0.030183447578, 0.00561428498], ['append', 15, 6.147035285923, 9, 5, -0.02153095445, 0.02538829628]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 2, 0, 0.009327464101, 0.004672665395], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 2, 0, 0.008384067875, 0.00561428498], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 2, 0, -0.006710271748, 0.004672665395], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 2, 0, -0.003880083069, 0.003731045809], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 2, 0, -0.004823479295, 0.003731045809], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 2, 0, -0.005766875521, 0.00561428498], ['TORQUE_COLUMNS', 3, 8.46896338081, 2, 0, -0.016144234012, 0.00561428498], ['_runs', 3, 8.46896338081, 2, 0, 0.009327464101, 0.004672665395], ['bad', 3, 8.46896338081, 2, 0, -0.015200837786, -0.007568389219], ['beside_script', 3, 8.46896338081, 1, 0, -0.003880083069, 0.004672665395]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-zstd" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

