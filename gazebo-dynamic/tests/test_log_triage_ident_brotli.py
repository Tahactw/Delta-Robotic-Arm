"""Identifier-brotli parity for log_triage.py (Issue #6951, static, no sim).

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
Primary BROTLI model: greedy LZ77 parse, window W=128 previous
positions, Lmax=24, min-match 2, overlapping matches allowed
(source start < current position; match may extend into current
positions), longest match, tie-break smallest distance. Parse
grouped into insert-and-copy commands: maximal literal run
(insert I>=0) + one copy (L 2..24, D 1..128), except a final
insert-only command if literals remain (I>=1,L=0,no distance),
then one EOB command symbol. Literal context: 0 if first literal
overall; else from immediately preceding identifier in x
(literal or copied): 1 if starts '_', 2 if first char uppercase,
3 otherwise. Four literal Huffman trees over sorted distinct
identifiers (V entries each), frequencies per context. Command
alphabet exact (I,L) pairs present sorted plus EOB. Distance
alphabet short S0..S3 for last-4 distinct distances ring
(most-recent first; after each copy insert D at front, remove
later duplicates, truncate 4; D in ring before coding uses short
symbol, else explicit exact D 1..128): 132 entries. Length-
limited Huffman max 15 per alphabet (4 literal, command,
distance) by deterministic package-merge (symbol items sorted
weight then alphabet order, consecutive-pair packaging level by
level, merge sort (weight,kind,key) kind symbol=0 package=1 key
alphabet index / package creation seq, first 2M-2 items of Q_1
for M used symbols, recursive counts = lengths; zero-frequency
length 0 excluded; single used symbol length 1; empty alphabet
no codes). Header = 6 window + 2 context mode + 4 bits per
code-length entry for 4V literal + command-alphabet-size command
+ 132 distance entries + 10 bits per command-alphabet symbol
definition excluding EOB. Payload = literal code lengths under
context trees + command code lengths incl EOB + distance code
lengths. B_brotli = header + payload.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_brotli,
B_brotli/N,redundancy B_brotli/N-H_bits,ratio,efficiency
H_bits/(B_brotli/N),excess B_brotli-N*H_bits,header,payload,
header share,payload share,payload/N,command count excl EOB,
insert literal count,copy count,copy-command share,final
insert-only count,covered by inserts,covered by copies,covered
insert share,covered copy share,insert-length distribution
[I,count,share of commands],copy-length distribution, distance
distribution,short/explicit distance [[label,count,share of
copies]],ring summary [final ring,distinct distances,max ring
size,short hits by ring index,explicit distinct distances],
context distribution [[ctx,literal count,share of literals]],
per-context literal code-length distributions [length,entry
count,share of entries,Kraft contribution],per-context Kraft,
per-context weighted mean code length,command code-length
distribution,distance code-length distribution,Kraft command,
Kraft distance,mean command code length weighted by frequency,
mean distance,literal top/bottom-10 per context [id,context
count,share of context literals,code length],command symbol
table [I,L,frequency,code length],distance symbol table used
[kind S/D,value,frequency,code length],first10,last10 commands
[index,start position,I,L,D or 0,context list of literals,
command charge,distance charge,literal charge,total charge,
cumulative payload bits],prefix,savings,decode,comparisons,
insert-length stats,copy-length stats,distance stats] with stats
[mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,commands fully within first k positions (command
end<=k; crossing command counted in first prefix >= its end),
payload bits,payload/k,(header+payload)/k, successive diff/ratio
of payload, of payload/k, of (header+payload)/k] (first
diffs/ratios 0.0; header charged once, labelled separately).
savings [[label,total,saving total-B_brotli,saving/total,
B_brotli/total]] vs fixed-length N*ceil(log2 V), literal-only
(no copies, same contexts/header rule), stored 6+32+8N, 8N.
decode [ok,covered,payload consumed,payload,trailing]: Huffman-
decoding payload with canonical codes (length,alphabet order)
yields commands plus EOB; expanding inserts in context order
(context from preceding output identifier, first literal 0) and
copies D back overlapping one symbol at a time, short symbols
resolved through the ring, equals original, covered==N,
consumed==payload, no trailing, pinned True.
comparisons [[label,total,B_brotli-total,B_brotli/total,
total-B_brotli]] vs DEFLATE (W=64,Lmax=16,min-match 2,dynamic
Huffman as previously pinned), LZSS, LZW, LZ77,
adaptive-Huffman, Elias delta/gamma/omega, package-merge L=10,
Golomb m* (1..64), static Huffman, Shannon-length, fixed, 8N,
arithmetic ideal/+2, tANS L=4096, rANS M=4096, DMC, Re-Pair,
CTW D=2, PPM K=2 PPM-C, BWT-MTF, LZ78 as previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,delta vs
primary B_brotli/N,ratio,decode ok,command count,insert literal
count,copy count]: W 32/64/256 (distance alphabet 4+W, header
distance entries 4+W); Lmax 8/16/32; min-match 3/4; no-overlap
(source must end before current position, length capped at
distance); lazy (defer to literal if current match >=min-match
and next-position match >=min-match and longer by >=1 -- labelled
rule); tie-break largest distance; single literal context (all
0, header literal entries V); two contexts (0 first, else 1 if
prev starts '_' or uppercase else 2, header 3V -- labelled rule);
eight contexts (primary base 0..3 combined with 0-based position
parity ctx=2*base+parity, header 8V); no short distance codes
(explicit only, alphabet W, header distance entries W); ring
size 2/8 (alphabet ring+W); header entry width 3/5; header
excluded; max code length 10; unlimited Huffman (package-merge
cap 64, labelled); reversed; hapax-merged; hapax-removed;
dis-merged (f_i<2 merged, literally); cap k=2,3,5 overflow
symbol; first-half, second-half, even positions, odd positions.
N/V rows: B_brotli denominator N/2,2N [label,value,delta,ratio];
header literal entries 4V replaced 4V_1 / 4(V-V_1): recomputed
total payload+8+4*((4Vx)+command alphabet+132)+10*(command
alphabet-1) [label,total,delta vs B_brotli,ratio].
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [DEFLATE bits/token,LZSS,LZW,LZ77,adaptive-Huffman,
Elias delta/gamma/omega,package-merge L=10,Golomb,m*,tANS,E,
rANS,E,DMC,states,Re-Pair B_rep/N,G/N,CTW D=2,PPM K=2 PPM-C,
escapes/token,BWT-MTF,R/M,LZ78,normalized complexity,Huffman
L_huff,redundancy,Shannon expected,fixed bits,arithmetic
L_ideal/N,(L_ideal+2)/N,adaptive arithmetic alpha=0.5,
simple-good-turing H_sgt,H_full,stupid-backoff,Katz,
Jelinek-Mercer,Kneser-Ney,modified,Witten-Bell H_wb,H_full_wb,
Perks,Laplace,Jeffreys,Wolpert-Wolf,NSB,Miller-Madow,
Panzeri-Treves,Grassberger,Hausser-Strimmer,Chao-Shen,jackknife,
Renyi-2,Basharin sd_b,Var_b,Simpson,Gini-Simpson,Berger-Parker,
Chao1,Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge,Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (as previously defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_brotli/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_brotli/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,BROTLI bits share (each position
attributed its payload charge share: literal charge, or copy
command+distance charge divided by copy length; final
insert-only/EOB command charges and header unattributed,
labelled; allocated bits summed over f_i==k / B_brotli),cum,
mean allocated bits/token in class,mean first-occurrence
position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,commands covering type (command span contains type at
least once),covered occurrences inside copies,allocated BROTLI
bits,share B_brotli,loo H_bits,delta,ratio,B_brotli/N',delta,
ratio,B' loo,lot H_bits,delta,ratio,B_brotli/N',delta,ratio,
B' lot] loo=remove first occurrence full BROTLI rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_brotli/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
commands covering,copy-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-brotli anchors in repo Markdown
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
    # ---- identifier-brotli primary (overrides deflate) ----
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
    prim_br=_brotli_encode(seq)
    B_br=prim_br["B"]; bpt_br=prim_br["bpt"]
    header_br=prim_br["header"]; payload_br=prim_br["payload"]
    B_deflate_tot=_deflate_total(seq); bpt_deflate=div(B_deflate_tot,total)
    B_lzss_tot=_lzss_total(seq); bpt_lzss=div(B_lzss_tot,total)
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim_br["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim_br["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim_br["match_cov"].get(a,0) for a in freq}
    _cmds=prim_br["commands"]; _raw=prim_br["raw_commands"]
    _copies=[c for c in _raw if c["copy"] is not None]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _ilens=[len(c["literals"]) for c in _raw]
    _clens=[c["copy"][0] for c in _copies]
    _cdists=[c["copy"][1] for c in _copies]
    def _dist_rows(vals,denom):
        cnt=collections.Counter(vals)
        return [[v,cnt[v],r(div(cnt[v],denom))] for v in sorted(cnt)]
    insert_dist=_dist_rows(_ilens,len(_raw))
    copy_dist=_dist_rows(_clens,len(_copies))
    dist_dist=_dist_rows(_cdists,len(_copies))
    _short=sum(1 for c in _copies if c["dist_sym"][0]=="S")
    _explicit=len(_copies)-_short
    short_explicit=[["short",_short,r(div(_short,len(_copies)))],
                    ["explicit",_explicit,
                     r(div(_explicit,len(_copies)))]]
    _short_by_idx=collections.Counter(
        c["dist_sym"][1] for c in _copies if c["dist_sym"][0]=="S")
    ring_summary=[list(prim_br["ring"]),len(set(_cdists)),
                  max((len(h) for h in prim_br["ring_hist"]),default=0),
                  [[k,_short_by_idx.get(k,0)] for k in range(4)],
                  len({c["copy"][1] for c in _copies
                       if c["dist_sym"][0]=="D"})]
    context_dist=[[ctx,prim_br["ctx_counts"].get(ctx,0),
                   r(div(prim_br["ctx_counts"].get(ctx,0),
                         prim_br["n_lit"]))]
                  for ctx in range(4)]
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
    ctx_cl_dists=[_cl_dist(prim_br["lit_alpha"],
                           prim_br["lit_lens"][ctx])
                  for ctx in range(4)]
    ctx_kraft=[r(_kraft(prim_br["lit_alpha"],
                         prim_br["lit_lens"][ctx]))
               for ctx in range(4)]
    ctx_mean=[r(_mean_cl(prim_br["lit_alpha"],
                          prim_br["lit_freq"][ctx],
                          prim_br["lit_lens"][ctx]))
              for ctx in range(4)]
    cmd_cl_dist=_cl_dist(prim_br["cmd_alpha"],prim_br["cmd_lens"])
    dist_cl_dist=_cl_dist(prim_br["dist_alpha"],prim_br["dist_lens"])
    kraft_cmd=_kraft(prim_br["cmd_alpha"],prim_br["cmd_lens"])
    kraft_dist=_kraft(prim_br["dist_alpha"],prim_br["dist_lens"])
    mean_cmd=_mean_cl(prim_br["cmd_alpha"],prim_br["cmd_freq"],
                      prim_br["cmd_lens"])
    mean_dist=_mean_cl(prim_br["dist_alpha"],prim_br["dist_freq"],
                       prim_br["dist_lens"])
    lit_top_bot=[]
    for ctx in range(4):
        lf=prim_br["lit_freq"][ctx]
        used={a:c for a,c in lf.items() if c>0}
        top=[[a,used[a],r(div(used[a],sum(used.values()))),
              prim_br["lit_lens"][ctx][a]]
             for a in sorted(used,key=lambda a:(-used[a],a))[:10]]
        bot=[[a,used[a],r(div(used[a],sum(used.values()))),
              prim_br["lit_lens"][ctx][a]]
             for a in sorted(used,key=lambda a:(used[a],a))[:10]]
        lit_top_bot.append([top,bot])
    cmd_table=[[s[1],s[2],prim_br["cmd_freq"][s],
                prim_br["cmd_lens"][s]]
               for s in prim_br["cmd_alpha"] if s[0]=="cmd"]
    dist_table=[[s[0],s[1],prim_br["dist_freq"][s],
                 prim_br["dist_lens"][s]]
                for s in prim_br["dist_alpha"]
                if prim_br["dist_freq"].get(s,0)>0]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[row for row,c in zip(_cmds,_raw)
                 if c["start"]+len(c["literals"])
                 +(c["copy"][0] if c["copy"] else 0)<=k]
        bits=sum(row[9] for row in in_pref)
        cur=[float(bits),div(bits,k),div(header_br+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only_br=_brotli_encode(seq,no_matches=True,
                                collect=False)["B"]
    savings=[[lab,tot,tot-B_br,r(div(tot-B_br,tot)),r(div(B_br,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only_br),
                             ("stored",6+32+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("deflate",float(B_deflate_tot)),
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
    comparisons=[[lab,r(tot),r(B_br-tot),r(div(B_br,tot)),
                  r(tot-B_br)] for lab,tot in comp_totals]
    _cov_ins=prim_br["n_lit"]; _cov_copy=sum(_clens)
    _final_only=1 if _raw and _raw[-1]["copy"] is None else 0
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_br,r(bpt_br),r(bpt_br-Hbits),r(div(bpt_br,Hbits)),
          r(div(Hbits,bpt_br)),r(B_br-total*Hbits),
          header_br,payload_br,r(div(header_br,B_br)),
          r(div(payload_br,B_br)),r(div(payload_br,total)),
          prim_br["n_cmd"],prim_br["n_lit"],prim_br["n_copy"],
          r(div(prim_br["n_copy"],prim_br["n_cmd"])),_final_only,
          _cov_ins,_cov_copy,r(div(_cov_ins,total)),
          r(div(_cov_copy,total)),
          insert_dist,copy_dist,dist_dist,short_explicit,
          ring_summary,context_dist,ctx_cl_dists,ctx_kraft,ctx_mean,
          cmd_cl_dist,dist_cl_dist,r(kraft_cmd),r(kraft_dist),
          r(mean_cmd),r(mean_dist),lit_top_bot,cmd_table,dist_table,
          _cmds[:10],_cmds[-10:] if total else [],
          prefix,savings,
          [prim_br["dec_ok"],prim_br["covered"],
           prim_br["consumed"],payload_br,0],comparisons,
          _stats5(_ilens),_stats5(_clens),_stats5(_cdists)]
    def variant_row_br(label,tokens,**kw):
        vm=_brotli_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_br),r(div(vm["bpt"],bpt_br)),
                vm["dec_ok"],vm["n_cmd"],vm["n_lit"],vm["n_copy"]]
    variants=[]
    for Wx in (32,64,256):
        variants.append(variant_row_br(f"W-{Wx}",seq,W=Wx))
    for Lx in (8,16,32):
        variants.append(variant_row_br(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (3,4):
        variants.append(variant_row_br(f"min-match-{mm}",seq,
                                       min_match=mm))
    variants.append(variant_row_br("no-overlap",seq,overlap=False))
    variants.append(variant_row_br("lazy",seq,lazy=True))
    variants.append(variant_row_br("tie-largest-distance",seq,
                                   tie_largest=True))
    variants.append(variant_row_br("single-context",seq,
                                   ctx_mode="single"))
    variants.append(variant_row_br("two-contexts",seq,
                                   ctx_mode="two"))
    variants.append(variant_row_br("eight-contexts",seq,
                                   ctx_mode="eight"))
    variants.append(variant_row_br("no-short-distance",seq,
                                   ring_size=0))
    for rs in (2,8):
        variants.append(variant_row_br(f"ring-{rs}",seq,ring_size=rs))
    for ew in (3,5):
        variants.append(variant_row_br(f"header-entry-width-{ew}",seq,
                                       entry_width=ew))
    variants.append(variant_row_br("header-excluded",seq,
                                   header_mode="none"))
    variants.append(variant_row_br("max-code-length-10",seq,
                                   max_len=10))
    variants.append(variant_row_br("unlimited-huffman",seq,
                                   max_len=64))
    variants.append(variant_row_br("reversed",list(reversed(seq))))
    variants.append(variant_row_br("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_br("hapax-removed",
                                   [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_br("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_br(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_br("first-half",seq[:half]))
    variants.append(variant_row_br("second-half",seq[half:]))
    variants.append(variant_row_br("even-positions",seq[0::2]))
    variants.append(variant_row_br("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_br,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_br),r(div(val,bpt_br))])
    for lab,Vx in [("V=V1-header-literal-entries",V1),
                   ("V=V-V1-header-literal-entries",n-V1)]:
        tot=(payload_br+8+4*((4*Vx)+len(prim_br["cmd_alpha"])+132)
             +10*(len(prim_br["cmd_alpha"])-1))
        nv_rows.append([lab,r(float(tot)),r(tot-B_br),r(div(tot,B_br))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_br(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_br("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_br("duplicate-hapax-occurrences",dup))
    B_pm=B_br; bpt0=bpt_br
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
    comparators=([r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=brotli_total_fast(tokens)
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


class TestLogTriageIdentBrotli(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 11085, 10.428033866416, 3.3005892415, 1.463081709532, 0.683488826007, 3508.526363714373, 4566, 6519, 0.411907983762, 0.588092016238, 6.1326434619, 120, 751, 119, 0.991666666667, 1, 751, 312, 0.706491063029, 0.293508936971, [[0, 26, 0.216666666667], [1, 15, 0.125], [2, 11, 0.091666666667], [3, 10, 0.083333333333], [4, 9, 0.075], [5, 7, 0.058333333333], [6, 4, 0.033333333333], [7, 5, 0.041666666667], [8, 7, 0.058333333333], [10, 4, 0.033333333333], [11, 2, 0.016666666667], [12, 2, 0.016666666667], [13, 2, 0.016666666667], [14, 4, 0.033333333333], [15, 2, 0.016666666667], [17, 1, 0.008333333333], [19, 1, 0.008333333333], [22, 3, 0.025], [26, 1, 0.008333333333], [32, 1, 0.008333333333], [37, 1, 0.008333333333], [45, 1, 0.008333333333], [58, 1, 0.008333333333]], [[2, 77, 0.647058823529], [3, 23, 0.193277310924], [4, 10, 0.084033613445], [5, 7, 0.058823529412], [6, 1, 0.008403361345], [8, 1, 0.008403361345]], [[1, 4, 0.033613445378], [2, 1, 0.008403361345], [3, 10, 0.084033613445], [4, 14, 0.117647058824], [5, 4, 0.033613445378], [6, 9, 0.075630252101], [7, 3, 0.025210084034], [8, 4, 0.033613445378], [9, 4, 0.033613445378], [10, 2, 0.016806722689], [12, 3, 0.025210084034], [13, 2, 0.016806722689], [14, 2, 0.016806722689], [15, 4, 0.033613445378], [16, 3, 0.025210084034], [17, 2, 0.016806722689], [18, 1, 0.008403361345], [20, 3, 0.025210084034], [21, 2, 0.016806722689], [22, 1, 0.008403361345], [26, 3, 0.025210084034], [28, 1, 0.008403361345], [35, 1, 0.008403361345], [39, 1, 0.008403361345], [40, 4, 0.033613445378], [43, 2, 0.016806722689], [44, 1, 0.008403361345], [47, 1, 0.008403361345], [51, 2, 0.016806722689], [52, 1, 0.008403361345], [53, 1, 0.008403361345], [54, 1, 0.008403361345], [58, 1, 0.008403361345], [60, 1, 0.008403361345], [61, 2, 0.016806722689], [74, 2, 0.016806722689], [79, 1, 0.008403361345], [82, 2, 0.016806722689], [84, 4, 0.033613445378], [90, 1, 0.008403361345], [102, 1, 0.008403361345], [108, 2, 0.016806722689], [109, 2, 0.016806722689], [116, 1, 0.008403361345], [118, 1, 0.008403361345], [122, 1, 0.008403361345]], [['short', 21, 0.176470588235], ['explicit', 98, 0.823529411765]], [[26, 15, 3, 4], 46, 4, [[0, 12], [1, 3], [2, 2], [3, 4]], 46], [[0, 1, 0.001331557923], [1, 9, 0.011984021305], [2, 60, 0.079893475366], [3, 681, 0.906790945406]], [[[0, 206, 0.995169082126, 0.0], [1, 1, 0.004830917874, 0.5]], [[0, 198, 0.95652173913, 0.0], [3, 7, 0.033816425121, 0.875], [4, 2, 0.009661835749, 0.125]], [[0, 159, 0.768115942029, 0.0], [4, 3, 0.014492753623, 0.1875], [5, 7, 0.033816425121, 0.21875], [6, 38, 0.183574879227, 0.59375]], [[0, 12, 0.057971014493, 0.0], [5, 3, 0.014492753623, 0.09375], [6, 8, 0.038647342995, 0.125], [7, 41, 0.19806763285, 0.3203125], [8, 93, 0.449275362319, 0.36328125], [9, 50, 0.24154589372, 0.09765625]]], [0.5, 1.0, 1.0, 1.0], [1.0, 3.222222222222, 5.483333333333, 7.209985315712], [[3, 1, 0.019230769231, 0.125], [4, 4, 0.076923076923, 0.25], [5, 8, 0.153846153846, 0.25], [6, 9, 0.173076923077, 0.140625], [7, 30, 0.576923076923, 0.234375]], [[0, 82, 0.621212121212, 0.0], [3, 1, 0.007575757576, 0.125], [4, 1, 0.007575757576, 0.0625], [5, 14, 0.106060606061, 0.4375], [6, 14, 0.106060606061, 0.21875], [7, 20, 0.151515151515, 0.15625]], 1.0, 1.0, 5.107438016529, 5.310924369748, [[[['DEFAULT_TORQUE_CAP', 1, 1.0, 1]], [['DEFAULT_TORQUE_CAP', 1, 1.0, 1]]], [[['add_argument', 1, 0.111111111111, 4], ['breach', 1, 0.111111111111, 4], ['directory', 1, 0.111111111111, 3], ['exit', 1, 0.111111111111, 3], ['flags', 1, 0.111111111111, 3], ['get', 1, 0.111111111111, 3], ['raw', 1, 0.111111111111, 3], ['results_dir', 1, 0.111111111111, 3], ['saturated', 1, 0.111111111111, 3]], [['add_argument', 1, 0.111111111111, 4], ['breach', 1, 0.111111111111, 4], ['directory', 1, 0.111111111111, 3], ['exit', 1, 0.111111111111, 3], ['flags', 1, 0.111111111111, 3], ['get', 1, 0.111111111111, 3], ['raw', 1, 0.111111111111, 3], ['results_dir', 1, 0.111111111111, 3], ['saturated', 1, 0.111111111111, 3]]], [[['DataError', 3, 0.05, 4], ['seed', 3, 0.05, 4], ['thresholds', 3, 0.05, 4], ['TORQUE_COLUMNS', 2, 0.033333333333, 5], ['burst_rows', 2, 0.033333333333, 5], ['csv', 2, 0.033333333333, 5], ['float', 2, 0.033333333333, 5], ['str', 2, 0.033333333333, 5], ['torque_cap', 2, 0.033333333333, 5], ['DEFAULT_BURST_ROWS', 1, 0.016666666667, 6]], [['DEFAULT_BURST_ROWS', 1, 0.016666666667, 6], ['DEFAULT_CLOSURE_FAIL_MM', 1, 0.016666666667, 6], ['DEFAULT_CLOSURE_WARN_MM', 1, 0.016666666667, 6], ['DEFAULT_MAX_SATURATION_PCT', 1, 0.016666666667, 6], ['DEFAULT_STALE_GAP_FACTOR', 1, 0.016666666667, 6], ['Error', 1, 0.016666666667, 6], ['Exception', 1, 0.016666666667, 6], ['FROZEN_COLUMNS', 1, 0.016666666667, 6], ['JSONDecodeError', 1, 0.016666666667, 6], ['REQUIRED_COLUMNS', 1, 0.016666666667, 6]]], [[['r', 24, 0.035242290749, 5], ['int', 22, 0.032305433186, 5], ['str', 19, 0.027900146843, 5], ['thresholds', 16, 0.023494860499, 6], ['args', 11, 0.016152716593, 6], ['float', 11, 0.016152716593, 6], ['list', 10, 0.014684287812, 6], ['self', 10, 0.014684287812, 6], ['triage', 10, 0.014684287812, 6], ['c', 9, 0.013215859031, 6]], [['ArgumentParser', 1, 0.001468428781, 9], ['DictReader', 1, 0.001468428781, 9], ['FROZEN_COLUMNS', 1, 0.001468428781, 9], ['OSError', 1, 0.001468428781, 9], ['REQUIRED_COLUMNS', 1, 0.001468428781, 9], ['TORQUE_COLUMNS', 1, 0.001468428781, 9], ['TypeError', 1, 0.001468428781, 9], ['ValueError', 1, 0.001468428781, 9], ['__doc__', 1, 0.001468428781, 9], ['__name__', 1, 0.001468428781, 9]]]], [[0, 2, 18, 3], [0, 3, 2, 6], [0, 4, 4, 5], [0, 5, 1, 7], [0, 8, 1, 7], [1, 2, 8, 4], [1, 3, 5, 5], [1, 5, 2, 6], [2, 2, 8, 4], [2, 3, 1, 7], [2, 4, 2, 6], [3, 2, 4, 5], [3, 3, 4, 5], [3, 4, 1, 7], [3, 5, 1, 7], [4, 0, 1, 7], [4, 2, 6, 4], [4, 3, 1, 7], [4, 5, 1, 7], [5, 2, 4, 5], [5, 3, 2, 6], [5, 4, 1, 7], [6, 2, 2, 6], [6, 3, 2, 6], [7, 2, 3, 5], [7, 3, 1, 7], [7, 5, 1, 7], [8, 2, 5, 4], [8, 4, 1, 7], [8, 5, 1, 7], [10, 2, 3, 5], [10, 3, 1, 7], [11, 2, 1, 7], [11, 3, 1, 7], [12, 2, 1, 7], [12, 3, 1, 7], [13, 2, 2, 6], [14, 2, 3, 5], [14, 4, 1, 7], [15, 2, 1, 7], [15, 3, 1, 7], [17, 2, 1, 7], [19, 2, 1, 7], [22, 2, 1, 7], [22, 3, 1, 7], [22, 6, 1, 7], [26, 2, 1, 7], [32, 2, 1, 7], [37, 2, 1, 7], [45, 2, 1, 7], [58, 2, 1, 6]], [['S', 0, 12, 3], ['S', 1, 3, 6], ['S', 2, 2, 6], ['S', 3, 4, 5], ['D', 1, 2, 6], ['D', 2, 1, 7], ['D', 3, 6, 5], ['D', 4, 7, 4], ['D', 5, 4, 5], ['D', 6, 4, 5], ['D', 7, 3, 5], ['D', 8, 4, 5], ['D', 9, 4, 5], ['D', 10, 2, 6], ['D', 12, 3, 5], ['D', 13, 1, 7], ['D', 14, 2, 6], ['D', 15, 4, 5], ['D', 16, 3, 5], ['D', 17, 2, 6], ['D', 18, 1, 7], ['D', 20, 3, 5], ['D', 21, 2, 6], ['D', 22, 1, 7], ['D', 26, 3, 5], ['D', 28, 1, 7], ['D', 35, 1, 7], ['D', 39, 1, 7], ['D', 40, 3, 5], ['D', 43, 2, 6], ['D', 44, 1, 7], ['D', 47, 1, 7], ['D', 51, 2, 6], ['D', 52, 1, 7], ['D', 53, 1, 7], ['D', 54, 1, 7], ['D', 58, 1, 7], ['D', 60, 1, 7], ['D', 61, 2, 6], ['D', 74, 2, 6], ['D', 79, 1, 7], ['D', 82, 2, 6], ['D', 84, 4, 5], ['D', 90, 1, 7], ['D', 102, 1, 7], ['D', 108, 1, 7], ['D', 109, 2, 6], ['D', 116, 1, 7], ['D', 118, 1, 7], ['D', 122, 1, 6]], [[1, 1, 22, 2, 3, [0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 2, 3, 3, 3, 3, 3, 2, 3], 7, 5, 126, 138, 138], [2, 25, 1, 2, 3, [3], 4, 3, 8, 15, 153], [3, 28, 1, 2, 3, [3], 4, 3, 8, 15, 168], [4, 31, 32, 2, 16, [3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 7, 5, 210, 222, 390], [5, 65, 45, 2, 17, [3, 3, 3, 3, 3, 3, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 7, 6, 304, 317, 707], [6, 112, 0, 4, 15, [], 5, 5, 0, 10, 717], [7, 116, 2, 4, 3, [3, 2], 6, 5, 13, 24, 741], [8, 122, 22, 3, 39, [3, 1, 3, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 2, 2, 3, 3, 3], 7, 7, 146, 160, 901], [9, 147, 0, 5, 8, [], 7, 5, 0, 12, 913], [10, 152, 8, 2, 3, [3, 3, 1, 3, 2, 3, 3, 3], 4, 6, 51, 61, 974]], [[111, 945, 3, 5, 12, [3, 3, 3], 7, 5, 21, 33, 5773], [112, 953, 1, 5, 6, [3], 6, 6, 8, 20, 5793], [113, 959, 1, 2, 6, [3], 4, 3, 8, 15, 5808], [114, 962, 1, 3, 40, [3], 5, 5, 9, 19, 5827], [115, 966, 0, 2, 4, [], 3, 5, 0, 8, 5835], [116, 968, 11, 2, 4, [3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 7, 3, 80, 90, 5925], [117, 981, 58, 2, 3, [3, 3, 3, 3, 3, 2, 1, 3, 3, 3, 3, 2, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 6, 5, 410, 421, 6346], [118, 1041, 15, 2, 15, [3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 7, 5, 112, 124, 6470], [119, 1058, 0, 2, 26, [], 3, 5, 0, 8, 6478], [120, 1060, 4, 0, 0, [3, 1, 3, 3], 7, 0, 28, 35, 6513]], [[1, 0, 0, 0.0, 4566.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 0, 0.0, 2283.0, 0.0, 0.0, 0.0, 0.0, -2283.0, 0.5], [4, 0, 0, 0.0, 1141.5, 0.0, 0.0, 0.0, 0.0, -1141.5, 0.5], [8, 0, 0, 0.0, 570.75, 0.0, 0.0, 0.0, 0.0, -570.75, 0.5], [16, 0, 0, 0.0, 285.375, 0.0, 0.0, 0.0, 0.0, -285.375, 0.5], [32, 3, 168, 5.25, 147.9375, 168.0, 0.0, 5.25, 0.0, -137.4375, 0.518396846255], [64, 4, 390, 6.09375, 77.4375, 222.0, 2.321428571429, 0.84375, 1.160714285714, -70.5, 0.523447401774], [128, 7, 741, 5.7890625, 41.4609375, 351.0, 1.9, -0.3046875, 0.95, -35.9765625, 0.535411622276], [256, 22, 1585, 6.19140625, 24.02734375, 844.0, 2.139001349528, 0.40234375, 1.069500674764, -17.43359375, 0.57951761824], [1063, 120, 6513, 6.126999059266, 10.422389463782, 4928.0, 4.109148264984, -0.064407190734, 0.989597324399, -13.604954286218, 0.433772021253]], [['fixed-length', 8504, -2581, -0.303504233302, 1.303504233302], ['literal-only', 11186, 101, 0.009029143572, 0.990970856428], ['stored', 8542, -2543, -0.297705455397, 1.297705455397], ['bytes8', 8504, -2581, -0.303504233302, 1.303504233302]], [True, 1063, 6519, 6519, 0], [['deflate', 7977.0, 3108.0, 1.389620157954, -3108.0], ['lzss', 8198.0, 2887.0, 1.352159063186, -2887.0], ['lzw', 8451.0, 2634.0, 1.311679091232, -2634.0], ['lz77', 8198.0, 2887.0, 1.352159063186, -2887.0], ['adaptive-huffman', 9051.0, 2034.0, 1.224726549553, -2034.0], ['elias-delta', 9832.0, 1253.0, 1.12744100895, -1253.0], ['elias-gamma', 10489.0, 596.0, 1.056821431976, -596.0], ['elias-omega', 11008.0, 77.0, 1.006994912791, -77.0], ['package-merge', 7606.0, 3479.0, 1.457402051012, -3479.0], ['golomb', 7701.0, 3384.0, 1.4394234515, -3384.0], ['huffman', 7606.0, 3479.0, 1.457402051012, -3479.0], ['shannon-length', 8237.0, 2848.0, 1.345756950346, -2848.0], ['fixed', 8504.0, 2581.0, 1.303504233302, -2581.0], ['bytes8', 8504.0, 2581.0, 1.303504233302, -2581.0], ['arithmetic-ideal', 7576.473636285627, 3508.526363714373, 1.463081709532, -3508.526363714373], ['arithmetic-terminated', 7578.473636285627, 3506.526363714373, 1.462695594391, -3506.526363714373], ['tans', 7594.0, 3491.0, 1.459705030287, -3491.0], ['rans', 7608.0, 3477.0, 1.457018927445, -3477.0], ['dmc', 11801.153584620093, -716.153584620093, 0.939314950908, 716.153584620093], ['repair', 8748.0, 2337.0, 1.267146776406, -2337.0], ['ctw', 7756.550548993906, 3328.449451006094, 1.429114647031, -3328.449451006094], ['ppm', 7843.040885569138, 3241.959114430862, 1.413354866018, -3241.959114430862], ['bwt-mtf', 7236.36542113873, 3848.63457886127, 1.531846355854, -3848.63457886127], ['lz78', 9533.0, 1552.0, 1.162802895206, -1552.0]], [6.258333333333, 3.0, 0, 58, 8.975425554752], [2.621848739496, 2.0, 2, 8, 1.053139337654], [28.36974789916, 13.0, 1, 122, 32.637006769323]], [[['W-32', 1063, 207, 10801, 10.160865475071, 4182, 6619, -0.267168391345, 0.974379792512, True, 87, 824, 86], ['W-64', 1063, 207, 10880, 10.235183443086, 4324, 6556, -0.19285042333, 0.98150654037, True, 104, 785, 103], ['W-256', 1063, 207, 11517, 10.834430856068, 5064, 6453, 0.406396989652, 1.038971583221, True, 132, 721, 131], ['Lmax-8', 1063, 207, 11085, 10.428033866416, 4566, 6519, 0.0, 1.0, True, 120, 751, 119], ['Lmax-16', 1063, 207, 11085, 10.428033866416, 4566, 6519, 0.0, 1.0, True, 120, 751, 119], ['Lmax-32', 1063, 207, 11085, 10.428033866416, 4566, 6519, 0.0, 1.0, True, 120, 751, 119], ['min-match-3', 1063, 207, 11053, 10.397930385701, 4384, 6669, -0.030103480715, 0.997113216058, True, 45, 897, 44], ['min-match-4', 1063, 207, 10980, 10.32925682032, 4132, 6848, -0.098777046096, 0.990527740189, True, 22, 965, 21], ['no-overlap', 1063, 207, 11125, 10.46566321731, 4580, 6545, 0.037629350894, 1.003608479928, True, 116, 760, 115], ['lazy', 1063, 207, 11116, 10.457196613358, 4594, 6522, 0.029162746943, 1.002796571944, True, 115, 756, 114], ['tie-largest-distance', 1063, 207, 11129, 10.469426152399, 4566, 6563, 0.041392285983, 1.003969327921, True, 120, 751, 119], ['single-context', 1063, 207, 8797, 8.275634995296, 2082, 6715, -2.152398871119, 0.793594948128, True, 120, 751, 119], ['two-contexts', 1063, 207, 10294, 9.683913452493, 3738, 6556, -0.744120413923, 0.928642309427, True, 120, 751, 119], ['eight-contexts', 1063, 207, 14132, 13.294449670743, 7878, 6254, 2.866415804327, 1.274875958502, True, 120, 751, 119], ['no-short-distance', 1063, 207, 11042, 10.387582314205, 4550, 6492, -0.040451552211, 0.996120884078, True, 120, 751, 119], ['ring-2', 1063, 207, 11063, 10.407337723424, 4558, 6505, -0.020696142992, 0.99801533604, True, 120, 751, 119], ['ring-8', 1063, 207, 11119, 10.460018814675, 4582, 6537, 0.03198494826, 1.003067207939, True, 120, 751, 119], ['header-entry-width-3', 1063, 207, 10073, 9.476011288805, 3554, 6519, -0.952022577611, 0.908705457826, True, 120, 751, 119], ['header-entry-width-5', 1063, 207, 12097, 11.380056444026, 5578, 6519, 0.952022577611, 1.091294542174, True, 120, 751, 119], ['header-excluded', 1063, 207, 6519, 6.1326434619, 0, 6519, -4.295390404516, 0.588092016238, True, 120, 751, 119], ['max-code-length-10', 1063, 207, 11085, 10.428033866416, 4566, 6519, 0.0, 1.0, True, 120, 751, 119], ['unlimited-huffman', 1063, 207, 11085, 10.428033866416, 4566, 6519, 0.0, 1.0, True, 120, 751, 119], ['reversed', 1063, 207, 11071, 10.414863593603, 4552, 6519, -0.013170272813, 0.998737032025, True, 113, 761, 112], ['hapax-merged', 1063, 170, 10257, 9.649106302916, 3918, 6339, -0.7789275635, 0.925304465494, True, 128, 731, 127], ['hapax-removed', 1025, 169, 10032, 9.787317073171, 3916, 6116, -0.640716793245, 0.938558236245, True, 121, 709, 120], ['dis-merged', 1063, 170, 10257, 9.649106302916, 3918, 6339, -0.7789275635, 0.925304465494, True, 128, 731, 127], ['cap-2-overflow', 1063, 208, 8718, 8.201317027281, 4666, 4052, -2.226716839135, 0.786468200271, True, 150, 369, 150], ['cap-3-overflow', 1063, 208, 9562, 8.995296331138, 4568, 4994, -1.432737535278, 0.862607126748, True, 173, 478, 173], ['cap-5-overflow', 1063, 208, 10419, 9.801505174036, 4512, 5907, -0.62652869238, 0.939918809202, True, 171, 613, 170], ['first-half', 531, 141, 6326, 11.913370998117, 3272, 3054, 1.485337131701, 1.142436930176, True, 60, 380, 59], ['second-half', 532, 138, 6210, 11.672932330827, 3210, 3000, 1.244898464411, 1.119379979041, True, 57, 380, 56], ['even-positions', 532, 168, 6984, 13.127819548872, 3620, 3364, 2.699785682456, 1.258896903965, True, 36, 450, 35], ['odd-positions', 531, 170, 6710, 12.636534839925, 3638, 3072, 2.208500973509, 1.211784982845, True, 49, 393, 48]], [['N-half', 20.856067732832, 10.428033866416, 2.0], ['N-double', 5.214016933208, -5.214016933208, 0.5], ['V=V1-header-literal-entries', 8381.0, -2704.0, 0.756066756879], ['V=V-V1-header-literal-entries', 10477.0, -608.0, 0.945151105097]]], [['drop-one-hapax-type', 1062, 206, 11062, 10.416195856874, 4550, 6512, -0.011838009542, 0.998864789883, True, 120, 750, 119], ['duplicate-hapax-occurrences', 1101, 207, 11384, 10.339691189827, 4538, 6846, -0.088342676588, 0.991528347748, True, 120, 789, 119]], [7.504233301976, 7.712135465663, 7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -3.510492091999, -3.151085522386, -3.358253686139, -3.154591702247, -3.194978353499, -3.3005892415, -3.2122322812, -3.497662477445, -3.148911566786, -3.430213428063, -3.247145617421, -3.327164433324, -3.424083504953, -3.154236621476, -3.16079847084, -3.17019263573, -3.129329126328, -3.123908938483, -3.120001494401, -3.122356107777, -3.805382485309, 0.663360117835, 0.697825538088, 0.67795907367, 0.697489311729, 0.693616419507, 0.683488826007, 0.691961848, 0.664590418266, 0.69803401033, 0.671058468739, 0.688613821261, 0.680940388577, 0.671646299886, 0.697523362325, 0.696894111457, 0.695993254688, 0.699911875391, 0.700431646224, 0.700806351958, 0.700580555474, 0.635081499153, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -85.448537999022, -76.700258522582, -81.742918140871, -76.785602096993, -77.768649548377, -80.339313643313, -78.188625682244, -85.136253630336, -76.647342486069, -83.494483044324, -79.038447718194, -80.986177737837, -83.345275197068, -76.77695911135, -76.936680432465, -77.165342863406, -76.170688255332, -76.038756003413, -75.943645296615, -76.00095870604, -92.626435660647, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -1152.638361569087, -1153.542020105672, -1132.724109452436, -1134.682752598987, -1149.404277086575, -1163.014215227623, -1141.975301948177, -1010.272611912966, -1124.455191660134, -1142.688361569087, -1142.688361569087, -1348.128249238333, -1371.339385162523, -1377.493629678212, 0.163353343381, 0.162697419617, 0.177808174149, 0.176386486051, 0.165700815112, 0.155821993079, 0.171093163154, 0.266690029404, 0.183810197555, 0.17057558629, 0.17057558629, 0.02145631273, 0.004608427119, 0.000141346836], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.028416779432, 0.028416779432, 8.289473684211, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.05399188092, 0.082408660352, 7.48125, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.054103142385, 0.136511802736, 7.404115226337, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.057807848444, 0.19431965118, 6.965217391304, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.052601112615, 0.246920763795, 6.859803921569, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.027201924523, 0.274122688318, 6.281944444444, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.068436325365, 0.342559013682, 6.020767195767, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.021729063299, 0.364288076981, 6.021666666667, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.034265523981, 0.398553600962, 6.029100529101, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.013046158472, 0.411599759435, 4.820555555556, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.175319500827, 0.586919260262, 5.114254385965, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 22.0, 0.00198466396, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.419811320755, -0.008222545661, 0.999211496072, 11045], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 22.0, 0.00198466396, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.42358490566, -0.004448960755, 0.999573365333, 11049], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 22.0, 0.00198466396, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.419811320755, -0.008222545661, 0.999211496072, 11045], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 22.0, 0.00198466396, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.417924528302, -0.010109338114, 0.999030561442, 11043], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 22.0, 0.00198466396, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.418867924528, -0.009165941888, 0.999121028757, 11044], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 17.0, 0.001533603969, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.402830188679, -0.025203677737, 0.997583084399, 11027], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 14, 9, 82.15, 0.007410915652, 7.128412745045, 0.000968120129, 1.000135829905, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.121969723319, -0.005474901597, 0.999231856312, 10.459407831901, 0.031373965485, 1.003008617529, 10951], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8, 4, 50.666666666667, 0.004570741242, 7.127596063263, 0.000151438347, 1.000021247215, 10.435969868173, 0.007936001757, 1.000761025699, 11083, 7.117256636676, -0.01018798824, 0.998570597349, 10.443074003795, 0.015040137379, 1.001442279299, 11007], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8, 4, 54.25, 0.004894000902, 7.127596063263, 0.000151438347, 1.000021247215, 10.450094161959, 0.022060295543, 1.002115479852, 11098, 7.117256636676, -0.01018798824, 0.998570597349, 10.420303605313, -0.007730261103, 0.999258703874, 10983], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8, 4, 54.25, 0.004894000902, 7.127596063263, 0.000151438347, 1.000021247215, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117256636676, -0.01018798824, 0.998570597349, 10.415559772296, -0.01247409412, 0.998803792328, 10978], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 5, 2, 38.166666666667, 0.003443091264, 7.127003605181, -0.000441019735, 0.999938123723, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.117339793097, -0.010104831819, 0.998582264423, 10.424787133396, -0.003246733019, 0.999688653387, 11019], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 19.0, 0.001714027966, 7.125925218149, -0.001519406767, 0.99978682307, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.119570541639, -0.007874083276, 0.998895244552, 10.410377358491, -0.017656507925, 0.998306822921, 11035], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 44.0, 0.003969327921, 7.127231076857, -0.000213548059, 0.999970038623, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117123199541, -0.010321425375, 0.998551875754, 10.439393939394, 0.011360072978, 1.001089378221, 11024], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 2, 21.333333333333, 0.001924522628, 7.126386823606, -0.00105780131, 0.999851587579, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.118506160317, -0.008938464599, 0.998745908938, 10.440037771483, 0.012003905067, 1.001151118727, 11056], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.119570541639, -0.007874083276, 0.998895244552, 10.425471698113, -0.002562168303, 0.999754299963, 11051], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 4, 29.0, 0.002616147948, 7.126730070289, -0.000714554627, 0.999899746029, 10.450094161959, 0.022060295543, 1.002115479852, 11098, 7.117785598969, -0.009659025947, 0.998644812208, 10.448015122873, 0.019981256458, 1.001916109663, 11054], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, 9, 31.45, 0.002837167343, 7.127747316486, 0.00030269157, 1.000042468456, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.117563894973, -0.009880729943, 0.99861370653, 10.488129154796, 0.06009528838, 1.005762858958, 11044], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 17, 15, 112.75, 0.010171402797, 7.128857367141, 0.001412742225, 1.000198211603, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.129669742183, 0.002225117267, 1.000312190046, 10.527377521614, 0.099343655198, 1.009526594991, 10959], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 13, 8, 78.083333333333, 0.007044053526, 7.12832211318, 0.000877488264, 1.000123114007, 10.441619585687, 0.013585719272, 1.00130280736, 11089, 7.120974321339, -0.006470303577, 0.999092198689, 10.470419847328, 0.042385980912, 1.004064618648, 10973], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 2, 1, 71.0, 0.006405051872, 7.128007058734, 0.000562433818, 1.000078911005, 10.416195856874, -0.011838009542, 0.998864789883, 11062, 7.118584036956, -0.00886058796, 0.998756835244, 10.411037107517, -0.016996758899, 0.998370089787, 10942], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 20.0, 0.001804239964, 7.125925218149, -0.001519406767, 0.99978682307, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.119570541639, -0.007874083276, 0.998895244552, 10.425471698113, -0.002562168303, 0.999754299963, 11051], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.416037735849, -0.011996130567, 0.998849626812, 11041], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 38.0, 0.003428055931, 7.126730070289, -0.000714554627, 0.999899746029, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.117785598969, -0.009659025947, 0.998644812208, 10.391304347826, -0.03672951859, 0.99647780981, 10994], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 0, 53.0, 0.004781235904, 7.127425809527, -1.8815389e-05, 0.999997360149, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117103515081, -0.010341109835, 0.99854911397, 10.390521327014, -0.037512539402, 0.996402721752, 10962], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 35.0, 0.003157419937, 7.126730070289, -0.000714554627, 0.999899746029, 10.418079096045, -0.009954770371, 0.999045383771, 11064, 7.117785598969, -0.009659025947, 0.998644812208, 10.386578449905, -0.04145541651, 0.996024618155, 10989], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 2, 41.75, 0.003766350925, 7.127231076857, -0.000213548059, 0.999970038623, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117123199541, -0.010321425375, 0.998551875754, 10.450757575758, 0.022723709342, 1.002179098153, 11036], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 4, 3, 74.333333333333, 0.006705758533, 7.12812039595, 0.000675771034, 1.000094812527, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119274698795, -0.008169926121, 0.998853736991, 10.429523809524, 0.001489943108, 1.000142878622, 10951], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 11, 62.666666666667, 0.00565328522, 7.128224996935, 0.000780372019, 1.000109488331, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.120073884529, -0.007370740387, 0.998965864938, 10.500476644423, 0.072442778007, 1.006946925848, 11015], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 1, 40.0, 0.003608479928, 7.127003605181, -0.000441019735, 0.999938123723, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117339793097, -0.010104831819, 0.998582264423, 10.399243140965, -0.028790725451, 0.997239103189, 10992], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 1, 21.0, 0.001894451962, 7.125925218149, -0.001519406767, 0.99978682307, 10.44538606403, 0.017352197614, 1.001663995134, 11093, 7.119570541639, -0.007874083276, 0.998895244552, 10.421698113208, -0.006335753208, 0.999392430703, 11047], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, 5, 73.666666666667, 0.0066456172, 7.128224996935, 0.000780372019, 1.000109488331, 10.435969868173, 0.007936001757, 1.000761025699, 11083, 7.120073884529, -0.007370740387, 0.998965864938, 10.483317445186, 0.05528357877, 1.005301438361, 10997], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.002886783942, 7.126386823606, -0.00105780131, 0.999851587579, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.118506160317, -0.008938464599, 0.998745908938, 10.432483474976, 0.004449608561, 1.000426696788, 11048], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 38.0, 0.003428055931, 7.126730070289, -0.000714554627, 0.999899746029, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.117785598969, -0.009659025947, 0.998644812208, 10.41965973535, -0.008374131066, 0.999196959736, 11024], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 1, 43.5, 0.003924221922, 7.127231076857, -0.000213548059, 0.999970038623, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117123199541, -0.010321425375, 0.998551875754, 10.435606060606, 0.00757219419, 1.000726138243, 11020], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.419811320755, -0.008222545661, 0.999211496072, 11045], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 1, 43.5, 0.003924221922, 7.127231076857, -0.000213548059, 0.999970038623, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117123199541, -0.010321425375, 0.998551875754, 10.435606060606, 0.00757219419, 1.000726138243, 11020], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.002886783942, 7.126386823606, -0.00105780131, 0.999851587579, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.118506160317, -0.008938464599, 0.998745908938, 10.419263456091, -0.008770410325, 0.999158958396, 11034], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 17.4, 0.001569688769, 7.125925218149, -0.001519406767, 0.99978682307, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.119570541639, -0.007874083276, 0.998895244552, 10.408490566038, -0.019543300378, 0.99812588829, 11033], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 2, 42.666666666667, 0.003849045256, 7.127231076857, -0.000213548059, 0.999970038623, 10.439736346516, 0.0117024801, 1.001122213473, 11087, 7.117123199541, -0.010321425375, 0.998551875754, 10.447916666667, 0.019882800251, 1.00190666817, 11033], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 4, 37.0, 0.003337843933, 7.127231076857, -0.000213548059, 0.999970038623, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.117123199541, -0.010321425375, 0.998551875754, 10.445075757576, 0.01704189116, 1.001634238187, 11030], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 4, 35.6, 0.003211547136, 7.127231076857, -0.000213548059, 0.999970038623, 10.419020715631, -0.009013150785, 0.999135680714, 11065, 7.117123199541, -0.010321425375, 0.998551875754, 10.42803030303, -3.563386e-06, 0.999999658288, 11012], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 6, 5, 35.95, 0.003243121335, 7.127425809527, -1.8815389e-05, 0.999997360149, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117103515081, -0.010341109835, 0.99854911397, 10.431279620853, 0.003245754437, 1.000311252771, 11005], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 2, 21.8, 0.001966621561, 7.126386823606, -0.00105780131, 0.999851587579, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.118506160317, -0.008938464599, 0.998745908938, 10.421152030217, -0.006881836199, 0.999340063881, 11036], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 1, 28.0, 0.002525935949, 7.126386823606, -0.00105780131, 0.999851587579, 10.411487758945, -0.01654610747, 0.998413305165, 11057, 7.118506160317, -0.008938464599, 0.998745908938, 10.406987724268, -0.021046142148, 0.997981772747, 11021], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 30.0, 0.002706359946, 7.126386823606, -0.00105780131, 0.999851587579, 10.436911487759, 0.008877621343, 1.000851322642, 11084, 7.118506160317, -0.008938464599, 0.998745908938, 10.415486307838, -0.012547558578, 0.998796747427, 11030], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, 10, 66.333333333333, 0.005984062547, 7.128224996935, 0.000780372019, 1.000109488331, 10.439736346516, 0.0117024801, 1.001122213473, 11087, 7.120073884529, -0.007370740387, 0.998965864938, 10.515729265968, 0.087695399552, 1.008409581391, 11031], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.002886783942, 7.126386823606, -0.00105780131, 0.999851587579, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.118506160317, -0.008938464599, 0.998745908938, 10.442870632672, 0.014836766257, 1.001422776954, 11059], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 1, 47.5, 0.004285069914, 7.127231076857, -0.000213548059, 0.999970038623, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.117123199541, -0.010321425375, 0.998551875754, 10.401515151515, -0.026518714901, 0.997456978445, 10984], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.119570541639, -0.007874083276, 0.998895244552, 10.399056603774, -0.028977262642, 0.997221215139, 11023], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 19.333333333333, 0.001744098632, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.414150943396, -0.01388292302, 0.998668692181, 11039], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.415254237288, -0.012779629128, 0.99877449294, 11061, 7.119570541639, -0.007874083276, 0.998895244552, 10.395283018868, -0.032750847548, 0.996859345878, 11019], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 32.0, 0.002886783942, 7.126386823606, -0.00105780131, 0.999851587579, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.118506160317, -0.008938464599, 0.998745908938, 10.395656279509, -0.032377586907, 0.996895139839, 11009], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.437853107345, 0.009819240929, 1.000941619586, 11085, 7.119570541639, -0.007874083276, 0.998895244552, 10.419811320755, -0.008222545661, 0.999211496072, 11045], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 32.0, 0.002886783942, 7.126386823606, -0.00105780131, 0.999851587579, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.118506160317, -0.008938464599, 0.998745908938, 10.428706326723, 0.000672460308, 1.000064485819, 11044], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 11, 7, 97.866666666667, 0.008828747557, 7.128724701803, 0.001280076887, 1.000179598293, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.126800514539, -0.000644110377, 0.99990962955, 10.492809204219, 0.064775337803, 1.006211653954, 10944], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 0, 56.0, 0.005051871899, 7.127425809527, -1.8815389e-05, 0.999997360149, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117103515081, -0.010341109835, 0.99854911397, 10.429383886256, 0.00135001984, 1.000129460631, 11003], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 21.0, 0.001894451962, 7.125925218149, -0.001519406767, 0.99978682307, 10.449152542373, 0.021118675957, 1.002025182909, 11097, 7.119570541639, -0.007874083276, 0.998895244552, 10.421698113208, -0.006335753208, 0.999392430703, 11047], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 8, 6, 49.166666666667, 0.004435423245, 7.127747316486, 0.00030269157, 1.000042468456, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117563894973, -0.009880729943, 0.99861370653, 10.434947768281, 0.006913901865, 1.000663011067, 10988], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 3, 19.083333333333, 0.001721545632, 7.126386823606, -0.00105780131, 0.999851587579, 10.43879472693, 0.010760860515, 1.001031916529, 11086, 7.118506160317, -0.008938464599, 0.998745908938, 10.434372049103, 0.006338182687, 1.000607802273, 11050], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 5, 7, 68.166666666667, 0.00614945121, 7.12812039595, 0.000675771034, 1.000094812527, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.119274698795, -0.008169926121, 0.998853736991, 10.487619047619, 0.059585181203, 1.00571394205, 11012], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 14, 6, 144.0, 0.01299052774, 7.129240306227, 0.001795681311, 1.000251939006, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.141710869809, 0.014266244893, 1.002001593228, 10.542553191489, 0.114519325074, 1.010981871227, 10901], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 1, 36.333333333333, 0.003277702601, 7.126730070289, -0.000714554627, 0.999899746029, 10.436911487759, 0.008877621343, 1.000851322642, 11084, 7.117785598969, -0.009659025947, 0.998644812208, 10.420604914934, -0.007428951482, 0.999287598067, 11025], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 0, 35.0, 0.003157419937, 7.126730070289, -0.000714554627, 0.999899746029, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117785598969, -0.009659025947, 0.998644812208, 10.413988657845, -0.014045208571, 0.998653129751, 11018], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 2, 40.0, 0.003608479928, 7.127003605181, -0.000441019735, 0.999938123723, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.117339793097, -0.010104831819, 0.998582264423, 10.432355723746, 0.004321857331, 1.000414446039, 11027], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 38.0, 0.003428055931, 7.126730070289, -0.000714554627, 0.999899746029, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.117785598969, -0.009659025947, 0.998644812208, 10.437618147448, 0.009584281032, 1.000919088023, 11043], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 23.333333333333, 0.002104946625, 7.126386823606, -0.00105780131, 0.999851587579, 10.436911487759, 0.008877621343, 1.000851322642, 11084, 7.118506160317, -0.008938464599, 0.998745908938, 10.43059490085, 0.002561034434, 1.000245591304, 11046], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, 4, 52.5, 0.004736129905, 7.127596063263, 0.000151438347, 1.000021247215, 10.419962335217, -0.008071531199, 0.999225977658, 11066, 7.117256636676, -0.01018798824, 0.998570597349, 10.432637571157, 0.004603704742, 1.000441473896, 10996], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 26.5, 0.002390617952, 7.126386823606, -0.00105780131, 0.999851587579, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.118506160317, -0.008938464599, 0.998745908938, 10.423040604344, -0.004993262072, 0.999521169366, 11038], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, 4, 49.25, 0.004442940911, 7.127425809527, -1.8815389e-05, 0.999997360149, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117103515081, -0.010341109835, 0.99854911397, 10.452132701422, 0.024098835006, 1.002310966316, 11027], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 9, 2, 69.5, 0.006269733875, 7.128007058734, 0.000562433818, 1.000078911005, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.118584036956, -0.00886058796, 0.998756835244, 10.459562321598, 0.031528455183, 1.003023432373, 10993], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 4, 33.166666666667, 0.002992031273, 7.127231076857, -0.000213548059, 0.999970038623, 10.439736346516, 0.0117024801, 1.001122213473, 11087, 7.117123199541, -0.010321425375, 0.998551875754, 10.455492424242, 0.027458557827, 1.002633148125, 11041], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 4, 26.166666666667, 0.002360547286, 7.126730070289, -0.000714554627, 0.999899746029, 10.442561205273, 0.014527338857, 1.001393104304, 11090, 7.117785598969, -0.009659025947, 0.998644812208, 10.465028355388, 0.036994488972, 1.003547599619, 11072], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 1, 43.0, 0.003879115922, 7.127003605181, -0.000441019735, 0.999938123723, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117339793097, -0.010104831819, 0.998582264423, 10.42573320719, -0.002300659226, 0.999779377469, 11020], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 0, 49.0, 0.004420387912, 7.127231076857, -0.000213548059, 0.999970038623, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.117123199541, -0.010321425375, 0.998551875754, 10.40625, -0.021783866416, 0.997911028417, 10989], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 2, 46.5, 0.004194857916, 7.127231076857, -0.000213548059, 0.999970038623, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117123199541, -0.010321425375, 0.998551875754, 10.452651515152, 0.024617648736, 1.002360718142, 11038], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.119570541639, -0.007874083276, 0.998895244552, 10.404716981132, -0.023316885284, 0.99776401903, 11029], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.119570541639, -0.007874083276, 0.998895244552, 10.428301886792, 0.000268020377, 1.000025701909, 11054], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 2, 42.5, 0.003834009923, 7.127003605181, -0.000441019735, 0.999938123723, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117339793097, -0.010104831819, 0.998582264423, 10.420056764428, -0.007977101988, 0.99923503298, 11014], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 1, 36.0, 0.003247631935, 7.126730070289, -0.000714554627, 0.999899746029, 10.413370998117, -0.014662868299, 0.998593899053, 11059, 7.117785598969, -0.009659025947, 0.998644812208, 10.410207939509, -0.017825926907, 0.998290576427, 11014], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 54.5, 0.004916553902, 7.127596063263, 0.000151438347, 1.000021247215, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.117256636676, -0.01018798824, 0.998570597349, 10.457305502846, 0.02927163643, 1.00280701394, 11022], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 10, 9, 51.45, 0.004641407307, 7.128007058734, 0.000562433818, 1.000078911005, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.118584036956, -0.00886058796, 0.998756835244, 10.475737392959, 0.047703526543, 1.004574546569, 11010], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.416037735849, -0.011996130567, 0.998849626812, 11041], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 14, 12, 98.65, 0.008899413622, 7.12865317034, 0.001208545425, 1.000169562233, 10.448210922787, 0.020177056371, 1.001934885965, 11096, 7.125474049226, -0.001970575689, 0.999723522834, 10.477011494253, 0.048977627837, 1.004696726964, 10938], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.403773584906, -0.02426028151, 0.997673551714, 11028], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 2, 33.0, 0.00297699594, 7.126730070289, -0.000714554627, 0.999899746029, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.117785598969, -0.009659025947, 0.998644812208, 10.433837429112, 0.005803562696, 1.0005565347, 11039], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 19.0, 0.001714027966, 7.125925218149, -0.001519406767, 0.99978682307, 10.411487758945, -0.01654610747, 0.998413305165, 11057, 7.119570541639, -0.007874083276, 0.998895244552, 10.41320754717, -0.014826319246, 0.998578224866, 11038], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 27.0, 0.002435723951, 7.126386823606, -0.00105780131, 0.999851587579, 10.450094161959, 0.022060295543, 1.002115479852, 11098, 7.118506160317, -0.008938464599, 0.998745908938, 10.400377714825, -0.02765615159, 0.997347903551, 11014], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 0, 38.0, 0.003428055931, 7.126730070289, -0.000714554627, 0.999899746029, 10.413370998117, -0.014662868299, 0.998593899053, 11059, 7.117785598969, -0.009659025947, 0.998644812208, 10.389413988658, -0.038619877758, 0.996296533148, 10992], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 12, 11, 172.083333333333, 0.015523981356, 7.129499871151, 0.002055246235, 1.000288356675, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.154141406987, 0.026696782071, 1.003745631636, 10.576848249027, 0.148814382611, 1.014270607913, 10873], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 2, 30.083333333333, 0.002713877612, 7.126730070289, -0.000714554627, 0.999899746029, 10.435969868173, 0.007936001757, 1.000761025699, 11083, 7.117785598969, -0.009659025947, 0.998644812208, 10.452741020794, 0.024707154378, 1.002369301317, 11059], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 1, 43.4, 0.003915200722, 7.127231076857, -0.000213548059, 0.999970038623, 10.427495291902, -0.000538574514, 0.999948353206, 11074, 7.117123199541, -0.010321425375, 0.998551875754, 10.394886363636, -0.033147502779, 0.996821308484, 10977], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.119570541639, -0.007874083276, 0.998895244552, 10.397169811321, -0.030864055095, 0.997040280508, 11021], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 9, 5, 64.5, 0.005818673884, 7.127883390799, 0.000438765883, 1.000061560055, 10.435969868173, 0.007936001757, 1.000761025699, 11083, 7.118010407565, -0.009434217351, 0.998676353469, 10.466730038023, 0.038696171607, 1.003710783078, 11011], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 2, 43.5, 0.003924221922, 7.127231076857, -0.000213548059, 0.999970038623, 10.414312617702, -0.013721248713, 0.998684195996, 11060, 7.117123199541, -0.010321425375, 0.998551875754, 10.413825757576, -0.01420810884, 0.998637508372, 10997], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 4, 2, 46.666666666667, 0.004209893249, 7.127425809527, -1.8815389e-05, 0.999997360149, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117103515081, -0.010341109835, 0.99854911397, 10.407582938389, -0.020450928027, 0.998038851016, 10980], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 41.666666666667, 0.003758833258, 7.127231076857, -0.000213548059, 0.999970038623, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.117123199541, -0.010321425375, 0.998551875754, 10.432765151515, 0.004731285099, 1.00045370826, 11017], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 2, 39.4, 0.003554352729, 7.127231076857, -0.000213548059, 0.999970038623, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117123199541, -0.010321425375, 0.998551875754, 10.411931818182, -0.016102048234, 0.998455888383, 10995], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8, 2, 56.666666666667, 0.005112013231, 7.127596063263, 0.000151438347, 1.000021247215, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117256636676, -0.01018798824, 0.998570597349, 10.469639468691, 0.041605602275, 1.003989783962, 11035], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 27.0, 0.002435723951, 7.126386823606, -0.00105780131, 0.999851587579, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.118506160317, -0.008938464599, 0.998745908938, 10.42776203966, -0.000271826756, 0.999973933077, 11043], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 33.0, 0.00297699594, 7.126730070289, -0.000714554627, 0.999899746029, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.117785598969, -0.009659025947, 0.998644812208, 10.433837429112, 0.005803562696, 1.0005565347, 11039], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 32.5, 0.002931889941, 7.126730070289, -0.000714554627, 0.999899746029, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.117785598969, -0.009659025947, 0.998644812208, 10.414933837429, -0.013100028987, 0.998743768082, 11019], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 35.0, 0.003157419937, 7.126730070289, -0.000714554627, 0.999899746029, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117785598969, -0.009659025947, 0.998644812208, 10.434782608696, 0.00674874228, 1.000647173031, 11040], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 28.5, 0.002571041949, 7.126386823606, -0.00105780131, 0.999851587579, 10.415254237288, -0.012779629128, 0.99877449294, 11061, 7.118506160317, -0.008938464599, 0.998745908938, 10.429650613787, 0.001616747371, 1.000155038562, 11045], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 0, 28.0, 0.002525935949, 7.126386823606, -0.00105780131, 0.999851587579, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.118506160317, -0.008938464599, 0.998745908938, 10.42492917847, -0.003104687946, 0.99970227485, 11040], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 10, 4, 77.833333333333, 0.007021500526, 7.128224996935, 0.000780372019, 1.000109488331, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.120073884529, -0.007370740387, 0.998965864938, 10.453765490944, 0.025731624528, 1.002467543245, 10966], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 30.0, 0.002706359946, 7.126386823606, -0.00105780131, 0.999851587579, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.118506160317, -0.008938464599, 0.998745908938, 10.418319169027, -0.009714697388, 0.999068405654, 11033], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 4, 4, 70.5, 0.006359945873, 7.128224996935, 0.000780372019, 1.000109488331, 10.432203389831, 0.004169523415, 1.000399837924, 11079, 7.120073884529, -0.007370740387, 0.998965864938, 10.473784556721, 0.045750690305, 1.004387278646, 10987], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.119570541639, -0.007874083276, 0.998895244552, 10.399056603774, -0.028977262642, 0.997221215139, 11023], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 28.0, 0.002525935949, 7.126386823606, -0.00105780131, 0.999851587579, 10.41713747646, -0.010896389956, 0.998955086827, 11063, 7.118506160317, -0.008938464599, 0.998745908938, 10.399433427762, -0.028600438654, 0.997257350808, 11013], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 35.0, 0.003157419937, 7.126730070289, -0.000714554627, 0.999899746029, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117785598969, -0.009659025947, 0.998644812208, 10.441398865784, 0.013364999369, 1.001281641347, 11047], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 1, 39.0, 0.00351826793, 7.127003605181, -0.000441019735, 0.999938123723, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117339793097, -0.010104831819, 0.998582264423, 10.422894985809, -0.005138880607, 0.999507205225, 11017], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 35.0, 0.003157419937, 7.126730070289, -0.000714554627, 0.999899746029, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117785598969, -0.009659025947, 0.998644812208, 10.438563327032, 0.010529460616, 1.001009726354, 11044], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 30.0, 0.002706359946, 7.126386823606, -0.00105780131, 0.999851587579, 10.41713747646, -0.010896389956, 0.998955086827, 11063, 7.118506160317, -0.008938464599, 0.998745908938, 10.421152030217, -0.006881836199, 0.999340063881, 11036], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 28.0, 0.002525935949, 7.126386823606, -0.00105780131, 0.999851587579, 10.430320150659, 0.002286284243, 1.000219244037, 11077, 7.118506160317, -0.008938464599, 0.998745908938, 10.420207743154, -0.007826123262, 0.999249511139, 11035], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 20, 5, 119.666666666667, 0.010795369117, 7.129089192184, 0.001644567268, 1.000230737291, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.136196183528, 0.008751558613, 1.00122786764, 10.49662487946, 0.068591013044, 1.006577559483, 10885], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 5, 39.3, 0.003545331529, 7.127231076857, -0.000213548059, 0.999970038623, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.117123199541, -0.010321425375, 0.998551875754, 10.453598484848, 0.025564618433, 1.002451528137, 11039], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 3, 41.0, 0.003698691926, 7.127231076857, -0.000213548059, 0.999970038623, 10.435028248588, 0.006994382172, 1.000670728755, 11082, 7.117123199541, -0.010321425375, 0.998551875754, 10.405303030303, -0.022730836113, 0.997820218422, 10988], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 17, 5, 132.0, 0.011907983762, 7.128978219586, 0.00153359467, 1.000215167532, 10.436911487759, 0.008877621343, 1.000851322642, 11084, 7.132808162422, 0.005363537506, 1.000752519001, 10.490856592878, 0.062822726462, 1.006024407598, 10900], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, 2, 64.0, 0.005773567885, 7.127747316486, 0.00030269157, 1.000042468456, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.117563894973, -0.009880729943, 0.99861370653, 10.464387464387, 0.036353597972, 1.00348614115, 11019], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 4, 0, 38.0, 0.003428055931, 7.127003605181, -0.000441019735, 0.999938123723, 10.431261770245, 0.003227903829, 1.000309540981, 11078, 7.117339793097, -0.010104831819, 0.998582264423, 10.411542100284, -0.016491766132, 0.998418516247, 11005], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 23, 20, 156.216666666667, 0.014092617651, 7.129332450024, 0.001887825108, 1.000264867033, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.145656044028, 0.018211419112, 1.002555111975, 10.533914728682, 0.105880862266, 1.010153482778, 10871], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.428436911488, 0.000403045072, 1.00003865015, 11075, 7.119570541639, -0.007874083276, 0.998895244552, 10.430188679245, 0.002154812829, 1.000206636539, 11056], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 26.75, 0.002413170952, 7.126386823606, -0.00105780131, 0.999851587579, 10.437853107345, 0.009819240929, 1.000941619586, 11085, 7.118506160317, -0.008938464599, 0.998745908938, 10.435316336166, 0.00728246975, 1.000698355015, 11051], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 5, 5, 20.866666666667, 0.001882423696, 7.127003605181, -0.000441019735, 0.999938123723, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.117339793097, -0.010104831819, 0.998582264423, 10.430463576159, 0.002429709743, 1.000232997876, 11025], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 24.0, 0.002165087957, 7.125925218149, -0.001519406767, 0.99978682307, 10.433145009416, 0.005111143, 1.000490134868, 11080, 7.119570541639, -0.007874083276, 0.998895244552, 10.430188679245, 0.002154812829, 1.000206636539, 11056], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 1, 1, 29.5, 0.002661253947, 7.126386823606, -0.00105780131, 0.999851587579, 10.437853107345, 0.009819240929, 1.000941619586, 11085, 7.118506160317, -0.008938464599, 0.998745908938, 10.42492917847, -0.003104687946, 0.99970227485, 11040], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 2, 46.166666666667, 0.00416478725, 7.127231076857, -0.000213548059, 0.999970038623, 10.434086629002, 0.006052762586, 1.000580431811, 11081, 7.117123199541, -0.010321425375, 0.998551875754, 10.419507575758, -0.008526290658, 0.999182368338, 11003], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, 2, 57.0, 0.005142083897, 7.127596063263, 0.000151438347, 1.000021247215, 10.439736346516, 0.0117024801, 1.001122213473, 11087, 7.117256636676, -0.01018798824, 0.998570597349, 10.433586337761, 0.005552471345, 1.000532456206, 10997], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 0, 28.0, 0.002525935949, 7.126386823606, -0.00105780131, 0.999851587579, 10.429378531073, 0.001344664658, 1.000128947093, 11076, 7.118506160317, -0.008938464599, 0.998745908938, 10.416430594901, -0.011603271515, 0.99888730017, 11031]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.006363590978, -0.000271826756, -0.04145541651, 0.148814382611], [0.003556375777, 0.003227903829, -0.01654610747, 0.022060295543]])
        self.assertEqual(self.bands, [[], ['DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_TORQUE_CAP', 'SeedTriage', 'TORQUE_COLUMNS', 'args', 'beside_script', 'bool', 'breach', 'burst', 'checks', 'column', 'detail', 'dict', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'isolated', 'missed', 'missing', 'ok', 'part', 'payload', 'positive', 'previous', 'print', 'raw', 'reader', 'results', 'results_dir', 'row_number', 'saturation_bursts', 'self_test', 'stale', 'taus', 'torque_cap', 'warn_only'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_STALE_GAP_FACTOR', 'Path', 'Sequence', '_runs', 'bad', 'clean', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'd', 'deltas', 'final', 'frozen_rows', 'isinstance', 'lengths', 'max_saturation_pct', 'name', 'saturated', 'saturation_runs', 'seeds', 'stale_gap_factor', 'stale_nonincreasing_t', 'stale_rows', 'v', 'value'], ['c', 'closure_breach_episodes', 'closure_fail_mm', 'closure_warn_mm', 'default', 'final_outside_box', 'frozen', 'get', 'help', 'join', 'json', 'key', 'len', 'missing_events', 'pose', 'row', 'saturated_rows', 'saturation_max_run', 'saturation_pct', 'triage_seed', 'tuple', 'type', 'unsorted', 'verified'], ['DataError', 'Optional', 'Thresholds', '_parse_finite', '_write_fixture', 'add_argument', 'anomalies', 'append', 'burst_rows', 'check', 'closure', 'cubes', 'current', 'directory', 'encoding', 'float', 'i', 'lines', 'list', 'main', 'max', 'missed_pick', 'outcome', 'parser', 'path', 'range', 'result', 'rows', 'seed', 'self', 'stale_frozen_rows', 'stale_gaps', 'str', 'sum', 'thresholds', 'times'], ['int', 'r', 'triage']])
        self.assertEqual(self.band_counts, [0, 38, 28, 24, 36, 3])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 12, 11, 0.148814382611, 0.006994382172], ['triage', 31, 5.099729571144, 23, 20, 0.105880862266, 0.000403045072], ['int', 29, 5.195944886404, 14, 6, 0.114519325074, 0.005111143], ['str', 26, 5.35348616339, 20, 5, 0.068591013044, 0.005111143], ['thresholds', 24, 5.46896338081, 17, 5, 0.062822726462, 0.008877621343], ['anomalies', 22, 5.594494262894, 17, 15, 0.099343655198, 0.003227903829], ['float', 20, 5.731997786644, 11, 7, 0.064775337803, 0.004169523415], ['path', 19, 5.805998368088, 14, 12, 0.048977627837, 0.020177056371], ['DataError', 16, 6.053925881531, 14, 9, 0.031373965485, 0.006052762586], ['append', 15, 6.147035285923, 13, 8, 0.042385980912, 0.013585719272]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 3, 0, -0.008222545661, 0.003227903829], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 0, -0.004448960755, 0.003227903829], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 3, 0, -0.008222545661, 0.003227903829], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 3, 0, -0.010109338114, 0.003227903829], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 3, 0, -0.009165941888, 0.003227903829], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 3, 0, -0.025203677737, 0.003227903829], ['TORQUE_COLUMNS', 3, 8.46896338081, 2, 0, -0.017656507925, 0.005111143], ['_runs', 3, 8.46896338081, 2, 0, -0.002562168303, 0.004169523415], ['bad', 3, 8.46896338081, 2, 1, -0.002562168303, 0.005111143], ['beside_script', 3, 8.46896338081, 1, 0, -0.011996130567, 0.002286284243]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-brotli" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

