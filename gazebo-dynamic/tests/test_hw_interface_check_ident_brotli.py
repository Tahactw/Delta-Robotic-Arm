"""Identifier-brotli parity for hw_interface_check.py (Issue #6949, static, no sim).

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


class TestHwInterfaceCheckIdentBrotli(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 2620, 13.1, 7.652986839539, 2.40498776377, 0.415802531333, 1530.597367907859, 1750, 870, 0.667938931298, 0.332061068702, 4.35, 27, 122, 26, 0.962962962963, 1, 122, 78, 0.61, 0.39, [[0, 5, 0.185185185185], [1, 6, 0.222222222222], [2, 2, 0.074074074074], [4, 2, 0.074074074074], [5, 2, 0.074074074074], [6, 3, 0.111111111111], [7, 1, 0.037037037037], [8, 1, 0.037037037037], [9, 2, 0.074074074074], [10, 1, 0.037037037037], [12, 1, 0.037037037037], [21, 1, 0.037037037037]], [[2, 14, 0.538461538462], [3, 5, 0.192307692308], [4, 4, 0.153846153846], [5, 1, 0.038461538462], [6, 1, 0.038461538462], [8, 1, 0.038461538462]], [[1, 1, 0.038461538462], [2, 1, 0.038461538462], [4, 2, 0.076923076923], [6, 3, 0.115384615385], [7, 2, 0.076923076923], [8, 1, 0.038461538462], [9, 2, 0.076923076923], [11, 5, 0.192307692308], [14, 1, 0.038461538462], [15, 2, 0.076923076923], [16, 1, 0.038461538462], [33, 1, 0.038461538462], [34, 1, 0.038461538462], [50, 1, 0.038461538462], [56, 1, 0.038461538462], [63, 1, 0.038461538462]], [['short', 6, 0.230769230769], ['explicit', 20, 0.769230769231]], [[63, 50, 33, 1], 16, 4, [[0, 2], [1, 3], [2, 0], [3, 1]], 16], [[0, 1, 0.008196721311], [1, 3, 0.024590163934], [2, 8, 0.065573770492], [3, 110, 0.901639344262]], [[[0, 58, 0.983050847458, 0.0], [1, 1, 0.016949152542, 0.5]], [[0, 56, 0.949152542373, 0.0], [1, 1, 0.016949152542, 0.5], [2, 2, 0.033898305085, 0.5]], [[0, 52, 0.881355932203, 0.0], [2, 1, 0.016949152542, 0.25], [3, 6, 0.101694915254, 0.75]], [[0, 3, 0.050847457627, 0.0], [4, 2, 0.033898305085, 0.125], [5, 13, 0.220338983051, 0.40625], [6, 19, 0.322033898305, 0.296875], [7, 22, 0.372881355932, 0.171875]]], [0.5, 1.0, 1.0, 1.0], [1.0, 1.666666666667, 2.75, 5.609090909091], [[3, 2, 0.1, 0.25], [4, 6, 0.3, 0.375], [5, 12, 0.6, 0.375]], [[0, 113, 0.856060606061, 0.0], [3, 2, 0.015151515152, 0.25], [4, 7, 0.05303030303, 0.4375], [5, 10, 0.075757575758, 0.3125]], 1.0, 1.0, 4.178571428571, 4.153846153846, [[[['EXPECTED', 1, 1.0, 1]], [['EXPECTED', 1, 1.0, 1]]], [[['bad', 1, 0.333333333333, 2], ['exists', 1, 0.333333333333, 2], ['exit', 1, 0.333333333333, 1]], [['bad', 1, 0.333333333333, 2], ['exists', 1, 0.333333333333, 2], ['exit', 1, 0.333333333333, 1]]], [[['get', 2, 0.25, 2], ['PID', 1, 0.125, 3], ['REQUIRED_SIGNALS', 1, 0.125, 3], ['__file__', 1, 0.125, 3], ['args', 1, 0.125, 3], ['check', 1, 0.125, 3], ['names', 1, 0.125, 3]], [['PID', 1, 0.125, 3], ['REQUIRED_SIGNALS', 1, 0.125, 3], ['__file__', 1, 0.125, 3], ['args', 1, 0.125, 3], ['check', 1, 0.125, 3], ['names', 1, 0.125, 3], ['get', 2, 0.25, 2]]], [[['path', 6, 0.054545454545, 4], ['errors', 5, 0.045454545455, 4], ['contract', 4, 0.036363636364, 5], ['i', 4, 0.036363636364, 5], ['print', 4, 0.036363636364, 5], ['v', 4, 0.036363636364, 5], ['args', 3, 0.027272727273, 5], ['check', 3, 0.027272727273, 5], ['cols', 3, 0.027272727273, 5], ['freeze', 3, 0.027272727273, 5]], [['EXPECTED', 1, 0.009090909091, 7], ['PID', 1, 0.009090909091, 7], ['REQUIRED_SIGNALS', 1, 0.009090909091, 7], ['__name__', 1, 0.009090909091, 7], ['append', 1, 0.009090909091, 7], ['bad', 1, 0.009090909091, 7], ['count', 1, 0.009090909091, 7], ['dict', 1, 0.009090909091, 7], ['dumps', 1, 0.009090909091, 7], ['ensure_ascii', 1, 0.009090909091, 7]]]], [[0, 2, 1, 5], [0, 3, 2, 4], [0, 4, 2, 4], [1, 2, 4, 3], [1, 3, 1, 5], [1, 4, 1, 5], [2, 2, 1, 5], [2, 8, 1, 5], [4, 0, 1, 5], [4, 4, 1, 5], [5, 2, 1, 5], [5, 3, 1, 5], [6, 2, 3, 3], [7, 6, 1, 5], [8, 3, 1, 5], [9, 2, 2, 4], [10, 2, 1, 5], [12, 5, 1, 4], [21, 2, 1, 4]], [['S', 0, 2, 4], ['S', 1, 3, 3], ['S', 3, 1, 5], ['D', 1, 1, 5], ['D', 2, 1, 5], ['D', 4, 1, 5], ['D', 6, 3, 3], ['D', 7, 2, 4], ['D', 8, 1, 5], ['D', 9, 1, 5], ['D', 11, 2, 4], ['D', 14, 1, 5], ['D', 15, 1, 5], ['D', 16, 1, 5], ['D', 33, 1, 5], ['D', 34, 1, 4], ['D', 50, 1, 4], ['D', 56, 1, 4], ['D', 63, 1, 4]], [[1, 1, 21, 2, 11, [0, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 3, 3, 3, 3, 3, 3], 4, 4, 101, 109, 109], [2, 24, 6, 2, 6, [3, 3, 3, 3, 2, 3], 3, 3, 33, 39, 148], [3, 32, 0, 2, 15, [], 5, 5, 0, 10, 158], [4, 34, 1, 4, 7, [3], 5, 4, 6, 15, 173], [5, 39, 0, 3, 15, [], 4, 3, 0, 7, 180], [6, 42, 2, 8, 16, [3, 2], 5, 5, 9, 19, 199], [7, 52, 0, 4, 8, [], 4, 5, 0, 9, 208], [8, 56, 1, 3, 6, [3], 5, 3, 5, 13, 221], [9, 60, 2, 2, 14, [3, 3], 5, 5, 10, 20, 241], [10, 64, 1, 2, 7, [3], 3, 4, 6, 13, 254]], [[18, 102, 9, 2, 11, [3, 3, 3, 3, 3, 3, 3, 3, 3], 4, 3, 49, 56, 466], [19, 113, 4, 4, 11, [3, 3, 3, 3], 5, 4, 24, 33, 499], [20, 121, 10, 2, 34, [3, 3, 3, 3, 3, 3, 3, 3, 3, 3], 5, 4, 59, 68, 567], [21, 133, 12, 5, 6, [3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2, 1], 4, 3, 65, 72, 639], [22, 150, 5, 3, 2, [1, 3, 3, 3, 3], 5, 5, 25, 35, 674], [23, 158, 5, 2, 1, [3, 3, 3, 3, 3], 5, 5, 28, 38, 712], [24, 165, 7, 6, 33, [3, 3, 3, 3, 3, 2, 3], 5, 5, 34, 44, 756], [25, 178, 8, 3, 50, [3, 3, 3, 3, 3, 3, 3, 3], 5, 4, 40, 49, 805], [26, 189, 6, 2, 63, [3, 3, 3, 3, 3, 3], 3, 4, 30, 37, 842], [27, 197, 4, 0, 0, [3, 1, 3, 3], 5, 0, 19, 24, 866]], [[1, 0, 0, 0.0, 1750.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 0, 0.0, 875.0, 0.0, 0.0, 0.0, 0.0, -875.0, 0.5], [4, 0, 0, 0.0, 437.5, 0.0, 0.0, 0.0, 0.0, -437.5, 0.5], [8, 0, 0, 0.0, 218.75, 0.0, 0.0, 0.0, 0.0, -218.75, 0.5], [16, 0, 0, 0.0, 109.375, 0.0, 0.0, 0.0, 0.0, -109.375, 0.5], [32, 2, 148, 4.625, 59.3125, 148.0, 0.0, 4.625, 0.0, -50.0625, 0.542285714286], [64, 9, 241, 3.765625, 31.109375, 93.0, 1.628378378378, -0.859375, 0.814189189189, -28.203125, 0.52449947313], [128, 19, 499, 3.8984375, 17.5703125, 258.0, 2.070539419087, 0.1328125, 1.035269709544, -13.5390625, 0.564791562029], [200, 27, 866, 4.33, 13.08, 367.0, 1.735470941884, 0.4315625, 1.110701402806, -4.4903125, 0.74443752779]], [['fixed-length', 1200, -1420, -1.183333333333, 2.183333333333], ['literal-only', 2532, -88, -0.034755134281, 1.034755134281], ['stored', 1638, -982, -0.599511599512, 1.599511599512], ['bytes8', 1600, -1020, -0.6375, 1.6375]], [True, 200, 870, 870, 0], [['deflate', 1511.0, 1109.0, 1.733951025811, -1109.0], ['lzss', 1140.0, 1480.0, 2.298245614035, -1480.0], ['lzw', 1236.0, 1384.0, 2.119741100324, -1384.0], ['lz77', 1140.0, 1480.0, 2.298245614035, -1480.0], ['adaptive-huffman', 1366.0, 1254.0, 1.918008784773, -1254.0], ['elias-delta', 1433.0, 1187.0, 1.828332170272, -1187.0], ['elias-gamma', 1410.0, 1210.0, 1.858156028369, -1210.0], ['elias-omega', 1582.0, 1038.0, 1.65613147914, -1038.0], ['package-merge', 1099.0, 1521.0, 2.38398544131, -1521.0], ['golomb', 1113.0, 1507.0, 2.353998203055, -1507.0], ['huffman', 1099.0, 1521.0, 2.38398544131, -1521.0], ['shannon-length', 1186.0, 1434.0, 2.20910623946, -1434.0], ['fixed', 1200.0, 1420.0, 2.183333333333, -1420.0], ['bytes8', 1600.0, 1020.0, 1.6375, -1020.0], ['arithmetic-ideal', 1089.402632092141, 1530.597367907859, 2.40498776377, -1530.597367907859], ['arithmetic-terminated', 1091.402632092141, 1528.597367907859, 2.400580613387, -1528.597367907859], ['tans', 1101.0, 1519.0, 2.379654859219, -1519.0], ['rans', 1120.0, 1500.0, 2.339285714286, -1500.0], ['dmc', 1250.039640685896, 1369.960359314104, 2.095933532606, -1369.960359314104], ['repair', 1239.0, 1381.0, 2.114608555287, -1381.0], ['ctw', 1076.150363622628, 1543.849636377372, 2.434604018699, -1543.849636377372], ['ppm', 1153.608215267324, 1466.391784732676, 2.271135005217, -1466.391784732676], ['bwt-mtf', 1025.936659513045, 1594.063340486955, 2.553763895369, -1594.063340486955], ['lz78', 1426.0, 1194.0, 1.837307152875, -1194.0]], [4.518518518519, 4.0, 0, 21, 4.76383264913], [3.0, 2.0, 2, 8, 1.467598771411], [16.153846153846, 11.0, 1, 63, 16.456685122074]], [[['W-32', 200, 59, 2212, 11.06, 1338, 874, -2.04, 0.84427480916, True, 23, 132, 22], ['W-64', 200, 59, 2364, 11.82, 1494, 870, -1.28, 0.902290076336, True, 27, 122, 26], ['W-256', 200, 59, 3132, 15.66, 2262, 870, 2.56, 1.195419847328, True, 27, 122, 26], ['Lmax-8', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['Lmax-16', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['Lmax-32', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['min-match-3', 200, 59, 2546, 12.73, 1666, 880, -0.37, 0.971755725191, True, 13, 150, 12], ['min-match-4', 200, 59, 2509, 12.545, 1596, 913, -0.555, 0.957633587786, True, 8, 165, 7], ['no-overlap', 200, 59, 2609, 13.045, 1736, 873, -0.055, 0.995801526718, True, 26, 125, 25], ['lazy', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['tie-largest-distance', 200, 59, 2630, 13.15, 1750, 880, 0.05, 1.003816793893, True, 27, 122, 26], ['single-context', 200, 59, 1959, 9.795, 1042, 917, -3.305, 0.747709923664, True, 27, 122, 26], ['two-contexts', 200, 59, 2394, 11.97, 1514, 880, -1.13, 0.913740458015, True, 27, 122, 26], ['eight-contexts', 200, 59, 3514, 17.57, 2694, 820, 4.47, 1.341221374046, True, 27, 122, 26], ['no-short-distance', 200, 59, 2595, 12.975, 1734, 861, -0.125, 0.990458015267, True, 27, 122, 26], ['ring-2', 200, 59, 2610, 13.05, 1742, 868, -0.05, 0.996183206107, True, 27, 122, 26], ['ring-8', 200, 59, 2643, 13.215, 1766, 877, 0.115, 1.008778625954, True, 27, 122, 26], ['header-entry-width-3', 200, 59, 2232, 11.16, 1362, 870, -1.94, 0.851908396947, True, 27, 122, 26], ['header-entry-width-5', 200, 59, 3008, 15.04, 2138, 870, 1.94, 1.148091603053, True, 27, 122, 26], ['header-excluded', 200, 59, 870, 4.35, 0, 870, -8.75, 0.332061068702, True, 27, 122, 26], ['max-code-length-10', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['unlimited-huffman', 200, 59, 2620, 13.1, 1750, 870, 0.0, 1.0, True, 27, 122, 26], ['reversed', 200, 59, 2636, 13.18, 1750, 886, 0.08, 1.006106870229, True, 28, 120, 27], ['hapax-merged', 200, 44, 2298, 11.49, 1496, 802, -1.61, 0.877099236641, True, 32, 110, 31], ['hapax-removed', 184, 43, 2240, 12.173913043478, 1494, 746, -0.926086956522, 0.929306339197, True, 28, 104, 27], ['dis-merged', 200, 44, 2298, 11.49, 1496, 802, -1.61, 0.877099236641, True, 32, 110, 31], ['cap-2-overflow', 200, 60, 2497, 12.485, 1738, 759, -0.615, 0.953053435115, True, 30, 97, 29], ['cap-3-overflow', 200, 60, 2646, 13.23, 1752, 894, 0.13, 1.009923664122, True, 34, 116, 33], ['cap-5-overflow', 200, 60, 2691, 13.455, 1780, 911, 0.355, 1.027099236641, True, 27, 130, 26], ['first-half', 100, 29, 1509, 15.09, 1158, 351, 1.99, 1.151908396947, True, 17, 52, 17], ['second-half', 100, 40, 1697, 16.97, 1292, 405, 3.87, 1.295419847328, True, 8, 75, 7], ['even-positions', 100, 46, 1813, 18.13, 1360, 453, 5.03, 1.383969465649, True, 9, 81, 8], ['odd-positions', 100, 46, 1870, 18.7, 1402, 468, 5.6, 1.427480916031, True, 9, 82, 8]], [['N-half', 26.2, 13.1, 2.0], ['N-double', 6.55, -6.55, 0.5], ['V=V1-header-literal-entries', 1932.0, -688.0, 0.737404580153], ['V=V-V1-header-literal-entries', 2364.0, -256.0, 0.902290076336]]], [['drop-one-hapax-type', 199, 58, 2601, 13.070351758794, 1734, 867, -0.029648241206, 0.99773677548, True, 27, 121, 26], ['duplicate-hapax-occurrences', 216, 59, 2756, 12.759259259259, 1778, 978, -0.340740740741, 0.973989256432, True, 27, 138, 26]], [7.555, 5.7, 6.18, 5.7, 6.83, 7.165, 7.05, 7.91, 5.495, 5.565, 13, 5.505, 1089, 5.6, 136, 6.250198203429, 10, 6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -8.070514950468, -7.459006455286, -7.863214269709, -7.483855620108, -7.572146696895, -7.652986839539, -7.554502373515, -7.953662525139, -7.379226413868, -7.840113891886, -7.635271038618, -7.721719697373, -7.824622972313, -7.442131599278, -7.44379605861, -7.461662028552, -7.407787379715, -7.402388694199, -7.359817799962, -7.365225783101, -8.062586038357, 0.383930156453, 0.430610194253, 0.3997546359, 0.428713311442, 0.421973534588, 0.415802531333, 0.423320429503, 0.392850188921, 0.436700273751, 0.40151802352, 0.417154882548, 0.410555748292, 0.402700536465, 0.4318983512, 0.431771293236, 0.430407478736, 0.43452004735, 0.434932160748, 0.438181847331, 0.437769024191, 0.384535416919, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -91.391406520912, -84.466616489896, -89.043910617166, -84.748011188736, -85.747829135957, -86.663271878451, -85.548022860803, -90.068156694635, -83.563178451277, -88.782319376292, -86.462656183694, -87.441610384757, -88.606898484715, -84.275523748614, -84.294372270726, -84.49668849613, -83.886605996647, -83.825470683026, -83.343393154499, -83.40463375545, -91.30161864065, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, -8711.825347954455, -8712.968205097312, -8705.048205097311, -8702.998556856106, -8712.609473275063, -8715.837770314703, -8708.559176621022, -8670.684754393085, -8704.70174994822, -8719.968205097312, -8719.968205097312, -8769.021333479881, -8775.79627508831, -8779.673205097311, 0.007761173566, 0.007631007133, 0.008533060513, 0.008766506489, 0.007671865119, 0.007304176198, 0.008133176204, 0.012446907341, 0.00857252024, 0.006833737731, 0.006833737731, 0.001246800827, 0.000475164592, 3.3599211e-05], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.039694656489, 0.039694656489, 6.5, 121.0625], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.054452926209, 0.094147582697, 5.095238095238, 92.857142857143], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.045025445293, 0.13917302799, 4.369135802469, 93.111111111111], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.063352417303, 0.202525445293, 4.610648148148, 121.666666666667], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.008142493639, 0.210667938931, 4.266666666667, 4.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.023937659033, 0.234605597964, 3.484259259259, 56.333333333333], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.02010178117, 0.254707379135, 3.761904761905, 55.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.020451653944, 0.275159033079, 3.348958333333, 57.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.013740458015, 0.288899491094, 4.0, 17.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.288899491094, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.039726463104, 0.328625954198, 3.35752688172, 7.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 2, 2, 15.066666666667, 0.005750636132, 5.445049277001, -0.00196388346, 0.999639456818, 13.226130653266, 0.126130653266, 1.009628294142, 2632, 5.413849610121, -0.033163550339, 0.993911608186, 13.255102040816, 0.155102040816, 1.011839850444, 2598], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 2, 2, 6.066666666667, 0.002315521628, 5.442585834812, -0.004427325649, 0.99918720122, 13.206030150754, 0.106030150754, 1.008093904638, 2628, 5.41589081255, -0.031122347911, 0.994286346114, 13.238578680203, 0.138578680203, 1.010578525206, 2608], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 9, 8, 36.0, 0.013740458015, 5.451502606223, 0.004489445762, 1.000824203216, 13.08040201005, -0.01959798995, 0.998503970233, 2603, 5.426437828822, -0.020575331639, 0.996222639632, 13.460732984293, 0.360732984293, 1.02753686903, 2571], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 2, 0, 18.0, 0.006870229008, 5.445049277001, -0.00196388346, 0.999639456818, 13.110552763819, 0.010552763819, 1.00080555449, 2609, 5.413849610121, -0.033163550339, 0.993911608186, 13.137755102041, 0.037755102041, 1.002882068858, 2575], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 1, 2, 22.0, 0.008396946565, 5.445049277001, -0.00196388346, 0.999639456818, 13.13567839196, 0.03567839196, 1.002723541371, 2614, 5.413849610121, -0.033163550339, 0.993911608186, 13.081632653061, -0.018367346939, 0.998597912447, 2564], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 3, 1, 21.333333333333, 0.008142493639, 5.446881075878, -0.000132084582, 0.999975751007, 13.140703517588, 0.040703517588, 1.003107138747, 2615, 5.413694593809, -0.033318566651, 0.993883149229, 13.215384615385, 0.115384615385, 1.008807985907, 2577], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 2, 0, 15.0, 0.00572519084, 5.442585834812, -0.004427325649, 0.99918720122, 13.291457286432, 0.191457286432, 1.014615060033, 2645, 5.41589081255, -0.031122347911, 0.994286346114, 13.182741116751, 0.082741116751, 1.006316115783, 2597], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 3, 2, 27.5, 0.010496183206, 5.448340845001, 0.001327684541, 1.000243745426, 13.140703517588, 0.040703517588, 1.003107138747, 2615, 5.415073507865, -0.031939652596, 0.99413629972, 13.278350515464, 0.178350515464, 1.013614543165, 2576], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 12, 10, 56.0, 0.021374045802, 5.455377304777, 0.008364144317, 1.001535546926, 13.145728643216, 0.045728643216, 1.003490736123, 2616, 5.473190936578, 0.026177776117, 1.004805895515, 13.832432432432, 0.732432432432, 1.055910872705, 2559], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 2, 0, 15.0, 0.00572519084, 5.442585834812, -0.004427325649, 0.99918720122, 13.070351758794, -0.029648241206, 0.99773677548, 2601, 5.41589081255, -0.031122347911, 0.994286346114, 12.94923857868, -0.15076142132, 0.988491494556, 2551], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 10, 11, 48.083333333333, 0.018352417303, 5.455860978348, 0.008847817887, 1.001624343035, 13.140703517588, 0.040703517588, 1.003107138747, 2615, 5.483515185064, 0.036502024603, 1.006701291796, 13.782608695652, 0.682608695652, 1.052107534019, 2536], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 2, 2, 18.666666666667, 0.007124681934, 5.445049277001, -0.00196388346, 0.999639456818, 13.13567839196, 0.03567839196, 1.002723541371, 2614, 5.413849610121, -0.033163550339, 0.993911608186, 13.005102040816, -0.094897959184, 0.992755880978, 2549], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 3, 0, 20.0, 0.007633587786, 5.445049277001, -0.00196388346, 0.999639456818, 13.145728643216, 0.045728643216, 1.003490736123, 2616, 5.413849610121, -0.033163550339, 0.993911608186, 13.158163265306, 0.058163265306, 1.004439943916, 2579], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3, 2, 13.5, 0.005152671756, 5.442585834812, -0.004427325649, 0.99918720122, 13.246231155779, 0.146231155779, 1.011162683647, 2636, 5.41589081255, -0.031122347911, 0.994286346114, 13.147208121827, 0.047208121827, 1.003603673422, 2590], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3, 1, 14.333333333333, 0.005470737913, 5.442585834812, -0.004427325649, 0.99918720122, 13.180904522613, 0.080904522613, 1.006175917757, 2623, 5.41589081255, -0.031122347911, 0.994286346114, 13.253807106599, 0.153807106599, 1.011741000504, 2611], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3, 1, 15.0, 0.00572519084, 5.442585834812, -0.004427325649, 0.99918720122, 13.040201005025, -0.059798994975, 0.995435191223, 2595, 5.41589081255, -0.031122347911, 0.994286346114, 13.05076142132, -0.04923857868, 0.996241329872, 2571], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5, 6, 24.333333333333, 0.009287531807, 5.450594015935, 0.003580855474, 1.000657397985, 13.266331658291, 0.166331658291, 1.012697073152, 2640, 5.421584345186, -0.025428815275, 0.995331603849, 13.328125, 0.228125, 1.017414122137, 2559], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 7, 5, 23.916666666667, 0.009128498728, 5.449554789324, 0.002541628863, 1.000466609642, 13.150753768844, 0.050753768844, 1.0038743335, 2617, 5.417756926344, -0.029256234117, 0.994628940071, 13.341968911917, 0.241968911917, 1.018470909307, 2575], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 1, 0, 15.0, 0.00572519084, 5.442585834812, -0.004427325649, 0.99918720122, 13.150753768844, 0.050753768844, 1.0038743335, 2617, 5.41589081255, -0.031122347911, 0.994286346114, 13.126903553299, 0.026903553299, 1.002053706359, 2586], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 2, 4, 18.133333333333, 0.006921119593, 5.448340845001, 0.001327684541, 1.000243745426, 13.170854271357, 0.070854271357, 1.005408723004, 2621, 5.415073507865, -0.031939652596, 0.99413629972, 13.355670103093, 0.255670103093, 1.019516801763, 2591], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 7, 2, 29.25, 0.011164122137, 5.450594015935, 0.003580855474, 1.000657397985, 13.251256281407, 0.151256281407, 1.011546281023, 2637, 5.421584345186, -0.025428815275, 0.995331603849, 13.401041666667, 0.301041666667, 1.022980279898, 2573], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 3, 0, 20.0, 0.007633587786, 5.445049277001, -0.00196388346, 0.999639456818, 13.140703517588, 0.040703517588, 1.003107138747, 2615, 5.413849610121, -0.033163550339, 0.993911608186, 13.229591836735, 0.129591836735, 1.009892506621, 2593], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 2, 2, 9.066666666667, 0.003460559796, 5.442585834812, -0.004427325649, 0.99918720122, 13.21608040201, 0.11608040201, 1.00886109939, 2630, 5.41589081255, -0.031122347911, 0.994286346114, 13.192893401015, 0.092893401015, 1.007091099314, 2599], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 4, 2, 17.75, 0.00677480916, 5.445049277001, -0.00196388346, 0.999639456818, 13.13567839196, 0.03567839196, 1.002723541371, 2614, 5.413849610121, -0.033163550339, 0.993911608186, 13.168367346939, 0.068367346939, 1.005218881446, 2581], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 3, 0, 15.0, 0.00572519084, 5.442585834812, -0.004427325649, 0.99918720122, 13.140703517588, 0.040703517588, 1.003107138747, 2615, 5.41589081255, -0.031122347911, 0.994286346114, 13.121827411168, 0.021827411168, 1.001666214593, 2585], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 4, 3, 28.75, 0.010973282443, 5.449554789324, 0.002541628863, 1.000466609642, 13.236180904523, 0.136180904523, 1.010395488895, 2634, 5.417756926344, -0.029256234117, 0.994628940071, 13.248704663212, 0.148704663212, 1.011351501009, 2557], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 4, 1, 17.25, 0.006583969466, 5.445049277001, -0.00196388346, 0.999639456818, 13.236180904523, 0.136180904523, 1.010395488895, 2634, 5.413849610121, -0.033163550339, 0.993911608186, 13.188775510204, 0.088775510204, 1.006776756504, 2585], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5, 5, 17.083333333333, 0.006520356234, 5.448340845001, 0.001327684541, 1.000243745426, 13.261306532663, 0.161306532663, 1.012313475776, 2639, 5.415073507865, -0.031939652596, 0.99413629972, 13.278350515464, 0.178350515464, 1.013614543165, 2576], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 2, 1, 17.25, 0.006583969466, 5.445049277001, -0.00196388346, 0.999639456818, 13.236180904523, 0.136180904523, 1.010395488895, 2634, 5.413849610121, -0.033163550339, 0.993911608186, 13.270408163265, 0.170408163265, 1.013008256738, 2601]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.151111291504, 0.129591836735, -0.15076142132, 0.732432432432], [0.073453474268, 0.050753768844, -0.059798994975, 0.191457286432]])
        self.assertEqual(self.bands, [['freeze'], ['argv', 'good', 'json'], [], [], ['args', 'cols', 'i', 'isinstance', 'missing', 'resolve', 'suction', 'sys', 'walk'], ['Path', '__file__', 'append', 'check', 'contract', 'errors', 'get', 'items', 'key', 'limits', 'parent', 'path', 'print', 'v', 'want', 'x']])
        self.assertEqual(self.band_counts, [1, 3, 0, 0, 9, 16])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 10, 11, 0.682608695652, 0.040703517588], ['errors', 15, 3.736965594166, 12, 10, 0.732432432432, 0.045728643216], ['append', 9, 4.473931188332, 9, 8, 0.360732984293, -0.01959798995], ['key', 8, 4.643856189775, 5, 6, 0.228125, 0.166331658291], ['path', 8, 4.643856189775, 7, 2, 0.301041666667, 0.151256281407], ['limits', 7, 4.836501267717, 7, 5, 0.241968911917, 0.050753768844], ['v', 7, 4.836501267717, 4, 3, 0.148704663212, 0.136180904523], ['contract', 6, 5.058893689054, 3, 2, 0.178350515464, 0.040703517588], ['parent', 6, 5.058893689054, 2, 4, 0.255670103093, 0.070854271357], ['want', 6, 5.058893689054, 5, 5, 0.178350515464, 0.161306532663]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 2, 2, 0.138578680203, 0.106030150754], ['cols', 3, 6.058893689054, 2, 0, 0.082741116751, 0.191457286432], ['freeze', 3, 6.058893689054, 2, 0, -0.15076142132, -0.029648241206], ['isinstance', 3, 6.058893689054, 3, 2, 0.047208121827, 0.146231155779], ['items', 3, 6.058893689054, 3, 1, 0.153807106599, 0.080904522613], ['json', 3, 6.058893689054, 3, 1, -0.04923857868, -0.059798994975], ['missing', 3, 6.058893689054, 1, 0, 0.026903553299, 0.050753768844], ['resolve', 3, 6.058893689054, 2, 2, 0.092893401015, 0.11608040201], ['sys', 3, 6.058893689054, 3, 0, 0.021827411168, 0.040703517588], ['Path', 4, 5.643856189775, 2, 2, 0.155102040816, 0.126130653266]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-brotli" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

