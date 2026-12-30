"""Identifier-deflate parity for kinematics.py (Issue #6920, static, no sim).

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
Primary DEFLATE model: greedy LZ77 parse, window W=64 previous
positions, Lmax=16, min-match 2, overlapping matches allowed
(source start < current position; match may extend into current
positions), longest match, tie-break smallest distance; match
token (length,distance) advance by length, else literal advance 1;
one end-of-block (EOB) symbol after parse. Literal/length alphabet
in exact order: sorted distinct identifiers (V), exact length
symbols 2..16 (15, no RFC extra bits), EOB: V+16 symbols,
frequencies literal counts / match-length counts / EOB 1. Distance
alphabet exact distances 1..64, frequencies match distances.
Length-limited Huffman code lengths max 15 per alphabet separately
by deterministic package-merge (symbol items sorted weight then
alphabet order, consecutive-pair packaging level by level, merge
sort (weight,kind,key) kind symbol=0 package=1 key alphabet index
/ package creation seq, first 2M-2 items of Q_1 for M used
symbols, recursive counts = lengths; zero-frequency length 0
excluded; single used symbol length 1; empty distance alphabet no
codes). Header = 3 + 4 bits per literal/length entry (all V+16) +
4 bits per distance entry (all 64). Payload = literal code lengths
+ match (length-symbol + distance code lengths) + EOB code length.
B_deflate = header + payload.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_deflate,
B_deflate/N,redundancy B_deflate/N-H_bits,ratio,efficiency
H_bits/(B_deflate/N),excess B_deflate-N*H_bits,header,payload,
header share,payload share,payload/N,token count (parse, excl
EOB),literal count,match count,literal share,match share,covered
by literals,covered by matches,covered literal share,covered
match share,match length distribution [length,count,share of
matches],match distance distribution,match length stats
[mean,median type-7,min,max,pop std],match distance stats,
literal/length code-length distribution [length,entry count,
share of entries,Kraft contribution],distance code-length
distribution,Kraft literal/length,Kraft distance,mean code length
weighted by frequency literal/length,mean distance,literal symbol
top-10 [id,literal count,share of literals,code length],literal
bottom-10,length-symbol table used [length,frequency,code
length],distance-symbol table used,first10,last10 parse tokens
[token index,start position,kind,literal-or-[length,distance],
literal/length code length,distance code length or 0,charge,
cumulative payload bits],prefix,savings,decode,comparisons].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,tokens fully within first k positions (end<=k;
crossing token counted in first prefix >= its end),payload bits,
payload/k,(header+payload)/k, successive diff/ratio of payload,
of payload/k, of (header+payload)/k] (first diffs/ratios 0.0;
header charged once, labelled separately in the total/k column).
savings [[label,total,saving total-B_deflate,saving/total,
B_deflate/total]] vs fixed-length N*ceil(log2 V), literal-only
dynamic-Huffman (no matches, same header rule V+16 and 64
entries), stored-block 3+32+8N, 8N.
decode [ok,covered,payload consumed,payload,trailing]: Huffman-
decoding payload symbol sequence with the two canonical code
tables (codes by (length,alphabet order)) yields parse tokens
plus EOB, expanding tokens (literal appends; match copies length
symbols from distance back, overlap one at a time) equals
original, covered==N, consumed==payload, no trailing, pinned True.
comparisons [[label,total,B_deflate-total,B_deflate/total,
total-B_deflate]] vs LZSS, LZW, LZ77, adaptive-Huffman, Elias
delta/gamma/omega, package-merge L=10, Golomb m* (1..64), static
Huffman, Shannon-length, fixed, 8N, arithmetic ideal/+2, tANS
L=4096, rANS M=4096, DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C,
BWT-MTF, LZ78 as previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,delta vs
primary B_deflate/N,ratio,decode ok,token count,literal count,
match count]: W 16/32/128/256 (distance alphabet 1..W, header
distance entries W); Lmax 4/8/32 (length symbols 2..Lmax);
min-match 3/4 (length symbols min-match..16); no-overlap (source
must end before current position, length capped at distance);
lazy (defer to literal if current match >=min-match and
next-position match >=min-match and longer by >=1 -- labelled
rule); tie-break largest distance; header excluded (payload
only); header 3 bits only; header entry width 3/5; max code
length 8/10/12; fixed literal/length length ceil(log2(V+16)) and
fixed distance 6 with primary header; fixed distance 6 only;
fixed literal/length only; single combined alphabet (literals,
length symbols, distances, EOB in that order, one length-limited
Huffman max 15, header 3+4 per combined entry); reversed;
hapax-merged; hapax-removed; dis-merged (f_i<2 merged); cap
k=2,5,10 overflow symbol.
N/V rows: B_deflate denominator N/2,2N [label,value,delta,ratio];
header literal/length entries V replaced V_1 / V-V_1: recomputed
total payload+3+4*((Vx+16)+64) [label,total,delta vs B_deflate,
ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1=0).
comparators [LZSS bits/token,LZW bits/token,LZ77 bits/token,
adaptive-Huffman bits/token,Elias delta/gamma/omega bits/token,
package-merge L=10 bits/token,Golomb bits/token,m*,tANS
bits/token,E,rANS bits/token,E,DMC bits/token,states,Re-Pair
B_rep/N,G/N,CTW D=2 bits/token,PPM K=2 PPM-C bits/token,
escapes/token,BWT-MTF bits/token,R/M,LZ78 bits/token,normalized
complexity,Huffman L_huff,redundancy,Shannon expected,fixed
bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive arithmetic
alpha=0.5,simple-good-turing H_sgt,H_full,stupid-backoff,Katz,
Jelinek-Mercer,Kneser-Ney,modified,Witten-Bell H_wb,H_full_wb,
Perks,Laplace,Jeffreys,Wolpert-Wolf,NSB,Miller-Madow,
Panzeri-Treves,Grassberger,Hausser-Strimmer,Chao-Shen,jackknife,
Renyi-2,Basharin sd_b,Var_b,Simpson,Gini-Simpson,Berger-Parker,
Chao1,Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge,Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (as previously defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_deflate/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_deflate/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,DEFLATE bits share (each token
payload charge allocated equally across covered positions and
header equally across all N positions, allocated bits summed over
f_i==k / B_deflate),cum,mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,tokens covering type (token span contains type at least
once),covered occurrences inside matches,allocated DEFLATE bits,
share B_deflate,loo H_bits,delta,ratio,B_deflate/N',delta,ratio,
B' loo,lot H_bits,delta,ratio,B_deflate/N',delta,ratio,B' lot]
loo=remove first occurrence full DEFLATE rerun, lot=exclude all
occurrences rerun.
Agg count+mean/median/min/max lot B_deflate/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
tokens covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-deflate anchors in repo Markdown
(code search total_count=0) -- code-only divergence pinned.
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
    # ---- identifier-deflate primary (overrides lzss) ----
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
        # deterministic package-merge: symbol items sorted weight then
        # alphabet order, consecutive-pair packaging level by level,
        # merge sort (weight,kind,key) kind symbol=0 package=1, key =
        # alphabet index (symbols) / creation seq (packages), first
        # 2M-2 items of Q_1, recursive counts = lengths. Zero-frequency
        # symbols length 0 excluded; single used symbol length 1;
        # empty alphabet / no used symbols -> all zero.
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
    def _deflate_encode(tokens,W=64,Lmax=16,min_match=2,overlap=True,
                        lazy=False,tie_largest=False,
                        header_mode="primary",entry_width=4,max_len=15,
                        fixed_litlen=False,fixed_dist=False,
                        combined=False,no_matches=False,collect=True):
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
        # parse: (start0, kind, value, span) value=id or (length,dist)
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
        lit_ids=sorted(fr)
        length_syms=list(range(min_match,Lmax+1))
        litlen_alpha=([("L",a) for a in lit_ids]
                      +[("len",l) for l in length_syms]+[("EOB",)])
        dist_alpha=list(range(1,W+1))
        ll_freq={s:0 for s in litlen_alpha}
        d_freq={d:0 for d in dist_alpha}
        for _st,kind,val,_span in parse:
            if kind=="literal":
                ll_freq[("L",val)]+=1
            else:
                ll_freq[("len",val[0])]+=1; d_freq[val[1]]+=1
        ll_freq[("EOB",)]=1
        if combined:
            comb_alpha=([("L",a) for a in lit_ids]
                        +[("len",l) for l in length_syms]
                        +[("dist",d) for d in dist_alpha]+[("EOB",)])
            comb_freq={s:0 for s in comb_alpha}
            for s,c in ll_freq.items(): comb_freq[s]=c
            for d,c in d_freq.items(): comb_freq[("dist",d)]=c
            comb_lens=_pm_lengths_alpha(comb_alpha,comb_freq,max_len)
            ll_lens={s:comb_lens[s] for s in litlen_alpha}
            d_lens={d:comb_lens[("dist",d)] for d in dist_alpha}
            header=(0 if header_mode=="none" else
                    3 if header_mode=="3only" else
                    3+entry_width*len(comb_alpha))
        else:
            comb_alpha=None; comb_lens=None
            if fixed_litlen:
                fl=clog2(len(litlen_alpha))
                ll_lens={s:fl for s in litlen_alpha}
            else:
                ll_lens=_pm_lengths_alpha(litlen_alpha,ll_freq,max_len)
            if fixed_dist:
                d_lens={d:6 for d in dist_alpha}
            else:
                d_lens=_pm_lengths_alpha(dist_alpha,d_freq,max_len)
            header=(0 if header_mode=="none" else
                    3 if header_mode=="3only" else
                    3+entry_width*(len(litlen_alpha)+W))
        toks=[]; payload=0
        for idx,(st,kind,val,span) in enumerate(parse):
            if kind=="literal":
                llc=ll_lens[("L",val)]; dc=0; charge=llc
                shown=val
            else:
                llc=ll_lens[("len",val[0])]; dc=d_lens[val[1]]
                charge=llc+dc; shown=[val[0],val[1]]
            payload+=charge
            if collect:
                toks.append([idx+1,st+1,kind,shown,llc,dc,charge,payload])
        eob_len=ll_lens[("EOB",)]
        payload+=eob_len
        B=header+payload
        # decode check: Huffman-decode payload symbol sequence with the
        # code tables -> parse tokens + EOB; expand -> original.
        dec_ok=True; covered=0; consumed=payload
        if collect:
            if combined:
                cw=_canonical_alpha(comb_alpha,comb_lens)
                bits=[]
                for _st,kind,val,_span in parse:
                    if kind=="literal":
                        bits.append(cw[("L",val)])
                    else:
                        bits.append(cw[("len",val[0])])
                        bits.append(cw[("dist",val[1])])
                bits.append(cw[("EOB",)])
                bitstr="".join(bits)
                rev={c:s for s,c in cw.items()}
                out=[]; pos=0; pending_len=None; seen_eob=False
                while pos<len(bitstr):
                    cur=""; found=None
                    while pos<len(bitstr):
                        cur+=bitstr[pos]; pos+=1
                        if cur in rev:
                            found=rev[cur]; break
                        if len(cur)>max(comb_lens.values(),default=0):
                            break
                    if found is None:
                        dec_ok=False; break
                    if pending_len is not None:
                        if found[0]!="dist" or found[1]>len(out):
                            dec_ok=False; break
                        for _ in range(pending_len):
                            out.append(out[-found[1]]); covered+=1
                        pending_len=None
                    elif found[0]=="L":
                        out.append(found[1]); covered+=1
                    elif found[0]=="len":
                        pending_len=found[1]
                    elif found[0]=="EOB":
                        seen_eob=True; break
                    else:
                        dec_ok=False; break
                consumed=pos
                dec_ok=bool(dec_ok and seen_eob and pending_len is None
                            and out==tokens and covered==N
                            and consumed==payload==len(bitstr))
            else:
                cw_ll=_canonical_alpha(litlen_alpha,ll_lens)
                cw_d=_canonical_alpha(dist_alpha,d_lens)
                bits=[]
                for _st,kind,val,_span in parse:
                    if kind=="literal":
                        bits.append(cw_ll[("L",val)])
                    else:
                        bits.append(cw_ll[("len",val[0])])
                        bits.append(cw_d[val[1]])
                bits.append(cw_ll[("EOB",)])
                bitstr="".join(bits)
                rev_ll={c:s for s,c in cw_ll.items()}
                rev_d={c:s for s,c in cw_d.items()}
                out=[]; pos=0; seen_eob=False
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
                max_ll=max(ll_lens.values(),default=0)
                max_d=max(d_lens.values(),default=0)
                while pos<len(bitstr):
                    sym=read_code(rev_ll,max_ll)
                    if sym is None:
                        dec_ok=False; break
                    if sym[0]=="L":
                        out.append(sym[1]); covered+=1
                    elif sym[0]=="len":
                        dist=read_code(rev_d,max_d)
                        if dist is None or dist>len(out):
                            dec_ok=False; break
                        for _ in range(sym[1]):
                            out.append(out[-dist]); covered+=1
                    elif sym[0]=="EOB":
                        seen_eob=True; break
                    else:
                        dec_ok=False; break
                consumed=pos
                dec_ok=bool(dec_ok and seen_eob and out==tokens
                            and covered==N
                            and consumed==payload==len(bitstr))
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter()
        if collect:
            hdr_per=div(header,N)
            for a in fr:
                attr[a]=fr[a]*hdr_per
            for t in toks:
                start=t[1]-1
                if t[2]=="literal":
                    span=[tokens[start]]; lit_counts[tokens[start]]+=1
                else:
                    span=tokens[start:start+t[3][0]]
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                for a in span:
                    attr[a]=attr.get(a,0.0)+t[6]/len(span)
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for p in parse if p[1]=="match")
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,tokens=toks,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_lit=len(parse)-n_match,n_match=n_match,
                    litlen_alpha=litlen_alpha,ll_freq=ll_freq,
                    ll_lens=ll_lens,dist_alpha=dist_alpha,
                    d_freq=d_freq,d_lens=d_lens,eob_len=eob_len)
    def deflate_total_fast(tokens):
        return _deflate_encode(tokens,collect=False)["B"]
    prim_df=_deflate_encode(seq)
    B_df=prim_df["B"]; bpt_df=prim_df["bpt"]
    header_df=prim_df["header"]; payload_df=prim_df["payload"]
    B_lzss_tot=_lzss_total(seq); bpt_lzss=div(B_lzss_tot,total)
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim_df["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim_df["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim_df["match_cov"].get(a,0) for a in freq}
    _toks=prim_df["tokens"]
    _matches=[t for t in _toks if t[2]=="match"]
    _lits=[t for t in _toks if t[2]=="literal"]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _mlens=[t[3][0] for t in _matches]; _mdists=[t[3][1] for t in _matches]
    _mld=collections.Counter(_mlens); _mdd=collections.Counter(_mdists)
    match_len_dist=[[l,_mld[l],r(div(_mld[l],len(_matches)))]
                    for l in sorted(_mld)]
    match_dist_dist=[[d,_mdd[d],r(div(_mdd[d],len(_matches)))]
                     for d in sorted(_mdd)]
    def _cl_dist(alphabet,lens):
        cnt=collections.Counter(lens[s] for s in alphabet)
        return [[l,cnt[l],r(div(cnt[l],len(alphabet))),
                 r(cnt[l]*(2.0**(-l)) if l>0 else 0.0)]
                for l in sorted(cnt)]
    ll_cl_dist=_cl_dist(prim_df["litlen_alpha"],prim_df["ll_lens"])
    d_cl_dist=_cl_dist(prim_df["dist_alpha"],prim_df["d_lens"])
    kraft_ll=sum(2.0**(-prim_df["ll_lens"][s])
                 for s in prim_df["litlen_alpha"]
                 if prim_df["ll_lens"][s]>0)
    kraft_d=sum(2.0**(-prim_df["d_lens"][d])
                for d in prim_df["dist_alpha"]
                if prim_df["d_lens"][d]>0)
    _ll_used=sum(prim_df["ll_freq"].values())
    _d_used=sum(prim_df["d_freq"].values())
    mean_ll_cl=div(sum(prim_df["ll_freq"][s]*prim_df["ll_lens"][s]
                       for s in prim_df["litlen_alpha"]),_ll_used)
    mean_d_cl=div(sum(prim_df["d_freq"][d]*prim_df["d_lens"][d]
                      for d in prim_df["dist_alpha"]),_d_used)
    _lc=prim_df["lit_counts"]
    lit_top=[[a,_lc[a],r(div(_lc[a],len(_lits))),
              prim_df["ll_lens"][("L",a)]]
             for a in sorted(_lc,key=lambda a:(-_lc[a],a))[:10]]
    lit_bot=[[a,_lc[a],r(div(_lc[a],len(_lits))),
              prim_df["ll_lens"][("L",a)]]
             for a in sorted(_lc,key=lambda a:(_lc[a],a))[:10]]
    length_table=[[l,prim_df["ll_freq"][("len",l)],
                   prim_df["ll_lens"][("len",l)]]
                  for l in range(2,17)
                  if prim_df["ll_freq"].get(("len",l),0)>0]
    dist_table=[[d,prim_df["d_freq"][d],prim_df["d_lens"][d]]
                for d in prim_df["dist_alpha"]
                if prim_df["d_freq"].get(d,0)>0]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[t for t in _toks
                 if t[1]+(t[3][0] if t[2]=="match" else 1)-1<=k]
        bits=sum(t[6] for t in in_pref)
        cur=[float(bits),div(bits,k),div(header_df+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only_df=_deflate_encode(seq,no_matches=True,collect=False)["B"]
    savings=[[lab,tot,tot-B_df,r(div(tot-B_df,tot)),r(div(B_df,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only-dynamic",_lit_only_df),
                             ("stored-block",3+32+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("lzss",float(B_lzss_tot)),("lzw",float(B_lzwtot)),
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
    comparisons=[[lab,r(tot),r(B_df-tot),r(div(B_df,tot)),
                  r(tot-B_df)] for lab,tot in comp_totals]
    _cov_lit=len(_lits); _cov_match=sum(_mlens)
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_df,r(bpt_df),r(bpt_df-Hbits),r(div(bpt_df,Hbits)),
          r(div(Hbits,bpt_df)),r(B_df-total*Hbits),
          header_df,payload_df,r(div(header_df,B_df)),
          r(div(payload_df,B_df)),r(div(payload_df,total)),
          len(_toks),len(_lits),len(_matches),
          r(div(len(_lits),len(_toks))),r(div(len(_matches),len(_toks))),
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          match_len_dist,match_dist_dist,
          _stats5(_mlens),_stats5(_mdists),
          ll_cl_dist,d_cl_dist,r(kraft_ll),r(kraft_d),
          r(mean_ll_cl),r(mean_d_cl),
          lit_top,lit_bot,length_table,dist_table,
          _toks[:10],_toks[-10:] if total else [],
          prefix,savings,
          [prim_df["dec_ok"],prim_df["covered"],prim_df["consumed"],
           payload_df,0],comparisons]
    def variant_row_df(label,tokens,**kw):
        vm=_deflate_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_df),r(div(vm["bpt"],bpt_df)),
                vm["dec_ok"],len(vm["tokens"]),vm["n_lit"],
                vm["n_match"]]
    variants=[]
    for Wx in (16,32,128,256):
        variants.append(variant_row_df(f"W-{Wx}",seq,W=Wx))
    for Lx in (4,8,32):
        variants.append(variant_row_df(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (3,4):
        variants.append(variant_row_df(f"min-match-{mm}",seq,
                                       min_match=mm))
    variants.append(variant_row_df("no-overlap",seq,overlap=False))
    variants.append(variant_row_df("lazy",seq,lazy=True))
    variants.append(variant_row_df("tie-largest-distance",seq,
                                   tie_largest=True))
    variants.append(variant_row_df("header-excluded",seq,
                                   header_mode="none"))
    variants.append(variant_row_df("header-3-bits-only",seq,
                                   header_mode="3only"))
    for ew in (3,5):
        variants.append(variant_row_df(f"header-entry-width-{ew}",seq,
                                       entry_width=ew))
    for ml in (8,10,12):
        variants.append(variant_row_df(f"max-code-length-{ml}",seq,
                                       max_len=ml))
    variants.append(variant_row_df("fixed-litlen-and-distance",seq,
                                   fixed_litlen=True,fixed_dist=True))
    variants.append(variant_row_df("fixed-distance-6-only",seq,
                                   fixed_dist=True))
    variants.append(variant_row_df("fixed-litlen-only",seq,
                                   fixed_litlen=True))
    variants.append(variant_row_df("single-combined-alphabet",seq,
                                   combined=True))
    variants.append(variant_row_df("reversed",list(reversed(seq))))
    variants.append(variant_row_df("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_df("hapax-removed",
                                   [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_df("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_df(f"cap-{cap}-overflow",toks2))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_df,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_df),r(div(val,bpt_df))])
    for lab,Vx in [("V=V1-header-litlen-entries",V1),
                   ("V=V-V1-header-litlen-entries",n-V1)]:
        tot=payload_df+3+4*((Vx+16)+64)
        nv_rows.append([lab,r(float(tot)),r(tot-B_df),r(div(tot,B_df))])
    sens=[variant_row_df("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_df("remove-first-hapax",rm))
    B_pm=B_df; bpt0=bpt_df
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
    comparators=([r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=deflate_total_fast(tokens)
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


class TestKinematicsIdentDeflate(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1607, 7.995024875622, 2.641868164454, 1.493515939659, 0.669560982542, 531.015501055179, 555, 1052, 0.345364032358, 0.654635967642, 5.233830845771, 170, 145, 25, 0.852941176471, 0.147058823529, 145, 56, 0.721393034826, 0.278606965174, [[2, 19, 0.76], [3, 6, 0.24]], [[2, 1, 0.04], [3, 3, 0.12], [5, 2, 0.08], [6, 1, 0.04], [7, 2, 0.08], [8, 1, 0.04], [9, 1, 0.04], [11, 2, 0.08], [16, 1, 0.04], [18, 1, 0.04], [22, 1, 0.04], [24, 1, 0.04], [27, 1, 0.04], [29, 1, 0.04], [30, 2, 0.08], [34, 1, 0.04], [48, 1, 0.04], [49, 1, 0.04], [63, 1, 0.04]], [2.24, 2.0, 2, 3, 0.427083130081], [18.8, 11.0, 2, 63, 16.255460620973], [[0, 13, 0.175675675676, 0.0], [3, 1, 0.013513513514, 0.125], [4, 2, 0.027027027027, 0.125], [5, 2, 0.027027027027, 0.0625], [6, 32, 0.432432432432, 0.5], [7, 24, 0.324324324324, 0.1875]], [[0, 45, 0.703125, 0.0], [3, 1, 0.015625, 0.125], [4, 10, 0.15625, 0.625], [5, 8, 0.125, 0.25]], 1.0, 1.0, 5.538011695906, 4.2, [['np', 11, 0.075862068966, 4], ['p', 10, 0.068965517241, 4], ['u', 5, 0.034482758621, 5], ['A', 4, 0.027586206897, 6], ['L1', 4, 0.027586206897, 6], ['e', 4, 0.027586206897, 6], ['h2', 4, 0.027586206897, 6], ['phi', 4, 0.027586206897, 6], ['qs', 4, 0.027586206897, 6], ['r2', 4, 0.027586206897, 6]], [['ValueError', 1, 0.006896551724, 7], ['__name__', 1, 0.006896551724, 7], ['abs', 1, 0.006896551724, 7], ['arctan2', 1, 0.006896551724, 7], ['array', 1, 0.006896551724, 7], ['asarray', 1, 0.006896551724, 7], ['deg2rad', 1, 0.006896551724, 7], ['enumerate', 1, 0.006896551724, 7], ['float', 1, 0.006896551724, 7], ['key', 1, 0.006896551724, 7]], [[2, 19, 3], [3, 6, 5]], [[2, 1, 5], [3, 3, 3], [5, 2, 4], [6, 1, 5], [7, 2, 4], [8, 1, 5], [9, 1, 5], [11, 2, 4], [16, 1, 5], [18, 1, 5], [22, 1, 5], [24, 1, 5], [27, 1, 4], [29, 1, 4], [30, 2, 4], [34, 1, 4], [48, 1, 4], [49, 1, 4], [63, 1, 4]], [[1, 1, 'literal', 'Rb', 7, 0, 7, 7], [2, 2, 'literal', 'Rp', 6, 0, 6, 13], [3, 3, 'literal', 'L1', 6, 0, 6, 19], [4, 4, 'literal', 'L2', 6, 0, 6, 25], [5, 5, 'literal', 'ZB', 7, 0, 7, 32], [6, 6, 'literal', 'PHIS', 6, 0, 6, 38], [7, 7, 'literal', 'deg2rad', 7, 0, 7, 45], [8, 8, 'literal', 'np', 4, 0, 4, 49], [9, 9, 'literal', 'ik', 6, 0, 6, 55], [10, 10, 'literal', 'p', 4, 0, 4, 59]], [[161, 192, 'literal', 'u', 5, 0, 5, 991], [162, 193, 'literal', 'print', 6, 0, 6, 997], [163, 194, 'literal', 'i', 6, 0, 6, 1003], [164, 195, 'literal', 'round', 6, 0, 6, 1009], [165, 196, 'literal', 'norm', 7, 0, 7, 1016], [166, 197, 'literal', 'linalg', 7, 0, 7, 1023], [167, 198, 'literal', 'np', 4, 0, 4, 1027], [168, 199, 'literal', 'e', 6, 0, 6, 1033], [169, 200, 'literal', 'i', 6, 0, 6, 1039], [170, 201, 'literal', 'A', 6, 0, 6, 1045]], [[1, 1, 7, 7.0, 562.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 13, 6.5, 284.0, 6.0, 1.857142857143, -0.5, 0.928571428571, -278.0, 0.505338078292], [4, 4, 25, 6.25, 145.0, 12.0, 1.923076923077, -0.25, 0.961538461538, -139.0, 0.510563380282], [8, 8, 49, 6.125, 75.5, 24.0, 1.96, -0.125, 0.98, -69.5, 0.520689655172], [16, 16, 92, 5.75, 40.4375, 43.0, 1.877551020408, -0.375, 0.938775510204, -35.0625, 0.53559602649], [32, 31, 178, 5.5625, 22.90625, 86.0, 1.934782608696, -0.1875, 0.967391304348, -17.53125, 0.566460587326], [64, 54, 327, 5.109375, 13.78125, 149.0, 1.837078651685, -0.453125, 0.918539325843, -9.125, 0.601637107776], [128, 105, 659, 5.1484375, 9.484375, 332.0, 2.015290519878, 0.0390625, 1.007645259939, -4.296875, 0.68820861678], [201, 170, 1045, 5.199004975124, 7.960199004975, 386.0, 1.585735963581, 0.050567475124, 1.009821907156, -1.524175995025, 0.839296105961]], [['fixed-length', 1206, -401, -0.332504145937, 1.332504145937], ['literal-only-dynamic', 1646, 39, 0.023693803159, 0.976306196841], ['stored-block', 1643, 36, 0.021911138162, 0.978088861838], ['bytes8', 1608, 1, 0.000621890547, 0.999378109453]], [True, 201, 1052, 1052, 0], [['lzss', 1290.0, 317.0, 1.245736434109, -317.0], ['lzw', 1250.0, 357.0, 1.2856, -357.0], ['lz77', 1290.0, 317.0, 1.245736434109, -317.0], ['adaptive-huffman', 1360.0, 247.0, 1.181617647059, -247.0], ['elias-delta', 1383.0, 224.0, 1.161966738973, -224.0], ['elias-gamma', 1365.0, 242.0, 1.177289377289, -242.0], ['elias-omega', 1527.0, 80.0, 1.052390307793, -80.0], ['package-merge', 1082.0, 525.0, 1.485212569316, -525.0], ['golomb', 1110.0, 497.0, 1.447747747748, -497.0], ['huffman', 1082.0, 525.0, 1.485212569316, -525.0], ['shannon-length', 1175.0, 432.0, 1.367659574468, -432.0], ['fixed', 1206.0, 401.0, 1.332504145937, -401.0], ['bytes8', 1608.0, -1.0, 0.999378109453, 1.0], ['arithmetic-ideal', 1075.984498944821, 531.015501055179, 1.493515939659, -531.015501055179], ['arithmetic-terminated', 1077.984498944821, 529.015501055179, 1.490744998256, -529.015501055179], ['tans', 1088.0, 519.0, 1.477022058824, -519.0], ['rans', 1104.0, 503.0, 1.455615942029, -503.0], ['dmc', 1248.536203670744, 358.463796329256, 1.287107250295, -358.463796329256], ['repair', 1274.0, 333.0, 1.261381475667, -333.0], ['ctw', 1099.429400507843, 507.570599492157, 1.461667296925, -507.570599492157], ['ppm', 1200.053111120161, 406.946888879839, 1.339107398755, -406.946888879839], ['bwt-mtf', 1038.47432397921, 568.52567602079, 1.547462429155, -568.52567602079], ['lz78', 1374.0, 233.0, 1.169577874818, -233.0]]], [[['W-16', 201, 58, 1437, 7.149253731343, 363, 1074, -0.845771144279, 0.894212818917, True, 183, 168, 15], ['W-32', 201, 58, 1484, 7.383084577114, 427, 1057, -0.611940298507, 0.923459863099, True, 174, 153, 21], ['W-128', 201, 58, 1855, 9.228855721393, 811, 1044, 1.233830845771, 1.154324828874, True, 167, 141, 26], ['W-256', 201, 58, 2319, 11.537313432836, 1323, 996, 3.542288557214, 1.443061605476, True, 156, 130, 26], ['Lmax-4', 201, 58, 1559, 7.756218905473, 507, 1052, -0.238805970149, 0.970130678283, True, 170, 145, 25], ['Lmax-8', 201, 58, 1575, 7.835820895522, 523, 1052, -0.1592039801, 0.980087118855, True, 170, 145, 25], ['Lmax-32', 201, 58, 1671, 8.313432835821, 619, 1052, 0.318407960199, 1.03982576229, True, 170, 145, 25], ['min-match-3', 201, 58, 1614, 8.029850746269, 551, 1063, 0.034825870647, 1.00435594275, True, 189, 183, 6], ['min-match-4', 201, 58, 1638, 8.149253731343, 547, 1091, 0.154228855721, 1.019290603609, True, 201, 201, 0], ['no-overlap', 201, 58, 1607, 7.995024875622, 555, 1052, 0.0, 1.0, True, 170, 145, 25], ['lazy', 201, 58, 1607, 7.995024875622, 555, 1052, 0.0, 1.0, True, 170, 145, 25], ['tie-largest-distance', 201, 58, 1605, 7.985074626866, 555, 1050, -0.009950248756, 0.998755444928, True, 170, 145, 25], ['header-excluded', 201, 58, 1052, 5.233830845771, 0, 1052, -2.761194029851, 0.654635967642, True, 170, 145, 25], ['header-3-bits-only', 201, 58, 1055, 5.248756218905, 3, 1052, -2.746268656716, 0.656502800249, True, 170, 145, 25], ['header-entry-width-3', 201, 58, 1469, 7.308457711443, 417, 1052, -0.686567164179, 0.914125700062, True, 170, 145, 25], ['header-entry-width-5', 201, 58, 1745, 8.681592039801, 693, 1052, 0.686567164179, 1.085874299938, True, 170, 145, 25], ['max-code-length-8', 201, 58, 1607, 7.995024875622, 555, 1052, 0.0, 1.0, True, 170, 145, 25], ['max-code-length-10', 201, 58, 1607, 7.995024875622, 555, 1052, 0.0, 1.0, True, 170, 145, 25], ['max-code-length-12', 201, 58, 1607, 7.995024875622, 555, 1052, 0.0, 1.0, True, 170, 145, 25], ['fixed-litlen-and-distance', 201, 58, 1902, 9.462686567164, 555, 1347, 1.467661691542, 1.183571873055, True, 170, 145, 25], ['fixed-distance-6-only', 201, 58, 1652, 8.218905472637, 555, 1097, 0.223880597015, 1.02800248911, True, 170, 145, 25], ['fixed-litlen-only', 201, 58, 1857, 9.238805970149, 555, 1302, 1.243781094527, 1.155569383945, True, 170, 145, 25], ['single-combined-alphabet', 201, 58, 1714, 8.52736318408, 555, 1159, 0.532338308458, 1.066583696329, True, 170, 145, 25], ['reversed', 201, 58, 1609, 8.004975124378, 555, 1054, 0.009950248756, 1.001244555072, True, 171, 147, 24], ['hapax-merged', 201, 47, 1514, 7.532338308458, 511, 1003, -0.462686567164, 0.942128189172, True, 165, 135, 30], ['hapax-removed', 189, 46, 1447, 7.656084656085, 507, 940, -0.338940219537, 0.957606108197, True, 156, 129, 27], ['dis-merged', 201, 47, 1514, 7.532338308458, 511, 1003, -0.462686567164, 0.942128189172, True, 165, 135, 30], ['cap-2-overflow', 201, 59, 1431, 7.119402985075, 559, 872, -0.875621890547, 0.890479153703, True, 139, 110, 29], ['cap-5-overflow', 201, 59, 1603, 7.975124378109, 559, 1044, -0.019900497512, 0.997510889857, True, 168, 141, 27], ['cap-10-overflow', 201, 59, 1624, 8.07960199005, 559, 1065, 0.084577114428, 1.010578718108, True, 172, 148, 24]], [['N-half', 15.990049751244, 7.995024875622, 2.0], ['N-double', 3.997512437811, -3.997512437811, 0.5], ['V=V1-header-litlen-entries', 1423.0, -184.0, 0.885500933416], ['V=V-V1-header-litlen-entries', 1559.0, -48.0, 0.970130678283]]], [['append-hapax', 202, 59, 1620, 8.019801980198, 559, 1061, 0.024777104576, 1.003099065351, True, 171, 146, 25], ['remove-first-hapax', 200, 57, 1594, 7.97, 551, 1043, -0.025024875622, 0.996869943995, True, 169, 144, 25]], [6.417910447761, 6.218905472637, 6.417910447761, 6.766169154229, 6.880597014925, 6.791044776119, 7.597014925373, 5.383084577114, 5.522388059701, 14, 5.412935323383, 1076, 5.492537313433, 134, 6.211622903835, 9, 6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -3.0191191999, -2.562339994456, -2.948246740245, -2.49104507335, -2.553774232464, -2.641868164454, -2.502320217944, -2.864509651757, -2.428751363293, -2.825217232384, -2.60722127549, -2.70019853966, -2.809128746749, -2.423056852525, -2.437306927313, -2.453842765311, -2.362654563042, -2.449823422315, -2.324434284621, -2.370415932084, -3.273180060764, 0.622375258756, 0.679508189866, 0.631239829005, 0.688425600658, 0.6805795764, 0.669560982542, 0.68701533055, 0.641713478529, 0.696217159912, 0.6466280873, 0.67389453866, 0.662265148431, 0.648640399442, 0.696929416703, 0.695147048917, 0.693078782933, 0.704484401262, 0.69358151345, 0.709264909018, 0.703513626416, 0.590597889102, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -30.232600669753, -25.658543668997, -29.522904023362, -24.944616613825, -25.572768565535, -26.45491613604, -25.057522703798, -28.684384644068, -24.32082512509, -28.290921535922, -26.107972047673, -27.039019917233, -28.129816018259, -24.263801914458, -24.406498108955, -24.572083285899, -23.6589505732, -24.531834728726, -23.276223579499, -23.736670714519, -32.776693845195, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -192.618706121927, -193.236353180751, -185.178407614465, -189.05940263934, -189.735822680214, -193.436166439388, -192.787735140037, -142.650621015544, -180.15433222422, -185.118706121927, -185.118706121927, -244.370691254183, -251.027701549948, -254.830148907997, 0.244983995686, 0.242562977376, 0.274148060605, 0.25893555391, 0.25628416056, 0.241779760568, 0.244321445218, 0.440846094024, 0.293841149625, 0.274382075168, 0.274382075168, 0.042129466048, 0.016035690343, 0.001131070388], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.072890061206, 0.072890061206, 9.761194029851, 106.833333333333], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.180061113227, 0.252951174433, 9.042444029851, 85.4375], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.240564445972, 0.493515620405, 8.59082365948, 67.533333333333], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.084118920023, 0.577634540428, 8.448694029851, 54.5], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.118043881402, 0.69567842183, 7.587860696517, 60.4], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029081413096, 0.724759834926, 7.788971807629, 25.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031629345494, 0.75638918042, 7.261194029851, 29.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.036355249267, 0.792744429687, 7.302860696517, 27.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.037036349057, 0.829780778745, 6.613045881703, 30.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.829780778745, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.165863278505, 0.99564405725, 6.501031428225, 9.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 35.044776119403, 0.021807576926, 5.350697297353, -0.002459413815, 0.999540567566, 8.005, 0.009975124378, 1.001247666459, 1601, 5.31810821041, -0.035048500758, 0.993452741504, 7.984771573604, -0.010253302018, 0.998717539698, 1573], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 35.044776119403, 0.021807576926, 5.350697297353, -0.002459413815, 0.999540567566, 8.005, 0.009975124378, 1.001247666459, 1601, 5.31810821041, -0.035048500758, 0.993452741504, 7.994923857868, -0.000101017754, 0.999987364923, 1575], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.015, 0.019975124378, 1.002498444306, 1603, 5.320659632807, -0.032497078361, 0.993929361662, 7.994949494949, -7.5380672e-05, 0.999990571552, 1583], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 4, 35.139303482587, 0.02186639918, 5.352519937236, -0.000636773932, 0.999881047022, 8.01, 0.014975124378, 1.001873055383, 1602, 5.31742795377, -0.035728757398, 0.99332566571, 8.040816326531, 0.045791450909, 1.005727493237, 1576], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 9, 8, 59.517412935323, 0.037036349057, 5.357118359929, 0.003961648761, 1.000740058432, 8.035, 0.039975124378, 1.005, 1607, 5.327943927965, -0.025212783203, 0.995290109264, 8.140625, 0.145600124378, 1.018211341008, 1563], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.969696969697, -0.025327905925, 0.996832041636, 1578], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 7.99, -0.005024875622, 0.999371499689, 1598, 5.320659632807, -0.032497078361, 0.993929361662, 7.989898989899, -0.005125885723, 0.999358865569, 1582], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 7.995, -2.4875622e-05, 0.999996888612, 1599, 5.320659632807, -0.032497078361, 0.993929361662, 7.969696969697, -0.025327905925, 0.996832041636, 1578], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 23.283582089552, 0.014488850087, 5.348246172375, -0.004910538793, 0.999082683535, 8.03, 0.034975124378, 1.004374611077, 1606, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 2, 30.044776119403, 0.018696189247, 5.350697297353, -0.002459413815, 0.999540567566, 8.025, 0.029975124378, 1.003749222153, 1605, 5.31810821041, -0.035048500758, 0.993452741504, 8.030456852792, 0.03543197717, 1.004431753212, 1582], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.015, 0.019975124378, 1.002498444306, 1603, 5.320659632807, -0.032497078361, 0.993929361662, 7.994949494949, -7.5380672e-05, 0.999990571552, 1583], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 3, 36.139303482587, 0.022488676716, 5.352519937236, -0.000636773932, 0.999881047022, 8.02, 0.024975124378, 1.00312383323, 1604, 5.31742795377, -0.035728757398, 0.99332566571, 8.010204081633, 0.015179206011, 1.001898581461, 1570], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 3, 36.139303482587, 0.022488676716, 5.352519937236, -0.000636773932, 0.999881047022, 8.02, 0.024975124378, 1.00312383323, 1604, 5.31742795377, -0.035728757398, 0.99332566571, 8.010204081633, 0.015179206011, 1.001898581461, 1570], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 35.044776119403, 0.021807576926, 5.350697297353, -0.002459413815, 0.999540567566, 8.005, 0.009975124378, 1.001247666459, 1601, 5.31810821041, -0.035048500758, 0.993452741504, 7.994923857868, -0.000101017754, 0.999987364923, 1575], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 41.139303482587, 0.025600064395, 5.352519937236, -0.000636773932, 0.999881047022, 8.0, 0.004975124378, 1.000622277536, 1600, 5.31742795377, -0.035728757398, 0.99332566571, 8.025510204082, 0.03048532846, 1.003813037349, 1573], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 8.005, 0.009975124378, 1.001247666459, 1601, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 26.283582089552, 0.016355682694, 5.348246172375, -0.004910538793, 0.999082683535, 7.995, -2.4875622e-05, 0.999996888612, 1599, 5.320659632807, -0.032497078361, 0.993929361662, 7.984848484848, -0.010176390773, 0.998727159586, 1581], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 26, 15, 166.791044776119, 0.103790320334, 5.365046874501, 0.011890163332, 1.00222114987, 8.015, 0.019975124378, 1.002498444306, 1603, 5.510265635772, 0.157108924604, 1.029348837159, 8.577142857143, 0.582117981521, 1.072810027558, 1501], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 15, 5, 99.751243781095, 0.062072958171, 5.360973684991, 0.007816973822, 1.001460254994, 8.015, 0.019975124378, 1.002498444306, 1603, 5.371021542033, 0.017864830864, 1.003337251612, 8.209677419355, 0.214652543733, 1.026848264649, 1527], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 24.283582089552, 0.015111127623, 5.348246172375, -0.004910538793, 0.999082683535, 8.0, 0.004975124378, 1.000622277536, 1600, 5.320659632807, -0.032497078361, 0.993929361662, 8.0, 0.004975124378, 1.000622277536, 1584], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 8, 4, 58.422885572139, 0.036355249267, 5.356214312592, 0.003057601424, 1.000571177268, 8.005, 0.009975124378, 1.001247666459, 1601, 5.323664856013, -0.029491855155, 0.994490754382, 8.088082901554, 0.093058025933, 1.011639491731, 1561], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 6, 2, 46.733830845771, 0.029081413096, 5.353972407513, 0.000815696345, 1.000152376698, 8.005, 0.009975124378, 1.001247666459, 1601, 5.31826818053, -0.034888530638, 0.993482624829, 8.05641025641, 0.061385380788, 1.007677947441, 1571], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 41.139303482587, 0.025600064395, 5.352519937236, -0.000636773932, 0.999881047022, 7.985, -0.010024875622, 0.998746110765, 1597, 5.31742795377, -0.035728757398, 0.99332566571, 7.994897959184, -0.000126916438, 0.999984125573, 1567], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 23.616915422886, 0.014696275932, 5.348246172375, -0.004910538793, 0.999082683535, 8.04, 0.044975124378, 1.005625388923, 1608, 5.320659632807, -0.032497078361, 0.993929361662, 7.994949494949, -7.5380672e-05, 0.999990571552, 1583], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 7, 2, 50.828358208955, 0.031629345494, 5.355180282114, 0.002023570946, 1.000378014517, 8.025, 0.029975124378, 1.003749222153, 1605, 5.320400437405, -0.032756273763, 0.993880942492, 8.087628865979, 0.092603990357, 1.011582701968, 1569]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.039615303997, -8.8199213e-05, -0.025327905925, 0.582117981521], [0.014641791045, 0.009975124378, -0.010024875622, 0.044975124378]])
        self.assertEqual(self.bands, [[], ['A', 'L2', 'PHIS', 'Rp', 'a', 'b', 'c', 'cos', 'elbows', 'i', 'max'], ['L1', 'S', 'base', 'dt', 'e', 'r2', 'sin'], ['perp'], ['ValueError', 'd', 'du', 'dz', 'h2', 'phi', 'qs', 'u'], ['array', 'np', 'p']])
        self.assertEqual(self.band_counts, [0, 11, 7, 1, 8, 3])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 26, 15, 0.582117981521, 0.019975124378], ['p', 15, 3.74416109557, 15, 5, 0.214652543733, 0.019975124378], ['array', 9, 4.481126689737, 9, 8, 0.145600124378, 0.039975124378], ['phi', 8, 4.651051691179, 8, 4, 0.093058025933, 0.009975124378], ['u', 7, 4.843696769121, 7, 2, 0.092603990357, 0.029975124378], ['qs', 6, 5.066089190458, 6, 2, 0.061385380788, 0.009975124378], ['ValueError', 5, 5.329123596292, 5, 4, 0.045791450909, 0.014975124378], ['du', 5, 5.329123596292, 5, 3, 0.015179206011, 0.024975124378], ['dz', 5, 5.329123596292, 5, 3, 0.015179206011, 0.024975124378], ['h2', 5, 5.329123596292, 5, 1, 0.03048532846, 0.004975124378]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 3, 0, -0.010176390773, 0.009975124378], ['PHIS', 3, 6.066089190458, 3, 0, -0.010176390773, 0.009975124378], ['Rp', 3, 6.066089190458, 3, 0, -0.010176390773, 0.009975124378], ['S', 3, 6.066089190458, 3, 0, -7.5380672e-05, 0.019975124378], ['a', 3, 6.066089190458, 3, 0, -0.010176390773, 0.009975124378], ['b', 3, 6.066089190458, 3, 0, -0.025327905925, 0.009975124378], ['base', 3, 6.066089190458, 3, 1, -0.005125885723, -0.005024875622], ['c', 3, 6.066089190458, 3, 0, -0.025327905925, -2.4875622e-05], ['cos', 3, 6.066089190458, 3, 1, -0.010176390773, 0.034975124378], ['dt', 3, 6.066089190458, 3, 0, -7.5380672e-05, 0.019975124378]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-deflate" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

