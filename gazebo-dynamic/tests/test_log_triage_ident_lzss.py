"""Identifier-lzss parity for log_triage.py (Issue #6891, static, no sim).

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
Primary greedy LZSS: window W=64 previous positions, Lmax=16,
min-match 2, overlapping matches allowed (source start < current
position; match may extend into current positions), longest match,
tie-break smallest distance. Match token charge 1 flag + 6 offset
bits (distance-1) + 4 length bits (length-2) = 11 bits, advance by
length. Literal charge 1 flag + ceil(log2 V) bits (sorted-distinct
index; 0 index bits if V<=1), advance 1. B_lzss total.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_lzss,
B_lzss/N,redundancy B_lzss/N-H_bits,ratio,efficiency
H_bits/(B_lzss/N),excess B_lzss-N*H_bits,token count,literal
count,match count,literal share,match share,covered by literals,
covered by matches,covered literal share,covered match share,
match length distribution [length,count,share of matches],match
distance distribution [distance,count,share],match length stats
[mean,median type-7,min,max,pop std],match distance stats,literal
symbol top-10 [id,count,share of literals],literal bottom-10,
first10,last10 parse tokens [token index,start position,kind,
literal-or-[distance,length],charge,cumulative bits],prefix,
savings,decode,comparisons].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap
k<=N plus k=N: [k,tokens fully within first k positions (end
<=k; crossing token counted in first prefix >= its end),
bits,bits/k,successive diff/ratio of bits,of bits/k] (first 0.0).
savings [[label,total,saving total-B_lzss,saving/total,
B_lzss/total]] vs fixed-length N*ceil(log2 V), literal-only
N*(1+ceil(log2 V)), 8N.
decode [ok,covered,bits]: decoding tokens alone (literal appends
symbol; match copies length symbols from distance back, overlap
one at a time) equals original, covered==N, bits==B_lzss, pinned
True.
comparisons [[label,total,B_lzss-total,B_lzss/total,total-B_lzss]]
vs LZW (sorted initial dictionary, variable width), LZ77 (W=64,
Lmax=16,min-match 2), adaptive-Huffman, Elias delta/gamma/omega,
package-merge L=10, Golomb m* (1..64), static Huffman,
Shannon-length, fixed, 8N, arithmetic ideal/+2, tANS L=4096,
rANS M=4096, DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C, BWT-MTF,
LZ78 as previously pinned.
variants rows [label,N',V',B',B'/N',delta vs primary B_lzss/N,
ratio,decode ok,token count,literal count,match count]:
W 16/32/128/256 (offset bits ceil(log2 W)); Lmax 4/8/32 (length
bits ceil(log2(Lmax-1))); min-match 3/4; no-overlap (source must
end before current position, length capped at distance); lazy
(defer to literal if next-position match >= min-match and longer
by >=1 than current best -- labelled rule); tie-break largest
distance; match charge without flag bit; literal charge without
flag bit; literal index order freq-desc/id-asc; literal index
order first-occurrence (width unchanged, totals identical by
construction); reversed; hapax-merged; hapax-removed; dis-merged
(f_i<2 merged); cap k=2,5,10 overflow symbol.
N/V rows: B_lzss denominator N/2,2N [label,value,delta,ratio];
literal width V replaced V_1 / V-V_1: recomputed total
matches*11+literals*(1+ceil(log2 Vx)) [label,total,delta vs
B_lzss,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1=0).
comparators [LZW bits/token,LZ77 bits/token,adaptive-Huffman
bits/token,Elias delta/gamma/omega bits/token,package-merge
L=10 bits/token,Golomb bits/token,m*,tANS bits/token,E,rANS
bits/token,E,DMC bits/token,states,Re-Pair B_rep/N,G/N,CTW D=2
bits/token,PPM K=2 PPM-C bits/token,escapes/token,BWT-MTF
bits/token,R/M,LZ78 bits/token,normalized complexity,Huffman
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
vs B_lzss/N, Basharin sd units vs both; richness diffs/ratios vs
exp(H) and vs 2^(B_lzss/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,LZSS bits share (each token
charge allocated equally across covered positions, allocated
bits summed over f_i==k / B_lzss),cum,mean allocated bits/token
in class,mean first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,tokens covering type (token span contains type at least
once),covered occurrences inside matches,allocated LZSS bits,
share B_lzss,loo H_bits,delta,ratio,B_lzss/N',delta,ratio,B' loo,
lot H_bits,delta,ratio,B_lzss/N',delta,ratio,B' lot] loo=remove
first occurrence LZSS rerun, lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_lzss/N delta,loo delta; lot
bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
tokens covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lzss anchors in repo Markdown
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
    # ---- identifier-lzss primary (overrides lzw) ----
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
    def _lzss_encode(tokens,W=64,Lmax=16,min_match=2,overlap=True,
                     lazy=False,tie_largest=False,match_flag=True,
                     lit_flag=True,lit_order="sorted",collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        if lit_order=="freq":
            lit_index={a:i for i,a in enumerate(
                sorted(fr,key=lambda a:(-fr[a],a)))}
        elif lit_order=="first":
            lit_index={}
            for t in tokens:
                if t not in lit_index: lit_index[t]=len(lit_index)
        else:
            lit_index={a:i for i,a in enumerate(sorted(fr))}
        offset_bits=clog2(W); length_bits=clog2(Lmax-1)
        match_charge=(1 if match_flag else 0)+offset_bits+length_bits
        lit_charge=(1 if lit_flag else 0)+clog2(V)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i+1>=N+1 or i>=N: return (0,0)
            if i+1>=N: return (0,0)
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
        toks=[]; B=0; i=0
        while i<N:
            ell,dist=best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                B+=match_charge
                if collect:
                    toks.append([len(toks)+1,i+1,"match",[dist,ell],
                                 match_charge,B])
                i+=ell
            else:
                B+=lit_charge
                if collect:
                    toks.append([len(toks)+1,i+1,"literal",tokens[i],
                                 lit_charge,B])
                i+=1
        # decode check from tokens alone
        dec_ok=True; covered=0
        if collect:
            out=[]
            for t in toks:
                if t[2]=="literal":
                    if lit_index.get(t[3],-1)<0: dec_ok=False; break
                    out.append(t[3]); covered+=1
                else:
                    dist,ell=t[3]
                    if dist<=0 or dist>len(out):
                        dec_ok=False; break
                    for _ in range(ell):
                        out.append(out[-dist]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter()
        if collect:
            for t in toks:
                start=t[1]-1
                if t[2]=="literal":
                    span=[tokens[start]]; lit_counts[tokens[start]]+=1
                else:
                    span=tokens[start:start+t[3][1]]
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                for a in span:
                    attr[a]=attr.get(a,0.0)+t[4]/len(span)
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for t in toks if t[2]=="match") if collect else 0
        return dict(N=N,V=V,B=B,bpt=div(B,N),tokens=toks,
                    dec_ok=dec_ok,covered=covered,attr=attr,
                    tok_contains=tok_contains,match_cov=match_cov,
                    lit_counts=lit_counts,
                    n_lit=(len(toks)-n_match) if collect else 0,
                    n_match=n_match,match_charge=match_charge,
                    lit_charge=lit_charge)
    def lzss_total_fast(tokens):
        # collect=True needed for counts; parse itself is the cost
        return _lzss_encode(tokens)["B"]
    prim_ss=_lzss_encode(seq)
    B_ss=prim_ss["B"]; bpt_ss=prim_ss["bpt"]
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim_ss["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim_ss["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim_ss["match_cov"].get(a,0) for a in freq}
    _toks=prim_ss["tokens"]
    _matches=[t for t in _toks if t[2]=="match"]
    _lits=[t for t in _toks if t[2]=="literal"]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _mlens=[t[3][1] for t in _matches]; _mdists=[t[3][0] for t in _matches]
    _mld=collections.Counter(_mlens); _mdd=collections.Counter(_mdists)
    match_len_dist=[[l,_mld[l],r(div(_mld[l],len(_matches)))]
                    for l in sorted(_mld)]
    match_dist_dist=[[d,_mdd[d],r(div(_mdd[d],len(_matches)))]
                     for d in sorted(_mdd)]
    _lc=prim_ss["lit_counts"]
    lit_top=[[a,_lc[a],r(div(_lc[a],len(_lits)))]
             for a in sorted(_lc,key=lambda a:(-_lc[a],a))[:10]]
    lit_bot=[[a,_lc[a],r(div(_lc[a],len(_lits)))]
             for a in sorted(_lc,key=lambda a:(_lc[a],a))[:10]]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[t for t in _toks
                 if t[1]+(t[3][1] if t[2]=="match" else 1)-1<=k]
        bits=sum(t[4] for t in in_pref)
        cur=[float(bits),div(bits,k)]
        row=[k,len(in_pref),bits,r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n); _lit_only=total*(1+clog2(n))
    savings=[[lab,tot,tot-B_ss,r(div(tot-B_ss,tot)),r(div(B_ss,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("lzw",float(B_lzwtot)),("lz77",float(B_lz77tot)),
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
    comparisons=[[lab,r(tot),r(B_ss-tot),r(div(B_ss,tot)),
                  r(tot-B_ss)] for lab,tot in comp_totals]
    _cov_lit=len(_lits); _cov_match=sum(_mlens)
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_ss,r(bpt_ss),r(bpt_ss-Hbits),r(div(bpt_ss,Hbits)),
          r(div(Hbits,bpt_ss)),r(B_ss-total*Hbits),
          len(_toks),len(_lits),len(_matches),
          r(div(len(_lits),len(_toks))),r(div(len(_matches),len(_toks))),
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          match_len_dist,match_dist_dist,
          _stats5(_mlens),_stats5(_mdists),lit_top,lit_bot,
          _toks[:10],_toks[-10:] if total else [],
          prefix,savings,
          [prim_ss["dec_ok"],prim_ss["covered"],B_ss],comparisons]
    def variant_row_ss(label,tokens,**kw):
        vm=_lzss_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpt"]-bpt_ss),r(div(vm["bpt"],bpt_ss)),
                vm["dec_ok"],len(vm["tokens"]),vm["n_lit"],
                vm["n_match"]]
    variants=[]
    for Wx in (16,32,128,256):
        variants.append(variant_row_ss(f"W-{Wx}",seq,W=Wx))
    for Lx in (4,8,32):
        variants.append(variant_row_ss(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (3,4):
        variants.append(variant_row_ss(f"min-match-{mm}",seq,
                                       min_match=mm))
    variants.append(variant_row_ss("no-overlap",seq,overlap=False))
    variants.append(variant_row_ss("lazy",seq,lazy=True))
    variants.append(variant_row_ss("tie-largest-distance",seq,
                                   tie_largest=True))
    variants.append(variant_row_ss("match-no-flag",seq,
                                   match_flag=False))
    variants.append(variant_row_ss("literal-no-flag",seq,
                                   lit_flag=False))
    variants.append(variant_row_ss("lit-order-freq-desc",seq,
                                   lit_order="freq"))
    variants.append(variant_row_ss("lit-order-first-occurrence",seq,
                                   lit_order="first"))
    variants.append(variant_row_ss("reversed",list(reversed(seq))))
    variants.append(variant_row_ss("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_ss("hapax-removed",
                                   [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_ss("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_ss(f"cap-{cap}-overflow",toks2))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ss,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_ss),r(div(val,bpt_ss))])
    for lab,Vx in [("V=V1-literal-width",V1),
                   ("V=V-V1-literal-width",n-V1)]:
        tot=len(_matches)*11+len(_lits)*(1+clog2(Vx))
        nv_rows.append([lab,r(float(tot)),r(tot-B_ss),r(div(tot,B_ss))])
    sens=[variant_row_ss("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_ss("remove-first-hapax",rm))
    B_pm=B_ss; bpt0=bpt_ss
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
    comparators=([r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=lzss_total_fast(tokens)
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


class TestLogTriageIdentLzss(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 8198, 7.712135465663, 0.584690840747, 1.082033726183, 0.924185610672, 621.526363714373, 888, 785, 103, 0.884009009009, 0.115990990991, 785, 278, 0.738476011289, 0.261523988711, [[2, 63, 0.611650485437], [3, 21, 0.203883495146], [4, 10, 0.097087378641], [5, 7, 0.067961165049], [6, 1, 0.009708737864], [8, 1, 0.009708737864]], [[1, 4, 0.038834951456], [2, 1, 0.009708737864], [3, 11, 0.106796116505], [4, 14, 0.135922330097], [5, 4, 0.038834951456], [6, 9, 0.087378640777], [7, 3, 0.029126213592], [8, 4, 0.038834951456], [9, 4, 0.038834951456], [10, 2, 0.019417475728], [12, 3, 0.029126213592], [13, 3, 0.029126213592], [14, 2, 0.019417475728], [15, 4, 0.038834951456], [16, 3, 0.029126213592], [17, 2, 0.019417475728], [18, 1, 0.009708737864], [20, 3, 0.029126213592], [21, 2, 0.019417475728], [22, 1, 0.009708737864], [26, 3, 0.029126213592], [28, 1, 0.009708737864], [35, 1, 0.009708737864], [39, 1, 0.009708737864], [40, 4, 0.038834951456], [43, 2, 0.019417475728], [44, 1, 0.009708737864], [47, 1, 0.009708737864], [51, 2, 0.019417475728], [52, 1, 0.009708737864], [53, 1, 0.009708737864], [54, 1, 0.009708737864], [58, 1, 0.009708737864], [60, 1, 0.009708737864], [61, 2, 0.019417475728]], [2.699029126214, 2.0, 2, 8, 1.104579623559], [16.339805825243, 9.0, 1, 61, 16.630509685198], [['int', 24, 0.030573248408], ['r', 23, 0.029299363057], ['str', 22, 0.028025477707], ['thresholds', 21, 0.026751592357], ['triage', 14, 0.017834394904], ['float', 13, 0.016560509554], ['c', 12, 0.015286624204], ['args', 11, 0.014012738854], ['seed', 11, 0.014012738854], ['list', 10, 0.012738853503]], [['ArgumentParser', 1, 0.00127388535], ['DictReader', 1, 0.00127388535], ['Error', 1, 0.00127388535], ['Exception', 1, 0.00127388535], ['JSONDecodeError', 1, 0.00127388535], ['TemporaryDirectory', 1, 0.00127388535], ['TypeError', 1, 0.00127388535], ['__doc__', 1, 0.00127388535], ['__file__', 1, 0.00127388535], ['__name__', 1, 0.00127388535]], [[1, 1, 'literal', 'DEFAULT_TORQUE_CAP', 9, 9], [2, 2, 'literal', 'DEFAULT_CLOSURE_WARN_MM', 9, 18], [3, 3, 'literal', 'DEFAULT_CLOSURE_FAIL_MM', 9, 27], [4, 4, 'literal', 'DEFAULT_BURST_ROWS', 9, 36], [5, 5, 'literal', 'DEFAULT_MAX_SATURATION_PCT', 9, 45], [6, 6, 'literal', 'DEFAULT_STALE_GAP_FACTOR', 9, 54], [7, 7, 'literal', 'TORQUE_COLUMNS', 9, 63], [8, 8, 'literal', 'FROZEN_COLUMNS', 9, 72], [9, 9, 'literal', 'REQUIRED_COLUMNS', 9, 81], [10, 10, 'literal', 'TORQUE_COLUMNS', 9, 90]], [[879, 1052, 'literal', 'render_text', 9, 8113], [880, 1053, 'literal', 'results', 9, 8122], [881, 1054, 'literal', 'thresholds', 9, 8131], [882, 1055, 'literal', 'any', 9, 8140], [883, 1056, 'match', [15, 2], 11, 8151], [884, 1058, 'match', [26, 2], 11, 8162], [885, 1060, 'literal', '__name__', 9, 8171], [886, 1061, 'literal', 'exit', 9, 8180], [887, 1062, 'literal', 'sys', 9, 8189], [888, 1063, 'literal', 'main', 9, 8198]], [[1, 1, 9, 9.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 18, 9.0, 9.0, 2.0, 0.0, 1.0], [4, 4, 36, 9.0, 18.0, 2.0, 0.0, 1.0], [8, 8, 72, 9.0, 36.0, 2.0, 0.0, 1.0], [16, 16, 144, 9.0, 72.0, 2.0, 0.0, 1.0], [32, 29, 267, 8.34375, 123.0, 1.854166666667, -0.65625, 0.927083333333], [64, 60, 548, 8.5625, 281.0, 2.052434456929, 0.21875, 1.026217228464], [128, 117, 1067, 8.3359375, 519.0, 1.947080291971, -0.2265625, 0.973540145985], [256, 219, 2015, 7.87109375, 948.0, 1.88847235239, -0.46484375, 0.944236176195], [1063, 888, 8198, 7.712135465663, 6183.0, 4.068486352357, -0.158958284337, 0.979804803578]], [['fixed-length', 8504, 306, 0.035983066792, 0.964016933208], ['literal-only', 9567, 1369, 0.143096059371, 0.856903940629], ['bytes8', 8504, 306, 0.035983066792, 0.964016933208]], [True, 1063, 8198], [['lzw', 8451.0, -253.0, 0.970062714472, 253.0], ['lz77', 8198.0, 0.0, 1.0, 0.0], ['adaptive-huffman', 9051.0, -853.0, 0.905756270025, 853.0], ['elias-delta', 9832.0, -1634.0, 0.833807973963, 1634.0], ['elias-gamma', 10489.0, -2291.0, 0.781580703594, 2291.0], ['elias-omega', 11008.0, -2810.0, 0.744731104651, 2810.0], ['package-merge', 7606.0, 592.0, 1.077833289508, -592.0], ['golomb', 7701.0, 497.0, 1.064537073107, -497.0], ['huffman', 7606.0, 592.0, 1.077833289508, -592.0], ['shannon-length', 8237.0, -39.0, 0.995265266481, 39.0], ['fixed', 8504.0, -306.0, 0.964016933208, 306.0], ['bytes8', 8504.0, -306.0, 0.964016933208, 306.0], ['arithmetic-ideal', 7576.473636285627, 621.526363714373, 1.082033726183, -621.526363714373], ['arithmetic-terminated', 7578.473636285627, 619.526363714373, 1.081748171657, -619.526363714373], ['tans', 7594.0, 604.0, 1.079536476165, -604.0], ['rans', 7608.0, 590.0, 1.077549947424, -590.0], ['dmc', 11801.153584620093, -3603.153584620093, 0.694677850027, 3603.153584620093], ['repair', 8748.0, -550.0, 0.937128486511, 550.0], ['ctw', 7756.550548993906, 441.449451006094, 1.056913114692, -441.449451006094], ['ppm', 7843.040885569138, 354.959114430862, 1.045257843177, -354.959114430862], ['bwt-mtf', 7236.36542113873, 961.63457886127, 1.132889167821, -961.63457886127], ['lz78', 9533.0, -1335.0, 0.859960138466, 1335.0]]], [[['W-16', 1063, 207, 8370, 7.873941674506, 0.161806208843, 1.020980727007, True, 930, 856, 74], ['W-32', 1063, 207, 8276, 7.785512699906, 0.073377234243, 1.009514515736, True, 910, 824, 86], ['W-128', 1063, 207, 8187, 7.701787394167, -0.010348071496, 0.998658209319, True, 870, 751, 119], ['W-256', 1063, 207, 8192, 7.706491063029, -0.005644402634, 0.999268114174, True, 852, 721, 131], ['Lmax-4', 1063, 207, 8073, 7.59454374412, -0.117591721543, 0.984752378629, True, 897, 792, 105], ['Lmax-8', 1063, 207, 8095, 7.615239887112, -0.096895578551, 0.98743595999, True, 888, 785, 103], ['Lmax-32', 1063, 207, 8301, 7.809031044214, 0.096895578551, 1.01256404001, True, 888, 785, 103], ['min-match-3', 1063, 207, 8614, 8.103480714958, 0.391345249294, 1.050744083923, True, 948, 907, 41], ['min-match-4', 1063, 207, 8941, 8.411100658514, 0.69896519285, 1.09063186143, True, 989, 969, 20], ['no-overlap', 1063, 207, 8235, 7.74694261524, 0.034807149577, 1.004513295926, True, 893, 794, 99], ['lazy', 1063, 207, 8192, 7.706491063029, -0.005644402634, 0.999268114174, True, 888, 788, 100], ['tie-largest-distance', 1063, 207, 8198, 7.712135465663, 0.0, 1.0, True, 888, 785, 103], ['match-no-flag', 1063, 207, 8095, 7.615239887112, -0.096895578551, 0.98743595999, True, 888, 785, 103], ['literal-no-flag', 1063, 207, 7413, 6.973659454374, -0.738476011289, 0.90424493779, True, 888, 785, 103], ['lit-order-freq-desc', 1063, 207, 8198, 7.712135465663, 0.0, 1.0, True, 888, 785, 103], ['lit-order-first-occurrence', 1063, 207, 8198, 7.712135465663, 0.0, 1.0, True, 888, 785, 103], ['reversed', 1063, 207, 8215, 7.728127939793, 0.01599247413, 1.002073676506, True, 891, 793, 98], ['hapax-merged', 1063, 170, 8115, 7.634054562559, -0.078080903104, 0.98987557941, True, 877, 766, 111], ['hapax-removed', 1025, 169, 7831, 7.64, -0.072135465663, 0.990646499146, True, 847, 743, 104], ['dis-merged', 1063, 170, 8115, 7.634054562559, -0.078080903104, 0.98987557941, True, 877, 766, 111], ['cap-2-overflow', 1063, 208, 5068, 4.767638758231, -2.944496707432, 0.618199560869, True, 530, 381, 149], ['cap-5-overflow', 1063, 208, 7503, 7.058325493885, -0.653809971778, 0.915223225177, True, 799, 643, 156], ['cap-10-overflow', 1063, 208, 8213, 7.726246472248, 0.014111006585, 1.001829714565, True, 887, 772, 115]], [['N-half', 15.424270931326, 7.712135465663, 2.0], ['N-double', 3.856067732832, -3.856067732832, 0.5], ['V=V1-literal-width', 6628.0, -1570.0, 0.808489875579], ['V=V-V1-literal-width', 8198.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 8207, 7.713345864662, 0.001210398998, 1.000156947321, True, 889, 786, 103], ['remove-first-hapax', 1062, 206, 8189, 7.710922787194, -0.001212678469, 0.99984275711, True, 887, 784, 103]], [7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.794593691246, -0.435187121634, -0.642355285387, -0.438693301495, -0.479079952746, -0.584690840747, -0.496333880447, -0.781764076692, -0.433013166033, -0.714315027311, -0.531247216669, -0.611266032572, -0.7081851042, -0.438338220724, -0.444900070087, -0.454294234977, -0.413430725575, -0.40801053773, -0.404103093648, -0.406457707025, -1.089484084556, 0.896968395487, 0.943571125848, 0.916708505932, 0.943116494329, 0.937879728011, 0.924185610672, 0.935642484153, 0.898631957365, 0.94385301348, 0.907377790433, 0.931115419454, 0.920739717904, 0.908172631646, 0.943162536152, 0.942311688887, 0.941093587243, 0.946392185742, 0.947094998584, 0.947601660338, 0.947296347577, 0.858731204942, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -19.341125813954, -10.592846337514, -15.635505955803, -10.678189911925, -11.661237363309, -14.231901458245, -12.081213497176, -19.028841445268, -10.539930301001, -17.387070859256, -12.931035533126, -14.878765552769, -17.237863012, -10.669546926282, -10.829268247397, -11.057930678338, -10.063276070264, -9.931343818345, -9.836233111547, -9.893546520972, -26.519023475579, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 15.356916586077, 14.453258049492, 35.271168702728, 33.312525556177, 18.591001068589, 4.98106292754, 26.019976206987, 157.722666242198, 43.54008649503, 25.306916586077, 25.306916586077, -180.13297108317, -203.344107007359, -209.498351523048, 1.073235208029, 1.06892577387, 1.168203777294, 1.158863253922, 1.088658151074, 1.023754064018, 1.124086001233, 1.752159602379, 1.207637208563, 1.120685509384, 1.120685509384, 0.140968466148, 0.030277471737, 0.00092865195], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.041717492071, 0.041717492071, 9.0, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.084593803367, 0.126311295438, 8.66875, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.08605147597, 0.212362771408, 8.709259259259, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.09128649264, 0.303649264048, 8.134420289855, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.086311702041, 0.389960966089, 8.324509803922, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.045291534521, 0.43525250061, 7.735416666667, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.112348540294, 0.547601040904, 7.309788359788, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037566073026, 0.58516711393, 7.699166666667, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.060272830772, 0.645439944702, 7.843121693122, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.021942343661, 0.667382288363, 5.996111111111, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.332617711637, 1.0, 7.175789473684, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 16, 9, 104.616666666667, 0.012761242579, 7.128412745045, 0.000968120129, 1.000135829905, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.121969723319, -0.005474901597, 0.999231856312, 7.758357211079, 0.046221745416, 1.005993378309, 8123], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 4, 65.166666666667, 0.007949093275, 7.127596063263, 0.000151438347, 1.000021247215, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.117256636676, -0.01018798824, 0.998570597349, 7.729601518027, 0.017466052363, 1.002264749166, 8147], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 1, 77.5, 0.00945352525, 7.127596063263, 0.000151438347, 1.000021247215, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.117256636676, -0.01018798824, 0.998570597349, 7.6944971537, -0.017638311963, 0.99771291466, 8110], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 3, 66.833333333333, 0.008152394893, 7.127596063263, 0.000151438347, 1.000021247215, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117256636676, -0.01018798824, 0.998570597349, 7.716318785579, 0.004183319916, 1.000542433407, 8133], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 2, 45.166666666667, 0.005509473855, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.719962157048, 0.007826691385, 1.001014853982, 8160], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 52.333333333333, 0.006383670814, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.720643939394, 0.008508473731, 1.001103257816, 8153], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 23.5, 0.002866552818, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.724268177526, 0.012132711863, 1.001573197452, 8180], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 2, 38.0, 0.004635276897, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.719281663516, 0.007146197853, 1.000926617262, 8167], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 9, 38.883333333333, 0.004743026754, 7.127747316486, 0.00030269157, 1.000042468456, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.117563894973, -0.009880729943, 0.99861370653, 7.773029439696, 0.060893974033, 1.007895864162, 8185], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 22, 15, 131.2, 0.016003903391, 7.128857367141, 0.001412742225, 1.000198211603, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.129669742183, 0.002225117267, 1.000312190046, 7.797310278578, 0.085174812915, 1.011044257883, 8117], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 15, 7, 97.666666666667, 0.011913474831, 7.12832211318, 0.000877488264, 1.000123114007, 7.727871939736, 0.015736474073, 1.002040482061, 8207, 7.120974321339, -0.006470303577, 0.999092198689, 7.75, 0.037864534337, 1.004909734081, 8122], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 1, 104.5, 0.012747011466, 7.128007058734, 0.000562433818, 1.000078911005, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118584036956, -0.00886058796, 0.998756835244, 7.690770694577, -0.021364771087, 0.99722972046, 8083], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 23.5, 0.002866552818, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.715094339623, 0.002958873959, 1.000383664677, 8178], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.69943289225, -0.012702573414, 0.99835291101, 8146], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 72.0, 0.00878262991, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117103515081, -0.010341109835, 0.99854911397, 7.697630331754, -0.01450513391, 0.998119180612, 8121], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.704331450094, -0.007804015569, 0.998988086295, 8182, 7.117785598969, -0.009659025947, 0.998644812208, 7.692816635161, -0.019318830503, 0.997495008926, 8139], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 56.75, 0.006922420102, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.712121212121, -1.4253542e-05, 0.999998151803, 8144], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 13, 1, 111.666666666667, 0.013621208425, 7.12812039595, 0.000675771034, 1.000094812527, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119274698795, -0.008169926121, 0.998853736991, 7.687619047619, -0.024516418044, 0.996821059724, 8072], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 11, 65.866666666667, 0.008034479954, 7.128224996935, 0.000780372019, 1.000109488331, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.120073884529, -0.007370740387, 0.998965864938, 7.781696854147, 0.069561388484, 1.009019731149, 8163], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 50.5, 0.006160039034, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.689687795648, -0.022447670015, 0.997089305535, 8128], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 23.5, 0.002866552818, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.715094339623, 0.002958873959, 1.000383664677, 8178], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 5, 100.616666666667, 0.012273318696, 7.128224996935, 0.000780372019, 1.000109488331, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.120073884529, -0.007370740387, 0.998965864938, 7.725452812202, 0.013317346539, 1.001726804022, 8104], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.69943289225, -0.012702573414, 0.99835291101, 8146], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 56.75, 0.006922420102, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.712121212121, -1.4253542e-05, 0.999998151803, 8144], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.701886792453, -0.01024867321, 0.998671097875, 8164], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 56.75, 0.006922420102, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.712121212121, -1.4253542e-05, 0.999998151803, 8144], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 20.2, 0.002464015614, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.716981132075, 0.004845666412, 1.000628317077, 8180], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 52.333333333333, 0.006383670814, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.720643939394, 0.008508473731, 1.001103257816, 8153], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 43.5, 0.005306172237, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.727272727273, 0.01513726161, 1.001962784715, 8160], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 36.9, 0.004501097829, 7.127231076857, -0.000213548059, 0.999970038623, 7.729755178908, 0.017619713245, 1.002284673723, 8209, 7.117123199541, -0.010321425375, 0.998551875754, 7.737689393939, 0.025553928276, 1.003313469841, 8171], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 5, 38.55, 0.004702366431, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.719397363465, 0.007261897802, 1.000941619586, 8198, 7.117103515081, -0.010341109835, 0.99854911397, 7.745023696682, 0.032888231019, 1.004264477869, 8171], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 22.95, 0.002799463284, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.726156751653, 0.014021285989, 1.001818080874, 8182], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 30.666666666667, 0.003740749776, 7.126386823606, -0.00105780131, 0.999851587579, 7.704331450094, -0.007804015569, 0.998988086295, 8182, 7.118506160317, -0.008938464599, 0.998745908938, 7.709159584514, -0.00297588115, 0.999614130073, 8164], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 7, 85.916666666667, 0.010480198422, 7.128224996935, 0.000780372019, 1.000109488331, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.120073884529, -0.007370740387, 0.998965864938, 7.751191611058, 0.039056145395, 1.005064245249, 8131], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 59.5, 0.007257867773, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.710227272727, -0.001908192936, 0.99975257269, 8142], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.700661000944, -0.011474464719, 0.998512154672, 8155], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 20, 7, 140.466666666667, 0.017134260389, 7.128724701803, 0.001280076887, 1.000179598293, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.126800514539, -0.000644110377, 0.99990962955, 7.745925215724, 0.033789750061, 1.004381374032, 8079], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 72.0, 0.00878262991, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117103515081, -0.010341109835, 0.99854911397, 7.695734597156, -0.016400868507, 0.997873368721, 8119], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 23.5, 0.002866552818, 7.125925218149, -0.001519406767, 0.99978682307, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.119570541639, -0.007874083276, 0.998895244552, 7.715094339623, 0.002958873959, 1.000383664677, 8178], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 6, 58.0, 0.007074896316, 7.127747316486, 0.00030269157, 1.000042468456, 7.712806026365, 0.000670560702, 1.000086948771, 8191, 7.117563894973, -0.009880729943, 0.99861370653, 7.742640075973, 0.03050461031, 1.00395540385, 8153], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 3, 20.916666666667, 0.002551435309, 7.126386823606, -0.00105780131, 0.999851587579, 7.727871939736, 0.015736474073, 1.002040482061, 8207, 7.118506160317, -0.008938464599, 0.998745908938, 7.722379603399, 0.010244137736, 1.001328314029, 8178], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 10, 7, 83.333333333333, 0.010165080914, 7.12812039595, 0.000675771034, 1.000094812527, 7.725988700565, 0.013853234902, 1.0017962904, 8205, 7.119274698795, -0.008169926121, 0.998853736991, 7.728571428571, 0.016435962908, 1.002131181821, 8115], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 29, 5, 243.5, 0.029702366431, 7.129240306227, 0.001795681311, 1.000251939006, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.141710869809, 0.014266244893, 1.002001593228, 7.709864603482, -0.002270862182, 0.999705546902, 7972], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 39.666666666667, 0.004838578515, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.70415879017, -0.007976675493, 0.998965698213, 8151], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.702448210923, -0.00968725474, 0.998743894634, 8180, 7.117785598969, -0.009659025947, 0.998644812208, 7.690926275992, -0.021209189671, 0.997249894045, 8137], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 50.5, 0.006160039034, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.711447492904, -0.000687972759, 0.999910793481, 8151], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 25.333333333333, 0.003090184598, 7.126386823606, -0.00105780131, 0.999851587579, 7.719397363465, 0.007261897802, 1.000941619586, 8198, 7.118506160317, -0.008938464599, 0.998745908938, 7.724268177526, 0.012132711863, 1.001573197452, 8180], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 4, 67.0, 0.008172725055, 7.127596063263, 0.000151438347, 1.000021247215, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117256636676, -0.01018798824, 0.998570597349, 7.721062618596, 0.008927152933, 1.001157546178, 8138], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 29.75, 0.003628933886, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.715769593957, 0.003634128293, 1.000471222051, 8171], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 2, 62.25, 0.007593315443, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117103515081, -0.010341109835, 0.99854911397, 7.717535545024, 0.00540007936, 1.00070020546, 8142], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 2, 101.0, 0.012320078068, 7.128007058734, 0.000562433818, 1.000078911005, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118584036956, -0.00886058796, 0.998756835244, 7.704091341579, -0.008044124084, 0.998956952439, 8097], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 4, 35.25, 0.004299829227, 7.127231076857, -0.000213548059, 0.999970038623, 7.727871939736, 0.015736474073, 1.002040482061, 8207, 7.117123199541, -0.010321425375, 0.998551875754, 7.737689393939, 0.025553928276, 1.003313469841, 8171], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 3, 30.833333333333, 0.003761079938, 7.126730070289, -0.000714554627, 0.999899746029, 7.719397363465, 0.007261897802, 1.000941619586, 8198, 7.117785598969, -0.009659025947, 0.998644812208, 7.729678638941, 0.017543173278, 1.002274749109, 8178], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 50.5, 0.006160039034, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.711447492904, -0.000687972759, 0.999910793481, 8151], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 63.0, 0.007684801171, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.690340909091, -0.021794556572, 0.997173991994, 8121], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 56.0, 0.006830934374, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.716856060606, 0.004720594943, 1.000612099588, 8149], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 2, 45.166666666667, 0.005509473855, 7.127003605181, -0.000441019735, 0.999938123723, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.117339793097, -0.010104831819, 0.998582264423, 7.719962157048, 0.007826691385, 1.001014853982, 8160], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 39.666666666667, 0.004838578515, 7.126730070289, -0.000714554627, 0.999899746029, 7.704331450094, -0.007804015569, 0.998988086295, 8182, 7.117785598969, -0.009659025947, 0.998644812208, 7.707939508507, -0.004195957157, 0.999455927975, 8155], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 67.95, 0.008288606977, 7.127596063263, 0.000151438347, 1.000021247215, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117256636676, -0.01018798824, 0.998570597349, 7.718216318786, 0.006080853122, 1.000788478515, 8135], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 9, 56.883333333333, 0.006938684232, 7.128007058734, 0.000562433818, 1.000078911005, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118584036956, -0.00886058796, 0.998756835244, 7.770694576594, 0.058559110931, 1.007593112335, 8167], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 19, 10, 127.2, 0.015515979507, 7.12865317034, 0.001208545425, 1.000169562233, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.125474049226, -0.001970575689, 0.999723522834, 7.748084291188, 0.035948825525, 1.004661332219, 8089], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 2, 38.0, 0.004635276897, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.712665406427, 0.000529940764, 1.000068715178, 8160], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 20.75, 0.002531105148, 7.125925218149, -0.001519406767, 0.99978682307, 7.721280602637, 0.009145136973, 1.001185811247, 8200, 7.119570541639, -0.007874083276, 0.998895244552, 7.718867924528, 0.006732458865, 1.000872969477, 8182], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 32.5, 0.003964381556, 7.126386823606, -0.00105780131, 0.999851587579, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.118506160317, -0.008938464599, 0.998745908938, 7.71388101983, 0.001745554167, 1.000226338629, 8169], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 34, 12, 266.583333333333, 0.032518093844, 7.129499871151, 0.002055246235, 1.000288356675, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.154141406987, 0.026696782071, 1.003745631636, 7.753891050584, 0.04175558492, 1.00541427016, 7971], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 2, 33.416666666667, 0.004076197447, 7.126730070289, -0.000714554627, 0.999899746029, 7.709039548023, -0.003095917641, 0.999598565449, 8187, 7.117785598969, -0.009659025947, 0.998644812208, 7.712665406427, 0.000529940764, 1.000068715178, 8160], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 56.2, 0.006855330568, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.705492424242, -0.006643041421, 0.999138624905, 8137], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.701886792453, -0.01024867321, 0.998671097875, 8164], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 10, 5, 77.833333333333, 0.009494185574, 7.127883390799, 0.000438765883, 1.000061560055, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118010407565, -0.009434217351, 0.998676353469, 7.729087452471, 0.016951986808, 1.002198092459, 8131], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 56.0, 0.006830934374, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.703598484848, -0.008536980815, 0.998893045791, 8135], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 2, 63.166666666667, 0.007705131333, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117103515081, -0.010341109835, 0.99854911397, 7.710900473934, -0.00123499173, 0.999839863844, 8135], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 45.166666666667, 0.005509473855, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.729166666667, 0.017031201003, 1.002208363829, 8162], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 49.033333333333, 0.00598113361, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.720643939394, 0.008508473731, 1.001103257816, 8153], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 72.166666666667, 0.008802960072, 7.127596063263, 0.000151438347, 1.000021247215, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117256636676, -0.01018798824, 0.998570597349, 7.714421252372, 0.002285786709, 1.000296388299, 8131], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 41.5, 0.005062210295, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.70415879017, -0.007976675493, 0.998965698213, 8151], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 41.5, 0.005062210295, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 3, 111.833333333333, 0.013641538587, 7.128224996935, 0.000780372019, 1.000109488331, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.120073884529, -0.007370740387, 0.998965864938, 7.710200190658, -0.001935275005, 0.999749061072, 8088], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.707271010387, -0.004864455276, 0.999369246651, 8162], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, 4, 101.0, 0.012320078068, 7.128224996935, 0.000780372019, 1.000109488331, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.120073884529, -0.007370740387, 0.998965864938, 7.729265967588, 0.017130501925, 1.002221239759, 8108], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.701886792453, -0.01024867321, 0.998671097875, 8164], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.704331450094, -0.007804015569, 0.998988086295, 8182, 7.118506160317, -0.008938464599, 0.998745908938, 7.694050991501, -0.018084474162, 0.997655062694, 8148], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 54.0, 0.006586972432, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.704824976348, -0.007310489315, 0.999052079758, 8144], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 45.0, 0.005489143694, 7.126730070289, -0.000714554627, 0.999899746029, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117785598969, -0.009659025947, 0.998644812208, 7.706049149338, -0.006086316325, 0.999210813094, 8153], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 32.5, 0.003964381556, 7.126386823606, -0.00105780131, 0.999851587579, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.118506160317, -0.008938464599, 0.998745908938, 7.71388101983, 0.001745554167, 1.000226338629, 8169], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.700661000944, -0.011474464719, 0.998512154672, 8155], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 25, 4, 206.25, 0.025158575262, 7.129089192184, 0.001644567268, 1.000230737291, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.136196183528, 0.008751558613, 1.00122786764, 7.699132111861, -0.013003353802, 0.998313910089, 7984], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 5, 42.2, 0.005147596975, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.738636363636, 0.026500897973, 1.003436259398, 8172], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 3, 49.2, 0.006001463772, 7.127231076857, -0.000213548059, 0.999970038623, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117123199541, -0.010321425375, 0.998551875754, 7.710227272727, -0.001908192936, 0.99975257269, 8142], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 24, 3, 201.833333333333, 0.024619825974, 7.128978219586, 0.00153359467, 1.000215167532, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.132808162422, 0.005363537506, 1.000752519001, 7.706448508181, -0.005686957482, 0.999262596267, 8007], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, 2, 83.0, 0.01012442059, 7.127747316486, 0.00030269157, 1.000042468456, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117563894973, -0.009880729943, 0.99861370653, 7.706552706553, -0.005582759111, 0.999276107229, 8115], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 54.0, 0.006586972432, 7.127003605181, -0.000441019735, 0.999938123723, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117339793097, -0.010104831819, 0.998582264423, 7.704824976348, -0.007310489315, 0.999052079758, 8144], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 31, 17, 207.033333333333, 0.025254127023, 7.129332450024, 0.001887825108, 1.000264867033, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.145656044028, 0.018211419112, 1.002555111975, 7.793604651163, 0.0814691855, 1.010563764843, 8043], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 29.75, 0.003628933886, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.715769593957, 0.003634128293, 1.000471222051, 8171], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 5, 21.466666666667, 0.002618524843, 7.127003605181, -0.000441019735, 0.999938123723, 7.729755178908, 0.017619713245, 1.002284673723, 8209, 7.117339793097, -0.010104831819, 0.998582264423, 7.747398297067, 0.035262831404, 1.004572382262, 8189], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003293486216, 7.125925218149, -0.001519406767, 0.99978682307, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.119570541639, -0.007874083276, 0.998895244552, 7.708490566038, -0.003644899625, 0.999527381276, 8171], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 32.5, 0.003964381556, 7.126386823606, -0.00105780131, 0.999851587579, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.118506160317, -0.008938464599, 0.998745908938, 7.71388101983, 0.001745554167, 1.000226338629, 8169], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 54.166666666667, 0.006607302594, 7.127231076857, -0.000213548059, 0.999970038623, 7.717514124294, 0.005378658631, 1.000697427924, 8196, 7.117123199541, -0.010321425375, 0.998551875754, 7.71875, 0.006614534337, 1.000857678702, 8151], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 1, 77.5, 0.00945352525, 7.127596063263, 0.000151438347, 1.000021247215, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.117256636676, -0.01018798824, 0.998570597349, 7.682163187856, -0.029972277807, 0.996113621455, 8097], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004391314955, 7.126386823606, -0.00105780131, 0.999851587579, 7.710922787194, -0.001212678469, 0.99984275711, 8189, 7.118506160317, -0.008938464599, 0.998745908938, 7.700661000944, -0.011474464719, 0.998512154672, 8155]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.003902038239, -0.00297588115, -0.029972277807, 0.085174812915], [0.000108508702, -0.001212678469, -0.00968725474, 0.017619713245]])
        self.assertEqual(self.bands, [[], ['Path', 'args', 'bool', 'breach', 'burst', 'c', 'checks', 'closure_breach_rows', 'closure_max_mm', 'fieldnames', 'frozen', 'isolated', 'missed', 'reader', 'self_test', 'stale', 'stale_rows', 'str', 'verified', 'warn_only'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'TORQUE_COLUMNS', '_runs', 'beside_script', 'burst_rows', 'closure_breach_episodes', 'closure_fail_mm', 'closure_warn_mm', 'closure_warn_rows', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'final', 'final_outside_box', 'int', 'isinstance', 'join', 'json', 'list', 'max_saturation_pct', 'missing', 'missing_events', 'ok', 'part', 'payload', 'print', 'raw', 'results', 'results_dir', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'taus', 'thresholds', 'times', 'torque_cap', 'triage_seed', 'unsorted'], ['SeedTriage', 'Sequence', 'Thresholds', '_write_fixture', 'bad', 'clean', 'column', 'cubes', 'frozen_rows', 'len', 'lengths', 'lines', 'missed_pick', 'name', 'outcome', 'pose', 'positive', 'previous', 'range', 'row_number', 'rows', 'stale_nonincreasing_t', 'tuple', 'v', 'value'], ['DataError', 'Optional', '_parse_finite', 'add_argument', 'anomalies', 'append', 'check', 'closure', 'current', 'd', 'default', 'deltas', 'directory', 'float', 'get', 'help', 'i', 'key', 'main', 'max', 'parser', 'path', 'r', 'result', 'row', 'self', 'sum', 'triage', 'type'], []])
        self.assertEqual(self.band_counts, [0, 20, 55, 25, 29, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 34, 12, 0.04175558492, -0.001212678469], ['triage', 31, 5.099729571144, 31, 17, 0.0814691855, -0.001212678469], ['int', 29, 5.195944886404, 29, 5, -0.002270862182, -0.001212678469], ['str', 26, 5.35348616339, 25, 4, -0.013003353802, -0.001212678469], ['thresholds', 24, 5.46896338081, 24, 3, -0.005686957482, -0.001212678469], ['anomalies', 22, 5.594494262894, 22, 15, 0.085174812915, -0.001212678469], ['float', 20, 5.731997786644, 20, 7, 0.033789750061, -0.001212678469], ['path', 19, 5.805998368088, 19, 10, 0.035948825525, 0.005378658631], ['DataError', 16, 6.053925881531, 16, 9, 0.046221745416, -0.001212678469], ['append', 15, 6.147035285923, 15, 7, 0.037864534337, 0.015736474073]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['TORQUE_COLUMNS', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['_runs', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469], ['bad', 3, 8.46896338081, 3, 1, 0.002958873959, -0.001212678469], ['beside_script', 3, 8.46896338081, 3, 0, -0.003644899625, -0.001212678469]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lzss" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

