"""Identifier-lzrw parity for kinematics.py (Issue #7190, static, no sim).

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
Primary LZRW-model profile: greedy LZ77 parse, window
W=4096 previous positions, Lmax=18, min-match 3, overlapping
matches allowed, longest match, tie-break smallest distance,
producing literal/match items (match ML 3..18 at offset
OF 1..4096). No entropy coding, no stream header (0 bits).
Items grouped in order into blocks of up to 8 items; each
block charged one 8-bit control mask (bit=1 match, 0 literal;
final partial block still 8 bits). Literal index width
Wlit=max(1,ceil(log2 V)) bits (sorted distinct identifiers).
Match charge 16 bits (12 bits OF-1, 4 bits ML-3; no reserved
bits, reserved total pinned as 0).
B_lzrw=8*ceil(items/8)+literals*Wlit+matches*16.
Payload = B_lzrw - header.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_lzrw,
B_lzrw/N,redundancy B_lzrw/N-H_bits,ratio,efficiency
H_bits/(B_lzrw/N),excess B_lzrw-N*H_bits,header,payload,Wlit,
control-mask bits total,literal bits total,match bits total,
reserved bits total (0, no reserved bits),
header share,mask share,literal share,match share,
reserved share,payload share,payload/N,item count,literal
count,match count,full-block count,partial-block count,
literal share of items,match share of items,full-block
share of blocks,partial-block share of blocks,
covered by literals,covered by matches,covered literal share,
covered match share,block-size distribution [items in block,
count,share of blocks],ML distribution,OF distribution,
block class counts [full,partial,0,0],match length-class
counts [ML=3,4..6,7..12,13..18],offset-class counts
[OF<=64,65..256,257..1024,1025..4096],literal top-10,bottom-10
[id,literal count,share of literals,Wlit],first10,last10
items [index,kind,start position,ML or 1,OF or 0,charge
incl. mask share 8/block-items labelled,cumulative incl.
mask shares],prefix,savings,decode,comparisons,
block-size stats,ML stats,OF stats,item charge stats
(excl. mask share)]
stats [mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,items fully within first k positions (item
end<=k; crossing item counted in first prefix >= its end),
payload bits (item charges of those items + 8 per block
started within prefix, block first item start<k),payload/k,
(header+payload)/k, successive
diff/ratio of payload, of payload/k, of (header+payload)/k]
(first diffs/ratios 0.0; header charged once, labelled
separately).
savings [[label,total,saving total-B_lzrw,saving/total,
B_lzrw/total]] vs fixed-length N*ceil(log2 V), literals-only
model (all literal items + masks), stored 8+8N, 8N.
decode [ok,covered,bits consumed,B_lzrw,trailing]: item
expansion (literals; copy OF back overlapping one symbol at a
time) equals original, covered==N, consumed==B_lzrw, no
trailing, pinned True.
comparisons [[label,total,B_lzrw-total,B_lzrw/total,
total-B_lzrw]] vs LZJB, LZF, LZMA, LZO, SNAPPY, LZ4, ZSTD, BROTLI, DEFLATE, LZSS, LZW,
LZ77, adaptive-Huffman, Elias delta/gamma/omega, package-merge
L=10, Golomb m* (1..64), static Huffman, Shannon-length,
fixed, 8N, arithmetic ideal/+2, tANS L=4096, rANS M=4096,
DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C, BWT-MTF, LZ78 as
previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,delta vs
primary B_lzrw/N,ratio,decode ok,item count,literal count,
match count,full-block count,partial-block count]: W
1024/16384/65536; Lmax 10/32/64; min-match 2/4; no-overlap
(length capped at distance); lazy (defer if next match
>=min-match and longer by >=1 -- labelled rule); tie-break
largest distance; block size 4/16 (mask 8 bits per block);
literal Huffman instead of fixed width (package-merge max
15 over V, literal frequencies); header +32 bits; match
charge 17 bits (13-bit OF-1 + 4-bit ML-3); reversed; hapax-merged;
hapax-removed; dis-merged (f_i<2 merged, literally); cap
k=2,3,5 overflow symbol; first-half, second-half, even
positions, odd positions.
N/V rows: B_lzrw denominator N/2,2N [label,value,delta,ratio];
literal width recomputed at V replaced V_1 / V-V_1:
header+mask+match totals
+Wlit(Vx)*literal count
[label,total,delta,ratio].
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [LZJB bits/token,LZF bits/token,LZMA bits/token,LZO bits/token,SNAPPY bits/token,LZ4 bits/token,ZSTD bits/token,BROTLI,DEFLATE,LZSS,LZW,LZ77,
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
vs B_lzrw/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_lzrw/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,LZRW bits share (each position
attributed its payload charge share: literal element charge
divided by LL, or match charge divided by ML; control bytes
attributed to their element,
labelled; allocated bits summed over f_i==k / B_lzrw),cum,
mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,items covering type (item span contains type
at least once),covered occurrences inside matches,allocated
LZRW bits,share B_lzrw,loo H_bits,delta,ratio,B_lzrw/N',delta,
ratio,B' loo,lot H_bits,delta,ratio,B_lzrw/N',delta,ratio,
B' lot] loo=remove first occurrence full LZRW rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_lzrw/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
items covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lzrw anchors in repo Markdown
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
    def _snappy_encode(tokens,W=65536,Lmax=64,min_match=4,overlap=True,
                    lazy=False,tie_largest=False,copy_mode="cheapest",
                    lit_mode="fixed",preamble_mode="full",
                    lit_tag_mode="normal",no_matches=False,collect=True):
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
        elems=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                if pending:
                    elems.append(dict(kind="literal",start=pending[0][0],
                                      literals=list(pending),match=None))
                    pending=[]
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        if pending:
            elems.append(dict(kind="literal",start=pending[0][0],
                              literals=list(pending),match=None))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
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
        def lit_tag_bytes(LL):
            if lit_tag_mode=="extended2": return 2
            if LL-1<60: return 1
            return min(5,1+max(1,((LL-1).bit_length()+7)//8))
        def copy_class(ML,OF):
            if copy_mode=="copy2": return 2
            if copy_mode=="copy4": return 4
            if ML<=11 and OF<2048: return 1
            if OF<65536: return 2
            return 4
        preamble=(max(1,(N.bit_length()+6)//7)*8
                  if preamble_mode=="full" else 0)
        elems_out=[]; payload=0
        lit_tag_total=0; lit_payload_total=0
        copy_totals={1:0,2:0,4:0}; copy_counts={1:0,2:0,4:0}
        short_lit=0; ext_lit=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                tag=lit_tag_bytes(LL)*8
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=tag+lit_c
                e["tag"]=tag; e["lit_charge"]=lit_c; e["charge"]=charge
                e["copy_class"]=0
                lit_tag_total+=tag; lit_payload_total+=lit_c
                if LL<=60: short_lit+=1
                else: ext_lit+=1
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                cc=copy_class(ML,OF)
                charge={1:16,2:24,4:40}[cc]
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                e["copy_class"]=cc
                copy_totals[cc]+=charge; copy_counts[cc]+=1
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=preamble+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["tag"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+lit_charge_of(a)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),preamble=preamble,
                    payload=payload,Wlit=Wlit,
                    lit_tag_total=lit_tag_total,
                    lit_payload_total=lit_payload_total,
                    copy_totals=copy_totals,copy_counts=copy_counts,
                    short_lit=short_lit,ext_lit=ext_lit,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzo_encode(tokens,W=65536,Lmax=64,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,copy_mode="cheapest",
                    lit_mode="fixed",header_mode="full",
                    lit_tag_mode="normal",no_matches=False,collect=True):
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
        elems=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                if pending:
                    elems.append(dict(kind="literal",start=pending[0][0],
                                      literals=list(pending),match=None))
                    pending=[]
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        if pending:
            elems.append(dict(kind="literal",start=pending[0][0],
                              literals=list(pending),match=None))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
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
        def lit_tag_bytes(LL):
            if lit_tag_mode=="extended2": return 2
            if LL<=18: return 1
            return 1+((LL-18+254)//255)
        def copy_class(ML,OF):
            if copy_mode=="medium": return 2
            if copy_mode=="long": return 3
            if ML<=8 and OF<=16384: return 1
            if ML<=33 and OF<=49151: return 2
            return 3
        header=24 if header_mode=="full" else 0
        eos=24 if header_mode=="full" else 0
        elems_out=[]; payload=0
        lit_tag_total=0; lit_payload_total=0
        copy_totals={1:0,2:0,3:0}; copy_counts={1:0,2:0,3:0}
        short_lit=0; ext_lit=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                tag=lit_tag_bytes(LL)*8
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=tag+lit_c
                e["tag"]=tag; e["lit_charge"]=lit_c; e["charge"]=charge
                e["copy_class"]=0
                lit_tag_total+=tag; lit_payload_total+=lit_c
                if LL<=18: short_lit+=1
                else: ext_lit+=1
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                cc=copy_class(ML,OF)
                charge=({1:16,2:24}[cc] if cc<3 else 24+8*((ML-33+254)//255 if ML>33 else 0))
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                e["copy_class"]=cc
                copy_totals[cc]+=charge; copy_counts[cc]+=1
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=header+payload+eos
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["tag"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+lit_charge_of(a)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,eos=eos,
                    payload=payload,Wlit=Wlit,
                    lit_tag_total=lit_tag_total,
                    lit_payload_total=lit_payload_total,
                    copy_totals=copy_totals,copy_counts=copy_counts,
                    short_lit=short_lit,ext_lit=ext_lit,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzma_encode(tokens,W=4096,Lmax=273,min_match=2,overlap=True,
                     lazy=False,tie_largest=False,rep_ring=4,
                     lit_mode="fixed",header_mode="full",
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
        lit_tokens=[val for _st,kind,val,_sp in parse if kind=="literal"]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: 2+lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: 2+Wlit
        header=104 if header_mode=="full" else 0
        eos=32 if header_mode=="full" else 0
        rep_bits=max(1,clog2(rep_ring)) if rep_ring>0 else 0
        ring=[]; elems=[]; elems_out=[]; payload=0
        lit_total=0; rep_total=0; explicit_total=0
        n_rep=0; n_explicit=0; rep_index_counts=collections.Counter()
        for idx,(st,kind,val,span) in enumerate(parse):
            if kind=="literal":
                charge=lit_charge_of(val); lit_total+=charge
                e=dict(kind="literal",start=st,literals=[(st,val)],
                       match=None,rep_index=-1,charge=charge)
                row=[idx+1,"literal",st+1,1,0,-1,charge,0]
            else:
                ML,OF=val
                if rep_ring>0 and OF in ring:
                    ri=ring.index(OF)
                    charge=2+rep_bits+clog2(ML)
                    rep_total+=charge; n_rep+=1
                    rep_index_counts[ri]+=1
                else:
                    ri=-1
                    charge=2+6+12+clog2(ML)
                    explicit_total+=charge; n_explicit+=1
                if rep_ring>0:
                    if OF in ring: ring.remove(OF)
                    ring.insert(0,OF); ring=ring[:rep_ring]
                e=dict(kind="match",start=st,literals=[],
                       match=(ML,OF),rep_index=ri,charge=charge)
                row=[idx+1,"match",st+1,ML,OF,ri,charge,0]
            payload+=charge; elems.append(e)
            if collect:
                row[7]=payload; elems_out.append(row)
        B=header+payload+eos
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    for a in span:
                        attr[a]=attr.get(a,0.0)+e["charge"]
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,eos=eos,
                    payload=payload,Wlit=Wlit,
                    lit_total=lit_total,rep_total=rep_total,
                    explicit_total=explicit_total,
                    n_rep=n_rep,n_explicit=n_explicit,
                    rep_index_counts=rep_index_counts,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzf_encode(tokens,W=8192,Lmax=262,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,lit_cap=32,
                    lit_mode="fixed",header_bits=0,short_max=8,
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
        elems=[]; pending=[]
        def flush():
            while pending:
                chunk=pending[:lit_cap]; del pending[:lit_cap]
                elems.append(dict(kind="literal",start=chunk[0][0],
                                  literals=list(chunk),match=None))
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                flush()
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        flush()
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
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
        header=header_bits
        elems_out=[]; payload=0
        control_total=0; lit_payload_total=0
        short_total=0; long_total=0; n_short=0; n_long=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=8+lit_c
                e["tag"]=8; e["lit_charge"]=lit_c; e["charge"]=charge
                control_total+=8; lit_payload_total+=lit_c
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                if ML<=short_max:
                    charge=16; short_total+=charge; n_short+=1
                else:
                    charge=24; long_total+=charge; n_long+=1
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["charge"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,long_total=long_total,
                    n_short=n_short,n_long=n_long,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzjb_encode(tokens,W=1024,Lmax=10,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,block_size=8,
                    lit_mode="fixed",header_bits=0,match_bits=16,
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
        elems=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                elems.append(dict(kind="literal",start=st,
                                  literals=[(st,val)],match=None))
            else:
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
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
        header=header_bits
        n_items=len(elems)
        n_blocks=(n_items+block_size-1)//block_size if n_items else 0
        mask_total=8*n_blocks
        elems_out=[]; payload=mask_total
        lit_total=0; match_total=0; n_match=0
        cum=0.0
        for idx,e in enumerate(elems):
            blk_start=(idx//block_size)*block_size
            blk_size=min(block_size,n_items-blk_start)
            mask_share=8.0/blk_size
            if e["kind"]=="literal":
                lit_c=lit_charge_of(e["literals"][0][1])
                charge=lit_c; lit_total+=lit_c
                e["tag"]=mask_share; e["lit_charge"]=lit_c
                row=[idx+1,"literal",e["start"]+1,1,0,
                     r(charge+mask_share),0]
            else:
                ML,OF=e["match"]; charge=match_bits
                match_total+=charge; n_match+=1
                e["tag"]=mask_share; e["lit_charge"]=0
                row=[idx+1,"match",e["start"]+1,ML,OF,
                     r(charge+mask_share),0]
            e["charge"]=charge; e["mask_share"]=mask_share
            payload+=charge; cum+=charge+mask_share
            if collect:
                row[6]=r(cum); elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=(e["charge"]+e["mask_share"])/len(span)
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=(e["charge"]+e["mask_share"])/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_lit_elem=n_items-n_match
        full_blocks=n_items//block_size if block_size else 0
        partial_blocks=n_blocks-full_blocks
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=mask_total,
                    lit_payload_total=lit_total,
                    short_total=match_total,long_total=3*n_match,
                    n_short=full_blocks,n_long=partial_blocks,
                    n_blocks=n_blocks,block_size=block_size,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzrw_encode(tokens,W=4096,Lmax=18,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,block_size=8,
                    lit_mode="fixed",header_bits=0,match_bits=16,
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
        elems=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                elems.append(dict(kind="literal",start=st,
                                  literals=[(st,val)],match=None))
            else:
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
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
        header=header_bits
        n_items=len(elems)
        n_blocks=(n_items+block_size-1)//block_size if n_items else 0
        mask_total=8*n_blocks
        elems_out=[]; payload=mask_total
        lit_total=0; match_total=0; n_match=0
        cum=0.0
        for idx,e in enumerate(elems):
            blk_start=(idx//block_size)*block_size
            blk_size=min(block_size,n_items-blk_start)
            mask_share=8.0/blk_size
            if e["kind"]=="literal":
                lit_c=lit_charge_of(e["literals"][0][1])
                charge=lit_c; lit_total+=lit_c
                e["tag"]=mask_share; e["lit_charge"]=lit_c
                row=[idx+1,"literal",e["start"]+1,1,0,
                     r(charge+mask_share),0]
            else:
                ML,OF=e["match"]; charge=match_bits
                match_total+=charge; n_match+=1
                e["tag"]=mask_share; e["lit_charge"]=0
                row=[idx+1,"match",e["start"]+1,ML,OF,
                     r(charge+mask_share),0]
            e["charge"]=charge; e["mask_share"]=mask_share
            payload+=charge; cum+=charge+mask_share
            if collect:
                row[6]=r(cum); elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=(e["charge"]+e["mask_share"])/len(span)
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=(e["charge"]+e["mask_share"])/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_lit_elem=n_items-n_match
        full_blocks=n_items//block_size if block_size else 0
        partial_blocks=n_blocks-full_blocks
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=mask_total,
                    lit_payload_total=lit_total,
                    short_total=match_total,long_total=0,
                    n_short=full_blocks,n_long=partial_blocks,
                    n_blocks=n_blocks,block_size=block_size,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def snappy_total_fast(tokens):
        return _snappy_encode(tokens,collect=False)["B"]
    def lzo_total_fast(tokens):
        return _lzo_encode(tokens,collect=False)["B"]
    def lzma_total_fast(tokens):
        return _lzma_encode(tokens,collect=False)["B"]
    def lzf_total_fast(tokens):
        return _lzf_encode(tokens,collect=False)["B"]
    def lzjb_total_fast(tokens):
        return _lzjb_encode(tokens,collect=False)["B"]
    def lzrw_total_fast(tokens):
        return _lzrw_encode(tokens,collect=False)["B"]
    def lz4_total_fast(tokens):
        return _lz4_encode(tokens,collect=False)["B"]
    prim_lz4=_lz4_encode(seq,collect=False)
    B_lz4tot=prim_lz4["B"]; bpt_lz4=prim_lz4["bpt"]
    prim_z=_zstd_encode(seq,collect=False)
    B_z=prim_z["B"]; bpt_z=prim_z["bpt"]
    prim_snappy=_snappy_encode(seq,collect=False)
    B_snappy_tot=prim_snappy["B"]; bpt_snappy_tot=prim_snappy["bpt"]
    prim_lzo=_lzo_encode(seq,collect=False)
    B_lzo_tot=prim_lzo["B"]; bpt_lzo_tot=prim_lzo["bpt"]
    prim_lzma=_lzma_encode(seq,collect=False)
    B_lzma_tot=prim_lzma["B"]; bpt_lzma_tot=prim_lzma["bpt"]
    prim_lzf=_lzf_encode(seq,collect=False)
    B_lzf_tot=prim_lzf["B"]; bpt_lzf_tot=prim_lzf["bpt"]
    prim_lzjb=_lzjb_encode(seq,collect=False)
    B_lzjb_tot=prim_lzjb["B"]; bpt_lzjb_tot=prim_lzjb["bpt"]
    prim=_lzrw_encode(seq)
    B_lzrw=prim["B"]; bpt_lzrw=prim["bpt"]
    header_lzrw=prim["header"]; payload_lzrw=prim["payload"]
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
    _elems=prim["elems"]; _raw=prim["raw_elems"]
    _lits=[e for e in _raw if e["kind"]=="literal"]
    _matches=[e for e in _raw if e["kind"]=="match"]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _bsizes=[min(8,prim["n_elem"]-8*i) for i in range(prim["n_blocks"])]
    _llens=_bsizes
    _mlens=[e["match"][0] for e in _matches]
    _odists=[e["match"][1] for e in _matches]
    def _dist_rows(vals,denom):
        cnt=collections.Counter(vals)
        return [[v,cnt[v],r(div(cnt[v],denom))] for v in sorted(cnt)]
    ll_dist=_dist_rows(_bsizes,prim["n_blocks"])
    ml_dist=_dist_rows(_mlens,len(_matches))
    of_dist=_dist_rows(_odists,len(_matches))
    ll_class=[prim["n_short"],prim["n_long"],0,0]
    ml_class=[sum(1 for v in _mlens if v==3),
              sum(1 for v in _mlens if 4<=v<=6),
              sum(1 for v in _mlens if 7<=v<=12),
              sum(1 for v in _mlens if 13<=v<=18)]
    of_class=[sum(1 for v in _odists if v<=64),
              sum(1 for v in _odists if 65<=v<=256),
              sum(1 for v in _odists if 257<=v<=1024),
              sum(1 for v in _odists if 1025<=v<=4096)]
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
        in_pref=[row for row,e in zip(_elems,_raw)
                 if e["start"]+(1
                 if e["kind"]=="literal" else e["match"][0])<=k]
        _started=sum(1 for bi in range(prim["n_blocks"])
                     if _raw[8*bi]["start"]<k)
        bits=sum(e["charge"] for e in _raw[:len(in_pref)])+8*_started
        if k==total:
            bits=payload_lzrw
        cur=[float(bits),div(bits,k),
             div(header_lzrw+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only=_lzrw_encode(seq,no_matches=True,collect=False)["B"]
    savings=[[lab,tot,tot-B_lzrw,r(div(tot-B_lzrw,tot)),
              r(div(B_lzrw,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("stored",8+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("lzjb",float(B_lzjb_tot)),("lzf",float(B_lzf_tot)),("lzma",float(B_lzma_tot)),("lzo",float(B_lzo_tot)),("snappy",float(B_snappy_tot)),("lz4",float(B_lz4tot)),("zstd",float(B_z)),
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
    comparisons=[[lab,r(tot),r(B_lzrw-tot),r(div(B_lzrw,tot)),
                  r(tot-B_lzrw)] for lab,tot in comp_totals]
    _cov_lit=prim["n_lit"]; _cov_match=sum(_mlens)
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_lzrw,r(bpt_lzrw),r(bpt_lzrw-Hbits),
          r(div(bpt_lzrw,Hbits)),r(div(Hbits,bpt_lzrw)),
          r(B_lzrw-total*Hbits),
          header_lzrw,payload_lzrw,prim["Wlit"],
          prim["control_total"],prim["lit_payload_total"],
          prim["short_total"],prim["long_total"],
          r(div(header_lzrw,B_lzrw)),
          r(div(prim["control_total"],B_lzrw)),
          r(div(prim["lit_payload_total"],B_lzrw)),
          r(div(prim["short_total"],B_lzrw)),
          r(div(prim["long_total"],B_lzrw)),
          r(div(payload_lzrw,B_lzrw)),
          r(div(payload_lzrw,total)),
          prim["n_elem"],prim["n_lit_elem"],prim["n_match"],
          prim["n_short"],prim["n_long"],
          r(div(prim["n_lit_elem"],prim["n_elem"])),
          r(div(prim["n_match"],prim["n_elem"])),
          r(div(prim["n_short"],prim["n_blocks"])),
          r(div(prim["n_long"],prim["n_blocks"])),
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          ll_dist,ml_dist,of_dist,ll_class,ml_class,of_class,
          lit_top,lit_bot,
          _elems[:10],_elems[-10:] if total else [],
          prefix,savings,
          [prim["dec_ok"],prim["covered"],prim["consumed"],
           B_lzrw,0],comparisons,
          _stats5(_llens),_stats5(_mlens),_stats5(_odists),
          _stats5([e["charge"] for e in _raw])]
    def variant_row_lzrw(label,tokens,**kw):
        vm=_lzrw_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_lzrw),r(div(vm["bpt"],bpt_lzrw)),
                vm["dec_ok"],vm["n_elem"],vm["n_lit_elem"],
                vm["n_match"],vm["n_short"],vm["n_long"]]
    variants=[]
    for Wx in (1024,16384,65536):
        variants.append(variant_row_lzrw(f"W-{Wx}",seq,W=Wx))
    for Lx in (10,32,64):
        variants.append(variant_row_lzrw(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (2,4):
        variants.append(variant_row_lzrw(f"min-match-{mm}",seq,
                                           min_match=mm))
    variants.append(variant_row_lzrw("no-overlap",seq,overlap=False))
    variants.append(variant_row_lzrw("lazy",seq,lazy=True))
    variants.append(variant_row_lzrw("tie-largest-distance",seq,
                                       tie_largest=True))
    for bs in (4,16):
        variants.append(variant_row_lzrw(f"block-size-{bs}",seq,block_size=bs))
    variants.append(variant_row_lzrw("literal-huffman",seq,
                                       lit_mode="huffman"))
    variants.append(variant_row_lzrw("header-plus-32",seq,header_bits=32))
    variants.append(variant_row_lzrw("match-17-bits",seq,match_bits=17))
    variants.append(variant_row_lzrw("reversed",list(reversed(seq))))
    variants.append(variant_row_lzrw("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_lzrw("hapax-removed",
                                       [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_lzrw("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_lzrw(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_lzrw("first-half",seq[:half]))
    variants.append(variant_row_lzrw("second-half",seq[half:]))
    variants.append(variant_row_lzrw("even-positions",seq[0::2]))
    variants.append(variant_row_lzrw("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_lzrw,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_lzrw),
                        r(div(val,bpt_lzrw))])
    for lab,Vx in [("V=V1-literal-width",V1),
                   ("V=V-V1-literal-width",n-V1)]:
        Wx=max(1,clog2(Vx))
        tot=(header_lzrw+prim["control_total"]+prim["short_total"]
             +Wx*prim["n_lit"])
        nv_rows.append([lab,r(float(tot)),r(tot-B_lzrw),
                        r(div(tot,B_lzrw))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_lzrw(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_lzrw("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_lzrw("duplicate-hapax-occurrences",dup))
    B_pm=B_lzrw; bpt0=bpt_lzrw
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
    comparators=([r(bpt_lzjb_tot),r(bpt_lzf_tot),r(bpt_lzma_tot),r(bpt_lzo_tot),r(bpt_snappy_tot),r(bpt_lz4),r(bpt_z),r(bpt_brotli),r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=lzrw_total_fast(tokens)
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


class TestKinematicsIdentLzrw(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1308, 6.507462686567, 1.154305975399, 1.215630895503, 0.822618118459, 232.015501055179, 0, 1308, 6, 176, 972, 160, 0, 0.0, 0.134556574924, 0.743119266055, 0.122324159021, 0.0, 1.0, 6.507462686567, 172, 162, 10, 21, 1, 0.941860465116, 0.058139534884, 0.954545454545, 0.045454545455, 162, 39, 0.805970149254, 0.194029850746, [[4, 1, 0.045454545455], [8, 21, 0.954545454545]], [[3, 7, 0.7], [4, 2, 0.2], [10, 1, 0.1]], [[3, 1, 0.1], [6, 1, 0.1], [11, 1, 0.1], [22, 1, 0.1], [24, 1, 0.1], [30, 1, 0.1], [135, 2, 0.2], [145, 1, 0.1], [149, 1, 0.1]], [21, 1, 0, 0], [7, 2, 1, 0], [6, 4, 0, 0], [['np', 17, 0.104938271605, 6], ['p', 12, 0.074074074074, 6], ['array', 6, 0.037037037037, 6], ['A', 4, 0.024691358025, 6], ['L1', 4, 0.024691358025, 6], ['d', 4, 0.024691358025, 6], ['du', 4, 0.024691358025, 6], ['dz', 4, 0.024691358025, 6], ['e', 4, 0.024691358025, 6], ['h2', 4, 0.024691358025, 6]], [['__name__', 1, 0.006172839506, 6], ['abs', 1, 0.006172839506, 6], ['all', 1, 0.006172839506, 6], ['arctan2', 1, 0.006172839506, 6], ['asarray', 1, 0.006172839506, 6], ['cos', 1, 0.006172839506, 6], ['deg2rad', 1, 0.006172839506, 6], ['enumerate', 1, 0.006172839506, 6], ['float', 1, 0.006172839506, 6], ['isfinite', 1, 0.006172839506, 6]], [[1, 'literal', 1, 1, 0, 7.0, 7.0], [2, 'literal', 2, 1, 0, 7.0, 14.0], [3, 'literal', 3, 1, 0, 7.0, 21.0], [4, 'literal', 4, 1, 0, 7.0, 28.0], [5, 'literal', 5, 1, 0, 7.0, 35.0], [6, 'literal', 6, 1, 0, 7.0, 42.0], [7, 'literal', 7, 1, 0, 7.0, 49.0], [8, 'literal', 8, 1, 0, 7.0, 56.0], [9, 'literal', 9, 1, 0, 7.0, 63.0], [10, 'literal', 10, 1, 0, 7.0, 70.0]], [[163, 'match', 190, 3, 145, 17.0, 1241.0], [164, 'literal', 193, 1, 0, 7.0, 1248.0], [165, 'literal', 194, 1, 0, 7.0, 1255.0], [166, 'literal', 195, 1, 0, 7.0, 1262.0], [167, 'literal', 196, 1, 0, 7.0, 1269.0], [168, 'literal', 197, 1, 0, 7.0, 1276.0], [169, 'literal', 198, 1, 0, 8.0, 1284.0], [170, 'literal', 199, 1, 0, 8.0, 1292.0], [171, 'literal', 200, 1, 0, 8.0, 1300.0], [172, 'literal', 201, 1, 0, 8.0, 1308.0]], [[1, 1, 14, 14.0, 14.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 20, 10.0, 10.0, 6.0, 1.428571428571, -4.0, 0.714285714286, -4.0, 0.714285714286], [4, 4, 32, 8.0, 8.0, 12.0, 1.6, -2.0, 0.8, -2.0, 0.8], [8, 8, 56, 7.0, 7.0, 24.0, 1.75, -1.0, 0.875, -1.0, 0.875], [16, 16, 112, 7.0, 7.0, 56.0, 2.0, 0.0, 1.0, 0.0, 1.0], [32, 32, 224, 7.0, 7.0, 112.0, 2.0, 0.0, 1.0, 0.0, 1.0], [64, 58, 442, 6.90625, 6.90625, 218.0, 1.973214285714, -0.09375, 0.986607142857, -0.09375, 0.986607142857], [128, 118, 878, 6.859375, 6.859375, 436.0, 1.986425339367, -0.046875, 0.993212669683, -0.046875, 0.993212669683], [201, 172, 1308, 6.507462686567, 6.507462686567, 430.0, 1.489749430524, -0.351912313433, 0.948696154762, -0.351912313433, 0.948696154762]], [['fixed-length', 1206, -102, -0.084577114428, 1.084577114428], ['literal-only', 1414, 106, 0.074964639321, 0.925035360679], ['stored', 1616, 308, 0.190594059406, 0.809405940594], ['bytes8', 1608, 300, 0.186567164179, 0.813432835821]], [True, 201, 1308, 1308, 0], [['lzjb', 1308.0, 0.0, 1.0, 0.0], ['lzf', 1228.0, 80.0, 1.065146579805, -80.0], ['lzma', 1702.0, -394.0, 0.768507638073, 394.0], ['lzo', 1284.0, 24.0, 1.018691588785, -24.0], ['snappy', 1202.0, 106.0, 1.088186356073, -106.0], ['lz4', 1266.0, 42.0, 1.03317535545, -42.0], ['zstd', 1473.0, -165.0, 0.887983706721, 165.0], ['brotli', 2648.0, -1340.0, 0.493957703927, 1340.0], ['deflate', 1607.0, -299.0, 0.813939016801, 299.0], ['lzss', 1290.0, 18.0, 1.013953488372, -18.0], ['lzw', 1250.0, 58.0, 1.0464, -58.0], ['lz77', 1290.0, 18.0, 1.013953488372, -18.0], ['adaptive-huffman', 1360.0, -52.0, 0.961764705882, 52.0], ['elias-delta', 1383.0, -75.0, 0.945770065076, 75.0], ['elias-gamma', 1365.0, -57.0, 0.958241758242, 57.0], ['elias-omega', 1527.0, -219.0, 0.856581532417, 219.0], ['package-merge', 1082.0, 226.0, 1.20887245841, -226.0], ['golomb', 1110.0, 198.0, 1.178378378378, -198.0], ['huffman', 1082.0, 226.0, 1.20887245841, -226.0], ['shannon-length', 1175.0, 133.0, 1.113191489362, -133.0], ['fixed', 1206.0, 102.0, 1.084577114428, -102.0], ['bytes8', 1608.0, -300.0, 0.813432835821, 300.0], ['arithmetic-ideal', 1075.984498944821, 232.015501055179, 1.215630895503, -232.015501055179], ['arithmetic-terminated', 1077.984498944821, 230.015501055179, 1.213375518183, -230.015501055179], ['tans', 1088.0, 220.0, 1.202205882353, -220.0], ['rans', 1104.0, 204.0, 1.184782608696, -204.0], ['dmc', 1248.536203670744, 59.463796329256, 1.047626809823, -59.463796329256], ['repair', 1274.0, 34.0, 1.026687598116, -34.0], ['ctw', 1099.429400507843, 208.570599492157, 1.18970804255, -208.570599492157], ['ppm', 1200.053111120161, 107.946888879839, 1.089951759534, -107.946888879839], ['bwt-mtf', 1038.47432397921, 269.52567602079, 1.259540048124, -269.52567602079], ['lz78', 1374.0, -66.0, 0.951965065502, 66.0]], [7.818181818182, 8.0, 4, 8, 0.833195580901], [3.9, 3.0, 3, 10, 2.071231517721], [66.0, 27.0, 3, 149, 61.840116429386], [6.581395348837, 6.0, 6, 16, 2.340071139244]], [[['W-1024', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['W-16384', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['W-65536', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['Lmax-10', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['Lmax-32', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['Lmax-64', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['min-match-2', 201, 58, 1356, 6.746268656716, 0, 1356, 0.238805970149, 1.036697247706, True, 156, 130, 26, 19, 1], ['min-match-4', 201, 58, 1338, 6.65671641791, 0, 1338, 0.149253731343, 1.022935779817, True, 186, 183, 3, 23, 1], ['no-overlap', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['lazy', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['tie-largest-distance', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['block-size-4', 201, 58, 1476, 7.34328358209, 0, 1476, 0.835820895522, 1.128440366972, True, 172, 162, 10, 43, 0], ['block-size-16', 201, 58, 1220, 6.069651741294, 0, 1220, -0.437810945274, 0.932721712538, True, 172, 162, 10, 10, 1], ['literal-huffman', 201, 58, 1231, 6.124378109453, 0, 1231, -0.383084577114, 0.941131498471, True, 172, 162, 10, 21, 1], ['header-plus-32', 201, 58, 1340, 6.666666666667, 32, 1308, 0.1592039801, 1.024464831804, True, 172, 162, 10, 21, 1], ['match-17-bits', 201, 58, 1318, 6.557213930348, 0, 1318, 0.049751243781, 1.007645259939, True, 172, 162, 10, 21, 1], ['reversed', 201, 58, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['hapax-merged', 201, 47, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['hapax-removed', 189, 46, 1214, 6.42328042328, 0, 1214, -0.084182263287, 0.98706373477, True, 159, 149, 10, 19, 1], ['dis-merged', 201, 47, 1308, 6.507462686567, 0, 1308, 0.0, 1.0, True, 172, 162, 10, 21, 1], ['cap-2-overflow', 201, 59, 1198, 5.960199004975, 0, 1198, -0.547263681592, 0.915902140673, True, 151, 137, 14, 18, 1], ['cap-3-overflow', 201, 59, 1342, 6.676616915423, 0, 1342, 0.169154228856, 1.025993883792, True, 176, 165, 11, 22, 0], ['cap-5-overflow', 201, 59, 1384, 6.885572139303, 0, 1384, 0.378109452736, 1.058103975535, True, 187, 180, 7, 23, 1], ['first-half', 100, 38, 688, 6.88, 0, 688, 0.372537313433, 1.057247706422, True, 92, 88, 4, 11, 1], ['second-half', 101, 46, 708, 7.009900990099, 0, 708, 0.502438303532, 1.077209555818, True, 99, 98, 1, 12, 1], ['even-positions', 101, 44, 710, 7.029702970297, 0, 710, 0.52224028373, 1.080252520665, True, 101, 101, 0, 12, 1], ['odd-positions', 100, 49, 704, 7.04, 0, 704, 0.532537313433, 1.081834862385, True, 100, 100, 0, 12, 1]], [['N-half', 13.014925373134, 6.507462686567, 2.0], ['N-double', 3.253731343284, -3.253731343284, 0.5], ['V=V1-literal-width', 984.0, -324.0, 0.752293577982], ['V=V-V1-literal-width', 1308.0, 0.0, 1.0]]], [['drop-one-hapax-type', 200, 57, 1302, 6.51, 0, 1302, 0.002537313433, 1.000389908257, True, 171, 161, 10, 21, 1], ['duplicate-hapax-occurrences', 213, 58, 1388, 6.516431924883, 0, 1388, 0.008969238315, 1.001378300383, True, 184, 174, 10, 23, 0]], [6.507462686567, 6.109452736318, 8.467661691542, 6.388059701493, 5.980099502488, 6.298507462687, 7.328358208955, 13.174129353234, 7.995024875622, 6.417910447761, 6.218905472637, 6.417910447761, 6.766169154229, 6.880597014925, 6.791044776119, 7.597014925373, 5.383084577114, 5.522388059701, 14, 5.412935323383, 1076, 5.492537313433, 134, 6.211622903835, 9, 6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -1.531557010845, -1.074777805402, -1.46068455119, -1.003482884295, -1.06621204341, -1.154305975399, -1.01475802889, -1.376947462702, -0.941189174239, -1.337655043329, -1.119659086435, -1.212636350605, -1.321566557694, -0.935494663471, -0.949744738258, -0.966280576256, -0.875092373988, -0.962261233261, -0.836872095566, -0.882853743029, -1.785617871709, 0.764646055673, 0.834839190454, 0.775537007042, 0.845795061358, 0.836155488742, 0.822618118459, 0.844062412992, 0.788404862383, 0.855367718638, 0.794442917654, 0.827942296351, 0.813654505756, 0.796915230813, 0.85624279254, 0.85405298747, 0.851511929796, 0.86552479574, 0.852129581127, 0.871398095406, 0.864332108296, 0.725604593109, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -15.336576148891, -10.762519148134, -14.626879502499, -10.048592092963, -10.676744044673, -11.558891615178, -10.161498182935, -13.788360123205, -9.424800604228, -13.39489701506, -11.211947526811, -12.14299539637, -13.233791497396, -9.367777393595, -9.510473588092, -9.676058765037, -8.762926052337, -9.635810207864, -8.380199058637, -8.840646193657, -17.880669324333, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -28.479063970843, -29.096711029667, -21.03876546338, -24.919760488256, -25.596180529129, -29.296524288303, -28.648092988953, 21.48902113554, -16.014690073136, -20.979063970843, -20.979063970843, -80.231049103099, -86.888059398863, -90.690506756913, 0.686971235712, 0.680182343501, 0.768751572668, 0.7260934615, 0.718658563718, 0.677986088121, 0.685113346537, 1.23619743046, 0.823973897135, 0.769407783998, 0.769407783998, 0.118137232882, 0.044966439458, 0.003171688093], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.064220183486, 0.064220183486, 7.0, 106.833333333333], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.167048929664, 0.23126911315, 6.828125, 85.4375], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.224273700306, 0.455542813456, 6.518888888889, 67.533333333333], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.087155963303, 0.542698776758, 7.125, 54.5], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.126592762487, 0.669291539246, 6.623333333333, 60.4], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028988277268, 0.698279816514, 6.319444444444, 25.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031371049949, 0.729650866463, 5.861904761905, 29.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.032670744139, 0.762321610601, 5.341666666667, 27.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.042074413863, 0.804396024465, 6.114814814815, 30.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.804396024465, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.195603975535, 1.0, 6.240243902439, 9.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 29.0, 0.022171253823, 5.350697297353, -0.002459413815, 0.999540567566, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31810821041, -0.035048500758, 0.993452741504, 6.477157360406, -0.030305326161, 0.99534298887, 1276], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 28.0, 0.021406727829, 5.350697297353, -0.002459413815, 0.999540567566, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31810821041, -0.035048500758, 0.993452741504, 6.477157360406, -0.030305326161, 0.99534298887, 1276], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 15.7, 0.012003058104, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.545454545455, 0.037991858887, 1.005838198499, 1296], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 19.666666666667, 0.01503567788, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.525252525253, 0.017789838685, 1.002733759614, 1292], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 2, 30.916666666667, 0.023636595311, 5.352519937236, -0.000636773932, 0.999881047022, 6.54, 0.032537313433, 1.005, 1308, 5.31742795377, -0.035728757398, 0.99332566571, 6.561224489796, 0.053761803229, 1.008261561505, 1286], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 9, 3, 55.033333333333, 0.042074413863, 5.357118359929, 0.003961648761, 1.000740058432, 6.63, 0.122537313433, 1.018830275229, 1326, 5.327943927965, -0.025212783203, 0.995290109264, 6.541666666667, 0.0342039801, 1.005256116208, 1256], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.464646464646, -0.042816221921, 0.993420442962, 1280], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 2, 14.366666666667, 0.010983690112, 5.348246172375, -0.004910538793, 0.999082683535, 6.68, 0.172537313433, 1.026513761468, 1336, 5.320659632807, -0.032497078361, 0.993929361662, 6.555555555556, 0.048092868988, 1.007390417941, 1298], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 28.0, 0.021406727829, 5.350697297353, -0.002459413815, 0.999540567566, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31810821041, -0.035048500758, 0.993452741504, 6.477157360406, -0.030305326161, 0.99534298887, 1276], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 33.666666666667, 0.025739041794, 5.352519937236, -0.000636773932, 0.999881047022, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31742795377, -0.035728757398, 0.99332566571, 6.448979591837, -0.05848309473, 0.991012918929, 1264], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 33.666666666667, 0.025739041794, 5.352519937236, -0.000636773932, 0.999881047022, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31742795377, -0.035728757398, 0.99332566571, 6.448979591837, -0.05848309473, 0.991012918929, 1264], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 4, 0, 29.0, 0.022171253823, 5.350697297353, -0.002459413815, 0.999540567566, 6.51, 0.002537313433, 1.000389908257, 1302, 5.31810821041, -0.035048500758, 0.993452741504, 6.477157360406, -0.030305326161, 0.99534298887, 1276], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 1, 18.25, 0.013952599388, 5.348246172375, -0.004910538793, 0.999082683535, 6.54, 0.032537313433, 1.005, 1308, 5.320659632807, -0.032497078361, 0.993929361662, 6.545454545455, 0.037991858887, 1.005838198499, 1296], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 33.666666666667, 0.025739041794, 5.352519937236, -0.000636773932, 0.999881047022, 6.52, 0.012537313433, 1.001926605505, 1304, 5.31742795377, -0.035728757398, 0.99332566571, 6.530612244898, 0.023149558331, 1.003557386257, 1280], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 22.0, 0.016819571865, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 23, 9, 156.266666666667, 0.119469928644, 5.365046874501, 0.011890163332, 1.00222114987, 6.51, 0.002537313433, 1.000389908257, 1302, 5.510265635772, 0.157108924604, 1.029348837159, 6.685714285714, 0.178251599147, 1.027391874181, 1170], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 15, 3, 99.583333333333, 0.076134046891, 5.360973684991, 0.007816973822, 1.001460254994, 6.51, 0.002537313433, 1.000389908257, 1302, 5.371021542033, 0.017864830864, 1.003337251612, 6.559139784946, 0.051677098379, 1.007941205485, 1220], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 21.0, 0.016055045872, 5.348246172375, -0.004910538793, 0.999082683535, 6.51, 0.002537313433, 1.000389908257, 1302, 5.320659632807, -0.032497078361, 0.993929361662, 6.515151515152, 0.007688828584, 1.001181540172, 1290], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 7, 4, 42.733333333333, 0.032670744139, 5.356214312592, 0.003057601424, 1.000571177268, 6.51, 0.002537313433, 1.000389908257, 1302, 5.323664856013, -0.029491855155, 0.994490754382, 6.559585492228, 0.052122805661, 1.0080096972, 1266], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 6, 2, 37.916666666667, 0.028988277268, 5.353972407513, 0.000815696345, 1.000152376698, 6.55, 0.042537313433, 1.006536697248, 1310, 5.31826818053, -0.034888530638, 0.993482624829, 6.564102564103, 0.056639877535, 1.008703834392, 1280], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 1, 33.666666666667, 0.025739041794, 5.352519937236, -0.000636773932, 0.999881047022, 6.5, -0.007462686567, 0.998853211009, 1300, 5.31742795377, -0.035728757398, 0.99332566571, 6.479591836735, -0.027870849832, 0.995717094177, 1270], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 2, 14.366666666667, 0.010983690112, 5.348246172375, -0.004910538793, 0.999082683535, 6.6, 0.092537313433, 1.014220183486, 1320, 5.320659632807, -0.032497078361, 0.993929361662, 6.555555555556, 0.048092868988, 1.007390417941, 1298], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 7, 3, 41.033333333333, 0.031371049949, 5.355180282114, 0.002023570946, 1.000378014517, 6.63, 0.122537313433, 1.018830275229, 1326, 5.320400437405, -0.032756273763, 0.993880942492, 6.577319587629, 0.069856901062, 1.010734890759, 1276]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.015664926976, 0.007688828584, -0.05848309473, 0.178251599147], [0.022537313433, 0.002537313433, -0.007462686567, 0.172537313433]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'b', 'd', 'du', 'dz', 'e', 'r2'], [], ['L2', 'S', 'a', 'base', 'c', 'dt', 'i', 'max', 'perp'], ['PHIS', 'Rp', 'ValueError', 'array', 'cos', 'elbows', 'h2', 'p', 'phi', 'qs', 'sin', 'u'], ['np']])
        self.assertEqual(self.band_counts, [0, 8, 0, 9, 12, 1])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 23, 9, 0.178251599147, 0.002537313433], ['p', 15, 3.74416109557, 15, 3, 0.051677098379, 0.002537313433], ['array', 9, 4.481126689737, 9, 3, 0.0342039801, 0.122537313433], ['phi', 8, 4.651051691179, 7, 4, 0.052122805661, 0.002537313433], ['u', 7, 4.843696769121, 7, 3, 0.069856901062, 0.122537313433], ['qs', 6, 5.066089190458, 6, 2, 0.056639877535, 0.042537313433], ['ValueError', 5, 5.329123596292, 5, 2, 0.053761803229, 0.032537313433], ['du', 5, 5.329123596292, 5, 1, -0.05848309473, 0.002537313433], ['dz', 5, 5.329123596292, 5, 1, -0.05848309473, 0.002537313433], ['h2', 5, 5.329123596292, 5, 1, 0.023149558331, 0.012537313433]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433], ['PHIS', 3, 6.066089190458, 3, 1, 0.037991858887, 0.002537313433], ['Rp', 3, 6.066089190458, 3, 1, 0.017789838685, 0.002537313433], ['S', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433], ['a', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433], ['b', 3, 6.066089190458, 3, 0, -0.042816221921, 0.002537313433], ['base', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433], ['c', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433], ['cos', 3, 6.066089190458, 3, 2, 0.048092868988, 0.172537313433], ['dt', 3, 6.066089190458, 3, 0, 0.007688828584, 0.002537313433]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lzrw" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

