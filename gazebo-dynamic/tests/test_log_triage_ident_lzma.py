"""Identifier-lzma parity for log_triage.py (Issue #7101, static, no sim).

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
Primary LZMA-model profile: greedy LZ77 parse, window
W=4096 previous positions, Lmax=273, min-match 2, overlapping
matches allowed (source start < current position; match may
extend into current positions), longest match, tie-break
smallest distance. Parse grouped into literal tokens and match
tokens ML 2..273 at offset OF=distance 1..4096. Range-coder
ideal-bit model (no actual range coding): stream header 104
bits (1 props byte + 4 dict-size bytes + 8 uncompressed-size
bytes), end marker 32 bits; literal index width
Wlit=max(1,ceil(log2 V)) bits (sorted distinct identifiers),
literal token charge 2+Wlit bits (is-match + literal-mode
context bits); match token rep-match if OF is among the last 4
distinct offsets (ring, most-recent-first, updated on every
match), charge 2+2+ceil(log2(ML)) bits (is-match + rep flag +
rep index 2 bits + length code), else explicit-offset charge
2+6+12+ceil(log2(ML)) bits (is-match + rep flag + slot 6 bits
+ 12-bit offset low bits + length code); length code
ceil(log2(ML)), ML>=2 so >=1.
Payload = sum of token charges.
B_lzma = header + payload + end marker.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_lzma,
B_lzma/N,redundancy B_lzma/N-H_bits,ratio,efficiency
H_bits/(B_lzma/N),excess B_lzma-N*H_bits,header,end marker,
payload,Wlit,literal bits total,rep-match bits total,
explicit-match bits total,header share,end share,literal
share,rep share,explicit share,payload share,payload/N,
token count,literal count,match count,rep count,explicit
count,literal share,match share,rep share of matches,explicit
share of matches,covered by literals,covered by matches,
covered literal share,covered match share,ML distribution
[ML,count,share of matches],OF distribution,rep-index
distribution [index,count,share of rep matches],literal
top-10,bottom-10 [id,literal count,share of literals,Wlit],
first10,last10 tokens [index,kind,start position,ML or 1,
OF or 0,rep-index or -1,charge,cumulative payload],prefix,
savings,decode,comparisons,ML stats,OF stats,charge stats]
stats [mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,tokens fully within first k positions (token
end<=k; crossing token counted in first prefix >= its end),
payload bits,payload/k,(header+end+payload)/k, successive
diff/ratio of payload, of payload/k, of (header+end+payload)/k]
(first diffs/ratios 0.0; header/end charged once, labelled
separately).
savings [[label,total,saving total-B_lzma,saving/total,
B_lzma/total]] vs fixed-length N*ceil(log2 V), literal-only
(no matches, same LZMA rule), stored header+8+8N+end, 8N.
decode [ok,covered,bits consumed,B_lzma,trailing]: token
expansion (literals; copy OF back overlapping one symbol at a
time) equals original, covered==N, consumed==B_lzma, no
trailing, pinned True.
comparisons [[label,total,B_lzma-total,B_lzma/total,
total-B_lzma]] vs LZO, SNAPPY, LZ4, ZSTD, BROTLI, DEFLATE, LZSS, LZW,
LZ77, adaptive-Huffman, Elias delta/gamma/omega, package-merge
L=10, Golomb m* (1..64), static Huffman, Shannon-length,
fixed, 8N, arithmetic ideal/+2, tANS L=4096, rANS M=4096,
DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C, BWT-MTF, LZ78 as
previously pinned.
variants rows [label,N',V',B',B'/N',header,end,payload,delta vs
primary B_lzma/N,ratio,decode ok,token count,literal
count,match count,rep count,explicit count]: W 256/1024/65536;
Lmax 16/64/128; min-match 3/4; no-overlap (length capped at
distance); lazy (defer if next match >=min-match and longer
by >=1 -- labelled rule); tie-break largest distance; no-rep
(all explicit); rep-ring size 1/2/8 (rep index width
max(1,ceil(log2(ring))) bits -- labelled; ring 4 gives the
primary 2 bits); literal Huffman instead of fixed width
(package-merge max 15 over V, literal frequencies, charge
2+length); header/end excluded; reversed; hapax-merged;
hapax-removed; dis-merged
(f_i<2 merged, literally); cap k=2,3,5 overflow symbol;
first-half, second-half, even positions, odd positions.
N/V rows: B_lzma denominator N/2,2N [label,value,delta,ratio];
literal width recomputed at V replaced V_1 / V-V_1:
header+end+rep+explicit totals
+(2+Wlit(Vx))*literal count
[label,total,delta,ratio].
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [LZO bits/token,SNAPPY bits/token,LZ4 bits/token,ZSTD bits/token,BROTLI,DEFLATE,LZSS,LZW,LZ77,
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
vs B_lzma/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_lzma/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,LZMA bits share (each position
attributed its payload charge share: literal token charge, or
match token charge divided by ML; header/end unattributed,
labelled; allocated bits summed over f_i==k / B_lzma),cum,
mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,tokens covering type (token span contains type
at least once),covered occurrences inside matches,allocated
LZMA bits,share B_lzma,loo H_bits,delta,ratio,B_lzma/N',delta,
ratio,B' loo,lot H_bits,delta,ratio,B_lzma/N',delta,ratio,
B' lot] loo=remove first occurrence full LZMA rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_lzma/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
tokens covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lzma anchors in repo Markdown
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
    def snappy_total_fast(tokens):
        return _snappy_encode(tokens,collect=False)["B"]
    def lzo_total_fast(tokens):
        return _lzo_encode(tokens,collect=False)["B"]
    def lzma_total_fast(tokens):
        return _lzma_encode(tokens,collect=False)["B"]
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
    prim=_lzma_encode(seq)
    B_lzma=prim["B"]; bpt_lzma=prim["bpt"]
    header_lzma=prim["header"]; eos_lzma=prim["eos"]; payload_lzma=prim["payload"]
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
    _mlens=[e["match"][0] for e in _matches]
    _odists=[e["match"][1] for e in _matches]
    def _dist_rows(vals,denom):
        cnt=collections.Counter(vals)
        return [[v,cnt[v],r(div(cnt[v],denom))] for v in sorted(cnt)]
    ml_dist=_dist_rows(_mlens,len(_matches))
    of_dist=_dist_rows(_odists,len(_matches))
    rep_index_dist=[[v,prim["rep_index_counts"][v],
                     r(div(prim["rep_index_counts"][v],prim["n_rep"]))]
                    for v in sorted(prim["rep_index_counts"])]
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
        bits=sum(row[6] for row in in_pref)
        if k==total:
            bits=payload_lzma
        cur=[float(bits),div(bits,k),
             div((header_lzma+eos_lzma)+bits,k)]
        row=[k,len(in_pref),bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only=_lzma_encode(seq,no_matches=True,collect=False)["B"]
    savings=[[lab,tot,tot-B_lzma,r(div(tot-B_lzma,tot)),
              r(div(B_lzma,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("stored",(header_lzma+eos_lzma)+8+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("lzo",float(B_lzo_tot)),("snappy",float(B_snappy_tot)),("lz4",float(B_lz4tot)),("zstd",float(B_z)),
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
    comparisons=[[lab,r(tot),r(B_lzma-tot),r(div(B_lzma,tot)),
                  r(tot-B_lzma)] for lab,tot in comp_totals]
    _cov_lit=prim["n_lit"]; _cov_match=sum(_mlens)
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_lzma,r(bpt_lzma),r(bpt_lzma-Hbits),
          r(div(bpt_lzma,Hbits)),r(div(Hbits,bpt_lzma)),
          r(B_lzma-total*Hbits),
          header_lzma,eos_lzma,payload_lzma,prim["Wlit"],
          prim["lit_total"],prim["rep_total"],prim["explicit_total"],
          r(div(header_lzma,B_lzma)),r(div(eos_lzma,B_lzma)),
          r(div(prim["lit_total"],B_lzma)),
          r(div(prim["rep_total"],B_lzma)),
          r(div(prim["explicit_total"],B_lzma)),
          r(div(payload_lzma,B_lzma)),
          r(div(payload_lzma,total)),
          prim["n_elem"],prim["n_lit_elem"],prim["n_match"],
          prim["n_rep"],prim["n_explicit"],
          r(div(prim["n_lit_elem"],prim["n_elem"])),
          r(div(prim["n_match"],prim["n_elem"])),
          r(div(prim["n_rep"],prim["n_match"])),
          r(div(prim["n_explicit"],prim["n_match"])),
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          ml_dist,of_dist,rep_index_dist,
          lit_top,lit_bot,
          _elems[:10],_elems[-10:] if total else [],
          prefix,savings,
          [prim["dec_ok"],prim["covered"],prim["consumed"],
           B_lzma,0],comparisons,
          _stats5(_mlens),_stats5(_odists),
          _stats5([e["charge"] for e in _raw])]
    def variant_row_lzma(label,tokens,**kw):
        vm=_lzma_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["eos"],vm["payload"],
                r(vm["bpt"]-bpt_lzma),r(div(vm["bpt"],bpt_lzma)),
                vm["dec_ok"],vm["n_elem"],vm["n_lit_elem"],
                vm["n_match"],vm["n_rep"],vm["n_explicit"]]
    variants=[]
    for Wx in (256,1024,65536):
        variants.append(variant_row_lzma(f"W-{Wx}",seq,W=Wx))
    for Lx in (16,64,128):
        variants.append(variant_row_lzma(f"Lmax-{Lx}",seq,Lmax=Lx))
    for mm in (3,4):
        variants.append(variant_row_lzma(f"min-match-{mm}",seq,
                                           min_match=mm))
    variants.append(variant_row_lzma("no-overlap",seq,overlap=False))
    variants.append(variant_row_lzma("lazy",seq,lazy=True))
    variants.append(variant_row_lzma("tie-largest-distance",seq,
                                       tie_largest=True))
    variants.append(variant_row_lzma("no-rep",seq,rep_ring=0))
    for rr in (1,2,8):
        variants.append(variant_row_lzma(f"rep-ring-{rr}",seq,rep_ring=rr))
    variants.append(variant_row_lzma("literal-huffman",seq,
                                       lit_mode="huffman"))
    variants.append(variant_row_lzma("header-end-excluded",seq,
                                       header_mode="none"))
    variants.append(variant_row_lzma("reversed",list(reversed(seq))))
    variants.append(variant_row_lzma("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_lzma("hapax-removed",
                                       [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_lzma("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_lzma(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_lzma("first-half",seq[:half]))
    variants.append(variant_row_lzma("second-half",seq[half:]))
    variants.append(variant_row_lzma("even-positions",seq[0::2]))
    variants.append(variant_row_lzma("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_lzma,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_lzma),
                        r(div(val,bpt_lzma))])
    for lab,Vx in [("V=V1-literal-width",V1),
                   ("V=V-V1-literal-width",n-V1)]:
        Wx=max(1,clog2(Vx))
        tot=((header_lzma+eos_lzma)+prim["rep_total"]
             +prim["explicit_total"]+(2+Wx)*prim["n_lit"])
        nv_rows.append([lab,r(float(tot)),r(tot-B_lzma),
                        r(div(tot,B_lzma))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_lzma(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_lzma("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_lzma("duplicate-hapax-occurrences",dup))
    B_pm=B_lzma; bpt0=bpt_lzma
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
    comparators=([r(bpt_lzo_tot),r(bpt_snappy_tot),r(bpt_lz4),r(bpt_z),r(bpt_brotli),r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=lzma_total_fast(tokens)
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


class TestLogTriageIdentLzma(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 9893, 9.306679209784, 2.179234584868, 1.30575258028, 0.765841871655, 2316.526363714373, 104, 32, 9757, 8, 6890, 90, 2777, 0.010512483574, 0.003234610331, 0.696452036794, 0.009097341555, 0.280703527747, 0.986252906095, 9.178739416745, 835, 689, 146, 16, 130, 0.825149700599, 0.174850299401, 0.109589041096, 0.890410958904, 689, 374, 0.648165569144, 0.351834430856, [[2, 99, 0.678082191781], [3, 26, 0.178082191781], [4, 11, 0.075342465753], [5, 8, 0.054794520548], [6, 1, 0.006849315068], [8, 1, 0.006849315068]], [[1, 3, 0.020547945205], [2, 1, 0.006849315068], [3, 9, 0.061643835616], [4, 14, 0.095890410959], [5, 4, 0.027397260274], [6, 9, 0.061643835616], [7, 3, 0.020547945205], [8, 4, 0.027397260274], [9, 4, 0.027397260274], [10, 2, 0.013698630137], [12, 3, 0.020547945205], [13, 2, 0.013698630137], [14, 2, 0.013698630137], [15, 4, 0.027397260274], [16, 3, 0.020547945205], [17, 2, 0.013698630137], [18, 1, 0.006849315068], [20, 3, 0.020547945205], [21, 2, 0.013698630137], [22, 1, 0.006849315068], [26, 3, 0.020547945205], [28, 1, 0.006849315068], [35, 1, 0.006849315068], [39, 1, 0.006849315068], [40, 4, 0.027397260274], [43, 2, 0.013698630137], [44, 1, 0.006849315068], [47, 1, 0.006849315068], [51, 2, 0.013698630137], [52, 1, 0.006849315068], [53, 1, 0.006849315068], [54, 1, 0.006849315068], [58, 1, 0.006849315068], [60, 1, 0.006849315068], [61, 2, 0.013698630137], [74, 2, 0.013698630137], [79, 1, 0.006849315068], [82, 2, 0.013698630137], [84, 4, 0.027397260274], [90, 1, 0.006849315068], [102, 1, 0.006849315068], [108, 2, 0.013698630137], [109, 2, 0.013698630137], [116, 1, 0.006849315068], [118, 1, 0.006849315068], [122, 1, 0.006849315068], [142, 2, 0.013698630137], [143, 1, 0.006849315068], [144, 1, 0.006849315068], [150, 1, 0.006849315068], [181, 1, 0.006849315068], [184, 1, 0.006849315068], [195, 1, 0.006849315068], [203, 1, 0.006849315068], [217, 1, 0.006849315068], [229, 1, 0.006849315068], [245, 1, 0.006849315068], [253, 1, 0.006849315068], [272, 1, 0.006849315068], [275, 1, 0.006849315068], [378, 1, 0.006849315068], [393, 1, 0.006849315068], [414, 1, 0.006849315068], [416, 1, 0.006849315068], [430, 1, 0.006849315068], [437, 1, 0.006849315068], [470, 1, 0.006849315068], [479, 1, 0.006849315068], [485, 1, 0.006849315068], [498, 1, 0.006849315068], [518, 1, 0.006849315068], [531, 1, 0.006849315068], [727, 1, 0.006849315068], [759, 1, 0.006849315068]], [[0, 9, 0.5625], [1, 4, 0.25], [2, 1, 0.0625], [3, 2, 0.125]], [['r', 22, 0.031930333817, 8], ['int', 21, 0.030478955007, 8], ['str', 20, 0.029027576197, 8], ['float', 13, 0.018867924528, 8], ['thresholds', 13, 0.018867924528, 8], ['args', 11, 0.015965166909, 8], ['self', 10, 0.014513788099, 8], ['closure', 9, 0.013062409289, 8], ['seed', 9, 0.013062409289, 8], ['c', 8, 0.011611030479, 8]], [['ArgumentParser', 1, 0.00145137881, 8], ['DictReader', 1, 0.00145137881, 8], ['Error', 1, 0.00145137881, 8], ['Exception', 1, 0.00145137881, 8], ['JSONDecodeError', 1, 0.00145137881, 8], ['OSError', 1, 0.00145137881, 8], ['TemporaryDirectory', 1, 0.00145137881, 8], ['TypeError', 1, 0.00145137881, 8], ['UnicodeDecodeError', 1, 0.00145137881, 8], ['ValueError', 1, 0.00145137881, 8]], [[1, 'literal', 1, 1, 0, -1, 10, 10], [2, 'literal', 2, 1, 0, -1, 10, 20], [3, 'literal', 3, 1, 0, -1, 10, 30], [4, 'literal', 4, 1, 0, -1, 10, 40], [5, 'literal', 5, 1, 0, -1, 10, 50], [6, 'literal', 6, 1, 0, -1, 10, 60], [7, 'literal', 7, 1, 0, -1, 10, 70], [8, 'literal', 8, 1, 0, -1, 10, 80], [9, 'literal', 9, 1, 0, -1, 10, 90], [10, 'literal', 10, 1, 0, -1, 10, 100]], [[826, 'literal', 1051, 1, 0, -1, 10, 9634], [827, 'match', 1052, 2, 531, -1, 21, 9655], [828, 'literal', 1054, 1, 0, -1, 10, 9665], [829, 'literal', 1055, 1, 0, -1, 10, 9675], [830, 'match', 1056, 2, 15, -1, 21, 9696], [831, 'match', 1058, 2, 26, -1, 21, 9717], [832, 'literal', 1060, 1, 0, -1, 10, 9727], [833, 'literal', 1061, 1, 0, -1, 10, 9737], [834, 'literal', 1062, 1, 0, -1, 10, 9747], [835, 'literal', 1063, 1, 0, -1, 10, 9757]], [[1, 1, 10, 10.0, 146.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 20, 10.0, 78.0, 10.0, 2.0, 0.0, 1.0, -68.0, 0.534246575342], [4, 4, 40, 10.0, 44.0, 20.0, 2.0, 0.0, 1.0, -34.0, 0.564102564103], [8, 8, 80, 10.0, 27.0, 40.0, 2.0, 0.0, 1.0, -17.0, 0.613636363636], [16, 16, 160, 10.0, 18.5, 80.0, 2.0, 0.0, 1.0, -8.5, 0.685185185185], [32, 29, 291, 9.09375, 13.34375, 131.0, 1.81875, -0.90625, 0.909375, -5.15625, 0.721283783784], [64, 60, 612, 9.5625, 11.6875, 321.0, 2.103092783505, 0.46875, 1.051546391753, -1.65625, 0.875878220141], [128, 117, 1201, 9.3828125, 10.4453125, 589.0, 1.962418300654, -0.1796875, 0.981209150327, -1.2421875, 0.89371657754], [256, 219, 2379, 9.29296875, 9.82421875, 1178.0, 1.980849292256, -0.08984375, 0.990424646128, -0.62109375, 0.940538519073], [1063, 835, 9757, 9.178739416745, 9.306679209784, 7378.0, 4.101303068516, -0.114229333255, 0.987707982634, -0.517539540216, 0.947320030896]], [['fixed-length', 8504, -1389, -0.163334901223, 1.163334901223], ['literal-only', 10766, 873, 0.081088612298, 0.918911387702], ['stored', 8648, -1245, -0.143963922294, 1.143963922294], ['bytes8', 8504, -1389, -0.163334901223, 1.163334901223]], [True, 1063, 9893, 9893, 0], [['lzo', 8368.0, 1525.0, 1.182241873805, -1525.0], ['snappy', 8264.0, 1629.0, 1.197120038722, -1629.0], ['lz4', 8368.0, 1525.0, 1.182241873805, -1525.0], ['zstd', 8464.0, 1429.0, 1.168832703214, -1429.0], ['brotli', 11085.0, -1192.0, 0.892467298151, 1192.0], ['deflate', 7977.0, 1916.0, 1.240190547825, -1916.0], ['lzss', 8198.0, 1695.0, 1.206757745792, -1695.0], ['lzw', 8451.0, 1442.0, 1.170630694592, -1442.0], ['lz77', 8198.0, 1695.0, 1.206757745792, -1695.0], ['adaptive-huffman', 9051.0, 842.0, 1.093028394653, -842.0], ['elias-delta', 9832.0, 61.0, 1.006204231082, -61.0], ['elias-gamma', 10489.0, -596.0, 0.943178568024, 596.0], ['elias-omega', 11008.0, -1115.0, 0.89871002907, 1115.0], ['package-merge', 7606.0, 2287.0, 1.300683670786, -2287.0], ['golomb', 7701.0, 2192.0, 1.284638358655, -2192.0], ['huffman', 7606.0, 2287.0, 1.300683670786, -2287.0], ['shannon-length', 8237.0, 1656.0, 1.201044069443, -1656.0], ['fixed', 8504.0, 1389.0, 1.163334901223, -1389.0], ['bytes8', 8504.0, 1389.0, 1.163334901223, -1389.0], ['arithmetic-ideal', 7576.473636285627, 2316.526363714373, 1.30575258028, -2316.526363714373], ['arithmetic-terminated', 7578.473636285627, 2314.526363714373, 1.305407985143, -2314.526363714373], ['tans', 7594.0, 2299.0, 1.302739004477, -2299.0], ['rans', 7608.0, 2285.0, 1.300341745531, -2285.0], ['dmc', 11801.153584620093, -1908.153584620093, 0.83830787635, 1908.153584620093], ['repair', 8748.0, 1145.0, 1.130887059899, -1145.0], ['ctw', 7756.550548993906, 2136.449451006094, 1.275438087783, -2136.449451006094], ['ppm', 7843.040885569138, 2049.959114430862, 1.261372998603, -2049.959114430862], ['bwt-mtf', 7236.36542113873, 2656.63457886127, 1.367122778391, -2656.63457886127], ['lz78', 9533.0, 360.0, 1.037763558166, -360.0]], [2.561643835616, 2.0, 2, 8, 1.006639620322], [90.972602739726, 20.5, 1, 759, 149.04674017314], [11.68502994012, 10.0, 5, 23, 4.205807629157]], [[['W-256', 1063, 207, 9864, 9.279397930386, 104, 32, 9728, -0.027281279398, 0.997068634388, True, 852, 721, 131, 18, 113], ['W-1024', 1063, 207, 9893, 9.306679209784, 104, 32, 9757, 0.0, 1.0, True, 835, 689, 146, 16, 130], ['W-65536', 1063, 207, 9893, 9.306679209784, 104, 32, 9757, 0.0, 1.0, True, 835, 689, 146, 16, 130], ['Lmax-16', 1063, 207, 9893, 9.306679209784, 104, 32, 9757, 0.0, 1.0, True, 835, 689, 146, 16, 130], ['Lmax-64', 1063, 207, 9893, 9.306679209784, 104, 32, 9757, 0.0, 1.0, True, 835, 689, 146, 16, 130], ['Lmax-128', 1063, 207, 9893, 9.306679209784, 104, 32, 9757, 0.0, 1.0, True, 835, 689, 146, 16, 130], ['min-match-3', 1063, 207, 9847, 9.263405456256, 104, 32, 9711, -0.043273753528, 0.99535024765, True, 926, 876, 50, 10, 40], ['min-match-4', 1063, 207, 10117, 9.517403574788, 104, 32, 9981, 0.210724365005, 1.022642272314, True, 979, 956, 23, 6, 17], ['no-overlap', 1063, 207, 9901, 9.314205079962, 104, 32, 9765, 0.007525870179, 1.000808652583, True, 839, 696, 143, 16, 127], ['lazy', 1063, 207, 9831, 9.248353715898, 104, 32, 9695, -0.058325493885, 0.993732942485, True, 835, 695, 140, 16, 124], ['tie-largest-distance', 1063, 207, 10053, 9.457196613358, 104, 32, 9917, 0.150517403575, 1.016173051653, True, 835, 689, 146, 6, 140], ['no-rep', 1063, 207, 10149, 9.547507055503, 104, 32, 10013, 0.24082784572, 1.025876882644, True, 835, 689, 146, 0, 146], ['rep-ring-1', 1063, 207, 9996, 9.403574788335, 104, 32, 9860, 0.096895578551, 1.010411402001, True, 835, 689, 146, 9, 137], ['rep-ring-2', 1063, 207, 9928, 9.339604891816, 104, 32, 9792, 0.032925682032, 1.003537855049, True, 835, 689, 146, 13, 133], ['rep-ring-8', 1063, 207, 9744, 9.166509877705, 104, 32, 9608, -0.140169332079, 0.984938845648, True, 835, 689, 146, 27, 119], ['literal-huffman', 1063, 207, 9416, 8.857949200376, 104, 32, 9280, -0.448730009407, 0.95178408976, True, 835, 689, 146, 16, 130], ['header-end-excluded', 1063, 207, 9757, 9.178739416745, 0, 0, 9757, -0.127939793039, 0.986252906095, True, 835, 689, 146, 16, 130], ['reversed', 1063, 207, 9726, 9.149576669802, 104, 32, 9590, -0.157102539981, 0.983119377338, True, 841, 704, 137, 24, 113], ['hapax-merged', 1063, 170, 9862, 9.277516462841, 104, 32, 9726, -0.029162746943, 0.996866471242, True, 820, 662, 158, 17, 141], ['hapax-removed', 1025, 169, 9415, 9.185365853659, 104, 32, 9279, -0.121313356125, 0.986964914833, True, 794, 647, 147, 21, 126], ['dis-merged', 1063, 170, 9862, 9.277516462841, 104, 32, 9726, -0.029162746943, 0.996866471242, True, 820, 662, 158, 17, 141], ['cap-2-overflow', 1063, 208, 6868, 6.460959548448, 104, 32, 6732, -2.845719661336, 0.694228242191, True, 508, 348, 160, 17, 143], ['cap-3-overflow', 1063, 208, 8290, 7.798682972719, 104, 32, 8154, -1.507996237065, 0.837966238755, True, 622, 429, 193, 20, 173], ['cap-5-overflow', 1063, 208, 9376, 8.820319849483, 104, 32, 9240, -0.486359360301, 0.947740826847, True, 739, 545, 194, 23, 171], ['first-half', 531, 141, 5082, 9.570621468927, 104, 32, 4946, 0.263942259143, 1.028360519708, True, 429, 363, 66, 6, 60], ['second-half', 532, 138, 4860, 9.135338345865, 104, 32, 4724, -0.171340863919, 0.981589473532, True, 423, 359, 64, 15, 49], ['even-positions', 532, 168, 5236, 9.842105263158, 104, 32, 5100, 0.535426053374, 1.057531375188, True, 476, 433, 43, 9, 34], ['odd-positions', 531, 170, 4846, 9.126177024482, 104, 32, 4710, -0.180502185302, 0.980605092189, True, 434, 379, 55, 16, 39]], [['N-half', 18.613358419567, 9.306679209784, 2.0], ['N-double', 4.653339604892, -4.653339604892, 0.5], ['V=V1-literal-width', 8515.0, -1378.0, 0.860709592641], ['V=V-V1-literal-width', 9893.0, 0.0, 1.0]]], [['drop-one-hapax-type', 1062, 206, 9883, 9.306026365348, 104, 32, 9747, -0.000652844435, 0.999929852054, True, 834, 688, 146, 16, 130], ['duplicate-hapax-occurrences', 1101, 207, 10273, 9.330608537693, 104, 32, 10137, 0.023929327909, 1.00257119939, True, 873, 727, 146, 16, 130]], [7.872060206961, 7.774223894638, 7.872060206961, 7.962370649106, 10.428033866416, 7.504233301976, 7.712135465663, 7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -2.389137435367, -2.029730865754, -2.236899029507, -2.033237045615, -2.073623696867, -2.179234584868, -2.090877624568, -2.376307820813, -2.027556910154, -2.308858771431, -2.125790960789, -2.205809776692, -2.302728848321, -2.032881964844, -2.039443814208, -2.048837979098, -2.007974469695, -2.00255428185, -1.998646837769, -2.001001451145, -2.684027828677, 0.743287870838, 0.781906003205, 0.759645843691, 0.781529265189, 0.777189731146, 0.765841871655, 0.775335801585, 0.744666409226, 0.782139594108, 0.751913790151, 0.771584373666, 0.76298637495, 0.752572448624, 0.781567418515, 0.780862349691, 0.77985294938, 0.784243721693, 0.784826119316, 0.785245973057, 0.784992970528, 0.71160198303, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -58.153756106192, -49.405476629752, -54.448136248041, -49.490820204163, -50.473867655546, -53.044531750483, -50.893843789414, -57.841471737505, -49.352560593238, -56.199701151494, -51.743665825364, -53.691395845007, -56.050493304238, -49.48217721852, -49.641898539635, -49.870560970576, -48.875906362502, -48.743974110583, -48.648863403785, -48.70617681321, -65.331653767816, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -408.221002563014, -409.1246610996, -388.306750446363, -390.265393592914, -404.986918080503, -418.596856221551, -397.557942942105, -265.855252906893, -380.037832654062, -398.271002563014, -398.271002563014, -603.710890232261, -626.922026156451, -633.076270672139, 0.355377080411, 0.353950110705, 0.38682373127, 0.383730832434, 0.360484032205, 0.338992541065, 0.372215147491, 0.580187231326, 0.399881202335, 0.371089153062, 0.371089153062, 0.046678455529, 0.010025686287, 0.00030750167], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.038410997675, 0.038410997675, 10.0, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.079753360962, 0.118164358637, 9.8625, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.080268876984, 0.198433235621, 9.803703703704, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.087388389097, 0.285821624718, 9.397101449275, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.083099161023, 0.368920785741, 9.671764705882, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.043178678527, 0.412099464268, 8.899305555556, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115736716197, 0.527836180464, 9.087169312169, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.035968192998, 0.563804373463, 8.895833333333, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.058297112436, 0.622101485899, 9.154497354497, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.023208329122, 0.645309815021, 7.653333333333, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.340943091074, 0.986252906095, 8.876184210526, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 16, 10, 138.433333333333, 0.013993059065, 7.128412745045, 0.000968120129, 1.000135829905, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.121969723319, -0.005474901597, 0.999231856312, 9.325692454632, 0.019013244849, 1.002042967682, 9764], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 5, 68.0, 0.006873546952, 7.127596063263, 0.000151438347, 1.000021247215, 9.320150659134, 0.01347144935, 1.001447503352, 9898, 7.117256636676, -0.01018798824, 0.998570597349, 9.335863377609, 0.029184167825, 1.003135830425, 9840], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 5, 84.333333333333, 0.008524545975, 7.127596063263, 0.000151438347, 1.000021247215, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117256636676, -0.01018798824, 0.998570597349, 9.324478178368, 0.017798968584, 1.001912494047, 9828], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 5, 76.166666666667, 0.007699046464, 7.127596063263, 0.000151438347, 1.000021247215, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117256636676, -0.01018798824, 0.998570597349, 9.327324478178, 0.020645268395, 1.002218328141, 9831], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 3, 45.0, 0.004548670777, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.326395458846, 0.019716249062, 1.002118505282, 9858], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 5, 61.166666666667, 0.006182822871, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.327651515152, 0.020972305368, 1.00225346817, 9850], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 31.166666666667, 0.003150375687, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.322001888574, 0.01532267879, 1.001646417422, 9872], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 4, 52.0, 0.005256241787, 7.126730070289, -0.000714554627, 0.999899746029, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117785598969, -0.009659025947, 0.998644812208, 9.299621928166, -0.007057281617, 0.999241697123, 9839], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 9, 49.833333333333, 0.005037231713, 7.127747316486, 0.00030269157, 1.000042468456, 9.290018832392, -0.016660377392, 0.998209847249, 9866, 7.117563894973, -0.009880729943, 0.99861370653, 9.389363722697, 0.082684512913, 1.008884427093, 9887], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 22, 17, 196.733333333333, 0.019886114761, 7.128857367141, 0.001412742225, 1.000198211603, 9.299435028249, -0.007244181535, 0.999221614781, 9876, 7.129669742183, 0.002225117267, 1.000312190046, 9.320845341018, 0.014166131235, 1.00152214672, 9703], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 15, 9, 131.5, 0.013292226827, 7.12832211318, 0.000877488264, 1.000123114007, 9.308851224105, 0.002172014322, 1.000233382313, 9886, 7.120974321339, -0.006470303577, 0.999092198689, 9.30820610687, 0.001526897087, 1.000164064652, 9755], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 1, 112.5, 0.011371676943, 7.128007058734, 0.000562433818, 1.000078911005, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118584036956, -0.00886058796, 0.998756835244, 9.314938154139, 0.008258944355, 1.000887421192, 9790], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 30.5, 0.003082987971, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.318867924528, 0.012188714745, 1.001309673888, 9878], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.304347826087, -0.002331383697, 0.999749493493, 9844], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 1, 80.5, 0.008137066613, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117103515081, -0.010341109835, 0.99854911397, 9.327014218009, 0.020335008226, 1.002184990776, 9840], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.322033898305, 0.015354688521, 1.001649856858, 9900, 7.117785598969, -0.009659025947, 0.998644812208, 9.305293005671, -0.001386204113, 0.999851052767, 9845], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 62.0, 0.006267057515, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.325757575758, 0.019078365974, 1.002049964928, 9848], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 11, 5, 129.333333333333, 0.013073216753, 7.12812039595, 0.000675771034, 1.000094812527, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.119274698795, -0.008169926121, 0.998853736991, 9.277142857143, -0.029536352641, 0.996826327418, 9741], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 11, 107.983333333333, 0.010915125173, 7.128224996935, 0.000780372019, 1.000109488331, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.120073884529, -0.007370740387, 0.998965864938, 9.34795042898, 0.041271219196, 1.004434580613, 9806], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 60.5, 0.006115435156, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.293282876064, -0.013396333719, 0.998560567801, 9823], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 30.5, 0.003082987971, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.303773584906, -0.002905624878, 0.999687791444, 9862], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 5, 125.233333333333, 0.012658782304, 7.128224996935, 0.000780372019, 1.000109488331, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.120073884529, -0.007370740387, 0.998965864938, 9.283126787417, -0.023552422367, 0.997469299002, 9738], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.318224740321, 0.011545530537, 1.00124056393, 9868], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 50.5, 0.005104619428, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.310018903592, 0.003339693808, 1.000358849138, 9850], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 66.0, 0.006671383807, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.295454545455, -0.011224664329, 0.998793913051, 9816], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 66.0, 0.006671383807, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.295454545455, -0.011224664329, 0.998793913051, 9816], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.28895184136, -0.017727368424, 0.99809519937, 9837], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 24.6, 0.002486606692, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.31320754717, 0.006528337386, 1.000701467971, 9872], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 65.166666666667, 0.006587149163, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.30303030303, -0.003648906753, 0.999607926021, 9824], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 62.0, 0.006267057515, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.319128787879, 0.012449578095, 1.00133770358, 9841], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 4, 50.2, 0.005074294956, 7.127231076857, -0.000213548059, 0.999970038623, 9.334274952919, 0.027595743135, 1.00296515465, 9913, 7.117123199541, -0.010321425375, 0.998551875754, 9.338068181818, 0.031388972035, 1.003372736002, 9861], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 5, 47.5, 0.004801374709, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.285310734463, -0.02136847532, 0.997703963483, 9861, 7.117103515081, -0.010341109835, 0.99854911397, 9.34691943128, 0.040240221496, 1.004323800207, 9861], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 30.1, 0.003042555342, 7.126386823606, -0.00105780131, 0.999851587579, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.118506160317, -0.008938464599, 0.998745908938, 9.316336166195, 0.009656956411, 1.001037637184, 9866], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 34.666666666667, 0.003504161191, 7.126386823606, -0.00105780131, 0.999851587579, 9.306967984934, 0.00028877515, 1.000031028807, 9884, 7.118506160317, -0.008938464599, 0.998745908938, 9.322001888574, 0.01532267879, 1.001646417422, 9872], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.275894538606, -0.030784671177, 0.996692195951, 9851, 7.118506160317, -0.008938464599, 0.998745908938, 9.273843248347, -0.032835961436, 0.996471785403, 9821], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 10, 118.416666666667, 0.011969742916, 7.128224996935, 0.000780372019, 1.000109488331, 9.304143126177, -0.002536083607, 0.999727498547, 9881, 7.120073884529, -0.007370740387, 0.998965864938, 9.32316491897, 0.016485709187, 1.001771384703, 9780], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.304060434372, -0.002618775412, 0.999718613336, 9853], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 70.0, 0.007075710098, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.293560606061, -0.013118603723, 0.998590409809, 9814], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 22.0, 0.002223794602, 7.125925218149, -0.001519406767, 0.99978682307, 9.299435028249, -0.007244181535, 0.999221614781, 9876, 7.119570541639, -0.007874083276, 0.998895244552, 9.283018867925, -0.023660341859, 0.997457703083, 9840], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.289896128423, -0.016783081361, 0.998196662743, 9838], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.321092278719, 0.014413068936, 1.001548680105, 9899, 7.118506160317, -0.008938464599, 0.998745908938, 9.319169027384, 0.012489817601, 1.001342027303, 9869], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 20, 7, 157.0, 0.015869806934, 7.128724701803, 0.001280076887, 1.000179598293, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.126800514539, -0.000644110377, 0.99990962955, 9.329817833174, 0.02313862339, 1.002486238417, 9731], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 80.0, 0.008086525826, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117103515081, -0.010341109835, 0.99854911397, 9.302369668246, -0.004309541537, 0.999536941003, 9814], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 30.5, 0.003082987971, 7.125925218149, -0.001519406767, 0.99978682307, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.119570541639, -0.007874083276, 0.998895244552, 9.303773584906, -0.002905624878, 0.999687791444, 9862], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 6, 83.666666666667, 0.00845715826, 7.127747316486, 0.00030269157, 1.000042468456, 9.285310734463, -0.02136847532, 0.997703963483, 9861, 7.117563894973, -0.009880729943, 0.99861370653, 9.31339031339, 0.006711103607, 1.000721106149, 9807], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 3, 25.333333333333, 0.002560733178, 7.126386823606, -0.00105780131, 0.999851587579, 9.293785310734, -0.012893899049, 0.998614554262, 9870, 7.118506160317, -0.008938464599, 0.998745908938, 9.312559017941, 0.005879808158, 1.000631783693, 9862], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 9, 9, 90.366666666667, 0.009134404798, 7.12812039595, 0.000675771034, 1.000094812527, 9.328625235405, 0.021946025621, 1.002358094131, 9907, 7.119274698795, -0.008169926121, 0.998853736991, 9.340952380952, 0.034273171169, 1.003682642369, 9808], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 29, 8, 266.833333333333, 0.026971933017, 7.129240306227, 0.001795681311, 1.000251939006, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.141710869809, 0.014266244893, 1.002001593228, 9.321083172147, 0.014403962363, 1.001547701606, 9638], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 47.333333333333, 0.004784527781, 7.126730070289, -0.000714554627, 0.999899746029, 9.275894538606, -0.030784671177, 0.996692195951, 9851, 7.117785598969, -0.009659025947, 0.998644812208, 9.261814744802, -0.044864464982, 0.995179326162, 9799], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.311676082863, 0.004996873079, 1.000536912573, 9889, 7.117785598969, -0.009659025947, 0.998644812208, 9.310018903592, 0.003339693808, 1.000358849138, 9850], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 2, 61.0, 0.006165975943, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.285714285714, -0.020964924069, 0.997747324948, 9815], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 50.5, 0.005104619428, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.317580340265, 0.010901130481, 1.00117132333, 9858], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 34.666666666667, 0.003504161191, 7.126386823606, -0.00105780131, 0.999851587579, 9.299435028249, -0.007244181535, 0.999221614781, 9876, 7.118506160317, -0.008938464599, 0.998745908938, 9.275731822474, -0.03094738731, 0.996674712149, 9823], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 4, 92.0, 0.0092995047, 7.127596063263, 0.000151438347, 1.000021247215, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117256636676, -0.01018798824, 0.998570597349, 9.307400379507, 0.000721169723, 1.000077489479, 9810], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 35.5, 0.003588395835, 7.126386823606, -0.00105780131, 0.999851587579, 9.321092278719, 0.014413068936, 1.001548680105, 9899, 7.118506160317, -0.008938464599, 0.998745908938, 9.313503305005, 0.006824095221, 1.000733247066, 9863], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 4, 77.0, 0.007783281108, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117103515081, -0.010341109835, 0.99854911397, 9.292890995261, -0.013788214523, 0.998518460322, 9804], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 4, 110.833333333333, 0.011203207655, 7.128007058734, 0.000562433818, 1.000078911005, 9.298493408663, -0.008185801121, 0.999120438028, 9875, 7.118584036956, -0.00886058796, 0.998756835244, 9.32159847764, 0.014919267857, 1.001603071033, 9797], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 4, 48.583333333333, 0.004910879747, 7.127231076857, -0.000213548059, 0.999970038623, 9.31450094162, 0.007821731836, 1.000840442832, 9892, 7.117123199541, -0.010321425375, 0.998551875754, 9.339015151515, 0.032335941732, 1.003474487624, 9862], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 4, 37.666666666667, 0.00380740591, 7.126730070289, -0.000714554627, 0.999899746029, 9.31450094162, 0.007821731836, 1.000840442832, 9892, 7.117785598969, -0.009659025947, 0.998644812208, 9.333648393195, 0.026969183411, 1.002897830988, 9875], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 60.5, 0.006115435156, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.286660359508, -0.020018850276, 0.997848980305, 9816], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 70.5, 0.007126250884, 7.127231076857, -0.000213548059, 0.999970038623, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117123199541, -0.010321425375, 0.998551875754, 9.272727272727, -0.033951937056, 0.996351874144, 9792], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 72.0, 0.007277873244, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.298295454545, -0.008383755238, 0.999099167915, 9819], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.33615819209, 0.029478982307, 1.003167508156, 9915, 7.119570541639, -0.007874083276, 0.998895244552, 9.334905660377, 0.028226450594, 1.003032923985, 9895], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 3, 55.166666666667, 0.005576333434, 7.127003605181, -0.000441019735, 0.999938123723, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117339793097, -0.010104831819, 0.998582264423, 9.318826868496, 0.012147658712, 1.001305262429, 9850], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 2, 44.666666666667, 0.00451497692, 7.126730070289, -0.000714554627, 0.999899746029, 9.306967984934, 0.00028877515, 1.000031028807, 9884, 7.117785598969, -0.009659025947, 0.998644812208, 9.306238185255, -0.000441024528, 0.999952612041, 9846], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 76.9, 0.007773172951, 7.127596063263, 0.000151438347, 1.000021247215, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117256636676, -0.01018798824, 0.998570597349, 9.318785578748, 0.012106368964, 1.001300825858, 9822], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 9, 69.833333333333, 0.007058863169, 7.128007058734, 0.000562433818, 1.000078911005, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118584036956, -0.00886058796, 0.998756835244, 9.388201712655, 0.081522502871, 1.008759569448, 9867], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 19, 13, 167.266666666667, 0.016907577749, 7.12865317034, 0.001208545425, 1.000169562233, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.125474049226, -0.001970575689, 0.999723522834, 9.301724137931, -0.004955071853, 0.999467578957, 9711], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 2, 51.0, 0.005155160214, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.302457466919, -0.004221742865, 0.999546374945, 9842], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 25.5, 0.002577580107, 7.125925218149, -0.001519406767, 0.99978682307, 9.324858757062, 0.018179547279, 1.001953387118, 9903, 7.119570541639, -0.007874083276, 0.998895244552, 9.308490566038, 0.001811356254, 1.000194629708, 9867], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.118506160317, -0.008938464599, 0.998745908938, 9.303116147309, -0.003563062475, 0.999617149964, 9852], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.303402646503, -0.003276563281, 0.999647934219, 9843], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 34, 13, 342.0, 0.034569897908, 7.129499871151, 0.002055246235, 1.000288356675, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.154141406987, 0.026696782071, 1.003745631636, 9.301556420233, -0.00512278955, 0.999449557739, 9562], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 3, 37.433333333333, 0.00378382021, 7.126730070289, -0.000714554627, 0.999899746029, 9.310734463277, 0.004055253493, 1.00043573582, 9888, 7.117785598969, -0.009659025947, 0.998644812208, 9.326086956522, 0.019407746738, 1.002085356796, 9867], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 64.6, 0.006529869605, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.311553030303, 0.004873820519, 1.000523690611, 9833], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.305660377358, -0.001018832425, 0.999890526749, 9864], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 10, 5, 106.166666666667, 0.010731493649, 7.127883390799, 0.000438765883, 1.000061560055, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118010407565, -0.009434217351, 0.998676353469, 9.284220532319, -0.022458677464, 0.997586821576, 9767], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 72.0, 0.007277873244, 7.127231076857, -0.000213548059, 0.999970038623, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117123199541, -0.010321425375, 0.998551875754, 9.300189393939, -0.006489815844, 0.999302671157, 9821], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 4, 70.833333333333, 0.007159944742, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117103515081, -0.010341109835, 0.99854911397, 9.323222748815, 0.016543539032, 1.001777598503, 9836], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 58.5, 0.005913272011, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.328598484848, 0.021919275065, 1.002355219791, 9851], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 58.933333333333, 0.005957074025, 7.127231076857, -0.000213548059, 0.999970038623, 9.306967984934, 0.00028877515, 1.000031028807, 9884, 7.117123199541, -0.010321425375, 0.998551875754, 9.320075757576, 0.013396547792, 1.001439455201, 9842], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 87.833333333333, 0.00887833148, 7.127596063263, 0.000151438347, 1.000021247215, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117256636676, -0.01018798824, 0.998570597349, 9.298861480076, -0.007817729708, 0.999159987195, 9801], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.28895184136, -0.017727368424, 0.99809519937, 9837], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 50.5, 0.005104619428, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.278827977316, -0.027851232468, 0.997007393095, 9817], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 50.5, 0.005104619428, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.318525519849, 0.011846310065, 1.001272882604, 9859], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117785598969, -0.009659025947, 0.998644812208, 9.333648393195, 0.026969183411, 1.002897830988, 9875], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.306967984934, 0.00028877515, 1.000031028807, 9884, 7.118506160317, -0.008938464599, 0.998745908938, 9.28895184136, -0.017727368424, 0.99809519937, 9837], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.304060434372, -0.002618775412, 0.999718613336, 9853], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 5, 133.0, 0.013443849186, 7.128224996935, 0.000780372019, 1.000109488331, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.120073884529, -0.007370740387, 0.998965864938, 9.297426120114, -0.009253089669, 0.999005758181, 9753], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.304060434372, -0.002618775412, 0.999718613336, 9853], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, 4, 114.0, 0.011523299303, 7.128224996935, 0.000780372019, 1.000109488331, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.120073884529, -0.007370740387, 0.998965864938, 9.364156339371, 0.057477129587, 1.006175901016, 9823], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306967984934, 0.00028877515, 1.000031028807, 9884, 7.118506160317, -0.008938464599, 0.998745908938, 9.305949008499, -0.000730201285, 0.999921540082, 9855], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.117785598969, -0.009659025947, 0.998644812208, 9.288279773157, -0.018399436627, 0.998022985835, 9827], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 60.5, 0.006115435156, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.286660359508, -0.020018850276, 0.997848980305, 9816], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005054078641, 7.126730070289, -0.000714554627, 0.999899746029, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.117785598969, -0.009659025947, 0.998644812208, 9.288279773157, -0.018399436627, 0.998022985835, 9827], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.118506160317, -0.008938464599, 0.998745908938, 9.288007554297, -0.018671655487, 0.997993735997, 9836], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.290960451977, -0.015718757806, 0.998311024002, 9867, 7.118506160317, -0.008938464599, 0.998745908938, 9.289896128423, -0.016783081361, 0.998196662743, 9838], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 25, 6, 236.416666666667, 0.02389736851, 7.129089192184, 0.001644567268, 1.000230737291, 9.299435028249, -0.007244181535, 0.999221614781, 9876, 7.136196183528, 0.008751558613, 1.00122786764, 9.31243972999, 0.005760520207, 1.000618966237, 9657], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 6, 67.1, 0.006782573537, 7.127231076857, -0.000213548059, 0.999970038623, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117123199541, -0.010321425375, 0.998551875754, 9.29071969697, -0.015959512814, 0.998285154946, 9811], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 3, 62.4, 0.006307490145, 7.127231076857, -0.000213548059, 0.999970038623, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117123199541, -0.010321425375, 0.998551875754, 9.300189393939, -0.006489815844, 0.999302671157, 9821], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 24, 11, 234.166666666667, 0.023669934971, 7.128978219586, 0.00153359467, 1.000215167532, 9.323917137476, 0.017237927693, 1.001852210365, 9902, 7.132808162422, 0.005363537506, 1.000752519001, 9.28103946102, -0.025639748763, 0.997245016382, 9643], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, 4, 96.1, 0.009713939149, 7.127747316486, 0.00030269157, 1.000042468456, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117563894973, -0.009880729943, 0.99861370653, 9.291547958215, -0.015131251569, 0.998374151378, 9784], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 60.5, 0.006115435156, 7.127003605181, -0.000441019735, 0.999938123723, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117339793097, -0.010104831819, 0.998582264423, 9.286660359508, -0.020018850276, 0.997848980305, 9816], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 31, 23, 284.933333333333, 0.028801509485, 7.129332450024, 0.001887825108, 1.000264867033, 9.323917137476, 0.017237927693, 1.001852210365, 9902, 7.145656044028, 0.018211419112, 1.002555111975, 9.320736434109, 0.014057224325, 1.001510444704, 9619], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 30.5, 0.003082987971, 7.125925218149, -0.001519406767, 0.99978682307, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.119570541639, -0.007874083276, 0.998895244552, 9.304716981132, -0.001962228652, 0.999789159097, 9863], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 30.1, 0.003042555342, 7.126386823606, -0.00105780131, 0.999851587579, 9.323917137476, 0.017237927693, 1.001852210365, 9902, 7.118506160317, -0.008938464599, 0.998745908938, 9.322946175637, 0.016266965854, 1.001747880795, 9873], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 5, 24.0, 0.002425957748, 7.127003605181, -0.000441019735, 0.999938123723, 9.333333333333, 0.02665412355, 1.002863977897, 9912, 7.117339793097, -0.010104831819, 0.998582264423, 9.330179754021, 0.023500544237, 1.002525126708, 9862], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003032447185, 7.125925218149, -0.001519406767, 0.99978682307, 9.321092278719, 0.014413068936, 1.001548680105, 9899, 7.119570541639, -0.007874083276, 0.998895244552, 9.319811320755, 0.013132110971, 1.001411041541, 9879], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 40.5, 0.0040938037, 7.126386823606, -0.00105780131, 0.999851587579, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.118506160317, -0.008938464599, 0.998745908938, 9.303116147309, -0.003563062475, 0.999617149964, 9852], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 67.833333333333, 0.006856700024, 7.127231076857, -0.000213548059, 0.999970038623, 9.305084745763, -0.001594464021, 0.9998286753, 9882, 7.117123199541, -0.010321425375, 0.998551875754, 9.309659090909, 0.002979881125, 1.000320187368, 9831], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 3, 91.5, 0.009248963914, 7.127596063263, 0.000151438347, 1.000021247215, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.117256636676, -0.01018798824, 0.998570597349, 9.261859582543, -0.044819627241, 0.995184143965, 9762], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004043262913, 7.126386823606, -0.00105780131, 0.999851587579, 9.306026365348, -0.000652844435, 0.999929852054, 9883, 7.118506160317, -0.008938464599, 0.998745908938, 9.305004721435, -0.001674488348, 0.999820076709, 9854]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.0028264711, -0.001018832425, -0.044864464982, 0.082684512913], [-0.000499557526, -0.000652844435, -0.030784671177, 0.029478982307]])
        self.assertEqual(self.bands, [[], ['c', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'closure_warn_rows', 'dict', 'entry', 'exc', 'fieldnames', 'isinstance', 'join', 'key', 'lines', 'max_saturation_pct', 'missed', 'result', 'saturated', 'saturated_rows', 'saturation_pct', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'thresholds', 'times', 'torque_cap', 'verified'], ['DEFAULT_BURST_ROWS', 'TORQUE_COLUMNS', '_runs', '_write_fixture', 'beside_script', 'bool', 'burst', 'clean', 'cubes', 'encoding', 'events', 'failed', 'final', 'frozen', 'frozen_rows', 'missed_pick', 'missing', 'ok', 'part', 'path', 'payload', 'pose', 'previous', 'print', 'r', 'reader', 'results', 'rows', 'saturation_runs', 'seed', 'seeds', 'self_test', 'stale', 'taus', 'triage_seed', 'v', 'warn_only'], ['append', 'args', 'closure_breach_rows', 'column', 'deltas', 'get', 'help', 'isolated', 'len', 'lengths', 'positive', 'raw', 'str', 'value'], ['DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', '_parse_finite', 'add_argument', 'anomalies', 'bad', 'breach', 'burst_rows', 'check', 'closure_breach_episodes', 'closure_max_mm', 'current', 'd', 'default', 'detail', 'directory', 'final_outside_box', 'float', 'i', 'int', 'json', 'list', 'main', 'max', 'missing_events', 'name', 'outcome', 'parser', 'range', 'results_dir', 'row', 'row_number', 'saturation_bursts', 'saturation_max_run', 'self', 'triage', 'tuple', 'type', 'unsorted'], []])
        self.assertEqual(self.band_counts, [0, 30, 37, 14, 48, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 34, 13, -0.00512278955, -0.015718757806], ['triage', 31, 5.099729571144, 31, 23, 0.014057224325, 0.017237927693], ['int', 29, 5.195944886404, 29, 8, 0.014403962363, -0.001594464021], ['str', 26, 5.35348616339, 25, 6, 0.005760520207, -0.007244181535], ['thresholds', 24, 5.46896338081, 24, 11, -0.025639748763, 0.017237927693], ['anomalies', 22, 5.594494262894, 22, 17, 0.014166131235, -0.007244181535], ['float', 20, 5.731997786644, 20, 7, 0.02313862339, -0.000652844435], ['path', 19, 5.805998368088, 19, 13, -0.004955071853, -0.001594464021], ['DataError', 16, 6.053925881531, 16, 10, 0.019013244849, -0.000652844435], ['append', 15, 6.147035285923, 15, 9, 0.001526897087, 0.002172014322]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 3, 0, -0.001962228652, -0.000652844435], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 0, 0.013132110971, -0.000652844435], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 3, 0, 0.013132110971, -0.000652844435], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 3, 0, 0.013132110971, -0.000652844435], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 3, 0, 0.013132110971, -0.000652844435], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 3, 0, 0.013132110971, -0.000652844435], ['TORQUE_COLUMNS', 3, 8.46896338081, 3, 0, -0.001962228652, -0.000652844435], ['_runs', 3, 8.46896338081, 3, 0, -0.001962228652, -0.000652844435], ['bad', 3, 8.46896338081, 3, 1, 0.012188714745, -0.000652844435], ['beside_script', 3, 8.46896338081, 3, 0, -0.001962228652, -0.000652844435]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lzma" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

