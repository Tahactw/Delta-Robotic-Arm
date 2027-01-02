"""Identifier-elias parity for hw_interface_check.py (Issue #6769, static, no sim).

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
Primary ranks r_i: distinct identifiers sorted frequency desc,
identifier asc, 1-based (r=1 most frequent). Codewords for n>=1:
Elias gamma: floor(log2 n) zeros then n in floor(log2 n)+1 bits,
length 2*floor(log2 n)+1. Elias delta: gamma(floor(log2 n)+1)
then low floor(log2 n) bits of n, length
floor(log2 n)+2*floor(log2(floor(log2 n)+1))+1. Elias omega:
recursive groups (binary of n, then binary of bitlen-1, ... until
1) in reverse group order plus terminating 0; omega(1)="0".
Fibonacci: Zeckendorf with F2=1,F3=2, bits F2-first (reversed)
plus terminating 1. Unary: n-1 zeros then 1, length n.
Primary B_elias=sum over occurrences of delta length of r(x_t);
also B_gamma,B_omega,B_fib,B_unary totals and bits/token.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_elias,
B_elias/N,B_gamma,B_gamma/N,B_omega,B_omega/N,B_fib,B_fib/N,
B_unary,B_unary/N,redundancy B_elias/N-H_bits,ratio,efficiency
H_bits/(B_elias/N),pairwise,best_of_five,length_dist,delta len
stats unweighted,delta len stats f-weighted,prefix_share,top10,
bottom10,first10,last10,prefix,decode,rank_bands,smallest_rank,
geom,comparisons].
pairwise rows [kind_i,kind_j,bits/token diff i-j,total ratio i/j]
for delta,gamma,omega,fib,unary i<j; best_of_five smallest total
(tie order as listed). length_dist rows [delta length,type count,
type share,token count,token share]. Len stats [mean,median
type-7 unweighted / cumulative-token f-weighted,pop std,min,max].
prefix_share [gamma unary-prefix bits (floor(log2 r)+1 per token),
share of B_gamma,gamma suffix bits,share,delta prefix bits
(gamma(floor(log2 r)+1) length),share of B_elias,delta suffix
bits,share], token-weighted.
top10/bottom10 rows [id,f_i,p_i,rank,gamma cw,len,delta cw,len,
omega cw,len,fib cw,len,unary cw,len,total delta bits,share]
top f desc id asc, bottom f asc id asc. first10/last10 rows
[position 1-based,token,f_i,rank,delta cw,delta len].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,sum first-k delta lengths,per token,successive
diff/ratio of sum,of per-token] (first 0.0). decode rows
[[delta_ok,consumed],[gamma_ok,consumed],[omega_ok,consumed]]:
concatenated codewords prefix-decoded to ranks then identifiers,
decoded sequence equals original, consumed == total, no trailing
bits, pinned True.
rank_bands rows [lo,hi or None,type count,type share,token
count,token share,delta bits,delta share,mean f_i] for rank
bands [1],[2,3],[4,7],[8,15],[16,31],[32,63],[64,127],[128,inf).
smallest_rank rows [delta length,smallest rank reaching it].
geom [token-weighted mean rank,type mean rank,implied geometric
p=1/mean token rank].
comparisons [[label,total,B_elias-total,B_elias/total,
total-B_elias]] vs package-merge L=10 total, Golomb m* total
(m 1..64, 0-based ranks f desc id asc), Huffman total (heap
(weight,height,min-identifier,creation-seq), V==1 length 1),
Shannon-length sum f_i*ceil(-log2 p_i) (0 if p_i==1), fixed
N*ceil(log2 V) (0 if V<=1), 8N, arithmetic L_ideal=N*H_bits,
terminated +2, tANS (L=4096), rANS (M=4096), DMC
(alpha0=0.5,T=4,beta=0.5), Re-Pair grammar, CTW (D=2 KT
alpha=0.5), PPM (K=2 PPM-C), BWT-MTF, LZ78 as previously pinned.
variants rows [label,N',V',B_delta,B_delta/N',B_gamma/N',
B_omega/N',decode delta,gamma,omega,B_delta/N' delta vs primary,
ratio] (ranks rebuilt on transformed sequence/order):
rank identifier asc only; frequency asc id asc; 0-based rank
coded r+1 (primary) vs r+2; first-occurrence order; reversed
(total invariant, prefix differs); hapax-merged; hapax-removed;
dis-merged (f_i<2 merged); cap k=2,5,10 overflow symbol.
N/V rows: B_elias denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [package-merge L=10 bits/token,Golomb bits/token,m*,
tANS bits/token,E,rANS bits/token,E,DMC bits/token,states,
Re-Pair B_rep/N,G/N,CTW D=2 bits/token,PPM K=2 PPM-C
bits/token,escapes/token,BWT-MTF bits/token,R/M,LZ78
bits/token,normalized complexity,Huffman L_huff,redundancy
L_huff-H_bits,Shannon expected sum p_i*ceil(-log2 p_i),fixed
bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive arithmetic
bits/token alpha=0.5 (known alphabet V, counts start alpha,
update after token),simple-good-turing H_sgt,H_full,
stupid-backoff H_sb K0=5 alpha0=0.4,Katz H_katz K0=5 d0=0.75,
Jelinek-Mercer lambda0=0.1,Kneser-Ney D=0.75,modified H_mkn,
Witten-Bell H_wb,H_full_wb,Perks a0=1/V,Laplace a0=1,Jeffreys
a0=1/2,Wolpert-Wolf beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,NSB alpha grid
10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,Grassberger,
Hausser-Strimmer,Chao-Shen,jackknife entropy,Renyi-2,Basharin
sd_b,Var_b,Simpson S2,Gini-Simpson,Berger-Parker,richness Chao1,
Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin
S_10(1.0),Margalef,Menhinick,TTR] (formulas as previously
defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_elias/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_elias/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,elias delta bits share (sum
f_i*delta_len(r_i) over f_i==k / B_elias),cum,mean delta
length/token in class,mean delta length in class (type mean)]
cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,delta len,delta codeword,total delta bits,share
B_elias,loo H_bits,delta,ratio,B_elias/N',delta,ratio,B' loo,
lot H_bits,delta,ratio,B_elias/N',delta,ratio,B' lot,rank]
loo=remove first occurrence ranks rebuilt, lot=exclude all
occurrences rebuilt.
Agg count+mean/median/min/max lot B_elias/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,rank,
delta len,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-elias anchors in repo Markdown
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
    comparators=([r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        db=sum(freq[x]*lenmap[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(lenmap[x] for x in vs),v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(freq[x]*lenmap[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(lenmap[x] for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=elias_full(tokens)
        return Hb,vm["bpt"],vm["B"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        tot=f*lenmap[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,L1=seq_quantities(loo_tokens)
        Hb2,bpt2,L2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       lenmap[v],cwmap[v],tot,r(div(tot,B_pm)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),L1,
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),L2,rankmap[v]])
    agg=[len(per_id),agg4([p[21] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[21]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[21]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[21]<0),
           sorted(p[0] for p in per_id if 0<=p[21]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[21]<0.1),
           sorted(p[0] for p in per_id if p[21]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[23],p[6],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[23],p[6],p[21],p[14]]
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


class TestHwInterfaceCheckIdentElias(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 1433, 7.165, 1410, 7.05, 1582, 7.91, 1250, 6.25, 3550, 17.75, 1.717986839539, 1.315399795985, 0.760225144516, [['delta', 'gamma', 0.115, 1.016312056738], ['delta', 'omega', -0.745, 0.905815423515], ['delta', 'fib', 0.915, 1.1464], ['delta', 'unary', -10.585, 0.403661971831], ['gamma', 'omega', -0.86, 0.891276864728], ['gamma', 'fib', 0.8, 1.128], ['gamma', 'unary', -10.7, 0.397183098592], ['omega', 'fib', 1.66, 1.2656], ['omega', 'unary', -9.84, 0.445633802817], ['fib', 'unary', -11.5, 0.352112676056]], 'fib', [[1, 1, 0.016949152542, 16, 0.08], [4, 2, 0.033898305085, 24, 0.12], [5, 4, 0.067796610169, 30, 0.15], [8, 8, 0.135593220339, 39, 0.195], [9, 16, 0.271186440678, 51, 0.255], [10, 28, 0.474576271186, 40, 0.2]], [8.762711864407, 9.0, 1.889659489108, 1, 10], [7.165, 8.0, 2.747321422768, 1, 10], [805, 0.570921985816, 605, 0.429078014184, 828, 0.577808792742, 605, 0.422191207258], [['get', 16, 0.08, 1, '1', 1, '1', 1, '0', 1, '11', 2, '1', 1, 16, 0.011165387299], ['errors', 15, 0.075, 2, '010', 3, '0100', 4, '100', 3, '011', 3, '01', 2, 60, 0.041870202373], ['append', 9, 0.045, 3, '011', 3, '0101', 4, '110', 3, '0011', 4, '001', 3, 36, 0.025122121424], ['key', 8, 0.04, 4, '00100', 5, '01100', 5, '101000', 6, '1011', 4, '0001', 4, 40, 0.027913468248], ['path', 8, 0.04, 5, '00101', 5, '01101', 5, '101010', 6, '00011', 5, '00001', 5, 40, 0.027913468248], ['limits', 7, 0.035, 6, '00110', 5, '01110', 5, '101100', 6, '10011', 5, '000001', 6, 35, 0.024424284717], ['v', 7, 0.035, 7, '00111', 5, '01111', 5, '101110', 6, '01011', 5, '0000001', 7, 35, 0.024424284717], ['contract', 6, 0.03, 8, '0001000', 7, '00100000', 8, '1110000', 7, '000011', 6, '00000001', 8, 48, 0.033496161898], ['parent', 6, 0.03, 9, '0001001', 7, '00100001', 8, '1110010', 7, '100011', 6, '000000001', 9, 48, 0.033496161898], ['want', 6, 0.03, 10, '0001010', 7, '00100010', 8, '1110100', 7, '010011', 6, '0000000001', 10, 48, 0.033496161898]], [['__name__', 1, 0.005, 44, '00000101100', 11, '0011001100', 10, '101011011000', 12, '010010011', 9, '00000000000000000000000000000000000000000001', 44, 10, 0.006978367062], ['count', 1, 0.005, 45, '00000101101', 11, '0011001101', 10, '101011011010', 12, '001010011', 9, '000000000000000000000000000000000000000000001', 45, 10, 0.006978367062], ['dict', 1, 0.005, 46, '00000101110', 11, '0011001110', 10, '101011011100', 12, '101010011', 9, '0000000000000000000000000000000000000000000001', 46, 10, 0.006978367062], ['dumps', 1, 0.005, 47, '00000101111', 11, '0011001111', 10, '101011011110', 12, '000001011', 9, '00000000000000000000000000000000000000000000001', 47, 10, 0.006978367062], ['ensure_ascii', 1, 0.005, 48, '00000110000', 11, '0011010000', 10, '101011100000', 12, '100001011', 9, '000000000000000000000000000000000000000000000001', 48, 10, 0.006978367062], ['enumerate', 1, 0.005, 49, '00000110001', 11, '0011010001', 10, '101011100010', 12, '010001011', 9, '0000000000000000000000000000000000000000000000001', 49, 10, 0.006978367062], ['exit', 1, 0.005, 50, '00000110010', 11, '0011010010', 10, '101011100100', 12, '001001011', 9, '00000000000000000000000000000000000000000000000001', 50, 10, 0.006978367062], ['file', 1, 0.005, 51, '00000110011', 11, '0011010011', 10, '101011100110', 12, '101001011', 9, '000000000000000000000000000000000000000000000000001', 51, 10, 0.006978367062], ['float', 1, 0.005, 52, '00000110100', 11, '0011010100', 10, '101011101000', 12, '000101011', 9, '0000000000000000000000000000000000000000000000000001', 52, 10, 0.006978367062], ['isfinite', 1, 0.005, 53, '00000110101', 11, '0011010101', 10, '101011101010', 12, '100101011', 9, '00000000000000000000000000000000000000000000000000001', 53, 10, 0.006978367062]], [[1, 'EXPECTED', 2, 30, '001011110', 9], [2, 'PID', 2, 31, '001011111', 9], [3, 'REQUIRED_SIGNALS', 2, 32, '0011000000', 10], [4, 'check', 5, 11, '00100011', 8], [5, 'contract', 6, 8, '00100000', 8], [6, 'errors', 15, 2, '0100', 4], [7, 'names', 2, 39, '0011000111', 10], [8, 'get', 16, 1, '1', 1], [9, 's', 2, 41, '0011001001', 10], [10, 's', 2, 41, '0011001001', 10]], [[191, 'errors', 15, 2, '0100', 4], [192, 'print', 4, 17, '001010001', 9], [193, 'e', 2, 34, '0011000010', 10], [194, 'print', 4, 17, '001010001', 9], [195, 'errors', 15, 2, '0100', 4], [196, 'errors', 15, 2, '0100', 4], [197, '__name__', 1, 44, '0011001100', 10], [198, 'exit', 1, 50, '0011010010', 10], [199, 'sys', 3, 29, '001011101', 9], [200, 'main', 2, 38, '0011000110', 10]], [[1, 9, 9.0, 0.0, 0.0, 0.0, 0.0], [2, 18, 9.0, 9.0, 2.0, 0.0, 1.0], [4, 36, 9.0, 18.0, 2.0, 0.0, 1.0], [8, 59, 7.375, 23.0, 1.638888888889, -1.625, 0.819444444444], [16, 126, 7.875, 67.0, 2.135593220339, 0.5, 1.067796610169], [32, 221, 6.90625, 95.0, 1.753968253968, -0.96875, 0.876984126984], [64, 384, 6.0, 163.0, 1.737556561086, -0.90625, 0.868778280543], [128, 842, 6.578125, 458.0, 2.192708333333, 0.578125, 1.096354166667], [200, 1433, 7.165, 591.0, 1.70190023753, 0.586875, 1.089216152019]], [[True, 1433], [True, 1410], [True, 1582]], [[1, 1, 1, 0.016949152542, 16, 0.08, 16, 0.011165387299, 16.0], [2, 3, 2, 0.033898305085, 24, 0.12, 96, 0.066992323796, 12.0], [4, 7, 4, 0.067796610169, 30, 0.15, 150, 0.104675505932, 7.5], [8, 15, 8, 0.135593220339, 39, 0.195, 312, 0.217725052338, 4.875], [16, 31, 16, 0.271186440678, 51, 0.255, 459, 0.320307048151, 3.1875], [32, 63, 28, 0.474576271186, 40, 0.2, 400, 0.279134682484, 1.428571428571], [64, 127, 0, 0.0, 0, 0.0, 0, 0.0, 0.0], [128, None, 0, 0.0, 0, 0.0, 0, 0.0, 0.0]], [[1, 1], [4, 2], [5, 4], [8, 8], [9, 16], [10, 32]], [17.75, 30.0, 0.056338028169], [['package-merge', 1099.0, 334.0, 1.303912647862, -334.0], ['golomb', 1113.0, 320.0, 1.287511230907, -320.0], ['huffman', 1099.0, 334.0, 1.303912647862, -334.0], ['shannon-length', 1186.0, 247.0, 1.20826306914, -247.0], ['fixed', 1200.0, 233.0, 1.194166666667, -233.0], ['bytes8', 1600.0, -167.0, 0.895625, 167.0], ['arithmetic-ideal', 1089.402632092141, 343.597367907859, 1.315399795985, -343.597367907859], ['arithmetic-terminated', 1091.402632092141, 341.597367907859, 1.312989320223, -341.597367907859], ['tans', 1101.0, 332.0, 1.301544050863, -332.0], ['rans', 1120.0, 313.0, 1.279464285714, -313.0], ['dmc', 1250.039640685896, 182.960359314104, 1.146363645887, -182.960359314104], ['repair', 1239.0, 194.0, 1.156577885391, -194.0], ['ctw', 1076.150363622628, 356.849636377372, 1.331598304884, -356.849636377372], ['ppm', 1153.608215267324, 279.391784732676, 1.242189489495, -279.391784732676], ['bwt-mtf', 1025.936659513045, 407.063340486955, 1.396772390101, -407.063340486955], ['lz78', 1426.0, 7.0, 1.004908835905, -7.0]]], [[['rank-id-asc', 200, 59, 1760, 8.8, 9.1, 10.225, True, True, True, 1.635, 1.228192602931], ['rank-freq-asc-id-asc', 200, 59, 1911, 9.555, 10.27, 11.375, True, True, True, 2.39, 1.333565945569], ['zero-based-r-plus-1', 200, 59, 1433, 7.165, 7.05, 7.91, True, True, True, 0.0, 1.0], ['zero-based-r-plus-2', 200, 59, 1517, 7.585, 7.43, 8.33, True, True, True, 0.42, 1.058618283322], ['first-occurrence', 200, 59, 1667, 8.335, 8.39, 9.335, True, True, True, 1.17, 1.163293789253], ['reversed', 200, 59, 1433, 7.165, 7.05, 7.91, True, True, True, 0.0, 1.0], ['hapax-merged', 200, 44, 1373, 6.865, 6.63, 7.45, True, True, True, -0.3, 0.958129797627], ['hapax-removed', 184, 43, 1273, 6.91847826087, 6.70652173913, 7.554347826087, True, True, True, -0.24652173913, 0.965593616311], ['dis-merged', 200, 44, 1373, 6.865, 6.63, 7.45, True, True, True, -0.3, 0.958129797627], ['cap-2-overflow', 200, 60, 990, 4.95, 5.06, 5.63, True, True, True, -2.215, 0.690858339149], ['cap-5-overflow', 200, 60, 1371, 6.855, 6.83, 7.67, True, True, True, -0.31, 0.956734124215], ['cap-10-overflow', 200, 60, 1484, 7.42, 7.32, 8.22, True, True, True, 0.255, 1.035589672017]], [['N-half', 14.33, 7.165, 2.0], ['N-double', 3.5825, -3.5825, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 60, 1443, 7.179104477612, 7.069651741294, 7.930348258706, True, True, True, 0.014104477612, 1.00196852444], ['remove-first-hapax', 199, 58, 1423, 7.150753768844, 7.030150753769, 7.889447236181, True, True, True, -0.014246231156, 0.998011691395]], [5.495, 5.565, 13, 5.505, 1089, 5.6, 136, 6.250198203429, 10, 6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -2.135514950468, -1.524006455286, -1.928214269709, -1.548855620108, -1.637146696895, -1.717986839539, -1.619502373515, -2.018662525139, -1.444226413868, -1.905113891886, -1.700271038618, -1.786719697373, -1.889622972313, -1.507131599278, -1.50879605861, -1.526662028552, -1.472787379715, -1.467388694199, -1.424817799962, -1.430225783101, -2.127586038357, 0.70195185618, 0.787298471, 0.730884261032, 0.783830339134, 0.771507788291, 0.760225144516, 0.773970359593, 0.718260638501, 0.798433159265, 0.734108319346, 0.762697691749, 0.750632282293, 0.736270345804, 0.789653649787, 0.789421345623, 0.7869278397, 0.794446981198, 0.795200461382, 0.801141967905, 0.800387190077, 0.703058473363, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -24.182808181081, -17.258018150065, -21.835312277335, -17.539412848905, -18.539230796126, -19.45467353862, -18.339424520972, -22.859558354804, -16.354580111446, -21.573721036461, -19.254057843863, -20.233012044926, -21.398300144884, -17.066925408783, -17.085773930896, -17.288090156299, -16.678007656816, -16.616872343195, -16.134794814668, -16.196035415619, -24.093020300819, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, -75.366400844792, -76.509257987649, -68.589257987649, -66.539609746443, -76.1505261654, -79.37882320504, -72.100229511359, -34.225807283424, -68.242802838558, -83.509257987649, -83.509257987649, -132.562386370219, -139.337327978649, -143.214257987649, 0.474832481879, 0.466868834384, 0.522056911523, 0.536339253094, 0.469368546439, 0.446873154261, 0.497591789391, 0.761508018623, 0.524471077368, 0.418091493478, 0.418091493478, 0.076279898391, 0.029070807469, 0.00205561651], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.111653872994, 0.111653872994, 10.0, 10.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.192602930914, 0.304256803908, 9.857142857143, 9.857142857143], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.169574319609, 0.473831123517, 9.0, 9.0], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.214933705513, 0.68876482903, 8.555555555556, 8.555555555556], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.027913468248, 0.716678297278, 8.0, 8.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.100488485694, 0.817166782973, 8.0, 8.0], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.048848569435, 0.866015352408, 5.0, 5.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.055826936497, 0.921842288904, 5.0, 5.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.025122121424, 0.946964410328, 4.0, 4.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.946964410328, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.053035589672, 1.0, 2.451612903226, 2.5]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 8, '00100100', 32, 0.022330774599, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 12], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001010101', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 21], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 4, '0101', 36, 0.025122121424, 5.451502606223, 0.004489445762, 1.000824203216, 7.180904522613, 0.015904522613, 1.002219751935, 1429, 5.426437828822, -0.020575331639, 0.996222639632, 7.146596858639, -0.018403141361, 0.99743152249, 1365, 3], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 8, '00100101', 32, 0.022330774599, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 13], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 8, '00100110', 32, 0.022330774599, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 14], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 8, '00100011', 40, 0.027913468248, 5.446881075878, -0.000132084582, 0.999975751007, 7.160804020101, -0.004195979899, 0.999414378242, 1425, 5.413694593809, -0.033318566651, 0.993883149229, 7.112820512821, -0.052179487179, 0.992717447707, 1387, 11], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001010110', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 22], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 8, '00100000', 48, 0.033496161898, 5.448340845001, 0.001327684541, 1.000243745426, 7.160804020101, -0.004195979899, 0.999414378242, 1425, 5.415073507865, -0.031939652596, 0.99413629972, 7.10824742268, -0.05675257732, 0.992079193675, 1379, 8], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 4, '0100', 60, 0.041870202373, 5.455377304777, 0.008364144317, 1.001535546926, 7.180904522613, 0.015904522613, 1.002219751935, 1429, 5.473190936578, 0.026177776117, 1.004805895515, 7.248648648649, 0.083648648649, 1.01167461949, 1341, 2], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001010111', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 23], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 1, '1', 16, 0.011165387299, 5.455860978348, 0.008847817887, 1.001624343035, 7.195979899497, 0.030979899497, 1.004323782205, 1432, 5.483515185064, 0.036502024603, 1.006701291796, 7.282608695652, 0.117608695652, 1.016414332959, 1340, 1], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 8, '00100111', 32, 0.022330774599, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 15], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 9, '001010000', 36, 0.025122121424, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 16], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011000', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 24], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011001', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 25], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011010', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 26], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5, '01100', 40, 0.027913468248, 5.450594015935, 0.003580855474, 1.000657397985, 7.175879396985, 0.010879396985, 1.001518408512, 1428, 5.421584345186, -0.025428815275, 0.995331603849, 7.130208333333, -0.034791666667, 0.995144219586, 1369, 4], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5, '01110', 35, 0.024424284717, 5.449554789324, 0.002541628863, 1.000466609642, 7.175879396985, 0.010879396985, 1.001518408512, 1428, 5.417756926344, -0.029256234117, 0.994628940071, 7.119170984456, -0.045829015544, 0.993603766149, 1374, 6], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011011', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 27], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 8, '00100001', 48, 0.033496161898, 5.448340845001, 0.001327684541, 1.000243745426, 7.160804020101, -0.004195979899, 0.999414378242, 1425, 5.415073507865, -0.031939652596, 0.99413629972, 7.10824742268, -0.05675257732, 0.992079193675, 1379, 9], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5, '01101', 40, 0.027913468248, 5.450594015935, 0.003580855474, 1.000657397985, 7.175879396985, 0.010879396985, 1.001518408512, 1428, 5.421584345186, -0.025428815275, 0.995331603849, 7.130208333333, -0.034791666667, 0.995144219586, 1369, 5], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 9, '001010001', 36, 0.025122121424, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 17], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011100', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 28], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 9, '001010010', 36, 0.025122121424, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 18], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 9, '001011101', 27, 0.018841591068, 5.442585834812, -0.004427325649, 0.99918720122, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.41589081255, -0.031122347911, 0.994286346114, 7.126903553299, -0.038096446701, 0.994682980223, 1404, 29], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5, '01111', 35, 0.024424284717, 5.449554789324, 0.002541628863, 1.000466609642, 7.175879396985, 0.010879396985, 1.001518408512, 1428, 5.417756926344, -0.029256234117, 0.994628940071, 7.119170984456, -0.045829015544, 0.993603766149, 1374, 7], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 9, '001010011', 36, 0.025122121424, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 19], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 8, '00100010', 48, 0.033496161898, 5.448340845001, 0.001327684541, 1.000243745426, 7.160804020101, -0.004195979899, 0.999414378242, 1425, 5.415073507865, -0.031939652596, 0.99413629972, 7.10824742268, -0.05675257732, 0.992079193675, 1379, 10], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 9, '001010100', 36, 0.025122121424, 5.445049277001, -0.00196388346, 0.999639456818, 7.155778894472, -0.009221105528, 0.998713034818, 1424, 5.413849610121, -0.033163550339, 0.993911608186, 7.117346938776, -0.047653061224, 0.993349188943, 1395, 20]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.033536894895, -0.045829015544, -0.05675257732, 0.117608695652], [-0.002636458153, -0.009221105528, -0.009221105528, 0.030979899497]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors'], ['get']])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 1340, 1, 0.117608695652, 0.030979899497], ['errors', 15, 3.736965594166, 1341, 4, 0.083648648649, 0.015904522613], ['append', 9, 4.473931188332, 1365, 4, -0.018403141361, 0.015904522613], ['key', 8, 4.643856189775, 1369, 5, -0.034791666667, 0.010879396985], ['path', 8, 4.643856189775, 1369, 5, -0.034791666667, 0.010879396985], ['limits', 7, 4.836501267717, 1374, 5, -0.045829015544, 0.010879396985], ['v', 7, 4.836501267717, 1374, 5, -0.045829015544, 0.010879396985], ['contract', 6, 5.058893689054, 1379, 8, -0.05675257732, -0.004195979899], ['parent', 6, 5.058893689054, 1379, 8, -0.05675257732, -0.004195979899], ['want', 6, 5.058893689054, 1379, 8, -0.05675257732, -0.004195979899]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['cols', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['freeze', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['isinstance', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['items', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['json', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['missing', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['resolve', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['sys', 3, 6.058893689054, 1404, 9, -0.038096446701, -0.009221105528], ['Path', 4, 5.643856189775, 1395, 8, -0.047653061224, -0.009221105528]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-elias" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

