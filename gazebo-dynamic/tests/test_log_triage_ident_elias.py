"""Identifier-elias parity for log_triage.py (Issue #6771, static, no sim).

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


class TestLogTriageIdentElias(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 9832, 9.249294449671, 10489, 9.8673565381, 11008, 10.355597365945, 8804, 8.282220131703, 58661, 55.184383819379, 2.121849824755, 1.297701341283, 0.770593331599, [['delta', 'gamma', -0.618062088429, 0.937362951664], ['delta', 'omega', -1.106302916275, 0.893168604651], ['delta', 'fib', 0.967074317968, 1.11676510677], ['delta', 'unary', -45.935089369708, 0.167607098413], ['gamma', 'omega', -0.488240827846, 0.95285247093], ['gamma', 'fib', 1.585136406397, 1.191390277147], ['gamma', 'unary', -45.317027281279, 0.178807043862], ['omega', 'fib', 2.073377234243, 1.250340754203], ['omega', 'unary', -44.828786453434, 0.187654489354], ['fib', 'unary', -46.902163687676, 0.150082678441]], 'fib', [[1, 1, 0.004830917874, 35, 0.032925682032], [4, 2, 0.009661835749, 60, 0.056444026341], [5, 4, 0.019323671498, 92, 0.086547507056], [8, 8, 0.038647342995, 120, 0.112888052681], [9, 16, 0.07729468599, 166, 0.156161806209], [10, 32, 0.154589371981, 219, 0.206020696143], [11, 64, 0.309178743961, 247, 0.232361241769], [14, 80, 0.386473429952, 124, 0.11665098777]], [11.502415458937, 11.0, 2.38528985495, 1, 14], [9.249294449671, 10.0, 3.000930707126, 1, 14], [5776, 0.55067213271, 4713, 0.44932786729, 5119, 0.520646867372, 4713, 0.479353132628], [['r', 35, 0.032925682032, 1, '1', 1, '1', 1, '0', 1, '11', 2, '1', 1, 35, 0.003559804719], ['triage', 31, 0.029162746943, 2, '010', 3, '0100', 4, '100', 3, '011', 3, '01', 2, 124, 0.012611879577], ['int', 29, 0.027281279398, 3, '011', 3, '0101', 4, '110', 3, '0011', 4, '001', 3, 116, 0.011798209927], ['str', 26, 0.024459078081, 4, '00100', 5, '01100', 5, '101000', 6, '1011', 4, '0001', 4, 130, 0.013222131814], ['thresholds', 24, 0.022577610536, 5, '00101', 5, '01101', 5, '101010', 6, '00011', 5, '00001', 5, 120, 0.012205044752], ['anomalies', 22, 0.020696142992, 6, '00110', 5, '01110', 5, '101100', 6, '10011', 5, '000001', 6, 110, 0.011187957689], ['float', 20, 0.018814675447, 7, '00111', 5, '01111', 5, '101110', 6, '01011', 5, '0000001', 7, 100, 0.010170870627], ['path', 19, 0.017873941675, 8, '0001000', 7, '00100000', 8, '1110000', 7, '000011', 6, '00000001', 8, 152, 0.015459723352], ['DataError', 16, 0.015051740357, 9, '0001001', 7, '00100001', 8, '1110010', 7, '100011', 6, '000000001', 9, 128, 0.013018714402], ['append', 15, 0.014111006585, 10, '0001010', 7, '00100010', 8, '1110100', 7, '010011', 6, '0000000001', 10, 120, 0.012205044752]], [['ArgumentParser', 1, 0.000940733772, 170, '000000010101010', 15, '00010000101010', 14, '10111101010100', 14, '000100100011', 12, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 170, 14, 0.001423921888], ['DictReader', 1, 0.000940733772, 171, '000000010101011', 15, '00010000101011', 14, '10111101010110', 14, '100100100011', 12, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 171, 14, 0.001423921888], ['Error', 1, 0.000940733772, 172, '000000010101100', 15, '00010000101100', 14, '10111101011000', 14, '010100100011', 12, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 172, 14, 0.001423921888], ['Exception', 1, 0.000940733772, 173, '000000010101101', 15, '00010000101101', 14, '10111101011010', 14, '000010100011', 12, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 173, 14, 0.001423921888], ['JSONDecodeError', 1, 0.000940733772, 174, '000000010101110', 15, '00010000101110', 14, '10111101011100', 14, '100010100011', 12, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 174, 14, 0.001423921888], ['TemporaryDirectory', 1, 0.000940733772, 175, '000000010101111', 15, '00010000101111', 14, '10111101011110', 14, '010010100011', 12, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 175, 14, 0.001423921888], ['TypeError', 1, 0.000940733772, 176, '000000010110000', 15, '00010000110000', 14, '10111101100000', 14, '001010100011', 12, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 176, 14, 0.001423921888], ['__doc__', 1, 0.000940733772, 177, '000000010110001', 15, '00010000110001', 14, '10111101100010', 14, '101010100011', 12, '000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 177, 14, 0.001423921888], ['__file__', 1, 0.000940733772, 178, '000000010110010', 15, '00010000110010', 14, '10111101100100', 14, '000000010011', 12, '0000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 178, 14, 0.001423921888], ['__name__', 1, 0.000940733772, 179, '000000010110011', 15, '00010000110011', 14, '10111101100110', 14, '100000010011', 12, '00000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000001', 179, 14, 0.001423921888]], [[1, 'DEFAULT_TORQUE_CAP', 3, 108, '00111101100', 11], [2, 'DEFAULT_CLOSURE_WARN_MM', 3, 105, '00111101001', 11], [3, 'DEFAULT_CLOSURE_FAIL_MM', 3, 104, '00111101000', 11], [4, 'DEFAULT_BURST_ROWS', 3, 103, '00111100111', 11], [5, 'DEFAULT_MAX_SATURATION_PCT', 3, 106, '00111101010', 11], [6, 'DEFAULT_STALE_GAP_FACTOR', 3, 107, '00111101011', 11], [7, 'TORQUE_COLUMNS', 3, 109, '00111101101', 11], [8, 'FROZEN_COLUMNS', 2, 130, '00010000000010', 14], [9, 'REQUIRED_COLUMNS', 2, 132, '00010000000100', 14], [10, 'TORQUE_COLUMNS', 3, 109, '00111101101', 11]], [[1054, 'thresholds', 24, 5, '01101', 5], [1055, 'any', 2, 137, '00010000001001', 14], [1056, 'anomalies', 22, 6, '01110', 5], [1057, 'r', 35, 1, '1', 1], [1058, 'r', 35, 1, '1', 1], [1059, 'results', 7, 49, '0011010001', 10], [1060, '__name__', 1, 179, '00010000110011', 14], [1061, 'exit', 1, 186, '00010000111010', 14], [1062, 'sys', 2, 160, '00010000100000', 14], [1063, 'main', 7, 45, '0011001101', 10]], [[1, 11, 11.0, 0.0, 0.0, 0.0, 0.0], [2, 22, 11.0, 11.0, 2.0, 0.0, 1.0], [4, 44, 11.0, 22.0, 2.0, 0.0, 1.0], [8, 91, 11.375, 47.0, 2.068181818182, 0.375, 1.034090909091], [16, 173, 10.8125, 82.0, 1.901098901099, -0.5625, 0.950549450549], [32, 304, 9.5, 131.0, 1.757225433526, -1.3125, 0.878612716763], [64, 564, 8.8125, 260.0, 1.855263157895, -0.6875, 0.927631578947], [128, 1163, 9.0859375, 599.0, 2.062056737589, 0.2734375, 1.031028368794], [256, 2437, 9.51953125, 1274.0, 2.095442820292, 0.43359375, 1.047721410146], [1063, 9832, 9.249294449671, 7395.0, 4.034468608945, -0.270236800329, 0.971612383716]], [[True, 9832], [True, 10489], [True, 11008]], [[1, 1, 1, 0.004830917874, 35, 0.032925682032, 35, 0.003559804719, 35.0], [2, 3, 2, 0.009661835749, 60, 0.056444026341, 240, 0.024410089504, 30.0], [4, 7, 4, 0.019323671498, 92, 0.086547507056, 460, 0.046786004882, 23.0], [8, 15, 8, 0.038647342995, 120, 0.112888052681, 960, 0.097640358015, 15.0], [16, 31, 16, 0.07729468599, 166, 0.156161806209, 1494, 0.15195280716, 10.375], [32, 63, 32, 0.154589371981, 219, 0.206020696143, 2190, 0.222742066721, 6.84375], [64, 127, 64, 0.309178743961, 247, 0.232361241769, 2717, 0.276342554923, 3.859375], [128, None, 80, 0.386473429952, 124, 0.11665098777, 1736, 0.176566314076, 1.55]], [[1, 1], [4, 2], [5, 4], [8, 8], [9, 16], [10, 32], [11, 64], [14, 128]], [55.184383819379, 104.0, 0.018121068512], [['package-merge', 7606.0, 2226.0, 1.292663686563, -2226.0], ['golomb', 7701.0, 2131.0, 1.27671730944, -2131.0], ['huffman', 7606.0, 2226.0, 1.292663686563, -2226.0], ['shannon-length', 8237.0, 1595.0, 1.193638460605, -1595.0], ['fixed', 8504.0, 1328.0, 1.156161806209, -1328.0], ['bytes8', 8504.0, 1328.0, 1.156161806209, -1328.0], ['arithmetic-ideal', 7576.473636285627, 2255.526363714373, 1.297701341283, -2255.526363714373], ['arithmetic-terminated', 7578.473636285627, 2253.526363714373, 1.297358870911, -2253.526363714373], ['tans', 7594.0, 2238.0, 1.294706347116, -2238.0], ['rans', 7608.0, 2224.0, 1.292323869611, -2224.0], ['dmc', 11801.153584620093, -1969.153584620093, 0.833138890152, 1969.153584620093], ['repair', 8748.0, 1084.0, 1.123914037494, -1084.0], ['ctw', 7756.550548993906, 2075.449451006094, 1.267573767217, -2075.449451006094], ['ppm', 7843.040885569138, 1988.959114430862, 1.253595403039, -1988.959114430862], ['bwt-mtf', 7236.36542113873, 2595.63457886127, 1.358693132229, -2595.63457886127], ['lz78', 9533.0, 299.0, 1.031364733033, -299.0]]], [[['rank-id-asc', 1063, 207, 12524, 11.781749764817, 12.937911571025, 12.808090310442, True, True, True, 2.532455315146, 1.273799837266], ['rank-freq-asc-id-asc', 1063, 207, 13860, 13.038570084666, 14.187206020696, 13.544684854186, True, True, True, 3.789275634995, 1.409682668836], ['zero-based-r-plus-1', 1063, 207, 9832, 9.249294449671, 9.8673565381, 10.355597365945, True, True, True, 0.0, 1.0], ['zero-based-r-plus-2', 1063, 207, 10063, 9.466603951082, 10.083725305738, 10.590780809031, True, True, True, 0.217309501411, 1.023494711147], ['first-occurrence', 1063, 207, 11822, 11.121354656632, 12.200376293509, 12.309501411101, True, True, True, 1.872060206961, 1.202400325468], ['reversed', 1063, 207, 9832, 9.249294449671, 9.8673565381, 10.355597365945, True, True, True, 0.0, 1.0], ['hapax-merged', 1063, 170, 9569, 9.001881467545, 9.583254938852, 10.126058325494, True, True, True, -0.247412982126, 0.973250610252], ['hapax-removed', 1025, 169, 9300, 9.073170731707, 9.677073170732, 10.220487804878, True, True, True, -0.176123717963, 0.980958145627], ['dis-merged', 1063, 170, 9569, 9.001881467545, 9.583254938852, 10.126058325494, True, True, True, -0.247412982126, 0.973250610252], ['cap-2-overflow', 1063, 208, 4943, 4.650047036689, 5.048918156162, 5.06020696143, True, True, True, -4.599247412982, 0.502746135069], ['cap-5-overflow', 1063, 208, 7674, 7.219190968956, 7.910630291627, 8.111006585136, True, True, True, -2.030103480715, 0.78051261188], ['cap-10-overflow', 1063, 208, 9223, 8.676387582314, 9.380056444026, 9.797742238946, True, True, True, -0.572906867357, 0.938059397884]], [['N-half', 18.498588899341, 9.249294449671, 2.0], ['N-double', 4.624647224835, -4.624647224835, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 9846, 9.253759398496, 9.872180451128, 10.359022556391, True, True, True, 0.004464948825, 1.000482733991], ['remove-first-hapax', 1062, 206, 9818, 9.244821092279, 9.86252354049, 10.352165725047, True, True, True, -0.004473357392, 0.999516356905]], [7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -2.331752675254, -1.972346105641, -2.179514269394, -1.975852285502, -2.016238936754, -2.121849824755, -2.033492864455, -2.3189230607, -1.970172150041, -2.251474011318, -2.068406200676, -2.148425016579, -2.245344088208, -1.975497204731, -1.982059054095, -1.991453218985, -1.950589709583, -1.945169521738, -1.941262077656, -1.943616691032, -2.626643068564, 0.74789940055, 0.786757128733, 0.764358862046, 0.786378053347, 0.782011595833, 0.770593331599, 0.780146164065, 0.749286491708, 0.786992168888, 0.756578837059, 0.77637146142, 0.767720118732, 0.757241582001, 0.786416443386, 0.785707000152, 0.784691337288, 0.789109350968, 0.78969536192, 0.79011782053, 0.789863248315, 0.716016926171, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -56.756959381811, -48.00867990537, -53.051339523659, -48.094023479781, -49.077070931165, -51.647735026101, -49.497047065032, -56.444675013124, -47.955763868857, -54.802904427112, -50.346869100982, -52.294599120625, -54.653696579857, -48.085380494138, -48.245101815254, -48.473764246194, -47.479109638121, -47.347177386201, -47.252066679403, -47.309380088828, -63.934857043435, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -383.526345696246, -384.430004232832, -363.612093579595, -365.570736726146, -380.292261213735, -393.902199354783, -372.863286075337, -241.160596040125, -355.343175787294, -373.576345696246, -373.576345696246, -579.016233365493, -602.227369289683, -608.381613805371, 0.3697974816, 0.368312608679, 0.402520166696, 0.399301764994, 0.375111661991, 0.352748094565, 0.387318799503, 0.603729921898, 0.416107480515, 0.386147114757, 0.386147114757, 0.048572562078, 0.010432506047, 0.000319979395], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.054109031733, 0.054109031733, 14.0, 14.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.113913751017, 0.16802278275, 14.0, 14.0], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.092453213995, 0.260475996745, 11.222222222222, 11.222222222222], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.10292921074, 0.363405207486, 11.0, 11.0], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.094589096827, 0.457994304312, 10.941176470588, 10.941176470588], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.048820179007, 0.50681448332, 10.0, 10.0], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.128152969894, 0.634967453214, 10.0, 10.0], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.040683482506, 0.67565093572, 10.0, 10.0], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057668836452, 0.733319772172, 9.0, 9.0], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027461350692, 0.760781122864, 9.0, 9.0], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.239218877136, 1.0, 6.189473684211, 7.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111100111', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 103], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101000', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 104], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101001', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 105], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101010', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 106], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101011', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 107], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101100', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 108], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 8, '00100001', 128, 0.013018714402, 7.128412745045, 0.000968120129, 1.000135829905, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.121969723319, -0.005474901597, 0.999231856312, 9.234957020057, -0.014337429613, 0.998449889374, 9669, 9], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011001', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 25], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011010', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 26], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011011', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 27], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011010111', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 55], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101101', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 109], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011000101', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 37], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010000', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 80], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101110', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 110], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 10, '0011011111', 50, 0.005085435313, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 63], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, '001010110', 90, 0.009153783564, 7.127747316486, 0.00030269157, 1.000042468456, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117563894973, -0.009880729943, 0.99861370653, 9.230769230769, -0.018525218902, 0.997997120861, 9720, 22], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 5, '01110', 110, 0.011187957689, 7.128857367141, 0.001412742225, 1.000198211603, 9.25329566855, 0.004001218879, 1.0004325972, 9827, 7.129669742183, 0.002225117267, 1.000312190046, 9.250720461095, 0.001426011424, 1.000154175157, 9630, 6], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 8, '00100010', 120, 0.012205044752, 7.12832211318, 0.000877488264, 1.000123114007, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120974321339, -0.006470303577, 0.999092198689, 9.233778625954, -0.015515823717, 0.998322485699, 9677, 10], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 9, '001010010', 108, 0.010984540277, 7.128007058734, 0.000562433818, 1.000078911005, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.118584036956, -0.00886058796, 0.998756835244, 9.231208372978, -0.018086076693, 0.998044599316, 9702, 18], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111101111', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 111], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110000', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 112], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000000', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 64], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 10, '0011000000', 80, 0.008136696501, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117103515081, -0.010341109835, 0.99854911397, 9.230331753555, -0.018962696116, 0.997949822419, 9738, 32], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000001', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 65], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011000110', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 38], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 9, '001010000', 117, 0.011899918633, 7.12812039595, 0.000675771034, 1.000094812527, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.119274698795, -0.008169926121, 0.998853736991, 9.231428571429, -0.017865878242, 0.99806840637, 9693, 16], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, '00100011', 112, 0.011391375102, 7.128224996935, 0.000780372019, 1.000109488331, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120073884529, -0.007370740387, 0.998965864938, 9.232602478551, -0.01669197112, 0.998195324929, 9685, 11], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011000', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 56], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110001', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 113], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, '00100100', 112, 0.011391375102, 7.128224996935, 0.000780372019, 1.000109488331, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120073884529, -0.007370740387, 0.998965864938, 9.232602478551, -0.01669197112, 0.998195324929, 9685, 12], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010001', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 81], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000010', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 66], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011000111', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 39], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110010', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 114], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001000', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 40], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010010', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 82], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110011', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 115], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001001', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 41], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001010', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 42], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001011', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 43], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 10, '0011000001', 80, 0.008136696501, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117103515081, -0.010341109835, 0.99854911397, 9.230331753555, -0.018962696116, 0.997949822419, 9738, 33], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010011', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 83], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010100', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 84], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010101', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 85], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, '00100101', 112, 0.011391375102, 7.128224996935, 0.000780372019, 1.000109488331, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120073884529, -0.007370740387, 0.998965864938, 9.232602478551, -0.01669197112, 0.998195324929, 9685, 13], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010110', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 86], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001100', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 44], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110100', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 116], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110101', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 117], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110110', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 118], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111010111', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 87], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111110111', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 119], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011000', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 88], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 5, '01111', 100, 0.010170870627, 7.128724701803, 0.001280076887, 1.000179598293, 9.25329566855, 0.004001218879, 1.0004325972, 9827, 7.126800514539, -0.000644110377, 0.99990962955, 9.242569511026, -0.006724938645, 0.999272924148, 9640, 7], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 10, '0011000010', 80, 0.008136696501, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117103515081, -0.010341109835, 0.99854911397, 9.230331753555, -0.018962696116, 0.997949822419, 9738, 34], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111000', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 120], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, '001010111', 90, 0.009153783564, 7.127747316486, 0.00030269157, 1.000042468456, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117563894973, -0.009880729943, 0.99861370653, 9.230769230769, -0.018525218902, 0.997997120861, 9720, 23], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011001', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 89], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 9, '001010001', 117, 0.011899918633, 7.12812039595, 0.000675771034, 1.000094812527, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.119274698795, -0.008169926121, 0.998853736991, 9.231428571429, -0.017865878242, 0.99806840637, 9693, 17], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 4, '0101', 116, 0.011798209927, 7.129240306227, 0.001795681311, 1.000251939006, 9.254237288136, 0.004942838465, 1.000534401677, 9828, 7.141710869809, 0.014266244893, 1.002001593228, 9.282398452611, 0.03310400294, 1.003579084126, 9598, 3], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000011', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 67], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000100', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 68], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011001', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 57], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000101', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 69], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011010', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 90], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011100', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 28], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011011', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 91], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 10, '0011000011', 80, 0.008136696501, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117103515081, -0.010341109835, 0.99854911397, 9.230331753555, -0.018962696116, 0.997949822419, 9738, 35], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 9, '001010011', 108, 0.010984540277, 7.128007058734, 0.000562433818, 1.000078911005, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.118584036956, -0.00886058796, 0.998756835244, 9.231208372978, -0.018086076693, 0.998044599316, 9702, 19], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001101', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 45], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000110', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 70], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011010', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 58], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001110', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 46], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011001111', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 47], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111001', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 121], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111010', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 122], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011011', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 59], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111000111', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 71], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011101', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 29], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 9, '001010100', 108, 0.010984540277, 7.128007058734, 0.000562433818, 1.000078911005, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.118584036956, -0.00886058796, 0.998756835244, 9.231208372978, -0.018086076693, 0.998044599316, 9702, 20], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111011', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 123], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 8, '00100000', 152, 0.015459723352, 7.12865317034, 0.001208545425, 1.000169562233, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.125474049226, -0.001970575689, 0.999723522834, 9.238505747126, -0.010788702544, 0.998833564808, 9645, 8], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111100', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 124], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001000', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 72], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111101', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 125], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011100', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 92], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001001', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 73], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 1, '1', 35, 0.003559804719, 7.129499871151, 0.002055246235, 1.000288356675, 9.257062146893, 0.007767697222, 1.000839815109, 9831, 7.154141406987, 0.026696782071, 1.003745631636, 9.324902723735, 0.075608274065, 1.008174490982, 9586, 1], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001010', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 74], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010000', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 48], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111110', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 126], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 9, '001010101', 99, 0.01006916192, 7.127883390799, 0.000438765883, 1.000061560055, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.118010407565, -0.009434217351, 0.998676353469, 9.230988593156, -0.018305856515, 0.998020837523, 9711, 21], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010001', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 49], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 10, '0011000100', 80, 0.008136696501, 7.127425809527, -1.8815389e-05, 0.999997360149, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117103515081, -0.010341109835, 0.99854911397, 9.230331753555, -0.018962696116, 0.997949822419, 9738, 36], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010010', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 50], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010011', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 51], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011110', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 30], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011101', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 93], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001011', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 75], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001100', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 76], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001101', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 77], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011110', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 94], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111011111', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 95], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, '00100110', 112, 0.011391375102, 7.128224996935, 0.000780372019, 1.000109488331, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120073884529, -0.007370740387, 0.998965864938, 9.232602478551, -0.01669197112, 0.998195324929, 9685, 14], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100000', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 96], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, '00100111', 112, 0.011391375102, 7.128224996935, 0.000780372019, 1.000109488331, 9.250470809793, 0.001176360122, 1.000127183768, 9824, 7.120073884529, -0.007370740387, 0.998965864938, 9.232602478551, -0.01669197112, 0.998195324929, 9685, 15], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 11, '00111111111', 33, 0.003356387307, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 127], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100001', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 97], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001110', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 78], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011100', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 60], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 11, '00111001111', 55, 0.005593978845, 7.126730070289, -0.000714554627, 0.999899746029, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.117785598969, -0.009659025947, 0.998644812208, 9.232514177694, -0.016780271977, 0.998185778162, 9768, 79], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100010', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 98], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100011', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 99], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 5, '01100', 130, 0.013222131814, 7.129089192184, 0.001644567268, 1.000230737291, 9.25329566855, 0.004001218879, 1.0004325972, 9827, 7.136196183528, 0.008751558613, 1.00122786764, 9.267116682739, 0.017822233068, 1.001926874873, 9610, 4], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010100', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 52], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010101', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 53], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 5, '01101', 120, 0.012205044752, 7.128978219586, 0.00153359467, 1.000215167532, 9.25329566855, 0.004001218879, 1.0004325972, 9827, 7.132808162422, 0.005363537506, 1.000752519001, 9.258902791145, 0.009608341475, 1.001038818856, 9620, 5], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, '001011000', 90, 0.009153783564, 7.127747316486, 0.00030269157, 1.000042468456, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117563894973, -0.009880729943, 0.99861370653, 9.230769230769, -0.018525218902, 0.997997120861, 9720, 24], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011101', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 61], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 4, '0100', 124, 0.012611879577, 7.129332450024, 0.001887825108, 1.000264867033, 9.254237288136, 0.004942838465, 1.000534401677, 9828, 7.145656044028, 0.018211419112, 1.002555111975, 9.292635658915, 0.043341209244, 1.004685893554, 9590, 2], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 14, '00010000000000', 42, 0.004271765663, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 128], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100100', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 100], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 10, '0011011110', 60, 0.006102522376, 7.127003605181, -0.000441019735, 0.999938123723, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117339793097, -0.010104831819, 0.998582264423, 9.23178807947, -0.017506370201, 0.998107275069, 9758, 62], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 14, '00010000000001', 42, 0.004271765663, 7.125925218149, -0.001519406767, 0.99978682307, 9.244821092279, -0.004473357392, 0.999516356905, 9818, 7.119570541639, -0.007874083276, 0.998895244552, 9.235849056604, -0.013445393067, 0.998546333113, 9790, 129], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100101', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 101], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 10, '0011010110', 70, 0.007119609439, 7.127231076857, -0.000213548059, 0.999970038623, 9.248587570621, -0.000706879049, 0.999923574814, 9822, 7.117123199541, -0.010321425375, 0.998551875754, 9.231060606061, -0.01823384361, 0.998028623296, 9748, 54], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, '001011111', 81, 0.008238405207, 7.127596063263, 0.000151438347, 1.000021247215, 9.249529190207, 0.000234740536, 1.000025379291, 9823, 7.117256636676, -0.01018798824, 0.998570597349, 9.23055028463, -0.018744165041, 0.997973449203, 9729, 31], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 11, '00111100110', 44, 0.004475183076, 7.126386823606, -0.00105780131, 0.999851587579, 9.247645951036, -0.001648498635, 0.999821770337, 9821, 7.118506160317, -0.008938464599, 0.998745908938, 9.23418319169, -0.01511125798, 0.998366225871, 9779, 102]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.013983876978, -0.01669197112, -0.018962696116, 0.075608274065], [-0.001254332297, -0.001648498635, -0.004473357392, 0.007767697222]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['float'], ['anomalies', 'thresholds'], ['int', 'r', 'str', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 122, 1, 2, 4, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 9586, 1, 0.075608274065, 0.007767697222], ['triage', 31, 5.099729571144, 9590, 4, 0.043341209244, 0.004942838465], ['int', 29, 5.195944886404, 9598, 4, 0.03310400294, 0.004942838465], ['str', 26, 5.35348616339, 9610, 5, 0.017822233068, 0.004001218879], ['thresholds', 24, 5.46896338081, 9620, 5, 0.009608341475, 0.004001218879], ['anomalies', 22, 5.594494262894, 9630, 5, 0.001426011424, 0.004001218879], ['float', 20, 5.731997786644, 9640, 5, -0.006724938645, 0.004001218879], ['path', 19, 5.805998368088, 9645, 8, -0.010788702544, 0.001176360122], ['DataError', 16, 6.053925881531, 9669, 8, -0.014337429613, 0.001176360122], ['append', 15, 6.147035285923, 9677, 8, -0.015515823717, 0.001176360122]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['TORQUE_COLUMNS', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['_runs', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['bad', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392], ['beside_script', 3, 8.46896338081, 9790, 11, -0.013445393067, -0.004473357392]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-elias" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

