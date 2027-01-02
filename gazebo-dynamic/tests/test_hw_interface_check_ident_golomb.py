"""Identifier-golomb parity for hw_interface_check.py (Issue #6709, static, no sim).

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
Primary ranks: frequency desc, identifier asc, rank r_i 0-based.
Golomb parameter m>=1: q=n//m, rem=n%m, b=ceil(log2 m) (0 if m=1),
cutoff=2^b-m; codeword q zeros then one (unary q+1 bits), remainder
none if m=1, rem in b-1 bits if rem<cutoff, else rem+cutoff in b
bits. Length l_m(n)=q+1+(0 if m=1 else b-1 if rem<cutoff else b).
m* argmin m in 1..64 of B(m)=sum l_m(rank(x_t)), tie smallest m.
B_golomb=B(m*), bits/token B_golomb/N (primary).
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,m*,B_golomb,
B_golomb/N,redundancy vs H_bits,ratio,efficiency H_bits/(B/N),
unary bits total,share,remainder bits total,share,quotient_prof,
remainder_prof,length_prof,top10,bottom10,first10,last10,prefix,
decode_ok,consumed,param_prof,comparisons,elias_prof].
quotient_prof [rows [q,count,share],stats mean/median type-7/pop
std/min/max]; remainder_prof [rows [rem,count,share],mean,min,max];
length_prof [stats,deciles type-7,rows [length,count,share]].
top10/bottom10 rows [id,rank,f_i,p_i,codeword,length,total bits,
share] top f desc id asc, bottom f asc id asc. first10/last10
occurrence rows [position 1-based,token,f_i,rank,q,rem,codeword,
length]. prefix rows k sorted unique [1,2,4,8,16,32,64,128,256]
cap k<=N plus k=N: [k,sum first-k lengths,per token,successive
diff/ratio of sum,of per-token] (first 0.0). Decode True:
concatenated codewords parsed unary+truncated-binary, decoded
ranks equal occurrence ranks, consumed == B_golomb, no trailing.
param_prof [rows [m,B(m),B(m)/N] m in 1,2,3,4,5,6,8,10,12,16,24,
32,48,64, second-best m, its B, margin B(second)-B(m*), Rice
[k,m=2^k best k 0..10,B_rice,bits/token,delta,ratio vs primary],
geometric [mean rank,m_geo=max(1,round(ln2/-ln(mean/(mean+1))))
if mean>0 else 1,B_geo,bits/token,delta,ratio]].
comparisons [[label,total,B_golomb-total,B_golomb/total,
total-B_golomb]] vs fixed N*ceil(log2 V) (0 if V<=1),8N,Huffman
total,arithmetic L_ideal=N*H_bits,terminated +2,LZ78 bits,BWT-MTF
total (sentinel BWT MTF order-0 entropy as previously pinned),PPM
total (K=2 PPM-C),CTW total (D=2 KT alpha=0.5),Re-Pair B_fixed,
DMC total (alpha0=0.5,T=4,beta=0.5),rANS total (M=4096,
Lstate=1<<23),tANS total (L=4096) as previously pinned.
elias_prof rows [label,total,bits/token,redundancy vs H_bits,
bits/token delta vs primary,ratio,total-B_golomb] for Elias gamma
2*floor(log2 v)+1, Elias delta gamma(bitlen v)+(bitlen v-1), Elias
omega recursive L(1)=1,L(v)=L(bitlen v-1)+bitlen v, Fibonacci
Zeckendorf F2=1,F3=2 (length = largest-Fib index+2 in F2-based
list), unary v; all at v=rank+1 over occurrences.
variants rows [label,N',V',m*,B,B/N',decode_ok,B/N' delta vs
primary,ratio,codeword of rank-0 symbol] (transformed sequence
own N'/V', ranks rebuilt freq desc id asc unless rank mode stated):
rank identifier asc; rank frequency asc id asc; rank
first-occurrence; rank last-occurrence; fixed m 1,2,4,8,16,32
primary ranks; unary ones-then-zero (same lengths/B, codewords
differ, decode under own convention); reversed (total invariant,
prefix differs); hapax-merged; hapax-removed; dis-merged
(f_i<2 merged); cap k=2,5,10 overflow symbol.
N/V rows: B_golomb denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [tANS bits/token,E,rANS bits/token,E,DMC bits/token,
states,Re-Pair B_rep/N,G/N,CTW D=2 bits/token,PPM K=2 PPM-C
bits/token,escapes/token,BWT-MTF bits/token,R/M,LZ78 bits/token,
normalized complexity,Huffman L_huff (heap (weight,height,
min-identifier,creation-seq), V==1 length 1),redundancy
L_huff-H_bits,Shannon expected sum p_i ceil(-log2 p_i) (0 if
p_i==1),fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive
arithmetic bits/token alpha=0.5 (known alphabet V, counts start
alpha, update after token),simple-good-turing H_sgt,H_full,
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
vs B_golomb/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_golomb/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,Golomb bits share (sum
f_i*l_m*(rank_i) over f_i==k / B_golomb),cum,mean length/token
in class,mean rank in class (type mean),mean quotient in class
(type mean)] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,rank,codeword,length,total bits,share B_golomb,loo
H_bits,delta,ratio,B_golomb/N',delta,ratio,m*',lot H_bits,delta,
ratio,B_golomb/N',delta,ratio,m*'] loo=remove first occurrence
ranks+m* rebuilt, lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot B_golomb/N delta,loo
B_golomb/N delta; lot B_golomb/N bands (-inf,-0.1),[-0.1,-0.01),
[-0.01,0),[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible
incl f_i,self-information,rank,length,lot/loo B_golomb/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-golomb anchors in repo Markdown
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
    def golomb_len(n,m):
        qq=n//m; rem=n%m
        if m==1: return qq+1
        b=(m-1).bit_length(); cutoff=(1<<b)-m
        return qq+1+(b-1 if rem<cutoff else b)
    def golomb_cw(n,m,unary="zero-one"):
        qq=n//m; rem=n%m
        u=("0"*qq+"1") if unary=="zero-one" else ("1"*qq+"0")
        if m==1: return u
        b=(m-1).bit_length(); cutoff=(1<<b)-m
        if rem<cutoff:
            return u+(format(rem,f"0{b-1}b") if b-1>0 else "")
        return u+format(rem+cutoff,f"0{b}b")
    def golomb_full(tokens,rank_mode="freq",fixed_m=None,unary="zero-one"):
        tokens=list(tokens); N=len(tokens); fr=collections.Counter(tokens)
        V=len(fr)
        if rank_mode=="id":
            order=sorted(fr)
        elif rank_mode=="freq-asc":
            order=sorted(fr,key=lambda a:(fr[a],a))
        elif rank_mode=="first":
            seen={}
            for i,t in enumerate(tokens):
                if t not in seen: seen[t]=i
            order=sorted(fr,key=lambda a:seen[a])
        elif rank_mode=="last":
            seen={}
            for i,t in enumerate(tokens): seen[t]=i
            order=sorted(fr,key=lambda a:seen[a])
        else:
            order=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i for i,a in enumerate(order)}
        ranks=[rank[t] for t in tokens]
        if fixed_m is not None:
            m=fixed_m; B=sum(golomb_len(x,m) for x in ranks)
        elif N==0:
            m=1; B=0
        else:
            cand=[(sum(golomb_len(x,mm) for x in ranks),mm)
                  for mm in range(1,65)]
            B,m=min(cand)
        lengths=[golomb_len(x,m) for x in ranks]
        cws={a:golomb_cw(rank[a],m,unary) for a in order}
        # decode concatenated primary codewords (zero-one convention;
        # ones-zero variant decodes under its own convention)
        bits="".join(cws[t] for t in tokens)
        dec=[]; pos=0; ok=True
        b=(m-1).bit_length() if m>1 else 0
        cutoff=(1<<b)-m if m>1 else 0
        one="1" if unary=="zero-one" else "0"
        zero="0" if unary=="zero-one" else "1"
        while pos<len(bits):
            qq=0
            while pos<len(bits) and bits[pos]==zero:
                qq+=1; pos+=1
            if pos>=len(bits) or bits[pos]!=one:
                ok=False; break
            pos+=1
            if m==1:
                rem=0
            else:
                if b-1>0:
                    if pos+(b-1)>len(bits): ok=False; break
                    v=int(bits[pos:pos+b-1],2) if b-1>0 else 0
                    if v<cutoff:
                        rem=v; pos+=b-1
                    else:
                        if pos+b>len(bits): ok=False; break
                        rem=int(bits[pos:pos+b],2)-cutoff; pos+=b
                else:
                    # b==1, m==2, cutoff==0: 1 remainder bit
                    if pos+1>len(bits): ok=False; break
                    rem=int(bits[pos:pos+1],2)-cutoff; pos+=1
            dec.append(qq*m+rem)
        decode_ok=bool(ok and dec==ranks and pos==len(bits)==B)
        unary_total=sum(x//m+1 for x in ranks)
        return dict(N=N,V=V,order=order,rank=rank,ranks=ranks,m=m,B=B,
                    bpt=div(B,N),lengths=lengths,cws=cws,
                    decode_ok=decode_ok,consumed=pos,
                    unary_total=unary_total,rem_total=B-unary_total,
                    mean_rank=mean(ranks))
    def elias_gamma_len(v):
        return 2*(v.bit_length()-1)+1
    def elias_delta_len(v):
        bl=v.bit_length()
        return elias_gamma_len(bl)+(bl-1)
    def elias_omega_len(v):
        # recursive: L(1)=1; L(v)=L(bl-1)+bl for v>1 (bl=bit length)
        if v<=1: return 1
        bl=v.bit_length()
        return elias_omega_len(bl-1)+bl
    def fib_len(v):
        # Zeckendorf with F2=1,F3=2,...; codeword = representation
        # (least significant first) + terminating 1; length = index+1
        fibs=[1,2]
        while fibs[-1]<=v: fibs.append(fibs[-1]+fibs[-2])
        # largest fib <= v is at position k (0-based in fibs)
        k=max(i for i,f in enumerate(fibs) if f<=v)
        return k+2
    prim=golomb_full(seq); B_golomb=prim["B"]; bpt0=prim["bpt"]
    m_star=prim["m"]; rankmap=prim["rank"]; cwmap=prim["cws"]
    lenmap={a:golomb_len(rankmap[a],m_star) for a in rankmap}
    def dist(vals):
        return [[k,v] for k,v in sorted(collections.Counter(vals).items())]
    def stats5(vals):
        if not vals: return [0.0,0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),r(min(vals)),r(max(vals))]
    quotients=[x//m_star for x in prim["ranks"]]
    remainders=[x%m_star for x in prim["ranks"]]
    lengths_tok=prim["lengths"]
    def dist_share(vals):
        return [[k,c,r(div(c,total))] for k,c in dist(vals)]
    quotient_prof=[dist_share(quotients),stats5(quotients)]
    remainder_prof=[dist_share(remainders),
                    r(mean(remainders)),
                    min(remainders) if remainders else 0,
                    max(remainders) if remainders else 0]
    length_prof=[stats5(lengths_tok),
                 [r(q(lengths_tok,p/10)) for p in range(1,10)],
                 dist_share(lengths_tok)]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    def sym_row(a):
        return [a,rankmap[a],freq[a],r(div(freq[a],total)),cwmap[a],
                lenmap[a],freq[a]*lenmap[a],
                r(div(freq[a]*lenmap[a],B_golomb))]
    top10=[sym_row(a) for a in ranked_ids[:10]]
    bot10=[sym_row(a) for a in bottom_ids[:10]]
    def occ_row(i):
        t=seq[i]; rk=rankmap[t]
        return [i+1,t,freq[t],rk,rk//m_star,rk%m_star,cwmap[t],lenmap[t]]
    first10=[occ_row(i) for i in range(min(10,total))]
    last10=[occ_row(i) for i in range(max(0,total-10),total)]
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
    # parameter profile
    B_by_m={mm:sum(golomb_len(x,mm) for x in prim["ranks"])
            for mm in range(1,65)}
    param_rows=[[mm,B_by_m[mm],r(div(B_by_m[mm],total))]
                for mm in (1,2,3,4,5,6,8,10,12,16,24,32,48,64)]
    sorted_m=sorted(B_by_m.items(),key=lambda kv:(kv[1],kv[0]))
    second_m,second_B=sorted_m[1] if len(sorted_m)>1 else (m_star,B_golomb)
    rice_cand=[(B_by_m[1<<k],k) for k in range(0,11) if (1<<k) in B_by_m]
    # m=1024 beyond 64: compute directly
    rice_all=[]
    for k in range(0,11):
        mm=1<<k
        bb=B_by_m.get(mm)
        if bb is None:
            bb=sum(golomb_len(x,mm) for x in prim["ranks"])
        rice_all.append((bb,k,mm))
    B_rice,rice_k,rice_m=min(rice_all)
    mean_rank=prim["mean_rank"]
    if mean_rank>0:
        m_geo=max(1,round(math.log(2)/-math.log(mean_rank/(mean_rank+1))))
    else:
        m_geo=1
    B_geo=sum(golomb_len(x,m_geo) for x in prim["ranks"])
    param_prof=[param_rows,second_m,second_B,second_B-B_golomb,
                [rice_k,rice_m,B_rice,r(div(B_rice,total)),
                 r(div(B_rice,total)-bpt0),r(div(div(B_rice,total),bpt0))],
                [r(mean_rank),m_geo,B_geo,r(div(B_geo,total)),
                 r(div(B_geo,total)-bpt0),r(div(div(B_geo,total),bpt0))]]
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total)),
                 ("ctw",float(ctw_total)),("repair",rep_total),
                 ("dmc",float(dmc_total)),("rans",float(rans_total)),
                 ("tans",float(tans_total))]
    comparisons=[[lab,r(tot),r(B_golomb-tot),r(div(B_golomb,tot)),
                  r(tot-B_golomb)] for lab,tot in comp_totals]
    def elias_row(label,lenfn):
        tot=sum(lenfn(rankmap[t]+1) for t in seq)
        bpt=div(tot,total)
        return [label,tot,r(bpt),r(bpt-Hbits),r(bpt-bpt0),
                r(div(bpt,bpt0)),tot-B_golomb]
    elias_prof=[elias_row("elias-gamma",elias_gamma_len),
                elias_row("elias-delta",elias_delta_len),
                elias_row("elias-omega",elias_omega_len),
                elias_row("fibonacci",fib_len),
                elias_row("unary",lambda v:v)]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          m_star,B_golomb,r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          r(div(Hbits,bpt0)),
          prim["unary_total"],r(div(prim["unary_total"],B_golomb)),
          prim["rem_total"],r(div(prim["rem_total"],B_golomb)),
          quotient_prof,remainder_prof,length_prof,
          top10,bot10,first10,last10,prefix,
          prim["decode_ok"],prim["consumed"],
          param_prof,comparisons,elias_prof]
    def variant_row(label,tokens,**kw):
        vm=golomb_full(tokens,**kw)
        cw0=vm["cws"][vm["order"][0]] if vm["order"] else ""
        return [label,vm["N"],vm["V"],vm["m"],vm["B"],r(vm["bpt"]),
                vm["decode_ok"],r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0)),
                cw0]
    variants=[]
    variants.append(variant_row("rank-id-asc",seq,rank_mode="id"))
    variants.append(variant_row("rank-freq-asc",seq,rank_mode="freq-asc"))
    variants.append(variant_row("rank-first-occurrence",seq,rank_mode="first"))
    variants.append(variant_row("rank-last-occurrence",seq,rank_mode="last"))
    for mm in (1,2,4,8,16,32):
        variants.append(variant_row(f"fixed-m-{mm}",seq,fixed_m=mm))
    variants.append(variant_row("unary-ones-then-zero",seq,
                                unary="ones-zero"))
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
        val=div(B_golomb,Nx)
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
    comparators=([r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    total_ideal=B_golomb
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
                         r(div(db,k*v)),r(div(sum(rankmap[x] for x in vs),v)),
                         r(div(sum(rankmap[x]//m_star for x in vs),v))])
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
                     r(div(sum(rankmap[x] for x in gt_ids),v_gt)),
                     r(div(sum(rankmap[x]//m_star for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=golomb_full(tokens)
        return Hb,vm["bpt"],vm["m"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        tot=f*lenmap[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,m1=seq_quantities(loo_tokens)
        Hb2,bpt2,m2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       rankmap[v],cwmap[v],lenmap[v],tot,
                       r(div(tot,B_golomb)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),m1,
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),m2])
    agg=[len(per_id),agg4([p[22] for p in per_id]),
         agg4([p[15] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[22]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[22]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[22]<0),
           sorted(p[0] for p in per_id if 0<=p[22]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[22]<0.1),
           sorted(p[0] for p in per_id if p[22]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[8],p[22],p[15]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[8],p[22],p[15]]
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


class TestHwInterfaceCheckIdentGolomb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 13, 1113, 5.565, 0.117986839539, 1.021660832472, 0.978798411583, 383, 0.344115004492, 730, 0.655884995508, [[[0, 101, 0.505], [1, 46, 0.23], [2, 29, 0.145], [3, 17, 0.085], [4, 7, 0.035]], [0.915, 0.0, 1.139199280196, 0.0, 4.0]], [[[0, 26, 0.13], [1, 25, 0.125], [2, 19, 0.095], [3, 17, 0.085], [4, 16, 0.08], [5, 15, 0.075], [6, 15, 0.075], [7, 12, 0.06], [8, 12, 0.06], [9, 12, 0.06], [10, 11, 0.055], [11, 10, 0.05], [12, 10, 0.05]], 4.855, 0, 12], [[5.565, 5.0, 1.251309314278, 4.0, 9.0], [4.0, 4.8, 5.0, 5.0, 5.0, 6.0, 6.0, 7.0, 7.0], [[4, 40, 0.2], [5, 73, 0.365], [6, 43, 0.215], [7, 26, 0.13], [8, 14, 0.07], [9, 4, 0.02]]], [['get', 0, 16, 0.08, '1000', 4, 64, 0.057502246181], ['errors', 1, 15, 0.075, '1001', 4, 60, 0.053908355795], ['append', 2, 9, 0.045, '1010', 4, 36, 0.032345013477], ['key', 3, 8, 0.04, '10110', 5, 40, 0.035938903863], ['path', 4, 8, 0.04, '10111', 5, 40, 0.035938903863], ['limits', 5, 7, 0.035, '11000', 5, 35, 0.031446540881], ['v', 6, 7, 0.035, '11001', 5, 35, 0.031446540881], ['contract', 7, 6, 0.03, '11010', 5, 30, 0.026954177898], ['parent', 8, 6, 0.03, '11011', 5, 30, 0.026954177898], ['want', 9, 6, 0.03, '11100', 5, 30, 0.026954177898]], [['__name__', 43, 1, 0.005, '00010111', 8, 8, 0.007187780773], ['count', 44, 1, 0.005, '00011000', 8, 8, 0.007187780773], ['dict', 45, 1, 0.005, '00011001', 8, 8, 0.007187780773], ['dumps', 46, 1, 0.005, '00011010', 8, 8, 0.007187780773], ['ensure_ascii', 47, 1, 0.005, '00011011', 8, 8, 0.007187780773], ['enumerate', 48, 1, 0.005, '00011100', 8, 8, 0.007187780773], ['exit', 49, 1, 0.005, '00011101', 8, 8, 0.007187780773], ['file', 50, 1, 0.005, '00011110', 8, 8, 0.007187780773], ['float', 51, 1, 0.005, '00011111', 8, 8, 0.007187780773], ['isfinite', 52, 1, 0.005, '00001000', 8, 8, 0.007187780773]], [[1, 'EXPECTED', 2, 29, 2, 3, '0010110', 7], [2, 'PID', 2, 30, 2, 4, '0010111', 7], [3, 'REQUIRED_SIGNALS', 2, 31, 2, 5, '0011000', 7], [4, 'check', 5, 10, 0, 10, '11101', 5], [5, 'contract', 6, 7, 0, 7, '11010', 5], [6, 'errors', 15, 1, 0, 1, '1001', 4], [7, 'names', 2, 38, 2, 12, '0011111', 7], [8, 'get', 16, 0, 0, 0, '1000', 4], [9, 's', 2, 40, 3, 1, '0001001', 7], [10, 's', 2, 40, 3, 1, '0001001', 7]], [[191, 'errors', 15, 1, 0, 1, '1001', 4], [192, 'print', 4, 16, 1, 3, '010110', 6], [193, 'e', 2, 33, 2, 7, '0011010', 7], [194, 'print', 4, 16, 1, 3, '010110', 6], [195, 'errors', 15, 1, 0, 1, '1001', 4], [196, 'errors', 15, 1, 0, 1, '1001', 4], [197, '__name__', 1, 43, 3, 4, '00010111', 8], [198, 'exit', 1, 49, 3, 10, '00011101', 8], [199, 'sys', 3, 28, 2, 2, '001010', 6], [200, 'main', 2, 37, 2, 11, '0011110', 7]], [[1, 7, 7.0, 0.0, 0.0, 0.0, 0.0], [2, 14, 7.0, 7.0, 2.0, 0.0, 1.0], [4, 26, 6.5, 12.0, 1.857142857143, -0.5, 0.928571428571], [8, 46, 5.75, 20.0, 1.769230769231, -0.75, 0.884615384615], [16, 95, 5.9375, 49.0, 2.065217391304, 0.1875, 1.032608695652], [32, 178, 5.5625, 83.0, 1.873684210526, -0.375, 0.936842105263], [64, 333, 5.203125, 155.0, 1.870786516854, -0.359375, 0.935393258427], [128, 698, 5.453125, 365.0, 2.096096096096, 0.25, 1.048048048048], [200, 1113, 5.565, 415.0, 1.594555873926, 0.111875, 1.020515759312]], True, 1113, [[[1, 3550, 17.75], [2, 2027, 10.135], [3, 1582, 7.91], [4, 1369, 6.845], [5, 1267, 6.335], [6, 1203, 6.015], [8, 1144, 5.72], [10, 1123, 5.615], [12, 1115, 5.575], [16, 1136, 5.68], [24, 1165, 5.825], [32, 1238, 6.19], [48, 1287, 6.435], [64, 1400, 7.0]], 14, 1114, 1, [4, 16, 1136, 5.68, 0.115, 1.020664869721], [16.75, 12, 1115, 5.575, 0.01, 1.001796945193]], [['fixed', 1200.0, -87.0, 0.9275, 87.0], ['bytes8', 1600.0, -487.0, 0.695625, 487.0], ['huffman', 1099.0, 14.0, 1.012738853503, -14.0], ['arithmetic-ideal', 1089.402632092141, 23.597367907859, 1.021660832472, -23.597367907859], ['arithmetic-terminated', 1091.402632092141, 21.597367907859, 1.019788634618, -21.597367907859], ['lz78', 1426.0, -313.0, 0.780504908836, 313.0], ['bwt-mtf', 1025.936659513045, 87.063340486955, 1.08486229601, -87.063340486955], ['ppm', 1153.608215267324, -40.608215267324, 0.964798954506, 40.608215267324], ['ctw', 1076.150363622628, 36.849636377372, 1.03424208886, -36.849636377372], ['repair', 1239.0, -126.0, 0.898305084746, 126.0], ['dmc', 1250.039640685896, -137.039640685896, 0.890371764042, 137.039640685896], ['rans', 1120.0, -7.0, 0.99375, 7.0], ['tans', 1101.0, 12.0, 1.010899182561, -12.0]], [['elias-gamma', 1410, 7.05, 1.602986839539, 1.485, 1.266846361186, 297], ['elias-delta', 1433, 7.165, 1.717986839539, 1.6, 1.287511230907, 320], ['elias-omega', 1582, 7.91, 2.462986839539, 2.345, 1.421383647799, 469], ['fibonacci', 1250, 6.25, 0.802986839539, 0.685, 1.123090745732, 137], ['unary', 3550, 17.75, 12.302986839539, 12.185, 3.18957771788, 2437]]], [[['rank-id-asc', 200, 59, 18, 1273, 6.365, True, 0.8, 1.143755615454, '10000'], ['rank-freq-asc', 200, 59, 27, 1345, 6.725, True, 1.16, 1.208445642408, '10000'], ['rank-first-occurrence', 200, 59, 16, 1199, 5.995, True, 0.43, 1.077268643306, '10000'], ['rank-last-occurrence', 200, 59, 19, 1274, 6.37, True, 0.805, 1.14465408805, '10000'], ['fixed-m-1', 200, 59, 1, 3550, 17.75, True, 12.185, 3.18957771788, '1'], ['fixed-m-2', 200, 59, 2, 2027, 10.135, True, 4.57, 1.821203953279, '10'], ['fixed-m-4', 200, 59, 4, 1369, 6.845, True, 1.28, 1.230008984726, '100'], ['fixed-m-8', 200, 59, 8, 1144, 5.72, True, 0.155, 1.027852650494, '1000'], ['fixed-m-16', 200, 59, 16, 1136, 5.68, True, 0.115, 1.020664869721, '10000'], ['fixed-m-32', 200, 59, 32, 1238, 6.19, True, 0.625, 1.112309074573, '100000'], ['unary-ones-then-zero', 200, 59, 13, 1113, 5.565, True, 0.0, 1.0, '0000'], ['reversed', 200, 59, 13, 1113, 5.565, True, 0.0, 1.0, '1000'], ['hapax-merged', 200, 44, 10, 1059, 5.295, True, -0.27, 0.951482479784, '1000'], ['hapax-removed', 184, 43, 9, 979, 5.320652173913, True, -0.244347826087, 0.956092034845, '1000'], ['dis-merged', 200, 44, 10, 1059, 5.295, True, -0.27, 0.951482479784, '1000'], ['cap-2-overflow', 200, 60, 15, 1030, 5.15, True, -0.415, 0.925426774483, '1000'], ['cap-5-overflow', 200, 60, 15, 1109, 5.545, True, -0.02, 0.996406109614, '1000'], ['cap-10-overflow', 200, 60, 13, 1132, 5.66, True, 0.095, 1.017070979335, '1000']], [['N-half', 11.13, 5.565, 2.0], ['N-double', 2.7825, -2.7825, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 60, 13, 1122, 5.582089552239, True, 0.017089552239, 1.003070898875, '1000'], ['remove-first-hapax', 199, 58, 13, 1104, 5.547738693467, True, -0.017261306533, 0.99689823782, '1000']], [5.505, 1089, 5.6, 136, 6.250198203429, 10, 6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.535514950468, 0.075993544714, -0.328214269709, 0.051144379892, -0.037146696895, -0.117986839539, -0.019502373515, -0.418662525139, 0.155773586132, -0.305113891886, -0.100271038618, -0.186719697373, -0.289622972313, 0.092868400722, 0.09120394139, 0.073337971448, 0.127212620285, 0.132611305801, 0.175182200038, 0.169774216899, -0.527586038357, 0.903770898388, 1.013655623489, 0.941021694572, 1.00919036476, 0.993324942157, 0.978798411583, 0.996495530366, 0.924768638789, 1.027991659682, 0.945172705861, 0.981981843914, 0.966447493733, 0.947956339207, 1.016687942628, 1.016388848408, 1.013178431527, 1.022859410653, 1.023829524852, 1.031479281229, 1.030507496298, 0.905195680439, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -6.064230701093, 0.860559329923, -3.716734797347, 0.579164631083, -0.420653316138, -1.336096058632, -0.220847040984, -4.740980874816, 1.763997368542, -3.455143556473, -1.135480363875, -2.114434564938, -3.279722664896, 1.051652071205, 1.032803549092, 0.830487323689, 1.440569823172, 1.501705136793, 1.98378266532, 1.922542064369, -5.974442820831, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 20.802456846894, 19.659599704037, 27.579599704037, 29.629247945243, 20.018331526286, 16.790034486646, 24.068628180327, 61.943050408263, 27.926054853129, 12.659599704037, 12.659599704037, -36.393528678533, -43.168470286962, -47.045400295963, 1.439422918202, 1.415281653326, 1.582580618914, 1.62587658237, 1.422859363274, 1.354666086085, 1.50841623708, 2.308460638715, 1.589899001245, 1.267416405964, 1.267416405964, 0.231237411365, 0.088126208966, 0.006231463996], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.118598382749, 0.118598382749, 8.25, 50.5, 3.4375], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.177897574124, 0.296495956873, 7.071428571429, 35.5, 2.285714285714], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.145552560647, 0.44204851752, 6.0, 24.0, 1.333333333333], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.176100628931, 0.618149146451, 5.444444444444, 15.0, 0.777777777778], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.022461814915, 0.640610961366, 5.0, 10.0, 0.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.080862533693, 0.721473495058, 5.0, 8.0, 0.0], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.062893081761, 0.784366576819, 5.0, 5.5, 0.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.071877807727, 0.856244384546, 5.0, 3.5, 0.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.032345013477, 0.888589398023, 4.0, 2.0, 0.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.888589398023, 0.0, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.111410601977, 1.0, 4.0, 0.5, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 11, '11110', 5, 20, 0.017969451932, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 20, '011010', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 2, '1010', 4, 36, 0.032345013477, 5.451502606223, 0.004489445762, 1.000824203216, 5.572864321608, 0.007864321608, 1.001413175491, 13, 5.426437828822, -0.020575331639, 0.996222639632, 5.549738219895, -0.015261780105, 0.99725754176, 13], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 12, '11111', 5, 20, 0.017969451932, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 13, '01000', 5, 20, 0.017969451932, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 10, '11101', 5, 25, 0.022461814915, 5.446881075878, -0.000132084582, 0.999975751007, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.413694593809, -0.033318566651, 0.993883149229, 5.533333333333, -0.031666666667, 0.994309673555, 13], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 21, '011011', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 7, '11010', 5, 30, 0.026954177898, 5.448340845001, 0.001327684541, 1.000243745426, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.415073507865, -0.031939652596, 0.99413629972, 5.536082474227, -0.028917525773, 0.994803679106, 13], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 1, '1001', 4, 60, 0.053908355795, 5.455377304777, 0.008364144317, 1.001535546926, 5.572864321608, 0.007864321608, 1.001413175491, 13, 5.473190936578, 0.026177776117, 1.004805895515, 5.6, 0.035, 1.006289308176, 13], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 22, '011100', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 0, '1000', 4, 64, 0.057502246181, 5.455860978348, 0.008847817887, 1.001624343035, 5.572864321608, 0.007864321608, 1.001413175491, 13, 5.483515185064, 0.036502024603, 1.006701291796, 5.608695652174, 0.043695652174, 1.007851869214, 13], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 14, '01001', 5, 20, 0.017969451932, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 15, '01010', 5, 20, 0.017969451932, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 23, '011101', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 24, '011110', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 25, '011111', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 3, '10110', 5, 40, 0.035938903863, 5.450594015935, 0.003580855474, 1.000657397985, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.421584345186, -0.025428815275, 0.995331603849, 5.541666666667, -0.023333333333, 0.995807127883, 13], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5, '11000', 5, 35, 0.031446540881, 5.449554789324, 0.002541628863, 1.000466609642, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.417756926344, -0.029256234117, 0.994628940071, 5.538860103627, -0.026139896373, 0.995302803886, 13], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 26, '001000', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 8, '11011', 5, 30, 0.026954177898, 5.448340845001, 0.001327684541, 1.000243745426, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.415073507865, -0.031939652596, 0.99413629972, 5.536082474227, -0.028917525773, 0.994803679106, 13], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 4, '10111', 5, 40, 0.035938903863, 5.450594015935, 0.003580855474, 1.000657397985, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.421584345186, -0.025428815275, 0.995331603849, 5.541666666667, -0.023333333333, 0.995807127883, 13], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 16, '010110', 6, 24, 0.021563342318, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 27, '001001', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 17, '010111', 6, 24, 0.021563342318, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 28, '001010', 6, 18, 0.016172506739, 5.442585834812, -0.004427325649, 0.99918720122, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.41589081255, -0.031122347911, 0.994286346114, 5.532994923858, -0.032005076142, 0.994248863227, 13], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 6, '11001', 5, 35, 0.031446540881, 5.449554789324, 0.002541628863, 1.000466609642, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.417756926344, -0.029256234117, 0.994628940071, 5.538860103627, -0.026139896373, 0.995302803886, 13], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 18, '011000', 6, 24, 0.021563342318, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 9, '11100', 5, 30, 0.026954177898, 5.448340845001, 0.001327684541, 1.000243745426, 5.56783919598, 0.00283919598, 1.000510187957, 13, 5.415073507865, -0.031939652596, 0.99413629972, 5.536082474227, -0.028917525773, 0.994803679106, 13], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 19, '011001', 6, 24, 0.021563342318, 5.445049277001, -0.00196388346, 0.999639456818, 5.562814070352, -0.002185929648, 0.999607200423, 13, 5.413849610121, -0.033163550339, 0.993911608186, 5.530612244898, -0.034387755102, 0.993820708877, 13]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.025912665949, -0.032005076142, -0.034387755102, 0.043695652174], [0.000239993069, -0.002185929648, -0.002185929648, 0.007864321608]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 0, 4, 0.043695652174, 0.007864321608], ['errors', 15, 3.736965594166, 1, 4, 0.035, 0.007864321608], ['append', 9, 4.473931188332, 2, 4, -0.015261780105, 0.007864321608], ['key', 8, 4.643856189775, 3, 5, -0.023333333333, 0.00283919598], ['path', 8, 4.643856189775, 4, 5, -0.023333333333, 0.00283919598], ['limits', 7, 4.836501267717, 5, 5, -0.026139896373, 0.00283919598], ['v', 7, 4.836501267717, 6, 5, -0.026139896373, 0.00283919598], ['contract', 6, 5.058893689054, 7, 5, -0.028917525773, 0.00283919598], ['parent', 6, 5.058893689054, 8, 5, -0.028917525773, 0.00283919598], ['want', 6, 5.058893689054, 9, 5, -0.028917525773, 0.00283919598]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 20, 6, -0.032005076142, -0.002185929648], ['cols', 3, 6.058893689054, 21, 6, -0.032005076142, -0.002185929648], ['freeze', 3, 6.058893689054, 22, 6, -0.032005076142, -0.002185929648], ['isinstance', 3, 6.058893689054, 23, 6, -0.032005076142, -0.002185929648], ['items', 3, 6.058893689054, 24, 6, -0.032005076142, -0.002185929648], ['json', 3, 6.058893689054, 25, 6, -0.032005076142, -0.002185929648], ['missing', 3, 6.058893689054, 26, 6, -0.032005076142, -0.002185929648], ['resolve', 3, 6.058893689054, 27, 6, -0.032005076142, -0.002185929648], ['sys', 3, 6.058893689054, 28, 6, -0.032005076142, -0.002185929648], ['Path', 4, 5.643856189775, 11, 5, -0.034387755102, -0.002185929648]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-golomb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

