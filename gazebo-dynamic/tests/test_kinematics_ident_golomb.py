"""Identifier-golomb parity for kinematics.py (Issue #6710, static, no sim).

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


class TestKinematicsIdentGolomb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 14, 1110, 5.522388059701, 0.169231348533, 1.031613374624, 0.969355404455, 366, 0.32972972973, 744, 0.67027027027, [[[0, 108, 0.537313432836], [1, 43, 0.213930348259], [2, 30, 0.149253731343], [3, 18, 0.089552238806], [4, 2, 0.009950248756]], [0.820895522388, 0.0, 1.049880919109, 0.0, 4.0]], [[[0, 36, 0.179104477612], [1, 24, 0.119402985075], [2, 16, 0.07960199005], [3, 15, 0.074626865672], [4, 13, 0.064676616915], [5, 12, 0.059701492537], [6, 11, 0.054726368159], [7, 11, 0.054726368159], [8, 11, 0.054726368159], [9, 11, 0.054726368159], [10, 11, 0.054726368159], [11, 10, 0.049751243781], [12, 10, 0.049751243781], [13, 10, 0.049751243781]], 5.039800995025, 0, 13], [[5.522388059701, 5.0, 1.188981866666, 4.0, 8.0], [4.0, 4.0, 5.0, 5.0, 5.0, 6.0, 6.0, 7.0, 7.0], [[4, 41, 0.203980099502], [5, 74, 0.36815920398], [6, 42, 0.208955223881], [7, 28, 0.139303482587], [8, 16, 0.07960199005]]], [['np', 0, 26, 0.129353233831, '1000', 4, 104, 0.093693693694], ['p', 1, 15, 0.074626865672, '1001', 4, 60, 0.054054054054], ['array', 2, 9, 0.044776119403, '10100', 5, 45, 0.040540540541], ['phi', 3, 8, 0.039800995025, '10101', 5, 40, 0.036036036036], ['u', 4, 7, 0.034825870647, '10110', 5, 35, 0.031531531532], ['qs', 5, 6, 0.029850746269, '10111', 5, 30, 0.027027027027], ['ValueError', 6, 5, 0.024875621891, '11000', 5, 25, 0.022522522523], ['du', 7, 5, 0.024875621891, '11001', 5, 25, 0.022522522523], ['dz', 8, 5, 0.024875621891, '11010', 5, 25, 0.022522522523], ['h2', 9, 5, 0.024875621891, '11011', 5, 25, 0.022522522523]], [['__name__', 46, 1, 0.004975124378, '00010110', 8, 8, 0.007207207207], ['abs', 47, 1, 0.004975124378, '00010111', 8, 8, 0.007207207207], ['arctan2', 48, 1, 0.004975124378, '00011000', 8, 8, 0.007207207207], ['asarray', 49, 1, 0.004975124378, '00011001', 8, 8, 0.007207207207], ['deg2rad', 50, 1, 0.004975124378, '00011010', 8, 8, 0.007207207207], ['enumerate', 51, 1, 0.004975124378, '00011011', 8, 8, 0.007207207207], ['float', 52, 1, 0.004975124378, '00011100', 8, 8, 0.007207207207], ['key', 53, 1, 0.004975124378, '00011101', 8, 8, 0.007207207207], ['linalg', 54, 1, 0.004975124378, '00011110', 8, 8, 0.007207207207], ['norm', 55, 1, 0.004975124378, '00011111', 8, 8, 0.007207207207]], [[1, 'Rb', 2, 31, 2, 3, '0010101', 7], [2, 'Rp', 3, 17, 1, 3, '010101', 6], [3, 'L1', 4, 12, 0, 12, '11110', 5], [4, 'L2', 3, 15, 1, 1, '01001', 5], [5, 'ZB', 2, 32, 2, 4, '0010110', 7], [6, 'PHIS', 3, 16, 1, 2, '010100', 6], [7, 'deg2rad', 1, 50, 3, 8, '00011010', 8], [8, 'np', 26, 0, 0, 0, '1000', 4], [9, 'ik', 2, 37, 2, 9, '0011011', 7], [10, 'p', 15, 1, 0, 1, '1001', 4]], [[192, 'u', 7, 4, 0, 4, '10110', 5], [193, 'print', 2, 40, 2, 12, '0011110', 7], [194, 'i', 3, 26, 1, 12, '011110', 6], [195, 'round', 2, 42, 3, 0, '0001000', 7], [196, 'norm', 1, 55, 3, 13, '00011111', 8], [197, 'linalg', 1, 54, 3, 12, '00011110', 8], [198, 'np', 26, 0, 0, 0, '1000', 4], [199, 'e', 4, 14, 1, 0, '01000', 5], [200, 'i', 3, 26, 1, 12, '011110', 6], [201, 'A', 4, 11, 0, 11, '11101', 5]], [[1, 7, 7.0, 0.0, 0.0, 0.0, 0.0], [2, 13, 6.5, 6.0, 1.857142857143, -0.5, 0.928571428571], [4, 23, 5.75, 10.0, 1.769230769231, -0.75, 0.884615384615], [8, 48, 6.0, 25.0, 2.086956521739, 0.25, 1.04347826087], [16, 95, 5.9375, 47.0, 1.979166666667, -0.0625, 0.989583333333], [32, 176, 5.5, 81.0, 1.852631578947, -0.4375, 0.926315789474], [64, 342, 5.34375, 166.0, 1.943181818182, -0.15625, 0.971590909091], [128, 701, 5.4765625, 359.0, 2.049707602339, 0.1328125, 1.02485380117], [201, 1110, 5.522388059701, 409.0, 1.583452211127, 0.045825559701, 1.008367577235]], True, 1110, [[[1, 3524, 17.532338308458], [2, 2017, 10.034825870647], [3, 1572, 7.820895522388], [4, 1369, 6.810945273632], [5, 1265, 6.293532338308], [6, 1200, 5.970149253731], [8, 1148, 5.71144278607], [10, 1122, 5.582089552239], [12, 1113, 5.537313432836], [16, 1141, 5.676616915423], [24, 1167, 5.805970149254], [32, 1246, 6.199004975124], [48, 1292, 6.427860696517], [64, 1407, 7.0]], 13, 1111, 1, [4, 16, 1141, 5.676616915423, 0.154228855721, 1.027927927928], [16.532338308458, 12, 1113, 5.537313432836, 0.014925373134, 1.002702702703]], [['fixed', 1206.0, -96.0, 0.92039800995, 96.0], ['bytes8', 1608.0, -498.0, 0.690298507463, 498.0], ['huffman', 1082.0, 28.0, 1.025878003697, -28.0], ['arithmetic-ideal', 1075.984498944821, 34.015501055179, 1.031613374624, -34.015501055179], ['arithmetic-terminated', 1077.984498944821, 32.015501055179, 1.029699407632, -32.015501055179], ['lz78', 1374.0, -264.0, 0.807860262009, 264.0], ['bwt-mtf', 1038.47432397921, 71.52567602079, 1.068875728912, -71.52567602079], ['ppm', 1200.053111120161, -90.053111120161, 0.92495906199, 90.053111120161], ['ctw', 1099.429400507843, 10.570599492157, 1.009614623265, -10.570599492157], ['repair', 1274.0, -164.0, 0.871271585557, 164.0], ['dmc', 1248.536203670744, -138.536203670744, 0.889041100079, 138.536203670744], ['rans', 1104.0, 6.0, 1.005434782609, -6.0], ['tans', 1088.0, 22.0, 1.020220588235, -22.0]], [['elias-gamma', 1365, 6.791044776119, 1.437888064951, 1.268656716418, 1.22972972973, 255], ['elias-delta', 1383, 6.880597014925, 1.527440303757, 1.358208955224, 1.245945945946, 273], ['elias-omega', 1527, 7.597014925373, 2.243858214205, 2.074626865672, 1.375675675676, 417], ['fibonacci', 1222, 6.07960199005, 0.726445278881, 0.557213930348, 1.100900900901, 112], ['unary', 3524, 17.532338308458, 12.179181597289, 12.009950248756, 3.174774774775, 2414]]], [[['rank-id-asc', 201, 58, 25, 1296, 6.44776119403, True, 0.925373134328, 1.167567567568, '10000'], ['rank-freq-asc', 201, 58, 26, 1345, 6.691542288557, True, 1.169154228856, 1.211711711712, '10000'], ['rank-first-occurrence', 201, 58, 16, 1208, 6.009950248756, True, 0.487562189055, 1.088288288288, '10000'], ['rank-last-occurrence', 201, 58, 25, 1317, 6.55223880597, True, 1.029850746269, 1.186486486486, '10000'], ['fixed-m-1', 201, 58, 1, 3524, 17.532338308458, True, 12.009950248756, 3.174774774775, '1'], ['fixed-m-2', 201, 58, 2, 2017, 10.034825870647, True, 4.512437810945, 1.817117117117, '10'], ['fixed-m-4', 201, 58, 4, 1369, 6.810945273632, True, 1.28855721393, 1.233333333333, '100'], ['fixed-m-8', 201, 58, 8, 1148, 5.71144278607, True, 0.189054726368, 1.034234234234, '1000'], ['fixed-m-16', 201, 58, 16, 1141, 5.676616915423, True, 0.154228855721, 1.027927927928, '10000'], ['fixed-m-32', 201, 58, 32, 1246, 6.199004975124, True, 0.676616915423, 1.122522522523, '100000'], ['unary-ones-then-zero', 201, 58, 14, 1110, 5.522388059701, True, 0.0, 1.0, '0000'], ['reversed', 201, 58, 14, 1110, 5.522388059701, True, 0.0, 1.0, '1000'], ['hapax-merged', 201, 47, 11, 1074, 5.34328358209, True, -0.179104477612, 0.967567567568, '1000'], ['hapax-removed', 189, 46, 11, 1011, 5.349206349206, True, -0.173181710495, 0.96864006864, '1000'], ['dis-merged', 201, 47, 11, 1074, 5.34328358209, True, -0.179104477612, 0.967567567568, '1000'], ['cap-2-overflow', 201, 59, 15, 1040, 5.174129353234, True, -0.348258706468, 0.936936936937, '1000'], ['cap-5-overflow', 201, 59, 15, 1111, 5.52736318408, True, 0.004975124378, 1.000900900901, '1000'], ['cap-10-overflow', 201, 59, 13, 1129, 5.616915422886, True, 0.094527363184, 1.017117117117, '1000']], [['N-half', 11.044776119403, 5.522388059701, 2.0], ['N-double', 2.761194029851, -2.761194029851, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 59, 14, 1119, 5.539603960396, True, 0.017215900695, 1.00311747391, '1000'], ['remove-first-hapax', 200, 57, 13, 1102, 5.51, True, -0.012388059701, 0.997756756757, '1000']], [5.412935323383, 1076, 5.492537313433, 134, 6.211622903835, 9, 6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.54648238398, -0.089703178536, -0.475609924325, -0.018408257429, -0.081137416544, -0.169231348533, -0.029683402024, -0.391872835836, 0.043885452627, -0.352580416463, -0.13458445957, -0.22756172374, -0.336491930828, 0.049579963395, 0.035329888608, 0.01879405061, 0.109982252878, 0.022813393605, 0.148202531299, 0.102220883837, -0.800543244843, 0.901042379117, 0.983756451454, 0.91387604073, 0.996666612844, 0.985307548896, 0.969355404455, 0.994624897471, 0.92903924324, 1.007946825205, 0.936154357019, 0.975629300564, 0.958792877053, 0.939067677391, 1.008977993372, 1.006397574424, 1.003403247002, 1.019915705251, 1.004131073977, 1.026836674587, 1.018510268154, 0.855036763772, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -5.47231910832, -0.898262107563, -4.762622461928, -0.184335052392, -0.812487004102, -1.694634574607, -0.297241142364, -3.924103082634, 0.439456436343, -3.530639974489, -1.34769048624, -2.278738355799, -3.369534456825, 0.496479646976, 0.353783452479, 0.188198275534, 1.101330988234, 0.228446832707, 1.484057981934, 1.023610846914, -8.016412283762, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 16.537414191949, 15.919767133126, 23.977712699412, 20.096717674536, 19.420297633663, 15.719953874489, 16.368385173839, 66.505499298332, 29.001788089656, 24.037414191949, 24.037414191949, -35.214570940307, -41.871581236071, -45.67402859412, 1.359801649564, 1.346363609733, 1.521678932503, 1.437240797514, 1.422524044116, 1.342016307354, 1.356124114561, 2.446948602415, 1.630986868554, 1.522977847511, 1.522977847511, 0.233842693547, 0.089007276246, 0.006278089208], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.086486486486, 0.086486486486, 8.0, 51.5, 3.166666666667], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.205405405405, 0.291891891892, 7.125, 37.5, 2.25], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.240540540541, 0.532432432432, 5.933333333333, 22.0, 1.133333333333], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.072072072072, 0.604504504505, 5.0, 12.5, 0.25], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.112612612613, 0.717117117117, 5.0, 8.0, 0.0], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.027027027027, 0.744144144144, 5.0, 5.0, 0.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031531531532, 0.775675675676, 5.0, 4.0, 0.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.036036036036, 0.811711711712, 5.0, 3.0, 0.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.040540540541, 0.852252252252, 5.0, 2.0, 0.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.852252252252, 0.0, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.147747747748, 1.0, 4.0, 0.5, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 11, '11101', 5, 20, 0.018018018018, 5.350697297353, -0.002459413815, 0.999540567566, 5.525, 0.002611940299, 1.000472972973, 14, 5.31810821041, -0.035048500758, 0.993452741504, 5.492385786802, -0.030002272899, 0.994567155988, 13], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 12, '11110', 5, 20, 0.018018018018, 5.350697297353, -0.002459413815, 0.999540567566, 5.525, 0.002611940299, 1.000472972973, 14, 5.31810821041, -0.035048500758, 0.993452741504, 5.492385786802, -0.030002272899, 0.994567155988, 13], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 15, '01001', 5, 15, 0.013513513514, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 16, '010100', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 17, '010101', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 18, '010110', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 6, '11000', 5, 25, 0.022522522523, 5.352519937236, -0.000636773932, 0.999881047022, 5.525, 0.002611940299, 1.000472972973, 14, 5.31742795377, -0.035728757398, 0.99332566571, 5.494897959184, -0.027490100518, 0.995022062879, 13], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 19, '010111', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 2, '10100', 5, 45, 0.040540540541, 5.357118359929, 0.003961648761, 1.000740058432, 5.525, 0.002611940299, 1.000472972973, 14, 5.327943927965, -0.025212783203, 0.995290109264, 5.510416666667, -0.011971393035, 0.997832207207, 13], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 20, '011000', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21, '011001', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 22, '011010', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 23, '011011', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 13, '11111', 5, 20, 0.018018018018, 5.350697297353, -0.002459413815, 0.999540567566, 5.525, 0.002611940299, 1.000472972973, 14, 5.31810821041, -0.035048500758, 0.993452741504, 5.492385786802, -0.030002272899, 0.994567155988, 13], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 24, '011100', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 7, '11001', 5, 25, 0.022522522523, 5.352519937236, -0.000636773932, 0.999881047022, 5.525, 0.002611940299, 1.000472972973, 14, 5.31742795377, -0.035728757398, 0.99332566571, 5.494897959184, -0.027490100518, 0.995022062879, 13], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 8, '11010', 5, 25, 0.022522522523, 5.352519937236, -0.000636773932, 0.999881047022, 5.525, 0.002611940299, 1.000472972973, 14, 5.31742795377, -0.035728757398, 0.99332566571, 5.494897959184, -0.027490100518, 0.995022062879, 13], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 14, '01000', 5, 20, 0.018018018018, 5.350697297353, -0.002459413815, 0.999540567566, 5.525, 0.002611940299, 1.000472972973, 14, 5.31810821041, -0.035048500758, 0.993452741504, 5.492385786802, -0.030002272899, 0.994567155988, 13], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 25, '011101', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 9, '11011', 5, 25, 0.022522522523, 5.352519937236, -0.000636773932, 0.999881047022, 5.525, 0.002611940299, 1.000472972973, 14, 5.31742795377, -0.035728757398, 0.99332566571, 5.494897959184, -0.027490100518, 0.995022062879, 13], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 26, '011110', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 27, '011111', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 0, '1000', 4, 104, 0.093693693694, 5.365046874501, 0.011890163332, 1.00222114987, 5.53, 0.007611940299, 1.001378378378, 14, 5.510265635772, 0.157108924604, 1.029348837159, 5.657142857143, 0.134754797441, 1.024401544402, 13], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 1, '1001', 4, 60, 0.054054054054, 5.360973684991, 0.007816973822, 1.001460254994, 5.53, 0.007611940299, 1.001378378378, 14, 5.371021542033, 0.017864830864, 1.003337251612, 5.559139784946, 0.036751725245, 1.006655042139, 13], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 28, '001000', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 3, '10101', 5, 40, 0.036036036036, 5.356214312592, 0.003057601424, 1.000571177268, 5.525, 0.002611940299, 1.000472972973, 14, 5.323664856013, -0.029491855155, 0.994490754382, 5.502590673575, -0.019797386126, 0.996415067918, 13], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5, '10111', 5, 30, 0.027027027027, 5.353972407513, 0.000815696345, 1.000152376698, 5.525, 0.002611940299, 1.000472972973, 14, 5.31826818053, -0.034888530638, 0.993482624829, 5.497435897436, -0.024952162266, 0.995481635482, 13], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 10, '11100', 5, 25, 0.022522522523, 5.352519937236, -0.000636773932, 0.999881047022, 5.525, 0.002611940299, 1.000472972973, 14, 5.31742795377, -0.035728757398, 0.99332566571, 5.494897959184, -0.027490100518, 0.995022062879, 13], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 29, '001001', 6, 18, 0.016216216216, 5.348246172375, -0.004910538793, 0.999082683535, 5.52, -0.002388059701, 0.999567567568, 13, 5.320659632807, -0.032497078361, 0.993929361662, 5.489898989899, -0.032489069803, 0.994116844117, 13], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 4, '10110', 5, 35, 0.031531531532, 5.355180282114, 0.002023570946, 1.000378014517, 5.525, 0.002611940299, 1.000472972973, 14, 5.320400437405, -0.032756273763, 0.993880942492, 5.5, -0.022388059701, 0.995945945946, 13]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.021746603989, -0.031245671351, -0.032489069803, 0.134754797441], [0.000445273632, 0.000111940299, -0.002388059701, 0.007611940299]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 0, 4, 0.134754797441, 0.007611940299], ['p', 15, 3.74416109557, 1, 4, 0.036751725245, 0.007611940299], ['array', 9, 4.481126689737, 2, 5, -0.011971393035, 0.002611940299], ['phi', 8, 4.651051691179, 3, 5, -0.019797386126, 0.002611940299], ['u', 7, 4.843696769121, 4, 5, -0.022388059701, 0.002611940299], ['qs', 6, 5.066089190458, 5, 5, -0.024952162266, 0.002611940299], ['ValueError', 5, 5.329123596292, 6, 5, -0.027490100518, 0.002611940299], ['du', 5, 5.329123596292, 7, 5, -0.027490100518, 0.002611940299], ['dz', 5, 5.329123596292, 8, 5, -0.027490100518, 0.002611940299], ['h2', 5, 5.329123596292, 9, 5, -0.027490100518, 0.002611940299]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 15, 5, -0.032489069803, -0.002388059701], ['PHIS', 3, 6.066089190458, 16, 6, -0.032489069803, -0.002388059701], ['Rp', 3, 6.066089190458, 17, 6, -0.032489069803, -0.002388059701], ['S', 3, 6.066089190458, 18, 6, -0.032489069803, -0.002388059701], ['a', 3, 6.066089190458, 19, 6, -0.032489069803, -0.002388059701], ['b', 3, 6.066089190458, 20, 6, -0.032489069803, -0.002388059701], ['base', 3, 6.066089190458, 21, 6, -0.032489069803, -0.002388059701], ['c', 3, 6.066089190458, 22, 6, -0.032489069803, -0.002388059701], ['cos', 3, 6.066089190458, 23, 6, -0.032489069803, -0.002388059701], ['dt', 3, 6.066089190458, 24, 6, -0.032489069803, -0.002388059701]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-golomb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

