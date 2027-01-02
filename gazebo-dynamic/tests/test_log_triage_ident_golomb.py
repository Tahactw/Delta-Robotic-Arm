"""Identifier-golomb parity for log_triage.py (Issue #6711, static, no sim).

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


class TestLogTriageIdentGolomb(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 40, 7701, 7.244590780809, 0.117146155893, 1.016435926487, 0.983829844992, 2080, 0.270094792884, 5621, 0.729905207116, [[[0, 541, 0.508936970837], [1, 235, 0.2210724365], [2, 142, 0.133584195673], [3, 89, 0.083725305738], [4, 49, 0.046095954845], [5, 7, 0.006585136406]], [0.956726246472, 0.0, 1.223019030034, 0.0, 5.0]], [[[0, 52, 0.048918156162], [1, 48, 0.045155221072], [2, 46, 0.043273753528], [3, 43, 0.040451552211], [4, 41, 0.038570084666], [5, 39, 0.036688617121], [6, 37, 0.034807149577], [7, 35, 0.032925682032], [8, 32, 0.030103480715], [9, 29, 0.027281279398], [10, 28, 0.026340545626], [11, 28, 0.026340545626], [12, 28, 0.026340545626], [13, 28, 0.026340545626], [14, 27, 0.025399811853], [15, 26, 0.024459078081], [16, 26, 0.024459078081], [17, 25, 0.023518344309], [18, 25, 0.023518344309], [19, 25, 0.023518344309], [20, 24, 0.022577610536], [21, 23, 0.021636876764], [22, 21, 0.019755409219], [23, 21, 0.019755409219], [24, 20, 0.018814675447], [25, 20, 0.018814675447], [26, 20, 0.018814675447], [27, 20, 0.018814675447], [28, 20, 0.018814675447], [29, 20, 0.018814675447], [30, 20, 0.018814675447], [31, 19, 0.017873941675], [32, 19, 0.017873941675], [33, 19, 0.017873941675], [34, 19, 0.017873941675], [35, 19, 0.017873941675], [36, 18, 0.016933207902], [37, 18, 0.016933207902], [38, 18, 0.016933207902], [39, 17, 0.01599247413]], 15.915333960489, 0, 39], [[7.244590780809, 7.0, 1.334260322668, 6.0, 11.0], [6.0, 6.0, 6.0, 7.0, 7.0, 7.0, 8.0, 8.0, 9.0], [[6, 410, 0.38570084666], [7, 287, 0.269990592662], [8, 173, 0.162746942615], [9, 105, 0.098777046096], [10, 65, 0.061147695202], [11, 23, 0.021636876764]]], [['r', 0, 35, 0.032925682032, '100000', 6, 210, 0.02726918582], ['triage', 1, 31, 0.029162746943, '100001', 6, 186, 0.024152707441], ['int', 2, 29, 0.027281279398, '100010', 6, 174, 0.022594468251], ['str', 3, 26, 0.024459078081, '100011', 6, 156, 0.020257109466], ['thresholds', 4, 24, 0.022577610536, '100100', 6, 144, 0.018698870277], ['anomalies', 5, 22, 0.020696142992, '100101', 6, 132, 0.017140631087], ['float', 6, 20, 0.018814675447, '100110', 6, 120, 0.015582391897], ['path', 7, 19, 0.017873941675, '100111', 6, 114, 0.014803272302], ['DataError', 8, 16, 0.015051740357, '101000', 6, 96, 0.012465913518], ['append', 9, 15, 0.014111006585, '101001', 6, 90, 0.011686793923]], [['ArgumentParser', 169, 1, 0.000940733772, '0000101001', 10, 10, 0.001298532658], ['DictReader', 170, 1, 0.000940733772, '0000101010', 10, 10, 0.001298532658], ['Error', 171, 1, 0.000940733772, '0000101011', 10, 10, 0.001298532658], ['Exception', 172, 1, 0.000940733772, '0000101100', 10, 10, 0.001298532658], ['JSONDecodeError', 173, 1, 0.000940733772, '0000101101', 10, 10, 0.001298532658], ['TemporaryDirectory', 174, 1, 0.000940733772, '0000101110', 10, 10, 0.001298532658], ['TypeError', 175, 1, 0.000940733772, '0000101111', 10, 10, 0.001298532658], ['__doc__', 176, 1, 0.000940733772, '0000110000', 10, 10, 0.001298532658], ['__file__', 177, 1, 0.000940733772, '0000110001', 10, 10, 0.001298532658], ['__name__', 178, 1, 0.000940733772, '0000110010', 10, 10, 0.001298532658]], [[1, 'DEFAULT_TORQUE_CAP', 3, 107, 2, 27, '001110011', 9], [2, 'DEFAULT_CLOSURE_WARN_MM', 3, 104, 2, 24, '001110000', 9], [3, 'DEFAULT_CLOSURE_FAIL_MM', 3, 103, 2, 23, '00110111', 8], [4, 'DEFAULT_BURST_ROWS', 3, 102, 2, 22, '00110110', 8], [5, 'DEFAULT_MAX_SATURATION_PCT', 3, 105, 2, 25, '001110001', 9], [6, 'DEFAULT_STALE_GAP_FACTOR', 3, 106, 2, 26, '001110010', 9], [7, 'TORQUE_COLUMNS', 3, 108, 2, 28, '001110100', 9], [8, 'FROZEN_COLUMNS', 2, 129, 3, 9, '000101001', 9], [9, 'REQUIRED_COLUMNS', 2, 131, 3, 11, '000101011', 9], [10, 'TORQUE_COLUMNS', 3, 108, 2, 28, '001110100', 9]], [[1054, 'thresholds', 24, 4, 0, 4, '100100', 6], [1055, 'any', 2, 136, 3, 16, '000110000', 9], [1056, 'anomalies', 22, 5, 0, 5, '100101', 6], [1057, 'r', 35, 0, 0, 0, '100000', 6], [1058, 'r', 35, 0, 0, 0, '100000', 6], [1059, 'results', 7, 48, 1, 8, '0101000', 7], [1060, '__name__', 1, 178, 4, 18, '0000110010', 10], [1061, 'exit', 1, 185, 4, 25, '00001110001', 11], [1062, 'sys', 2, 159, 3, 39, '0001111111', 10], [1063, 'main', 7, 44, 1, 4, '0100100', 7]], [[1, 9, 9.0, 0.0, 0.0, 0.0, 0.0], [2, 18, 9.0, 9.0, 2.0, 0.0, 1.0], [4, 34, 8.5, 16.0, 1.888888888889, -0.5, 0.944444444444], [8, 70, 8.75, 36.0, 2.058823529412, 0.25, 1.029411764706], [16, 132, 8.25, 62.0, 1.885714285714, -0.5, 0.942857142857], [32, 246, 7.6875, 114.0, 1.863636363636, -0.5625, 0.931818181818], [64, 476, 7.4375, 230.0, 1.934959349593, -0.25, 0.967479674797], [128, 930, 7.265625, 454.0, 1.953781512605, -0.171875, 0.976890756303], [256, 1884, 7.359375, 954.0, 2.025806451613, 0.09375, 1.012903225806], [1063, 7701, 7.244590780809, 5817.0, 4.087579617834, -0.114784219191, 0.984402993571]], True, 7701, [[[1, 58661, 55.184383819379], [2, 30664, 28.846660395108], [3, 21676, 20.391345249294], [4, 17201, 16.181561618062], [5, 14702, 13.830667920978], [6, 13046, 12.272812793979], [8, 11008, 10.355597365945], [10, 9947, 9.35747883349], [12, 9259, 8.710253998119], [16, 8462, 7.960489181562], [24, 7877, 7.410159924741], [32, 7741, 7.282220131703], [48, 7712, 7.254938852305], [64, 7943, 7.472248353716]], 41, 7701, 0, [5, 32, 7741, 7.282220131703, 0.037629350894, 1.005194130632], [54.184383819379, 38, 7703, 7.246472248354, 0.001881467545, 1.000259706532]], [['fixed', 8504.0, -803.0, 0.905573847601, 803.0], ['bytes8', 8504.0, -803.0, 0.905573847601, 803.0], ['huffman', 7606.0, 95.0, 1.012490139364, -95.0], ['arithmetic-ideal', 7576.473636285627, 124.526363714373, 1.016435926487, -124.526363714373], ['arithmetic-terminated', 7578.473636285627, 122.526363714373, 1.016167683573, -122.526363714373], ['lz78', 9533.0, -1832.0, 0.807825448442, 1832.0], ['bwt-mtf', 7236.36542113873, 464.63457886127, 1.064208280237, -464.63457886127], ['ppm', 7843.040885569138, -142.040885569138, 0.981889564565, 142.040885569138], ['ctw', 7756.550548993906, -55.550548993906, 0.992838240576, 55.550548993906], ['repair', 8748.0, -1047.0, 0.880315500686, 1047.0], ['dmc', 11801.153584620093, -4100.153584620093, 0.652563323134, 4100.153584620093], ['rans', 7608.0, 93.0, 1.012223974763, -93.0], ['tans', 7594.0, 107.0, 1.014090071109, -107.0]], [['elias-gamma', 10489, 9.8673565381, 2.739911913184, 2.622765757291, 1.362030905077, 2788], ['elias-delta', 9832, 9.249294449671, 2.121849824755, 2.004703668862, 1.27671730944, 2131], ['elias-omega', 11008, 10.355597365945, 3.22815274103, 3.111006585136, 1.429424750032, 3307], ['fibonacci', 8804, 8.282220131703, 1.154775506787, 1.037629350894, 1.143228152188, 1103], ['unary', 58661, 55.184383819379, 48.056939194463, 47.93979303857, 7.617322425659, 50960]]], [[['rank-id-asc', 1063, 207, 64, 8708, 8.191909689558, True, 0.947318908749, 1.13076223867, '1000000'], ['rank-freq-asc', 1063, 207, 64, 9493, 8.930385700847, True, 1.685794920038, 1.232697052331, '1000000'], ['rank-first-occurrence', 1063, 207, 64, 8426, 7.926622765757, True, 0.682031984948, 1.094143617712, '1000000'], ['rank-last-occurrence', 1063, 207, 64, 8898, 8.370649106303, True, 1.126058325494, 1.155434359174, '1000000'], ['fixed-m-1', 1063, 207, 1, 58661, 55.184383819379, True, 47.93979303857, 7.617322425659, '1'], ['fixed-m-2', 1063, 207, 2, 30664, 28.846660395108, True, 21.602069614299, 3.981820542787, '10'], ['fixed-m-4', 1063, 207, 4, 17201, 16.181561618062, True, 8.936970837253, 2.233606025192, '100'], ['fixed-m-8', 1063, 207, 8, 11008, 10.355597365945, True, 3.111006585136, 1.429424750032, '1000'], ['fixed-m-16', 1063, 207, 16, 8462, 7.960489181562, True, 0.715898400753, 1.098818335281, '10000'], ['fixed-m-32', 1063, 207, 32, 7741, 7.282220131703, True, 0.037629350894, 1.005194130632, '100000'], ['unary-ones-then-zero', 1063, 207, 40, 7701, 7.244590780809, True, 0.0, 1.0, '000000'], ['reversed', 1063, 207, 40, 7701, 7.244590780809, True, 0.0, 1.0, '100000'], ['hapax-merged', 1063, 170, 36, 7540, 7.093132643462, True, -0.151458137347, 0.979093624205, '100000'], ['hapax-removed', 1025, 169, 35, 7291, 7.113170731707, True, -0.131420049102, 0.981859562109, '100000'], ['dis-merged', 1063, 170, 36, 7540, 7.093132643462, True, -0.151458137347, 0.979093624205, '100000'], ['cap-2-overflow', 1063, 208, 31, 6662, 6.267168391345, True, -0.977422389464, 0.865082456824, '10000'], ['cap-5-overflow', 1063, 208, 31, 7363, 6.926622765757, True, -0.317968015052, 0.956109596156, '10000'], ['cap-10-overflow', 1063, 208, 31, 7629, 7.1768579492, True, -0.067732831609, 0.990650564862, '10000']], [['N-half', 14.489181561618, 7.244590780809, 2.0], ['N-double', 3.622295390405, -3.622295390405, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 40, 7712, 7.248120300752, True, 0.003529519943, 1.000487193832, '100000'], ['remove-first-hapax', 1062, 206, 40, 7690, 7.241054613936, True, -0.003536166873, 0.999511888666, '100000']], [7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.327049006392, 0.03235756322, -0.174810600533, 0.02885138336, -0.011535267892, -0.117146155893, -0.028789195593, -0.314219391838, 0.034531518821, -0.246770342457, -0.063702531815, -0.143721347717, -0.240640419346, 0.029206464131, 0.022644614767, 0.013250449877, 0.054113959279, 0.059534147124, 0.063441591206, 0.061086977829, -0.621939399702, 0.954856110402, 1.004466444579, 0.975870189798, 1.003982472473, 0.998407740583, 0.983829844992, 0.996026111555, 0.956627033694, 1.004766524413, 0.96593729723, 0.99120688335, 0.980161564391, 0.966783435169, 1.004031485699, 1.003125727243, 1.001829012884, 1.007469567422, 1.008217737747, 1.008757097968, 1.008432081214, 0.914151203495, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -7.960667256289, 0.787612220151, -4.255047398138, 0.70226864574, -0.280778805644, -2.85144290058, -0.700754939511, -7.648382887603, 0.840528256664, -6.006612301591, -1.550576975461, -3.498306995104, -5.857404454335, 0.710911631383, 0.551190310268, 0.322527879327, 1.317182487401, 1.44911473932, 1.544225446118, 1.486912036693, -15.138564917914, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 73.401146485777, 72.497487949192, 93.315398602428, 91.356755455877, 76.635230968289, 63.025292827241, 84.064206106687, 215.766896141898, 101.58431639473, 83.351146485777, 83.351146485777, -122.08874118347, -145.299877107659, -151.454121623348, 1.484020451094, 1.478061563073, 1.615338635539, 1.602422987967, 1.505346589785, 1.415600193254, 1.554334597055, 2.422805983308, 1.669865376761, 1.549632552797, 1.549632552797, 0.194924733328, 0.04186630007, 0.00128409735], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.052330866121, 0.052330866121, 10.605263157895, 187.5, 4.184210526316], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.099987014673, 0.152317880795, 9.625, 148.5, 3.225], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.09388391118, 0.246201791975, 8.925925925926, 115.0, 2.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.095572003636, 0.341773795611, 8.0, 90.0, 1.95652173913], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.087001688092, 0.428775483703, 7.882352941176, 70.0, 1.0], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.043630697312, 0.472406181015, 7.0, 57.5, 1.0], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.114530580444, 0.58693676146, 7.0, 44.5, 0.777777777778], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036358914427, 0.623295675886, 7.0, 33.0, 0.0], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057265290222, 0.680560966108, 7.0, 27.0, 0.0], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.023373587846, 0.703934553954, 6.0, 22.0, 0.0], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.296065446046, 1.0, 6.0, 10.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 102, '00110110', 8, 24, 0.003116478379, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 103, '00110111', 8, 24, 0.003116478379, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 104, '001110000', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 105, '001110001', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 106, '001110010', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 107, '001110011', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 8, '101000', 6, 96, 0.012465913518, 7.128412745045, 0.000968120129, 1.000135829905, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.121969723319, -0.005474901597, 0.999231856312, 7.243553008596, -0.001037772213, 0.999856752128, 41], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 24, '1110000', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 25, '1110001', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 26, '1110010', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 54, '0101110', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 108, '001110100', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 36, '1111100', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 79, '01111111', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 109, '001110101', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 62, '0110110', 7, 35, 0.004544864303, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 21, '110101', 6, 60, 0.007791195949, 7.127747316486, 0.00030269157, 1.000042468456, 7.244821092279, 0.00023031147, 1.000031790818, 41, 7.117563894973, -0.009880729943, 0.99861370653, 7.236467236467, -0.008123544342, 0.998878674505, 41], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 5, '100101', 6, 132, 0.017140631087, 7.128857367141, 0.001412742225, 1.000198211603, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.129669742183, 0.002225117267, 1.000312190046, 7.250720461095, 0.006129680286, 1.000846104421, 41], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 9, '101001', 6, 90, 0.011686793923, 7.12832211318, 0.000877488264, 1.000123114007, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120974321339, -0.006470303577, 0.999092198689, 7.242366412214, -0.002224368595, 0.999692961457, 41], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 17, '110001', 6, 72, 0.009349435138, 7.128007058734, 0.000562433818, 1.000078911005, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.118584036956, -0.00886058796, 0.998756835244, 7.238820171265, -0.005770609544, 0.999203459558, 41], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 110, '001110110', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 111, '001110111', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63, '0110111', 7, 35, 0.004544864303, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 31, '1110111', 7, 56, 0.007271782885, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117103515081, -0.010341109835, 0.99854911397, 7.236018957346, -0.008571823463, 0.998816796735, 40], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 64, '01110000', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 37, '1111101', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 15, '101111', 6, 78, 0.010128554733, 7.12812039595, 0.000675771034, 1.000094812527, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.119274698795, -0.008169926121, 0.998853736991, 7.24, -0.004590780809, 0.999366316063, 41], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 10, '101010', 6, 84, 0.010907674328, 7.128224996935, 0.000780372019, 1.000109488331, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120073884529, -0.007370740387, 0.998965864938, 7.24118207817, -0.003408702639, 0.999529483066, 41], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 55, '0101111', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 112, '001111000', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 11, '101011', 6, 84, 0.010907674328, 7.128224996935, 0.000780372019, 1.000109488331, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120073884529, -0.007370740387, 0.998965864938, 7.24118207817, -0.003408702639, 0.999529483066, 41], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 80, '00100000', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 65, '01110001', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 38, '1111110', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 113, '001111001', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 39, '1111111', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 81, '00100001', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 114, '001111010', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 40, '0100000', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 41, '0100001', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 42, '0100010', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 32, '1111000', 7, 56, 0.007271782885, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117103515081, -0.010341109835, 0.99854911397, 7.236018957346, -0.008571823463, 0.998816796735, 40], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 82, '00100010', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 83, '00100011', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 84, '00100100', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, '101100', 6, 84, 0.010907674328, 7.128224996935, 0.000780372019, 1.000109488331, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120073884529, -0.007370740387, 0.998965864938, 7.24118207817, -0.003408702639, 0.999529483066, 41], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 85, '00100101', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 43, '0100011', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 115, '001111011', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 116, '001111100', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 117, '001111101', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 86, '00100110', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 118, '001111110', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 87, '00100111', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 6, '100110', 6, 120, 0.015582391897, 7.128724701803, 0.001280076887, 1.000179598293, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.126800514539, -0.000644110377, 0.99990962955, 7.248322147651, 0.003731366842, 1.000515055571, 41], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 33, '1111001', 7, 56, 0.007271782885, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117103515081, -0.010341109835, 0.99854911397, 7.236018957346, -0.008571823463, 0.998816796735, 40], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 119, '001111111', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 22, '110110', 6, 60, 0.007791195949, 7.127747316486, 0.00030269157, 1.000042468456, 7.244821092279, 0.00023031147, 1.000031790818, 41, 7.117563894973, -0.009880729943, 0.99861370653, 7.236467236467, -0.008123544342, 0.998878674505, 41], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 88, '00101000', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 16, '110000', 6, 78, 0.010128554733, 7.12812039595, 0.000675771034, 1.000094812527, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.119274698795, -0.008169926121, 0.998853736991, 7.24, -0.004590780809, 0.999366316063, 41], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 2, '100010', 6, 174, 0.022594468251, 7.129240306227, 0.001795681311, 1.000251939006, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.141710869809, 0.014266244893, 1.002001593228, 7.25918762089, 0.014596840081, 1.002014860538, 41], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 66, '01110010', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 67, '01110011', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 56, '0110000', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 68, '01110100', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 89, '00101001', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 27, '1110011', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 90, '00101010', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 34, '1111010', 7, 56, 0.007271782885, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117103515081, -0.010341109835, 0.99854911397, 7.236018957346, -0.008571823463, 0.998816796735, 40], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 18, '110010', 6, 72, 0.009349435138, 7.128007058734, 0.000562433818, 1.000078911005, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.118584036956, -0.00886058796, 0.998756835244, 7.238820171265, -0.005770609544, 0.999203459558, 41], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 44, '0100100', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 69, '01110101', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 57, '0110001', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 45, '0100101', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 46, '0100110', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 120, '000100000', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 121, '000100001', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 58, '0110010', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 70, '01110110', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 28, '1110100', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 19, '110011', 6, 72, 0.009349435138, 7.128007058734, 0.000562433818, 1.000078911005, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.118584036956, -0.00886058796, 0.998756835244, 7.238820171265, -0.005770609544, 0.999203459558, 41], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 122, '000100010', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 7, '100111', 6, 114, 0.014803272302, 7.12865317034, 0.001208545425, 1.000169562233, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.125474049226, -0.001970575689, 0.999723522834, 7.247126436782, 0.002535655973, 1.000350006791, 41], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 123, '000100011', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 71, '01110111', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 124, '000100100', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 91, '00101011', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 72, '01111000', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 0, '100000', 6, 210, 0.02726918582, 7.129499871151, 0.002055246235, 1.000288356675, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.154141406987, 0.026696782071, 1.003745631636, 7.266536964981, 0.021946184172, 1.003029320059, 41], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 73, '01111001', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 47, '0100111', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 125, '000100101', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 20, '110100', 6, 66, 0.008570315543, 7.127883390799, 0.000438765883, 1.000061560055, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.118010407565, -0.009434217351, 0.998676353469, 7.237642585551, -0.006948195258, 0.999040912666, 41], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 48, '0101000', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 35, '1111011', 7, 56, 0.007271782885, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117103515081, -0.010341109835, 0.99854911397, 7.236018957346, -0.008571823463, 0.998816796735, 40], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 49, '0101001', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 50, '0101010', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 29, '1110101', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 92, '00101100', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 74, '01111010', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 75, '01111011', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 76, '01111100', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 93, '00101101', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 94, '00101110', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, '101101', 6, 84, 0.010907674328, 7.128224996935, 0.000780372019, 1.000109488331, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120073884529, -0.007370740387, 0.998965864938, 7.24118207817, -0.003408702639, 0.999529483066, 41], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 95, '00101111', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, '101110', 6, 84, 0.010907674328, 7.128224996935, 0.000780372019, 1.000109488331, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.120073884529, -0.007370740387, 0.998965864938, 7.24118207817, -0.003408702639, 0.999529483066, 41], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 126, '000100110', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 96, '00110000', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 77, '01111101', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 59, '0110011', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 78, '01111110', 8, 40, 0.005194130632, 7.126730070289, -0.000714554627, 0.999899746029, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.117785598969, -0.009659025947, 0.998644812208, 7.235349716446, -0.009241064363, 0.998724418723, 40], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 97, '00110001', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 98, '00110010', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 3, '100011', 6, 156, 0.020257109466, 7.129089192184, 0.001644567268, 1.000230737291, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.136196183528, 0.008751558613, 1.00122786764, 7.255544840887, 0.010954060078, 1.001512032965, 41], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 51, '0101011', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 52, '0101100', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 4, '100100', 6, 144, 0.018698870277, 7.128978219586, 0.00153359467, 1.000215167532, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.132808162422, 0.005363537506, 1.000752519001, 7.2531280077, 0.008537226891, 1.001178427761, 41], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 23, '110111', 6, 60, 0.007791195949, 7.127747316486, 0.00030269157, 1.000042468456, 7.244821092279, 0.00023031147, 1.000031790818, 41, 7.117563894973, -0.009880729943, 0.99861370653, 7.236467236467, -0.008123544342, 0.998878674505, 41], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 60, '0110100', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 1, '100001', 6, 186, 0.024152707441, 7.129332450024, 0.001887825108, 1.000264867033, 7.245762711864, 0.001171931055, 1.000161766357, 40, 7.145656044028, 0.018211419112, 1.002555111975, 7.261627906977, 0.017037126168, 1.002351703041, 41], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 127, '000100111', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 99, '00110011', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 61, '0110101', 7, 42, 0.005453837164, 7.127003605181, -0.000441019735, 0.999938123723, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117339793097, -0.010104831819, 0.998582264423, 7.235572374645, -0.009018406164, 0.998755153129, 40], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 128, '000101000', 9, 27, 0.003506038177, 7.125925218149, -0.001519406767, 0.99978682307, 7.242937853107, -0.001652927702, 0.999771839742, 40, 7.119570541639, -0.007874083276, 0.998895244552, 7.23679245283, -0.007798327979, 0.998923565428, 40], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 100, '00110100', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 53, '0101101', 7, 49, 0.006362810025, 7.127231076857, -0.000213548059, 0.999970038623, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117123199541, -0.010321425375, 0.998551875754, 7.235795454545, -0.008795326264, 0.998785945745, 40], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 30, '1110110', 7, 63, 0.008180755746, 7.127596063263, 0.000151438347, 1.000021247215, 7.244821092279, 0.00023031147, 1.000031790818, 40, 7.117256636676, -0.01018798824, 0.998570597349, 7.23624288425, -0.008347896559, 0.998847706266, 40], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 101, '00110101', 8, 32, 0.004155304506, 7.126386823606, -0.00105780131, 0.999851587579, 7.243879472693, -0.000711308116, 0.99990181528, 40, 7.118506160317, -0.008938464599, 0.998745908938, 7.236071765817, -0.008519014992, 0.998824086101, 40]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.006883701874, -0.008519014992, -0.009241064363, 0.021946184172], [-0.000302543025, -0.000711308116, -0.001652927702, 0.001171931055]])
        self.assertEqual(self.bands, [[], [], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['anomalies', 'float', 'path', 'thresholds'], ['int', 'r', 'str', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 0, 121, 4, 4, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 0, 6, 0.021946184172, 0.001171931055], ['triage', 31, 5.099729571144, 1, 6, 0.017037126168, 0.001171931055], ['int', 29, 5.195944886404, 2, 6, 0.014596840081, 0.001171931055], ['str', 26, 5.35348616339, 3, 6, 0.010954060078, 0.001171931055], ['thresholds', 24, 5.46896338081, 4, 6, 0.008537226891, 0.001171931055], ['anomalies', 22, 5.594494262894, 5, 6, 0.006129680286, 0.001171931055], ['float', 20, 5.731997786644, 6, 6, 0.003731366842, 0.001171931055], ['path', 19, 5.805998368088, 7, 6, 0.002535655973, 0.001171931055], ['DataError', 16, 6.053925881531, 8, 6, -0.001037772213, 0.001171931055], ['append', 15, 6.147035285923, 9, 6, -0.002224368595, 0.001171931055]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 102, 8, -0.007798327979, -0.001652927702], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 103, 8, -0.007798327979, -0.001652927702], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 104, 9, -0.007798327979, -0.001652927702], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 105, 9, -0.007798327979, -0.001652927702], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 106, 9, -0.007798327979, -0.001652927702], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 107, 9, -0.007798327979, -0.001652927702], ['TORQUE_COLUMNS', 3, 8.46896338081, 108, 9, -0.007798327979, -0.001652927702], ['_runs', 3, 8.46896338081, 109, 9, -0.007798327979, -0.001652927702], ['bad', 3, 8.46896338081, 110, 9, -0.007798327979, -0.001652927702], ['beside_script', 3, 8.46896338081, 111, 9, -0.007798327979, -0.001652927702]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-golomb" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

