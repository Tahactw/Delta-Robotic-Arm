"""Identifier-rans parity for hw_interface_check.py (Issue #6649, static, no sim).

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
Primary rANS: alphabet ascending identifier; table M=4096 if
V<=4096 else smallest power of two >=2V, Mbits=log2 M. Quantized
q_i>=1 sum q_i=M: q_i=1 plus distribute R=M-V by largest remainder
of R*f_i/N (floor, remaining by fractional part desc, f_i desc,
identifier asc). Cumulative C_i alphabet order. Encode x_N..x_1
(reverse), L=1<<23, initial x=L, byte renormalization: symbol s,
q=q_s, C=C_s, x_max=((L>>Mbits)<<8)*q; while x>=x_max emit byte
x&255, x>>=8; then x=((x//q)<<Mbits)+(x%q)+C. Flush final state
4 bytes little-endian after emitted bytes. B_rans=8*(E+4).
Decode: slot=x&(M-1), symbol [C,C+q) contains slot,
x=q*(x>>Mbits)+(slot-C); while x<L: x=(x<<8)|next byte popped
from end of emitted list; decoded equals original pinned True.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,M,Mbits,
quant,encprof,comparisons].
quant [L1,L2,KL(p||q/M),KL(q/M||p),JS (bits),max abs error,id,
max relative error,id,count q_i==1,H_q,cross-entropy
-sum p_i log2(q_i/M) (primary ideal bits/token),cross-H_bits,
ratio,efficiency,top-10 rows,bottom-10 rows] rows [id,f_i,q_i,
C_i,p_i,q_i/M,abs diff,relative diff,ideal bits -log2(q_i/M)]
top f desc id asc, bottom f asc id asc.
encprof [x_final,E,E+4,B_rans,B_rans/N (primary),redundancy vs
H_bits,ratio,efficiency H_bits/(B_rans/N),state-bit estimate
log2(x_final/L)+8E,per token,E/N,emit counts 0/1/2+ bytes,shares,
per-token ideal bits [mean,median type-7,pop std,min,max],deciles
q0.1..q0.9 type-7,bands [lo,hi,count,share] [0,1),[1,2),[2,4),
[4,6),[6,8),[8,10),[10,inf),first-10 encoded rows,last-10,prefix,
decode_ok,final decode state,bytes consumed] encoded rows
[position 1-based in original,token,q,C,state before,bytes
emitted,state after]; prefix rows k sorted unique
[1,2,4,8,16,32,64,128,256] cap k<=N plus k=N [k,sum first-k
ideal bits,per token,successive diff/ratio pairs] (first 0.0).
comparisons [[label,total,B_rans-total,B_rans/total,total-B_rans]]
vs fixed N*ceil(log2 V) (0 if V<=1),8N,Huffman total,arithmetic
L_ideal=N*H_bits,terminated +2,LZ78 bits,BWT-MTF total (sentinel
BWT MTF order-0 entropy as previously pinned),PPM total (K=2
PPM-C),CTW total (D=2 KT alpha=0.5),Re-Pair B_fixed,DMC total
(alpha0=0.5,T=4,beta=0.5) as previously pinned.
variants rows [label,N',V',M used,M replaced (M<V -> smallest
pow2>=2V),cross-entropy bits/token,B_rans/N',E,x_final,
decode_ok,B_rans/N' delta vs primary,ratio] (transformed sequence
own N'/V'): M 256/1024/16384/65536; allocation pure largest
remainder of M*f_i/N q_i=max(1,floor) then remove excess from
largest q_i (tie id desc, q_i>1) / add deficit by largest
remainder (frac desc,f desc,id asc, cycling); alphabet freq-desc
id-asc cumulative; encode forward (decode check = reversed
original); L 1<<16/1<<20/1<<26; no flush charge B=8E+log2(x_final);
8-byte flush; reversed; hapax-merged; hapax-removed; dis-merged
(f_i<2 merged); cap k=2,5,10 overflow symbol.
N/V rows: B_rans denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [DMC bits/token,states,Re-Pair B_rep/N,G/N,CTW D=2
bits/token,PPM K=2 PPM-C bits/token,escapes/token,BWT-MTF
bits/token,R/M,LZ78 bits/token,normalized complexity,Huffman
L_huff (heap (weight,height,min-identifier,creation-seq), V==1
length 1),redundancy L_huff-H_bits,Shannon expected
sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits,arithmetic
L_ideal/N,(L_ideal+2)/N,adaptive arithmetic bits/token alpha=0.5
(known alphabet V, counts start alpha, update after token),
simple-good-turing H_sgt,H_full,stupid-backoff H_sb K0=5
alpha0=0.4,Katz H_katz K0=5 d0=0.75,Jelinek-Mercer lambda0=0.1,
Kneser-Ney D=0.75,modified H_mkn,Witten-Bell H_wb,H_full_wb,
Perks a0=1/V,Laplace a0=1,Jeffreys a0=1/2,Wolpert-Wolf
beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,NSB alpha grid
10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,Grassberger,
Hausser-Strimmer,Chao-Shen,jackknife entropy,Renyi-2,Basharin
sd_b,Var_b,Simpson S2,Gini-Simpson,Berger-Parker,richness Chao1,
Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin
S_10(1.0),Margalef,Menhinick,TTR] (formulas as previously
defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_rans/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_rans/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,rANS ideal-bits share (sum
f_i*-log2(q_i/M) over f_i==k / total ideal bits),cum,mean ideal
bits/token in class,mean q_i in class] cumulative at >10
(0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,q_i,ideal bits,ideal total,share total ideal,loo H_bits,
delta,ratio,B_rans/N',delta,ratio,cross-entropy,delta,ratio,E,
delta,ratio,lot H_bits,delta,ratio,B_rans/N',delta,ratio,
cross-entropy,delta,ratio,E,delta,ratio] loo=remove first
occurrence rebuilt, lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot B_rans/N delta,loo B_rans/N
delta; lot B_rans/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),
[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl
f_i,self-information,q_i,ideal bits,lot/loo B_rans/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-rans anchors in repo Markdown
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
    prim=rans_full(seq); B_rans=prim["B"]; bpt0=prim["bpt"]
    qmap=prim["q"]; Cmap=prim["C"]; M0=prim["M"]
    ideal={a:-math.log(qmap[a]/M0,2) for a in qmap} if M0 else {}
    ideal_list=[ideal[t] for t in seq]
    def dist(vals):
        return [[k,v] for k,v in sorted(collections.Counter(vals).items())]
    def stats5(vals):
        if not vals: return [0.0,0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),r(min(vals)),r(max(vals))]
    band_edges=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
    bit_bands=[]
    for lo,hi in band_edges:
        cnt=sum(1 for b in ideal_list if b>=lo and (hi is None or b<hi))
        bit_bands.append([lo,hi,cnt,r(div(cnt,total))])
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cumideal=0.0; cum_at={}
    for i,t in enumerate(seq,1):
        cumideal+=ideal[t]
        if i in ks: cum_at[i]=cumideal
    for k in ks:
        cur=[cum_at[k],div(cum_at[k],k)]
        row=[k,r(cur[0]),r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,b in zip(cur,prev): row+=[r(a-b),r(div(a,b))]
        prefix.append(row); prev=cur
    # quantization profile
    def qrow(a):
        p=div(freq[a],total); qq=div(qmap[a],M0)
        return [a,freq[a],qmap[a],Cmap[a],r(p),r(qq),r(abs(qq-p)),
                r(div(abs(qq-p),p)),r(ideal[a])]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    L1=sum(abs(div(qmap[a],M0)-div(freq[a],total)) for a in freq)
    L2=math.sqrt(sum((div(qmap[a],M0)-div(freq[a],total))**2 for a in freq))
    KLpq=sum(div(freq[a],total)*math.log(div(freq[a],total)/div(qmap[a],M0),2)
             for a in freq) if total else 0.0
    KLqp=sum(div(qmap[a],M0)*math.log(div(qmap[a],M0)/div(freq[a],total),2)
             for a in freq) if total else 0.0
    JS=0.0
    for a in freq:
        p=div(freq[a],total); qq=div(qmap[a],M0); m=0.5*(p+qq)
        JS+=0.5*p*math.log(p/m,2)+0.5*qq*math.log(qq/m,2)
    absdiff={a:abs(div(qmap[a],M0)-div(freq[a],total)) for a in freq}
    reldiff={a:div(absdiff[a],div(freq[a],total)) for a in freq}
    amax=max(absdiff,key=lambda a:(absdiff[a],a)) if freq else None
    rmax=max(reldiff,key=lambda a:(reldiff[a],a)) if freq else None
    cross=prim["cross"]
    quant=[r(L1),r(L2),r(KLpq),r(KLqp),r(JS),
           r(absdiff[amax]) if amax else 0.0,amax,
           r(reldiff[rmax]) if rmax else 0.0,rmax,
           sum(1 for a in freq if qmap[a]==1),
           r(prim["Hq"]),r(cross),r(cross-Hbits),r(div(cross,Hbits)),
           r(div(Hbits,cross)),
           [qrow(a) for a in ranked_ids[:10]],
           [qrow(a) for a in bottom_ids[:10]]]
    state_est=(math.log(prim["x_final"]/(1<<23),2)+8*prim["E"]
               if prim["x_final"]>0 else 0.0)
    encprof=[prim["x_final"],prim["E"],prim["E"]+4,r(B_rans),r(bpt0),
             r(bpt0-Hbits),r(div(bpt0,Hbits)),r(div(Hbits,bpt0)),
             r(state_est),r(div(state_est,total)),r(div(prim["E"],total)),
             prim["emit_counts"],
             [r(div(c,total)) for c in prim["emit_counts"]],
             stats5(ideal_list),
             [r(q(ideal_list,p/10)) for p in range(1,10)],bit_bands,
             prim["rows"][:10],prim["rows"][-10:],prefix,
             prim["decode_ok"],prim["decode_final"],prim["consumed"]]
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total)),
                 ("ctw",float(ctw_total)),("repair",rep_total),
                 ("dmc",float(dmc_total))]
    comparisons=[[lab,r(tot),r(B_rans-tot),r(div(B_rans,tot)),r(tot-B_rans)]
                 for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          M0,prim["Mbits"],quant,encprof,comparisons]
    def variant_row(label,tokens,**kw):
        vm=rans_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["M"],vm["replaced"],
                r(vm["cross"]),r(vm["bpt"]),vm["E"],vm["x_final"],
                vm["decode_ok"],r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0))]
    variants=[]
    for Mx in (256,1024,16384,65536):
        variants.append(variant_row(f"M-{Mx}",seq,M=Mx))
    variants.append(variant_row("alloc-pure-largest-remainder",seq,alloc="pure"))
    variants.append(variant_row("alphabet-freq-desc",seq,alpha_order="freq"))
    variants.append(variant_row("encode-forward",seq,forward=True))
    for Lx in (1<<16,1<<20,1<<26):
        variants.append(variant_row(f"L-{Lx}",seq,L=Lx))
    variants.append(variant_row("no-flush-charge",seq,flush=0))
    variants.append(variant_row("flush-8-byte",seq,flush=8))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [("\x00hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",[t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [("\x00dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else "\x00overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_rans,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row("append-hapax",seq+["\x00a3_hapax"])]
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
    comparators=([r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    total_ideal=sum(ideal_list)
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        db=sum(freq[x]*ideal[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(qmap[x] for x in vs),v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(freq[x]*ideal[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(qmap[x] for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=rans_full(tokens)
        return Hb,vm["bpt"],vm["cross"],vm["E"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        itot=f*ideal[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,cr1,E1=seq_quantities(loo_tokens)
        Hb2,bpt2,cr2,E2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),qmap[v],
                       r(ideal[v]),r(itot),r(div(itot,total_ideal)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(cr1),r(cr1-cross),r(div(cr1,cross)),
                       E1,r(E1-prim["E"]),r(div(E1,prim["E"])),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       r(cr2),r(cr2-cross),r(div(cr2,cross)),
                       E2,r(E2-prim["E"]),r(div(E2,prim["E"]))])
    agg=[len(per_id),agg4([p[26] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[26]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[26]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[26]<0),
           sorted(p[0] for p in per_id if 0<=p[26]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[26]<0.1),
           sorted(p[0] for p in per_id if p[26]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[7],p[26],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[7],p[26],p[14]]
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


class TestHwInterfaceCheckIdentRans(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 4096, 12, [0.00763671875, 0.001571385866, 7.404706e-05, 7.433929e-05, 1.8547992e-05, 0.0008984375, 'get', 0.025390625, 'stderr', 0, 5.456911286389, 5.44708720752, 7.404706e-05, 1.000013594067, 0.999986406118, [['get', 16, 324, 1579, 0.08, 0.0791015625, 0.0008984375, 0.01123046875, 3.660149997115], ['errors', 15, 304, 1109, 0.075, 0.07421875, 0.00078125, 0.010416666667, 3.752072486556], ['append', 9, 183, 289, 0.045, 0.044677734375, 0.000322265625, 0.007161458333, 4.484300161716], ['key', 8, 163, 2315, 0.04, 0.039794921875, 0.000205078125, 0.005126953125, 4.651271845769], ['path', 8, 163, 2990, 0.04, 0.039794921875, 0.000205078125, 0.005126953125, 4.651271845769], ['limits', 7, 142, 2499, 0.035, 0.03466796875, 0.00033203125, 0.009486607143, 4.850252880495], ['v', 7, 142, 3668, 0.035, 0.03466796875, 0.00033203125, 0.009486607143, 4.850252880495], ['contract', 6, 122, 841, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437], ['parent', 6, 122, 2868, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437], ['want', 6, 122, 3892, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437]], [['__name__', 1, 21, 268, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['count', 1, 21, 963, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['dict', 1, 21, 984, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['dumps', 1, 21, 1005, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['ensure_ascii', 1, 21, 1067, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['enumerate', 1, 21, 1088, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['exit', 1, 21, 1454, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['file', 1, 21, 1475, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['float', 1, 21, 1496, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['isfinite', 1, 21, 2067, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221]]], [22396936, 136, 140, 1120.0, 5.6, 0.152986839539, 1.028086372298, 0.972680921511, 1089.416798042925, 5.447083990215, 0.68, [64, 136, 0], [0.32, 0.68, 0.0], [5.44708720752, 5.642447995382, 1.108779376189, 3.660149997115, 7.607682577221], [3.752072486556, 4.617877508958, 4.850252880495, 5.069262662437, 5.642447995382, 5.642447995382, 6.045803689613, 6.642447995382, 6.642447995382], [[0, 1, 0, 0.0], [1, 2, 0, 0.0], [2, 4, 31, 0.155], [4, 6, 98, 0.49], [6, 8, 71, 0.355], [8, 10, 0, 0.0], [10, None, 0, 0.0]], [[200, 'main', 41, 2703, 8388608, 0, 838044311], [199, 'sys', 62, 3565, 838044311, 1, 216272375], [198, 'exit', 21, 1454, 216272375, 1, 164779442], [197, '__name__', 21, 268, 164779442, 1, 125542687], [196, 'errors', 304, 1109, 125542687, 0, 1691522244], [195, 'errors', 304, 1109, 1691522244, 1, 89027737], [194, 'print', 82, 3153, 89027737, 1, 17374291], [193, 'e', 41, 1026, 17374291, 0, 1735734282], [192, 'print', 82, 3153, 1735734282, 1, 338680955], [191, 'errors', 304, 1109, 338680955, 1, 17823073]], [[10, 's', 41, 3359, 1854256776, 1, 723615014], [9, 's', 41, 3359, 723615014, 1, 282385735], [8, 'get', 324, 1579, 282385735, 1, 13944536], [7, 'names', 41, 2827, 13944536, 0, 1393093413], [6, 'errors', 304, 1109, 1393093413, 1, 73319680], [5, 'contract', 122, 841, 73319680, 1, 9614224], [4, 'check', 102, 677, 9614224, 0, 386077359], [3, 'REQUIRED_SIGNALS', 41, 165, 386077359, 1, 150663344], [2, 'PID', 41, 42, 150663344, 1, 58794040], [1, 'EXPECTED', 42, 0, 58794040, 1, 22396936]], [[1, 6.607682577221, 6.607682577221, 0.0, 0.0, 0.0, 0.0], [2, 13.250130572603, 6.625065286302, 6.642447995382, 2.005261363232, 0.01738270908, 1.002630681616], [4, 25.220153226014, 6.305038306503, 11.97002265341, 1.903389033627, -0.320026979798, 0.951694516813], [8, 44.344086367504, 5.543010795938, 19.123933141491, 1.758279815753, -0.762027510565, 0.879139907877], [16, 91.734898387811, 5.733431149238, 47.390812020306, 2.068706470296, 0.1904203533, 1.034353235148], [32, 172.293681165538, 5.384177536423, 80.558782777728, 1.878169422908, -0.349253612815, 0.939084711454], [64, 322.193352924007, 5.034271139438, 149.899671758468, 1.870024197895, -0.349906396985, 0.935012098948], [128, 675.061811123014, 5.273920399399, 352.868458199007, 2.095207132601, 0.239649259961, 1.047603566301], [200, 1089.417441504097, 5.44708720752, 414.355630381083, 1.613803985878, 0.173166808122, 1.032834550962]], True, 8388608, 136], [['fixed', 1200.0, -80.0, 0.933333333333, 80.0], ['bytes8', 1600.0, -480.0, 0.7, 480.0], ['huffman', 1099.0, 21.0, 1.019108280255, -21.0], ['arithmetic-ideal', 1089.402632092141, 30.597367907859, 1.028086372298, -30.597367907859], ['arithmetic-terminated', 1091.402632092141, 28.597367907859, 1.026202399616, -28.597367907859], ['lz78', 1426.0, -306.0, 0.785413744741, 306.0], ['bwt-mtf', 1025.936659513045, 94.063340486955, 1.091685329318, -94.063340486955], ['ppm', 1153.608215267324, -33.608215267324, 0.970866872459, 33.608215267324], ['ctw', 1076.150363622628, 43.849636377372, 1.040746756085, -43.849636377372], ['repair', 1239.0, -119.0, 0.90395480226, 119.0], ['dmc', 1250.039640685896, -130.039640685896, 0.895971586457, 130.039640685896]]], [[['M-256', 200, 59, 256, False, 5.473614767465, 5.6, 136, 886112513, True, 0.0, 1.0], ['M-1024', 200, 59, 1024, False, 5.449702261497, 5.6, 136, 32195593, True, 0.0, 1.0], ['M-16384', 200, 59, 16384, False, 5.447025565099, 5.6, 136, 22233133, True, 0.0, 1.0], ['M-65536', 200, 59, 65536, False, 5.447013420674, 5.6, 136, 21954962, True, 0.0, 1.0], ['alloc-pure-largest-remainder', 200, 59, 4096, False, 5.447054502558, 5.6, 136, 22278153, True, 0.0, 1.0], ['alphabet-freq-desc', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 22400149, True, 0.0, 1.0], ['encode-forward', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 22420148, True, 0.0, 1.0], ['L-65536', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 159770, True, 0.0, 1.0], ['L-1048576', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 2785296, True, 0.0, 1.0], ['L-67108864', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 179245078, True, 0.0, 1.0], ['no-flush-charge', 200, 59, 4096, False, 5.44708720752, 5.562083990215, 136, 22396936, True, -0.037916009785, 0.993229283967], ['flush-8-byte', 200, 59, 4096, False, 5.44708720752, 5.76, 136, 22396936, True, 0.16, 1.028571428571], ['reversed', 200, 59, 4096, False, 5.44708720752, 5.6, 136, 22420148, True, 0.0, 1.0], ['hapax-merged', 200, 44, 4096, False, 5.127058655346, 5.28, 128, 22298958, True, -0.32, 0.942857142857], ['hapax-removed', 184, 43, 4096, False, 5.13571019525, 5.304347826087, 118, 16441354, True, -0.295652173913, 0.947204968944], ['dis-merged', 200, 44, 4096, False, 5.127058655346, 5.28, 128, 22298958, True, -0.32, 0.942857142857], ['cap-2-overflow', 200, 60, 4096, False, 3.97283707937, 4.12, 99, 49747912, True, -1.48, 0.735714285714], ['cap-5-overflow', 200, 60, 4096, False, 5.294321618619, 5.44, 132, 61068046, True, -0.16, 0.971428571429], ['cap-10-overflow', 200, 60, 4096, False, 5.537634339227, 5.68, 138, 96678117, True, 0.08, 1.014285714286]], [['N-half', 11.2, 5.6, 2.0], ['N-double', 2.8, -2.8, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 60, 4096, False, 5.465225114547, 5.611940298507, 137, 47771678, True, 0.011940298507, 1.002132196162], ['remove-first-hapax', 199, 58, 4096, False, 5.428833078204, 5.587939698492, 135, 10588198, True, -0.012060301508, 0.997846374731]], [6.250198203429, 10, 6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.570514950468, 0.040993544714, -0.363214269709, 0.016144379892, -0.072146696895, -0.152986839539, -0.054502373515, -0.453662525139, 0.120773586132, -0.340113891886, -0.135271038618, -0.221719697373, -0.324622972313, 0.057868400722, 0.05620394139, 0.038337971448, 0.092212620285, 0.097611305801, 0.140182200038, 0.134774216899, -0.562586038357, 0.898122330274, 1.007320275842, 0.935140308981, 1.002882924981, 0.987116661269, 0.972680921511, 0.990267433301, 0.918988834797, 1.021566711809, 0.939265376449, 0.97584445739, 0.960407196898, 0.942031612087, 1.010333642986, 1.010036418105, 1.00684606633, 1.016466539337, 1.017430590322, 1.025032535721, 1.024066824446, 0.899538207436, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -6.460574583468, 0.464215447548, -4.113078679721, 0.182820748708, -0.816997198513, -1.732439941007, -0.617190923359, -5.137324757191, 1.367653486168, -3.851487438847, -1.53182424625, -2.510778447313, -3.676066547271, 0.65530818883, 0.636459666718, 0.434143441314, 1.044225940797, 1.105361254419, 1.587438782945, 1.526198181994, -6.370786703205, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 19.639927014524, 18.497069871667, 26.417069871667, 28.466718112873, 18.855801693916, 15.627504654276, 22.906098347957, 60.780520575893, 26.763525020759, 11.497069871667, 11.497069871667, -37.556058510903, -44.331000119332, -48.207930128333, 1.404922485354, 1.38135984409, 1.544648948049, 1.586907183495, 1.388755929673, 1.322197125265, 1.47226215586, 2.253130901887, 1.551791921642, 1.23703866635, 1.23703866635, 0.225695057772, 0.086013978907, 0.006082106776], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.111732120855, 0.111732120855, 7.607682577221, 21.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.170659111881, 0.282391232736, 6.639964751228, 41.071428571429], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.149838522315, 0.432229755051, 6.045803689613, 62.0], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.186455733216, 0.618685488267, 5.642447995382, 82.0], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.024451484138, 0.643136972404, 5.327574658029, 102.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.083757359161, 0.726894331565, 5.069262662437, 122.0], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.062330138788, 0.789224470353, 4.850252880495, 142.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.068312059911, 0.857536530264, 4.651271845769, 163.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.037046131187, 0.894582661451, 4.484300161716, 183.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.894582661451, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.105417338549, 1.0, 3.704628621038, 314.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 183, 4.484300161716, 40.358701455444, 0.037046131187, 5.451502606223, 0.004489445762, 1.000824203216, 5.587939698492, -0.012060301508, 0.997846374731, 5.451596469902, 0.004509262382, 1.000827830033, 135, -1.0, 0.992647058824, 5.426437828822, -0.020575331639, 0.996222639632, 5.570680628272, -0.029319371728, 0.994764397906, 5.426513467174, -0.020573740347, 0.996222983117, 129, -7.0, 0.948529411765], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 102, 5.327574658029, 26.637873290143, 0.024451484138, 5.446881075878, -0.000132084582, 0.999975751007, 5.587939698492, -0.012060301508, 0.997846374731, 5.44696942044, -0.000117787081, 0.999978376135, 135, -1.0, 0.992647058824, 5.413694593809, -0.033318566651, 0.993883149229, 5.538461538462, -0.061538461538, 0.989010989011, 5.413854782022, -0.033232425498, 0.993899046549, 131, -5.0, 0.963235294118], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.587939698492, -0.012060301508, 0.997846374731, 5.448434298804, 0.001347091284, 1.000247304886, 135, -1.0, 0.992647058824, 5.415073507865, -0.031939652596, 0.99413629972, 5.567010309278, -0.032989690722, 0.9941089838, 5.415244697181, -0.031842510339, 0.994154213229, 131, -5.0, 0.963235294118], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 304, 3.752072486556, 56.281087298346, 0.051661635985, 5.455377304777, 0.008364144317, 1.001535546926, 5.587939698492, -0.012060301508, 0.997846374731, 5.455464944403, 0.008377736882, 1.001538021435, 135, -1.0, 0.992647058824, 5.473190936578, 0.026177776117, 1.004805895515, 5.621621621622, 0.021621621622, 1.003861003861, 5.473346228207, 0.026259020686, 1.004820745416, 126, -10.0, 0.926470588235], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 324, 3.660149997115, 58.562399953846, 0.053755702564, 5.455860978348, 0.008847817887, 1.001624343035, 5.587939698492, -0.012060301508, 0.997846374731, 5.455955447843, 0.008868240323, 1.001628070193, 135, -1.0, 0.992647058824, 5.483515185064, 0.036502024603, 1.006701291796, 5.652173913043, 0.052173913043, 1.009316770186, 5.483638355273, 0.036551147753, 1.006710218941, 126, -10.0, 0.926470588235], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 163, 4.651271845769, 37.210174766151, 0.034156029956, 5.450594015935, 0.003580855474, 1.000657397985, 5.587939698492, -0.012060301508, 0.997846374731, 5.45068201936, 0.003594811839, 1.000659951218, 135, -1.0, 0.992647058824, 5.421584345186, -0.025428815275, 0.995331603849, 5.583333333333, -0.016666666667, 0.997023809524, 5.421667593614, -0.025419613906, 0.995333356538, 130, -6.0, 0.955882352941], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 142, 4.850252880495, 33.951770163467, 0.031165069394, 5.449554789324, 0.002541628863, 1.000466609642, 5.587939698492, -0.012060301508, 0.997846374731, 5.449643257797, 0.002556050276, 1.000469250845, 135, -1.0, 0.992647058824, 5.417756926344, -0.029256234117, 0.994628940071, 5.554404145078, -0.045595854922, 0.99185788305, 5.417899716521, -0.029187491, 0.994641633246, 130, -6.0, 0.955882352941], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.587939698492, -0.012060301508, 0.997846374731, 5.448434298804, 0.001347091284, 1.000247304886, 135, -1.0, 0.992647058824, 5.415073507865, -0.031939652596, 0.99413629972, 5.567010309278, -0.032989690722, 0.9941089838, 5.415244697181, -0.031842510339, 0.994154213229, 131, -5.0, 0.963235294118], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 163, 4.651271845769, 37.210174766151, 0.034156029956, 5.450594015935, 0.003580855474, 1.000657397985, 5.587939698492, -0.012060301508, 0.997846374731, 5.45068201936, 0.003594811839, 1.000659951218, 135, -1.0, 0.992647058824, 5.421584345186, -0.025428815275, 0.995331603849, 5.583333333333, -0.016666666667, 0.997023809524, 5.421667593614, -0.025419613906, 0.995333356538, 130, -6.0, 0.955882352941], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.587939698492, -0.012060301508, 0.997846374731, 5.442678141014, -0.004409066507, 0.999190564362, 135, -1.0, 0.992647058824, 5.41589081255, -0.031122347911, 0.994286346114, 5.56345177665, -0.03654822335, 0.993473531545, 5.416105737929, -0.030981469591, 0.994312286841, 133, -3.0, 0.977941176471], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 142, 4.850252880495, 33.951770163467, 0.031165069394, 5.449554789324, 0.002541628863, 1.000466609642, 5.587939698492, -0.012060301508, 0.997846374731, 5.449643257797, 0.002556050276, 1.000469250845, 135, -1.0, 0.992647058824, 5.417756926344, -0.029256234117, 0.994628940071, 5.554404145078, -0.045595854922, 0.99185788305, 5.417899716521, -0.029187491, 0.994641633246, 130, -6.0, 0.955882352941], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.587939698492, -0.012060301508, 0.997846374731, 5.448434298804, 0.001347091284, 1.000247304886, 135, -1.0, 0.992647058824, 5.415073507865, -0.031939652596, 0.99413629972, 5.567010309278, -0.032989690722, 0.9941089838, 5.415244697181, -0.031842510339, 0.994154213229, 131, -5.0, 0.963235294118], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.587939698492, -0.012060301508, 0.997846374731, 5.445138769163, -0.001948438357, 0.999642297198, 135, -1.0, 0.992647058824, 5.413849610121, -0.033163550339, 0.993911608186, 5.551020408163, -0.048979591837, 0.991253644315, 5.414014088518, -0.033073119002, 0.993928292729, 132, -4.0, 0.970588235294]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.034838163815, -0.03654822335, -0.061538461538, 0.052173913043], [-0.012060301508, -0.012060301508, -0.012060301508, -0.012060301508]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 324, 3.660149997115, 0.052173913043, -0.012060301508], ['errors', 15, 3.736965594166, 304, 3.752072486556, 0.021621621622, -0.012060301508], ['append', 9, 4.473931188332, 183, 4.484300161716, -0.029319371728, -0.012060301508], ['key', 8, 4.643856189775, 163, 4.651271845769, -0.016666666667, -0.012060301508], ['path', 8, 4.643856189775, 163, 4.651271845769, -0.016666666667, -0.012060301508], ['limits', 7, 4.836501267717, 142, 4.850252880495, -0.045595854922, -0.012060301508], ['v', 7, 4.836501267717, 142, 4.850252880495, -0.045595854922, -0.012060301508], ['contract', 6, 5.058893689054, 122, 5.069262662437, -0.032989690722, -0.012060301508], ['parent', 6, 5.058893689054, 122, 5.069262662437, -0.032989690722, -0.012060301508], ['want', 6, 5.058893689054, 122, 5.069262662437, -0.032989690722, -0.012060301508]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['cols', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['freeze', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['isinstance', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['items', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['json', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['missing', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['resolve', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['sys', 3, 6.058893689054, 62, 6.045803689613, -0.03654822335, -0.012060301508], ['Path', 4, 5.643856189775, 82, 5.642447995382, -0.048979591837, -0.012060301508]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-rans" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

