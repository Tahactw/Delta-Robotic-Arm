"""Identifier-dmc parity for kinematics.py (Issue #6617, static, no sim).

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
Primary V-ary DMC: alpha0=0.5, clone threshold T=4, clone scale
beta=0.5. State: base b (init alpha0), sparse explicit e(a)
(c(a)=e(a) if present else b), total C (init V*alpha0), sparse
next(a), default_next, sparse tc(a) default 0, visits. Start root
0, default_next=0, current=0. Per token x: p=c_current(x)/C_current
(guard C<=0: p=1/V), bits=-log2 p; visits+=1; e(x)=c(x)+1, C+=1,
tc(x)+=1; dest=next(x) else default_next; if tc(x)>=T and dest
visits before this token > tc(x): clone dest to d' with
b'=beta*b_dest, e'=beta*e_dest explicit, C'=beta*C_dest,
transitions copied, default_next'=d' if default_next_dest==dest
else default_next_dest, tc' empty, visits'=0; next_current(x)=d',
reset tc_current(x)=0, current=d', clones+=1; else current=dest.
At most one clone/token; dest unchanged by cloning.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_dmc,
B_dmc/N (primary),redundancy vs H_bits,ratio,efficiency
H_bits/(B_dmc/N),per-token bits [mean,median type-7,pop std,min,
max] (12dp rounded bits),deciles q0.1..q0.9 type-7,bands
[lo,hi,count,share] [0,1),[1,2),[2,4),[4,6),[6,8),[8,10),[10,inf),
first-10 tokens [token,coding state,p,bits,cloned-after],last-10,
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N [k,B(k),B(k)/k,states,clones,successive diff/ratio pairs
for B,B/k,states,clones] (first row 0.0),inventory,comparisons].
inventory [S,clones,S/N,visits distribution [[visits,states]...],
visits [mean,median,pop std,min,max],visit bands 0/1/2/3-5/6-10/
>10 [label,count,share],tokens at root/cloned [counts,shares],
explicit transition count,tc distribution over explicit tc
entries [[tc,count]...],max/mean explicit out-degree,reachable
states from root via explicit+default count/share,final
[current id,visits,C],final C [sum,mean,median,min,max],final b
same,top-10 states visits desc id asc [id,visits,C,b,explicit
transitions,default_next],bottom-10 visits asc id asc].
comparisons [[label,total,B_dmc-total,B_dmc/total,total-B_dmc]...]
vs fixed N*ceil(log2 V) (0 if V<=1),8N,Huffman total,arithmetic
L_ideal=N*H_bits,terminated +2,LZ78 bits,BWT-MTF total (sentinel
BWT, MTF order-0 entropy total as previously pinned),PPM total
(K=2 PPM-C, no exclusion, contexts previous K..0, update orders
0..K after coding, order -1 prob 1/V),CTW total (D=2, KT
alpha=0.5, node prior 0.5, as previously pinned),Re-Pair B_fixed
(deterministic pair replacement, repr tie-break, grammar
G=M+2*R_count, alphabet V+R_count, B=G*ceil(log2 A) as previously
pinned).
variants rows [label,N',V',B,B/N',redundancy vs H_bits,states,
clones,B/N' delta vs primary,ratio] (transformed sequence own
N'/V'): alpha0 0.1/1.0/2.0; T 2/3/6/8,no-clone T=inf; beta
0.0/0.25/1.0 (beta=0 guard p=1/V if C<=0, then e(x)=1,C=1);
clone condition tc>=T only (no visits guard); no tc reset;
reversed; hapax-merged; hapax-removed; dis-merged (f_i<=2);
cap k=2,5,10 overflow symbol.
N/V rows: B_dmc denominator N/2,2N [label,value,delta,ratio];
alpha0=1/V variant row; fixed-length charge V replaced V_1 /
V-V_1 [label,total,delta vs fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [Re-Pair B_rep/N,G/N,CTW D=2 bits/token,PPM K=2
PPM-C bits/token,escapes/token,BWT-MTF bits/token,R/M,LZ78
bits/token,normalized complexity,Huffman L_huff (heap
(weight,height,min-identifier,creation-seq), V==1 length 1),
redundancy L_huff-H_bits,Shannon expected sum p_i ceil(-log2 p_i)
(0 if p_i==1),fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,
adaptive arithmetic bits/token alpha=0.5 (known alphabet V,
counts start alpha, update after token),simple-good-turing
H_sgt,H_full,stupid-backoff H_sb K0=5 alpha0=0.4,Katz H_katz
K0=5 d0=0.75,Jelinek-Mercer lambda0=0.1,Kneser-Ney D=0.75,
modified H_mkn,Witten-Bell H_wb,H_full_wb,Perks a0=1/V,Laplace
a0=1,Jeffreys a0=1/2,Wolpert-Wolf beta0=1/sqrt(N) posterior
expected entropies psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,
NSB alpha grid 10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,
Grassberger,Hausser-Strimmer,Chao-Shen,jackknife entropy,
Renyi-2,Basharin sd_b,Var_b,Simpson S2,Gini-Simpson,
Berger-Parker,richness Chao1,Chao1_bc,jack1,jack2,bootstrap,
Good-Turing V/C,Zelterman,Chao-Bunge S_cb(10),Chao-Lee,
Efron-Thisted/Good-Toulmin S_10(1.0),Margalef,Menhinick,TTR]
(formulas as previously defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_dmc/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_dmc/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,DMC bits share (sum bits_t,
12dp rounded, over tokens f_i==k, /B_dmc),cum,mean bits/token
in class] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,DMC bits total,share B_dmc,mean/occurrence,root-coded
count,cloned-state count,shares,loo H_bits,delta,ratio,B_dmc/N',
delta,ratio,states,delta,ratio,lot H_bits,delta,ratio,B_dmc/N',
delta,ratio,states,delta,ratio] loo=remove first occurrence
rebuilt, lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot B_dmc/N delta,loo B_dmc/N
delta; lot B_dmc/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),
[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl
f_i,self-information,mean DMC bits,lot/loo B_dmc/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-dmc anchors in repo Markdown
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
    prim=dmc_full(seq); B_dmc=prim["B"]; bpt0=prim["bpt"]
    states=prim["states"]; S=len(states); clones=prim["clones"]
    bits_list=[row[3] for row in prim["rows"]]
    # exact bits from B (rows rounded); distribution on rounded 12dp values
    def dist(vals):
        return [[k,v] for k,v in sorted(collections.Counter(vals).items())]
    def stats5(vals):
        if not vals: return [0.0,0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),r(min(vals)),r(max(vals))]
    band_edges=[(0,1),(1,2),(2,4),(4,6),(6,8),(8,10),(10,None)]
    bit_bands=[]
    for lo,hi in band_edges:
        cnt=sum(1 for b in bits_list if b>=lo and (hi is None or b<hi))
        bit_bands.append([lo,hi,cnt,r(div(cnt,total))])
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        Bk,Sk,ck=prim["snaps"][k-1]
        cur=[Bk,div(Bk,k),Sk,ck]
        row=[k,r(Bk),r(div(Bk,k)),Sk,ck]
        if prev is None: row+=[0.0]*8
        else:
            for a,b in zip(cur,prev): row+=[r(a-b),r(div(a,b))]
        prefix.append(row); prev=cur
    visits=[s["visits"] for s in states]
    visit_bands=[]
    for lab,pred in [("0",lambda v:v==0),("1",lambda v:v==1),
                     ("2",lambda v:v==2),("3-5",lambda v:3<=v<=5),
                     ("6-10",lambda v:6<=v<=10),(">10",lambda v:v>10)]:
        cnt=sum(1 for v in visits if pred(v))
        visit_bands.append([lab,cnt,r(div(cnt,S))])
    root_toks=sum(1 for row in prim["rows"] if row[1]==0)
    clone_toks=total-root_toks
    expl=[len(s["next"]) for s in states]
    tc_vals=[v for s in states for v in s["tc"].values()]
    seen=set(); stack=[0]
    while stack:
        u=stack.pop()
        if u in seen: continue
        seen.add(u)
        stack.extend(states[u]["next"].values())
        stack.append(states[u]["default"])
    Cs=[s["C"] for s in states]; bs=[s["b"] for s in states]
    def cstats(vals):
        if not vals: return [0.0,0.0,0.0,0.0,0.0]
        return [r(sum(vals)),r(mean(vals)),r(q(vals,0.5)),r(min(vals)),r(max(vals))]
    state_rows=[[i,s["visits"],r(s["C"]),r(s["b"]),len(s["next"]),s["default"]]
                for i,s in enumerate(states)]
    top_states=sorted(state_rows,key=lambda x:(-x[1],x[0]))[:10]
    bot_states=sorted(state_rows,key=lambda x:(x[1],x[0]))[:10]
    fin=states[prim["cur"]]
    inventory=[S,clones,r(div(S,total)),dist(visits),stats5(visits),
               visit_bands,[root_toks,clone_toks,r(div(root_toks,total)),
                            r(div(clone_toks,total))],
               sum(expl),dist(tc_vals),max(expl) if expl else 0,
               r(mean(expl)),len(seen),r(div(len(seen),S)),
               [prim["cur"],fin["visits"],r(fin["C"])],
               cstats(Cs),cstats(bs),top_states,bot_states]
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total)),
                 ("ctw",float(ctw_total)),("repair",rep_total)]
    comparisons=[[lab,r(tot),r(B_dmc-tot),r(div(B_dmc,tot)),r(tot-B_dmc)]
                 for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(B_dmc),r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          r(div(Hbits,bpt0)),stats5(bits_list),
          [r(q(bits_list,p/10)) for p in range(1,10)],bit_bands,
          prim["rows"][:10],prim["rows"][-10:],prefix,inventory,comparisons]
    def variant_row(label,tokens,**kw):
        vm=dmc_full(tokens,**kw)
        return [label,vm["N"],vm["V"],r(vm["B"]),r(vm["bpt"]),
                r(vm["bpt"]-Hbits),len(vm["states"]),vm["clones"],
                r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0))]
    variants=[]
    for a in (0.1,1.0,2.0):
        variants.append(variant_row(f"alpha0-{a}",seq,alpha0=a))
    for T in (2,3,6,8):
        variants.append(variant_row(f"T-{T}",seq,T=T))
    variants.append(variant_row("no-clone",seq,T=float("inf")))
    for beta in (0.0,0.25,1.0):
        variants.append(variant_row(f"beta-{beta}",seq,beta=beta))
    variants.append(variant_row("no-visits-guard",seq,guard=False))
    variants.append(variant_row("no-tc-reset",seq,reset=False))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [("\x00hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",[t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [("\x00dis" if freq[t]<=2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else "\x00overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_dmc,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    nv_rows.append(variant_row("alpha0-1-over-V",seq,alpha0=div(1,n)))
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
    comparators=([r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    bits_by_type=collections.Counter(); root_by_type=collections.Counter()
    for row in prim["rows"]:
        bits_by_type[row[0]]+=row[3]
        if row[1]==0: root_by_type[row[0]]+=1
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        db=sum(bits_by_type[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,B_dmc)),r(div(cum[3],B_dmc)),
                         r(div(db,k*v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(bits_by_type[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,B_dmc)),r(div(cum[3]+db_gt,B_dmc)),
                     r(div(db_gt,tok_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=dmc_full(tokens)
        return Hb,vm["bpt"],len(vm["states"])
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        db=bits_by_type[v]; rc=root_by_type.get(v,0); cc=f-rc
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,S1=seq_quantities(loo_tokens)
        Hb2,bpt2,S2x=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),r(db),
                       r(div(db,B_dmc)),r(div(db,f)),rc,cc,
                       r(div(rc,f)),r(div(cc,f)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       S1,S1-S,r(div(S1,S)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       S2x,S2x-S,r(div(S2x,S))])
    agg=[len(per_id),agg4([p[26] for p in per_id]),
         agg4([p[17] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[26]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[26]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[26]<0),
           sorted(p[0] for p in per_id if 0<=p[26]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[26]<0.1),
           sorted(p[0] for p in per_id if p[26]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[8],p[26],p[17]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[8],p[26],p[17]]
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


class TestKinematicsIdentDmc(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1248.536203670744, 6.211622903835, 0.858466192666, 1.160366348117, 0.861796795144, [6.211622903835, 5.726318349967, 2.49307868216, 2.844557053848, 13.855257827193], [3.504792152037, 4.252387161634, 4.717157113086, 5.096861539253, 5.726318349967, 6.097870064314, 6.523561956057, 8.228818690496, 10.134426320221], [[0, 1, 0, 0.0], [1, 2, 0, 0.0], [2, 4, 33, 0.164179104478], [4, 6, 81, 0.402985074627], [6, 8, 44, 0.218905472637], [8, 10, 21, 0.10447761194], [10, None, 22, 0.109452736318]], [['Rb', 0, 0.01724137931, 5.857980995128, False], ['Rp', 0, 0.016666666667, 5.906890595609, False], ['L1', 0, 0.016129032258, 5.954196310387, False], ['L2', 0, 0.015625, 6.0, False], ['ZB', 0, 0.015151515152, 6.044394119358, False], ['PHIS', 0, 0.014705882353, 6.08746284125, False], ['deg2rad', 0, 0.014285714286, 6.129283016945, False], ['np', 0, 0.013888888889, 6.169925001442, False], ['ik', 0, 0.013513513514, 6.209453365629, False], ['p', 0, 0.013157894737, 6.247927513444, False]], [['u', 8, 0.028466557912, 5.134588132368, False], ['print', 8, 0.01010021923, 6.629469582147, False], ['i', 8, 0.019346582355, 5.691777458309, False], ['round', 8, 0.018628587997, 5.746337864267, False], ['norm', 8, 6.989097e-05, 13.804534402995, False], ['linalg', 8, 6.7476383e-05, 13.855257827193, False], ['np', 8, 0.130772241064, 2.934871761458, False], ['e', 8, 0.012181267357, 6.359191948637, False], ['i', 8, 0.047016385424, 4.410692559565, False], ['A', 8, 0.031361157221, 4.994877394165, False]], [[1, 5.857980995128, 5.857980995128, 1, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 11.764871590736, 5.882435795368, 1, 0, 5.906890595609, 2.008349224848, 0.02445480024, 1.004174612424, 0.0, 1.0, 0.0, 0.0], [4, 23.719067901123, 5.929766975281, 1, 0, 11.954196310387, 2.016092374506, 0.047331179913, 1.008046187253, 0.0, 1.0, 0.0, 0.0], [8, 48.150132880119, 6.018766610015, 1, 0, 24.431064978996, 2.030017919795, 0.088999634734, 1.015008959898, 0.0, 1.0, 0.0, 0.0], [16, 93.358556777348, 5.834909798584, 1, 0, 45.208423897229, 1.938905485677, -0.183856811431, 0.969452742839, 0.0, 1.0, 0.0, 0.0], [32, 182.770083951508, 5.711565123485, 2, 1, 89.41152717416, 1.957721822836, -0.1233446751, 0.978860911418, 1.0, 2.0, 1.0, 0.0], [64, 350.192236667747, 5.471753697934, 4, 3, 167.422152716239, 1.916026020761, -0.239811425551, 0.95801301038, 2.0, 2.0, 2.0, 3.0], [128, 746.433800717823, 5.831514068108, 5, 4, 396.241564050076, 2.131497282237, 0.359760370174, 1.065748641119, 1.0, 1.25, 1.0, 1.333333333333], [201, 1248.536203670744, 6.211622903835, 9, 8, 502.102402952921, 1.672668363182, 0.380108835727, 1.065181843221, 4.0, 1.8, 4.0, 2.0]], [9, 8, 0.044776119403, [[13, 1], [16, 3], [17, 1], [19, 1], [27, 1], [38, 1], [39, 1]], [22.333333333333, 17.0, 9.380831519647, 13.0, 39.0], [['0', 0, 0.0], ['1', 0, 0.0], ['2', 0, 0.0], ['3-5', 0, 0.0], ['6-10', 0, 0.0], ['>10', 9, 1.0]], [17, 184, 0.084577114428, 0.915422885572], 8, [[0, 8], [1, 77], [2, 34], [3, 8]], 1, 0.888888888889, 9, 1.0, [8, 16, 33.9453125], [426.0546875, 47.339409722222, 46.0, 33.9453125, 69.125], [0.998046875, 0.110894097222, 0.03125, 0.001953125, 0.5], [[3, 39, 62.25, 0.0625, 1, 3], [4, 38, 69.125, 0.03125, 1, 4], [2, 27, 46.5, 0.125, 1, 2], [5, 19, 53.5625, 0.015625, 1, 5], [0, 17, 46.0, 0.5, 1, 0], [1, 16, 39.0, 0.25, 1, 1], [7, 16, 35.890625, 0.00390625, 1, 7], [8, 16, 33.9453125, 0.001953125, 0, 8], [6, 13, 39.78125, 0.0078125, 1, 6]], [[6, 13, 39.78125, 0.0078125, 1, 6], [1, 16, 39.0, 0.25, 1, 1], [7, 16, 35.890625, 0.00390625, 1, 7], [8, 16, 33.9453125, 0.001953125, 0, 8], [0, 17, 46.0, 0.5, 1, 0], [5, 19, 53.5625, 0.015625, 1, 5], [2, 27, 46.5, 0.125, 1, 2], [4, 38, 69.125, 0.03125, 1, 4], [3, 39, 62.25, 0.0625, 1, 3]]], [['fixed', 1206.0, 42.536203670744, 1.035270483972, -42.536203670744], ['bytes8', 1608.0, -359.463796329256, 0.776452862979, 359.463796329256], ['huffman', 1082.0, 166.536203670744, 1.153915160509, -166.536203670744], ['arithmetic-ideal', 1075.984498944821, 172.551704725923, 1.160366348117, -172.551704725923], ['arithmetic-terminated', 1077.984498944821, 170.551704725923, 1.158213503898, -170.551704725923], ['lz78', 1374.0, -125.463796329256, 0.908687193356, 125.463796329256], ['bwt-mtf', 1038.47432397921, 210.061879691534, 1.202279319614, -210.061879691534], ['ppm', 1200.053111120161, 48.483092550583, 1.040400789016, -48.483092550583], ['ctw', 1099.429400507843, 149.106803162901, 1.135621990001, -149.106803162901], ['repair', 1274.0, -25.463796329256, 0.980012718737, 25.463796329256]]], [[['alpha0-0.1', 201, 58, 1342.587664451875, 6.679540619164, 1.326383907995, 9, 8, 0.467917715329, 1.075329382123], ['alpha0-1.0', 201, 58, 1217.814178273736, 6.058777006337, 0.705620295169, 9, 8, -0.152845897498, 0.975393564635], ['alpha0-2.0', 201, 58, 1193.418567017754, 5.937405806058, 0.58424909489, 9, 8, -0.274217097776, 0.955854194303], ['T-2', 201, 58, 1784.384356417747, 8.877534111531, 3.524377400363, 29, 28, 2.665911207697, 1.429181109183], ['T-3', 201, 58, 1384.571515949467, 6.888415502236, 1.535258791068, 15, 14, 0.676792598402, 1.108955841151], ['T-6', 201, 58, 1205.241468855045, 5.996226213209, 0.643069502041, 5, 4, -0.215396690625, 0.965323604803], ['T-8', 201, 58, 1188.40679549162, 5.912471619361, 0.559314908193, 4, 3, -0.299151284473, 0.951840076401], ['no-clone', 201, 58, 1172.826640297512, 5.83495840944, 0.481801698272, 1, 0, -0.376664494394, 0.939361339182], ['beta-0.0', 201, 58, 396.979856492171, 1.975024161653, -3.378132549516, 9, 8, -4.236598742182, 0.317956223716], ['beta-0.25', 201, 58, 1414.805273671366, 7.03883220732, 1.685675496152, 9, 8, 0.827209303486, 1.133171204417], ['beta-1.0', 201, 58, 1172.826640297512, 5.83495840944, 0.481801698272, 9, 8, -0.376664494394, 0.939361339182], ['no-visits-guard', 201, 58, 1248.536203670744, 6.211622903835, 0.858466192666, 9, 8, 0.0, 1.0], ['no-tc-reset', 201, 58, 1248.536203670744, 6.211622903835, 0.858466192666, 9, 8, 0.0, 1.0], ['reversed', 201, 58, 1245.804488228422, 6.198032279743, 0.844875568575, 9, 8, -0.013590624091, 0.997812065494], ['hapax-merged', 201, 47, 1175.672720023822, 5.849118010069, 0.4959612989, 9, 8, -0.362504893766, 0.941640872381], ['hapax-removed', 189, 46, 1106.471885034029, 5.854348598064, 0.501191886895, 9, 8, -0.357274305771, 0.94248293702], ['dis-merged', 201, 31, 1006.807210328018, 5.008991096159, -0.344165615009, 15, 14, -1.202631807675, 0.806390080935], ['cap-2-overflow', 201, 59, 1091.42636694344, 5.429981925092, 0.076825213923, 18, 17, -0.781640978743, 0.874164772903], ['cap-5-overflow', 201, 59, 1207.419376930939, 6.007061576771, 0.653904865603, 12, 11, -0.204561327064, 0.967067973985], ['cap-10-overflow', 201, 59, 1250.045991477652, 6.219134285958, 0.86597757479, 9, 8, 0.007511382124, 1.001209246318]], [['N-half', 12.423245807669, 6.211622903835, 2.0], ['N-double', 3.105811451917, -3.105811451917, 0.5], ['alpha0-1-over-V', 201, 58, 1471.281899254313, 7.319810444051, 1.966653732883, 9, 8, 1.108187540217, 1.178405475891], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 59, 1263.454546972549, 6.254725480062, 0.901568768894, 9, 8, 0.043102576228, 1.006939020107], ['remove-first-hapax', 200, 57, 1234.744566543267, 6.173722832716, 0.820566121548, 9, 8, -0.037900071118, 0.993898523509]], [6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -1.235717228113, -0.778938022669, -1.164844768458, -0.707643101562, -0.770372260677, -0.858466192666, -0.718918246157, -1.08110767997, -0.645349391506, -1.041815260596, -0.823819303703, -0.916796567873, -1.025726774961, -0.639654880738, -0.653904955525, -0.670440793523, -0.579252591255, -0.666421450528, -0.541032312834, -0.587013960296, -1.489778088976, 0.801063707948, 0.874599917811, 0.812473360587, 0.886077581895, 0.875978907187, 0.861796795144, 0.884262413014, 0.825954070827, 0.896106154302, 0.832279699408, 0.867374546643, 0.852406274163, 0.834869760956, 0.897022905183, 0.894728806682, 0.892066726538, 0.906746980584, 0.892713794632, 0.912900006776, 0.905497489242, 0.760162825072, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -12.37412073677, -7.800063736013, -11.664424090378, -7.086136680842, -7.714288632552, -8.596436203057, -7.199042770815, -10.825904711084, -6.462345192107, -10.432441602939, -8.24949211469, -9.180539984249, -10.271336085275, -6.405321981475, -6.548018175972, -6.713603352916, -5.800470640216, -6.673354795743, -5.417743646516, -5.878190781536, -14.918213912212, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -11.611365602811, -12.229012661635, -4.171067095348, -8.052062120224, -8.728482161097, -12.428825920271, -11.780394620921, 38.356719503572, 0.853008294896, -4.111365602811, -4.111365602811, -63.363350735067, -70.020361030831, -73.822808388881, 0.843325439919, 0.834991400278, 0.94371892811, 0.891351858723, 0.882224783067, 0.83229527861, 0.841044696382, 1.517555157587, 1.011509817529, 0.944524492709, 0.944524492709, 0.145025189866, 0.055200771686, 0.00389356223], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.096825095525, 0.096825095525, 10.074136432237], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.203074079207, 0.299899174732, 7.923291872424], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.251372904829, 0.551272079561, 6.974403828909], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.08243447444, 0.633706554001, 6.432651610559], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.11579795523, 0.749504509232, 5.783117576639], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.027996282354, 0.777500791585, 5.825728681091], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.030906367481, 0.808407159066, 5.512531246294], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.031322840778, 0.839729999845, 4.888462589202], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.037421211878, 0.877151211723, 5.191304201671], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.877151211723, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.122848788277, 1.0, 3.741003896128]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 26.972426089575, 0.021603239065, 6.743106522394, 0, 4, 0.0, 1.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.214813082728, 0.003190178894, 1.00051358219, 9, 0, 1.0, 5.31810821041, -0.035048500758, 0.993452741504, 6.175747981036, -0.035874922798, 0.994224549147, 9, 0, 1.0], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 25.230345865504, 0.02020794094, 6.307586466376, 1, 3, 0.25, 0.75, 5.350697297353, -0.002459413815, 0.999540567566, 6.214354607379, 0.002731703544, 1.00043977292, 9, 0, 1.0, 5.31810821041, -0.035048500758, 0.993452741504, 6.178603868355, -0.03301903548, 0.99468431423, 9, 0, 1.0], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 18.47295799015, 0.014795692697, 6.157652663383, 1, 2, 0.333333333333, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.213930162891, 0.002307259056, 1.000371442229, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.183780172742, -0.027842731093, 0.99551763983, 9, 0, 1.0], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21.48857091987, 0.017211011468, 7.16285697329, 1, 2, 0.333333333333, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.215554973666, 0.003932069831, 1.000633018117, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.174472391704, -0.03715051213, 0.994019193904, 9, 0, 1.0], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 22.359903950076, 0.01790889514, 7.453301316692, 1, 2, 0.333333333333, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.214575372616, 0.002952468781, 1.00047531359, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.169387770005, -0.04223513383, 0.993200628164, 9, 0, 1.0], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 19.716074807639, 0.015791352105, 6.57202493588, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.214703160979, 0.003080257144, 1.00049588605, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.178148102332, -0.033474801502, 0.994610941131, 9, 0, 1.0], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 29.525741516134, 0.023648286233, 5.905148303227, 0, 5, 0.0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.214819204371, 0.003196300537, 1.000514567704, 9, 0, 1.0, 5.31742795377, -0.035728757398, 0.99332566571, 6.181029291382, -0.030593612453, 0.995074779502, 9, 0, 1.0], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21.75994563253, 0.017428365768, 7.253315210843, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.212166830428, 0.000543926594, 1.000087565939, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.17661309057, -0.035009813264, 0.994363821854, 9, 0, 1.0], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 46.721737815036, 0.037421211878, 5.191304201671, 0, 9, 0.0, 1.0, 5.357118359929, 0.003961648761, 1.000740058432, 6.217389022015, 0.005766118181, 1.000928278852, 9, 0, 1.0, 5.327943927965, -0.025212783203, 0.995290109264, 6.201466048848, -0.010156854986, 0.998364862912, 9, 0, 1.0], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21.85847927434, 0.017507285099, 7.286159758113, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.212166830428, 0.000543926594, 1.000087565939, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.17661309057, -0.035009813264, 0.994363821854, 9, 0, 1.0], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 20.419026387733, 0.016354372687, 6.806342129244, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.214168973751, 0.002546069916, 1.000409888037, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.179983549091, -0.031639354744, 0.994906426994, 9, 0, 1.0], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 20.197293495529, 0.016176778404, 6.732431165176, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.213710315302, 0.002087411468, 1.00033604929, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.179088547299, -0.032534356536, 0.994762341977, 9, 0, 1.0], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 22.044217845879, 0.017656050166, 7.348072615293, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.213427855088, 0.001804951253, 1.000290576437, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.169233634845, -0.04238926899, 0.993175814172, 9, 0, 1.0], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 21.591660663985, 0.017293579954, 5.397915165996, 0, 4, 0.0, 1.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.217485127722, 0.005862223887, 1.000943750768, 9, 0, 1.0, 5.31810821041, -0.035048500758, 0.993452741504, 6.191883530436, -0.019739373399, 0.996822187421, 9, 0, 1.0], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 17.933028526945, 0.014363242711, 5.977676175648, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.213710315302, 0.002087411468, 1.00033604929, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.183647483921, -0.027975419914, 0.995496278453, 9, 0, 1.0], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 28.704191629271, 0.022990275768, 5.740838325854, 0, 5, 0.0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.215300511678, 0.003677607844, 1.000592052657, 9, 0, 1.0, 5.31742795377, -0.035728757398, 0.99332566571, 6.185403215244, -0.026219688591, 0.995778931046, 9, 0, 1.0], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 28.811224798503, 0.023076002693, 5.762244959701, 0, 5, 0.0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.215300511678, 0.003677607844, 1.000592052657, 9, 0, 1.0, 5.31742795377, -0.035728757398, 0.99332566571, 6.185403215244, -0.026219688591, 0.995778931046, 9, 0, 1.0], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 29.127993149882, 0.02332971448, 7.28199828747, 0, 4, 0.0, 1.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.215476674546, 0.003853770712, 1.000620412857, 9, 0, 1.0, 5.31810821041, -0.035048500758, 0.993452741504, 6.172378449181, -0.039244454654, 0.993682093189, 9, 0, 1.0], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21.698944853777, 0.017379507931, 7.232981617926, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.212334365399, 0.000711461564, 1.000114537147, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.173612226645, -0.03801067719, 0.993880717201, 9, 0, 1.0], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 28.697694522511, 0.022985071989, 5.739538904502, 0, 5, 0.0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.183932119601, -0.027690784234, 0.995542101531, 8, -1, 0.888888888889, 5.31742795377, -0.035728757398, 0.99332566571, 6.155973656222, -0.055649247613, 0.991041109791, 8, -1, 0.888888888889], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 22.680842709235, 0.018165947165, 7.560280903078, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.217633295507, 0.006010391673, 1.000967604081, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.180276087135, -0.0313468167, 0.994953522262, 9, 0, 1.0], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 20.823055063872, 0.016677974577, 6.941018354624, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.213710315302, 0.002087411468, 1.00033604929, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.179088547299, -0.032534356536, 0.994762341977, 9, 0, 1.0], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 89.672127552719, 0.071821808041, 3.448927982797, 2, 24, 0.076923076923, 0.923076923077, 5.365046874501, 0.011890163332, 1.00222114987, 6.223955526793, 0.012332622959, 1.001985410761, 9, 0, 1.0, 5.510265635772, 0.157108924604, 1.029348837159, 6.262833555621, 0.051210651787, 1.00824432722, 6, -3, 0.666666666667], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 63.709032188547, 0.051026980236, 4.24726881257, 4, 11, 0.266666666667, 0.733333333333, 5.360973684991, 0.007816973822, 1.001460254994, 6.204009341534, -0.0076135623, 0.998774303846, 9, 0, 1.0, 5.371021542033, 0.017864830864, 1.003337251612, 6.240310842543, 0.028687938709, 1.004618428896, 8, -1, 0.888888888889], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 20.737118912762, 0.016609145055, 6.912372970921, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.214168973751, 0.002546069916, 1.000409888037, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.179983549091, -0.031639354744, 0.994906426994, 9, 0, 1.0], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 39.107700713616, 0.031322840778, 4.888462589202, 0, 8, 0.0, 1.0, 5.356214312592, 0.003057601424, 1.000571177268, 6.217617016415, 0.005994112581, 1.000964983334, 9, 0, 1.0, 5.323664856013, -0.029491855155, 0.994490754382, 6.196383408404, -0.015239495431, 0.997546616131, 9, 0, 1.0], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 34.954372086545, 0.027996282354, 5.825728681091, 0, 6, 0.0, 1.0, 5.353972407513, 0.000815696345, 1.000152376698, 6.213296554154, 0.00167365032, 1.000269438494, 9, 0, 1.0, 5.31826818053, -0.034888530638, 0.993482624829, 6.188724791606, -0.022898112228, 0.996313666721, 9, 0, 1.0], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 28.839086949554, 0.023098318547, 5.767817389911, 0, 5, 0.0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.218149304876, 0.006526401041, 1.001050675668, 9, 0, 1.0, 5.31742795377, -0.035728757398, 0.99332566571, 6.188423946039, -0.023198957796, 0.996265234037, 9, 0, 1.0], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 21.658711930564, 0.017347283857, 7.219570643521, 0, 3, 0.0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.214703160979, 0.003080257144, 1.00049588605, 9, 0, 1.0, 5.320659632807, -0.032497078361, 0.993929361662, 6.171791360998, -0.039831542836, 0.993587578729, 9, 0, 1.0], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 38.587718724056, 0.030906367481, 5.512531246294, 0, 7, 0.0, 1.0, 5.355180282114, 0.002023570946, 1.000378014517, 6.217551332971, 0.005928429137, 1.000954409054, 9, 0, 1.0, 5.320400437405, -0.032756273763, 0.993880942492, 6.188644273275, -0.02297863056, 0.996300704194, 9, 0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.026658581245, -0.031639354744, -0.055649247613, 0.051210651787], [0.002180924161, 0.003016362963, -0.027690784234, 0.012332622959]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['np', 'p'], []])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 3.448927982797, 0.051210651787, 0.012332622959], ['p', 15, 3.74416109557, 4.24726881257, 0.028687938709, -0.0076135623], ['array', 9, 4.481126689737, 5.191304201671, -0.010156854986, 0.005766118181], ['phi', 8, 4.651051691179, 4.888462589202, -0.015239495431, 0.005994112581], ['u', 7, 4.843696769121, 5.512531246294, -0.02297863056, 0.005928429137], ['qs', 6, 5.066089190458, 5.825728681091, -0.022898112228, 0.00167365032], ['ValueError', 5, 5.329123596292, 5.905148303227, -0.030593612453, 0.003196300537], ['du', 5, 5.329123596292, 5.740838325854, -0.026219688591, 0.003677607844], ['dz', 5, 5.329123596292, 5.762244959701, -0.026219688591, 0.003677607844], ['h2', 5, 5.329123596292, 5.739538904502, -0.055649247613, -0.027690784234]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 6.157652663383, -0.027842731093, 0.002307259056], ['PHIS', 3, 6.066089190458, 7.16285697329, -0.03715051213, 0.003932069831], ['Rp', 3, 6.066089190458, 7.453301316692, -0.04223513383, 0.002952468781], ['S', 3, 6.066089190458, 6.57202493588, -0.033474801502, 0.003080257144], ['a', 3, 6.066089190458, 7.253315210843, -0.035009813264, 0.000543926594], ['b', 3, 6.066089190458, 7.286159758113, -0.035009813264, 0.000543926594], ['base', 3, 6.066089190458, 6.806342129244, -0.031639354744, 0.002546069916], ['c', 3, 6.066089190458, 6.732431165176, -0.032534356536, 0.002087411468], ['cos', 3, 6.066089190458, 7.348072615293, -0.04238926899, 0.001804951253], ['dt', 3, 6.066089190458, 5.977676175648, -0.027975419914, 0.002087411468]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-dmc" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

