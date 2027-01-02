"""Identifier-dmc parity for hw_interface_check.py (Issue #6616, static, no sim).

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


class TestHwInterfaceCheckIdentDmc(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 1250.039640685896, 6.250198203429, 0.803185042969, 1.14745421377, 0.871494468363, [6.25019820343, 5.014042564202, 3.19542988963, 2.233313707714, 14.968261788268], [3.449271222283, 3.854418776798, 4.297329373915, 4.70478178003, 5.014042564202, 5.50869610528, 6.272684912751, 9.822441756709, 12.039930004757], [[0, 1, 0, 0.0], [1, 2, 0, 0.0], [2, 4, 48, 0.24], [4, 6, 85, 0.425], [6, 8, 23, 0.115], [8, 10, 5, 0.025], [10, None, 39, 0.195]], [['EXPECTED', 0, 0.016949152542, 5.882643049362, False], ['PID', 0, 0.016393442623, 5.930737337563, False], ['REQUIRED_SIGNALS', 0, 0.015873015873, 5.9772799235, False], ['check', 0, 0.015384615385, 6.022367813028, False], ['contract', 0, 0.014925373134, 6.066089190458, False], ['errors', 0, 0.014492753623, 6.108524456778, False], ['names', 0, 0.014084507042, 6.149747119505, False], ['get', 0, 0.013698630137, 6.18982455888, False], ['s', 0, 0.013333333333, 6.228818690496, False], ['s', 0, 0.038961038961, 4.681824039974, False]], [['errors', 9, 0.03861453771, 4.6947120901, False], ['print', 9, 0.029678514916, 5.074437287044, False], ['e', 9, 0.038054575831, 4.715786250334, False], ['print', 9, 0.06412961837, 3.962865367937, False], ['errors', 9, 0.068488424249, 3.867996021997, False], ['errors', 9, 0.100276602126, 3.317943078513, False], ['__name__', 9, 3.2225839e-05, 14.921422569223, False], ['exit', 9, 3.1196381e-05, 14.968261788268, False], ['sys', 9, 0.030986426434, 5.012219806702, False], ['main', 9, 0.007535993901, 7.05198648734, False]], [[1, 5.882643049362, 5.882643049362, 1, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 11.813380386925, 5.906690193462, 1, 0, 5.930737337563, 2.008175625785, 0.024047144101, 1.004087812893, 0.0, 1.0, 0.0, 0.0], [4, 23.813028123453, 5.953257030863, 1, 0, 11.999647736528, 2.015767489364, 0.046566837401, 1.007883744682, 0.0, 1.0, 0.0, 0.0], [8, 48.327213449074, 6.040901681134, 1, 0, 24.514185325621, 2.029444268849, 0.087644650271, 1.014722134424, 0.0, 1.0, 0.0, 0.0], [16, 89.659781721299, 5.603736357581, 1, 0, 41.332568272225, 1.855264877123, -0.437165323553, 0.927632438562, 0.0, 1.0, 0.0, 0.0], [32, 178.077656706065, 5.564926772065, 2, 1, 88.417874984766, 1.986148675441, -0.038809585517, 0.99307433772, 1.0, 2.0, 1.0, 0.0], [64, 312.673634314953, 4.885525536171, 4, 3, 134.595977608888, 1.755827430002, -0.679401235893, 0.877913715001, 2.0, 2.0, 2.0, 3.0], [128, 712.784397896762, 5.568628108568, 7, 6, 400.11076358181, 2.279643435426, 0.683102572397, 1.139821717713, 3.0, 1.75, 3.0, 2.0], [200, 1250.039640685896, 6.250198203429, 10, 9, 537.255242789133, 1.75374158634, 0.681570094861, 1.122394615258, 3.0, 1.428571428571, 3.0, 1.5]], [10, 9, 0.05, [[11, 2], [13, 1], [15, 1], [18, 1], [20, 1], [25, 1], [28, 1], [29, 1], [30, 1]], [20.0, 19.0, 7.141428428543, 11.0, 30.0], [['0', 0, 0.0], ['1', 0, 0.0], ['2', 0, 0.0], ['3-5', 0, 0.0], ['6-10', 0, 0.0], ['>10', 10, 1.0]], [28, 172, 0.14, 0.86], 9, [[0, 9], [1, 74], [2, 24], [3, 14]], 1, 0.9, 10, 1.0, [9, 11, 34.3037109375], [424.6962890625, 42.46962890625, 43.037109375, 31.4375, 57.5], [0.9990234375, 0.09990234375, 0.0234375, 0.0009765625, 0.5], [[4, 30, 45.71875, 0.03125, 1, 4], [6, 29, 50.4296875, 0.0078125, 1, 6], [0, 28, 57.5, 0.5, 1, 0], [8, 25, 46.607421875, 0.001953125, 1, 8], [5, 20, 42.859375, 0.015625, 1, 5], [7, 18, 43.21484375, 0.00390625, 1, 7], [3, 15, 31.4375, 0.0625, 1, 3], [2, 13, 32.875, 0.125, 1, 2], [1, 11, 39.75, 0.25, 1, 1], [9, 11, 34.3037109375, 0.0009765625, 0, 9]], [[1, 11, 39.75, 0.25, 1, 1], [9, 11, 34.3037109375, 0.0009765625, 0, 9], [2, 13, 32.875, 0.125, 1, 2], [3, 15, 31.4375, 0.0625, 1, 3], [7, 18, 43.21484375, 0.00390625, 1, 7], [5, 20, 42.859375, 0.015625, 1, 5], [8, 25, 46.607421875, 0.001953125, 1, 8], [0, 28, 57.5, 0.5, 1, 0], [6, 29, 50.4296875, 0.0078125, 1, 6], [4, 30, 45.71875, 0.03125, 1, 4]]], [['fixed', 1200.0, 50.039640685896, 1.041699700572, -50.039640685896], ['bytes8', 1600.0, -349.960359314104, 0.781274775429, 349.960359314104], ['huffman', 1099.0, 151.039640685896, 1.137433703991, -151.039640685896], ['arithmetic-ideal', 1089.402632092141, 160.637008593755, 1.14745421377, -160.637008593755], ['arithmetic-terminated', 1091.402632092141, 158.637008593755, 1.145351499006, -158.637008593755], ['lz78', 1426.0, -175.960359314104, 0.87660563863, 175.960359314104], ['bwt-mtf', 1025.936659513045, 224.102981172851, 1.218437443574, -224.102981172851], ['ppm', 1153.608215267324, 96.431425418571, 1.083591139645, -96.431425418571], ['ctw', 1076.150363622628, 173.889277063268, 1.161584554484, -173.889277063268], ['repair', 1239.0, 11.039640685896, 1.008910121619, -11.039640685896]]], [[['alpha0-0.1', 200, 59, 1343.98867302952, 6.719943365148, 1.272930204687, 10, 9, 0.469745161718, 1.07515684246], ['alpha0-1.0', 200, 59, 1219.451701236293, 6.097258506181, 0.650245345721, 10, 9, -0.152939697248, 0.975530424433], ['alpha0-2.0', 200, 59, 1194.77796882787, 5.973889844139, 0.526876683679, 10, 9, -0.27630835929, 0.95579206446], ['T-2', 200, 59, 1681.17386345245, 8.405869317262, 2.958856156802, 29, 28, 2.155671113833, 1.344896440668], ['T-3', 200, 59, 1353.605060938926, 6.768025304695, 1.321012144234, 16, 15, 0.517827101265, 1.082849708827], ['T-6', 200, 59, 1194.353396617454, 5.971766983087, 0.524753822627, 5, 4, -0.278431220342, 0.955452417463], ['T-8', 200, 59, 1189.569833868369, 5.947849169342, 0.500836008881, 4, 3, -0.302349034088, 0.951625688619], ['no-clone', 200, 59, 1187.163949708891, 5.935819748544, 0.488806588084, 1, 0, -0.314378454885, 0.949701042327], ['beta-0.0', 200, 59, 400.663288250866, 2.003316441254, -3.443696719206, 10, 9, -4.246881762175, 0.32052046608], ['beta-0.25', 200, 59, 1454.843589086132, 7.274217945431, 1.82720478497, 10, 9, 1.024019742001, 1.163837963001], ['beta-1.0', 200, 59, 1187.163949708891, 5.935819748544, 0.488806588084, 10, 9, -0.314378454885, 0.949701042327], ['no-visits-guard', 200, 59, 1250.039640685896, 6.250198203429, 0.803185042969, 10, 9, 0.0, 1.0], ['no-tc-reset', 200, 59, 1250.039640685896, 6.250198203429, 0.803185042969, 10, 9, 0.0, 1.0], ['reversed', 200, 59, 1178.239153808234, 5.891195769041, 0.44418260858, 10, 9, -0.359002434388, 0.942561432021], ['hapax-merged', 200, 44, 1119.906259150583, 5.599531295753, 0.152518135292, 11, 10, -0.650666907677, 0.895896596156], ['hapax-removed', 184, 43, 1034.965148565739, 5.624810590031, 0.17779742957, 10, 9, -0.625387613398, 0.899941154977], ['dis-merged', 200, 30, 948.437791979683, 4.742188959898, -0.704824200562, 14, 13, -1.508009243531, 0.758726172443], ['cap-2-overflow', 200, 60, 1072.361620398797, 5.361808101994, -0.085205058467, 17, 16, -0.888390101435, 0.857862091326], ['cap-5-overflow', 200, 60, 1298.596132663106, 6.492980663316, 1.045967502855, 15, 14, 0.242782459886, 1.038843961741], ['cap-10-overflow', 200, 60, 1264.727165658577, 6.323635828293, 0.876622667832, 10, 9, 0.073437624863, 1.011749647367]], [['N-half', 12.500396406859, 6.250198203429, 2.0], ['N-double', 3.125099101715, -3.125099101715, 0.5], ['alpha0-1-over-V', 200, 59, 1475.537328051649, 7.377686640258, 1.930673479798, 10, 9, 1.127488436829, 1.180392429189], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 60, 1265.97367543605, 6.298376494707, 0.851363334246, 10, 9, 0.048178291277, 1.007708282155], ['remove-first-hapax', 199, 58, 1234.140657675192, 6.201711847614, 0.754698687153, 10, 9, -0.048486355815, 0.992242429082]], [6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -1.220713153898, -0.609204658716, -1.013412473138, -0.634053823538, -0.722344900325, -0.803185042969, -0.704700576944, -1.103860728569, -0.529424617298, -0.990312095315, -0.785469242048, -0.871917900803, -0.974821175742, -0.592329802707, -0.59399426204, -0.611860231982, -0.557985583144, -0.552586897629, -0.510016003391, -0.51542398653, -1.212784241786, 0.804692089088, 0.902530345617, 0.837859146198, 0.898554605326, 0.884428481015, 0.871494468363, 0.887251483232, 0.823387884249, 0.915294747452, 0.841555089441, 0.874328906623, 0.860497559849, 0.844033557975, 0.905230236958, 0.90496393191, 0.902105467368, 0.91072513783, 0.911588900121, 0.918400027201, 0.917534777338, 0.805960674796, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -13.823491162334, -6.898701131318, -11.475995258588, -7.180095830158, -8.179913777379, -9.095356519873, -7.980107502225, -12.500241336057, -5.995263092699, -11.214404017714, -8.894740825116, -9.873695026179, -11.038983126137, -6.707608390036, -6.726456912149, -6.928773137552, -6.318690638069, -6.257555324448, -5.775477795921, -5.836718396872, -13.733703282072, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, -7.976855140835, -9.119712283692, -1.199712283692, 0.849935957514, -8.760980461443, -11.989277501084, -4.710683807402, 33.163738420533, -0.853257134601, -16.119712283692, -16.119712283692, -65.172840666263, -71.947782274692, -75.824712283692, 0.89520644651, 0.880192501915, 0.984239137962, 1.011165779954, 0.884905234155, 0.842494445376, 0.93811479752, 1.435678714824, 0.988790589073, 0.788232091267, 0.788232091267, 0.143811258464, 0.05480748526, 0.003875474449], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.148075563386, 0.148075563386, 11.568770253111], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.178830098477, 0.326905661863, 7.983739715858], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.148142093348, 0.475047755212, 6.858647745911], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.183493048988, 0.6585408042, 6.371488472929], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.024939356437, 0.683480160637, 6.235036831826], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.076495962022, 0.759976122658, 5.312388048872], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.051984004313, 0.811960126972, 4.641576148089], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.059906907272, 0.871867034243, 4.680375552537], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.033007152253, 0.904874186497, 4.584472082522], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.904874186497, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.095125813503, 1.0, 3.835839926828]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 27.469651017029, 0.02197502393, 6.867412754257, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.25365291323, 0.0034547098, 1.000552736039, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.212250136335, -0.037948067094, 0.993928501808, 10, 0, 1.0], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 23.73048409551, 0.018983785252, 7.91016136517, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.25253671028, 0.002338506851, 1.000374149231, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.205800850464, -0.044397352966, 0.992896648791, 10, 0, 1.0], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 41.260248742698, 0.033007152253, 4.584472082522, 1, 8, 0.111111111111, 0.888888888889, 5.451502606223, 0.004489445762, 1.000824203216, 6.256319016553, 0.006120813123, 1.000979299044, 10, 0, 1.0, 5.426437828822, -0.020575331639, 0.996222639632, 6.256673238982, 0.006475035552, 1.001035972835, 10, 0, 1.0], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 26.397274507358, 0.021117149927, 6.599318626839, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.255479358669, 0.005281155239, 1.000844958043, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.218016759965, -0.032181443465, 0.994851132329, 10, 0, 1.0], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 26.755208672726, 0.021403488179, 6.688802168182, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.264635406482, 0.014437203053, 1.002309879236, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.226553462252, -0.023644741177, 0.996216961381, 10, 0, 1.0], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 31.175184159132, 0.024939356437, 6.235036831826, 1, 4, 0.2, 0.8, 5.446881075878, -0.000132084582, 0.999975751007, 6.251867004469, 0.00166880104, 1.000266999699, 10, 0, 1.0, 5.413694593809, -0.033318566651, 0.993883149229, 6.219837359127, -0.030360844302, 0.995142418958, 10, 0, 1.0], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 18.297994534236, 0.014637931421, 6.099331511412, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.254334408613, 0.004136205184, 1.000661771843, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.223269160568, -0.026929042861, 0.995691489776, 10, 0, 1.0], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 33.10036337604, 0.02647945097, 5.51672722934, 3, 3, 0.5, 0.5, 5.448340845001, 0.001327684541, 1.000243745426, 6.258375440378, 0.008177236949, 1.001308316422, 10, 0, 1.0, 5.415073507865, -0.031939652596, 0.99413629972, 6.226430920214, -0.023767283216, 0.996197355277, 10, 0, 1.0], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 65.7457922326, 0.052594965866, 4.383052815507, 2, 13, 0.133333333333, 0.866666666667, 5.455377304777, 0.008364144317, 1.001535546926, 6.259321043131, 0.009122839702, 1.001459608064, 10, 0, 1.0, 5.473190936578, 0.026177776117, 1.004805895515, 6.307170523754, 0.056972320325, 1.009115282183, 10, 0, 1.0], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 16.310685392213, 0.013048134524, 5.436895130738, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.255682852098, 0.005484648669, 1.000877515959, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.232559383868, -0.017638819562, 0.997177878367, 10, 0, 1.0], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 53.16524549908, 0.042530847638, 3.322827843692, 4, 12, 0.25, 0.75, 5.455860978348, 0.008847817887, 1.001624343035, 6.225085838865, -0.025112364565, 0.995982149086, 10, 0, 1.0, 5.483515185064, 0.036502024603, 1.006701291796, 6.17740179211, -0.07279641132, 0.988352943547, 9, -1, 0.9], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 26.496055240081, 0.021196172007, 6.62401381002, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.254151612446, 0.003953409016, 1.000632525384, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.216936752799, -0.033261450631, 0.994678336663, 10, 0, 1.0], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 24.741076726745, 0.019792233719, 6.185269181686, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.256401315212, 0.006203111783, 1.000992466412, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.217703803528, -0.032494399901, 0.994801060887, 10, 0, 1.0], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 20.430650069228, 0.016344001745, 6.810216689743, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.252322204269, 0.002124000839, 1.000339829357, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.216498641761, -0.033699561669, 0.994608241119, 10, 0, 1.0], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 20.00760656087, 0.016005577671, 6.669202186957, 1, 2, 0.333333333333, 0.666666666667, 5.442585834812, -0.004427325649, 0.99918720122, 6.25321857236, 0.003020368931, 1.000483243704, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.219468669396, -0.030729534034, 0.995083430472, 10, 0, 1.0], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 23.646193454508, 0.018916354878, 7.882064484836, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.254603580669, 0.004405377239, 1.000704838006, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.206564123311, -0.043634080119, 0.993018768574, 10, 0, 1.0], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 32.989413035868, 0.026390693513, 4.123676629483, 1, 7, 0.125, 0.875, 5.450594015935, 0.003580855474, 1.000657397985, 6.25848622355, 0.008288020121, 1.001326041167, 10, 0, 1.0, 5.421584345186, -0.025428815275, 0.995331603849, 6.23501994215, -0.01517826128, 0.997571555207, 10, 0, 1.0], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 30.776299987298, 0.024620259219, 4.3966142839, 1, 6, 0.142857142857, 0.857142857143, 5.449554789324, 0.002541628863, 1.000466609642, 6.257180863289, 0.006982659859, 1.001117190149, 10, 0, 1.0, 5.417756926344, -0.029256234117, 0.994628940071, 6.2629434806, 0.01274527717, 1.00203917968, 10, 0, 1.0], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 15.543795108892, 0.012434641753, 5.181265036297, 3, 0, 1.0, 0.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.255467109933, 0.005268906503, 1.000842998307, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.246808374622, -0.003389828808, 0.99945764459, 10, 0, 1.0], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 35.189152380485, 0.028150429183, 5.864858730081, 0, 6, 0.0, 1.0, 5.448340845001, 0.001327684541, 1.000243745426, 6.262030413661, 0.011832210231, 1.001893093602, 10, 0, 1.0, 5.415073507865, -0.031939652596, 0.99413629972, 6.232491932064, -0.017706271366, 0.99716708642, 10, 0, 1.0], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 41.89659580473, 0.033516213759, 5.237074475591, 0, 8, 0.0, 1.0, 5.450594015935, 0.003580855474, 1.000657397985, 6.255382138021, 0.005183934592, 1.000829403232, 10, 0, 1.0, 5.421584345186, -0.025428815275, 0.995331603849, 6.249126712341, -0.001071491088, 0.999828566862, 10, 0, 1.0], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 28.364293428705, 0.022690715163, 7.091073357176, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.254979920263, 0.004781716834, 1.000765050432, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.217855012656, -0.032343190773, 0.994825253581, 10, 0, 1.0], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 23.465521201892, 0.018771821659, 7.821840400631, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.25253671028, 0.002338506851, 1.000374149231, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.205800850464, -0.044397352966, 0.992896648791, 10, 0, 1.0], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 20.298543123643, 0.01623831954, 5.074635780911, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.255335448261, 0.005137244832, 1.000821933108, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.228525032443, -0.021673170986, 0.996532402609, 10, 0, 1.0], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 23.75055872225, 0.018999844444, 7.916852907417, 0, 3, 0.0, 1.0, 5.442585834812, -0.004427325649, 0.99918720122, 6.257504134162, 0.007305930732, 1.001168911848, 10, 0, 1.0, 5.41589081255, -0.031122347911, 0.994286346114, 6.21126985568, -0.03892834775, 0.993771661877, 10, 0, 1.0], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 34.205766085943, 0.027363745095, 4.886538012278, 0, 7, 0.0, 1.0, 5.449554789324, 0.002541628863, 1.000466609642, 6.260806066599, 0.010607863169, 1.001697204284, 10, 0, 1.0, 5.417756926344, -0.029256234117, 0.994628940071, 6.243645847398, -0.006552356031, 0.998951656281, 10, 0, 1.0], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 24.784148330369, 0.019826689909, 6.196037082592, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.253434385947, 0.003236182517, 1.000517772783, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.214887030156, -0.035311173274, 0.99435039144, 10, 0, 1.0], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 27.333469123165, 0.021866081869, 4.555578187194, 1, 5, 0.166666666667, 0.833333333333, 5.448340845001, 0.001327684541, 1.000243745426, 6.25702220458, 0.00682400115, 1.00109180556, 10, 0, 1.0, 5.415073507865, -0.031939652596, 0.99413629972, 6.25732275366, 0.00712455023, 1.001139891888, 10, 0, 1.0], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 24.067333978803, 0.019253256613, 6.016833494701, 0, 4, 0.0, 1.0, 5.445049277001, -0.00196388346, 0.999639456818, 6.257475534937, 0.007277331508, 1.001164336117, 10, 0, 1.0, 5.413849610121, -0.033163550339, 0.993911608186, 6.221230261103, -0.028967942326, 0.995365276207, 10, 0, 1.0]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.022265008127, -0.028967942326, -0.07279641132, 0.056972320325], [0.004823466612, 0.005268906503, -0.025112364565, 0.014437203053]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'parent', 'print', 'resolve', 'suction', 'sys', 'walk', 'x'], ['missing', 'path', 'v'], ['append', 'want'], ['errors', 'limits'], []])
        self.assertEqual(self.band_counts, [0, 22, 3, 2, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 3.322827843692, -0.07279641132, -0.025112364565], ['errors', 15, 3.736965594166, 4.383052815507, 0.056972320325, 0.009122839702], ['append', 9, 4.473931188332, 4.584472082522, 0.006475035552, 0.006120813123], ['key', 8, 4.643856189775, 4.123676629483, -0.01517826128, 0.008288020121], ['path', 8, 4.643856189775, 5.237074475591, -0.001071491088, 0.005183934592], ['limits', 7, 4.836501267717, 4.3966142839, 0.01274527717, 0.006982659859], ['v', 7, 4.836501267717, 4.886538012278, -0.006552356031, 0.010607863169], ['contract', 6, 5.058893689054, 5.51672722934, -0.023767283216, 0.008177236949], ['parent', 6, 5.058893689054, 5.864858730081, -0.017706271366, 0.011832210231], ['want', 6, 5.058893689054, 4.555578187194, 0.00712455023, 0.00682400115]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 7.91016136517, -0.044397352966, 0.002338506851], ['cols', 3, 6.058893689054, 6.099331511412, -0.026929042861, 0.004136205184], ['freeze', 3, 6.058893689054, 5.436895130738, -0.017638819562, 0.005484648669], ['isinstance', 3, 6.058893689054, 6.810216689743, -0.033699561669, 0.002124000839], ['items', 3, 6.058893689054, 6.669202186957, -0.030729534034, 0.003020368931], ['json', 3, 6.058893689054, 7.882064484836, -0.043634080119, 0.004405377239], ['missing', 3, 6.058893689054, 5.181265036297, -0.003389828808, 0.005268906503], ['resolve', 3, 6.058893689054, 7.821840400631, -0.044397352966, 0.002338506851], ['sys', 3, 6.058893689054, 7.916852907417, -0.03892834775, 0.007305930732], ['Path', 4, 5.643856189775, 6.867412754257, -0.037948067094, 0.0034547098]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-dmc" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

