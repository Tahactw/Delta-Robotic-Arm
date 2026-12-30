"""Identifier-dmc parity for log_triage.py (Issue #6618, static, no sim).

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


class TestLogTriageIdentDmc(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 11801.153584620093, 11.101743729652, 3.974299104736, 1.557605048357, 0.642011273047, [11.101743729652, 5.50944867285, 12.134924427527, 1.215179066429, 59.160874702233], [3.275571910688, 3.977335897053, 4.437725463555, 4.97895808916, 5.50944867285, 7.202878288217, 10.027320556862, 15.812237593902, 25.371565623333], [[0, 1, 0, 0.0], [1, 2, 18, 0.016933207902], [2, 4, 200, 0.188146754468], [4, 6, 367, 0.34524929445], [6, 8, 90, 0.084666039511], [8, 10, 68, 0.063969896519], [10, None, 320, 0.30103480715]], [['DEFAULT_TORQUE_CAP', 0, 0.004830917874, 7.693486957499, False], ['DEFAULT_CLOSURE_WARN_MM', 0, 0.004784688995, 7.707359132081, False], ['DEFAULT_CLOSURE_FAIL_MM', 0, 0.004739336493, 7.721099188707, False], ['DEFAULT_BURST_ROWS', 0, 0.004694835681, 7.734709620226, False], ['DEFAULT_MAX_SATURATION_PCT', 0, 0.004651162791, 7.748192849589, False], ['DEFAULT_STALE_GAP_FACTOR', 0, 0.004608294931, 7.761551232444, False], ['TORQUE_COLUMNS', 0, 0.004566210046, 7.774787059601, False], ['FROZEN_COLUMNS', 0, 0.004524886878, 7.787902559391, False], ['REQUIRED_COLUMNS', 0, 0.004484304933, 7.80089989992, False], ['TORQUE_COLUMNS', 0, 0.013333333333, 6.228818690496, False]], [['thresholds', 53, 0.021720871229, 5.524774218661, False], ['any', 53, 0.0, 42.896001390038, False], ['anomalies', 53, 0.016286951095, 5.940139632046, False], ['r', 53, 0.062942922466, 3.989812024651, False], ['r', 53, 0.091533639035, 3.449554151836, False], ['results', 53, 0.051813682174, 4.270523076465, False], ['__name__', 53, 0.0, 59.119973301677, False], ['exit', 53, 0.0, 59.160874702233, False], ['sys', 53, 0.006798120184, 7.200648417064, False], ['main', 53, 0.000413634756, 11.239354963848, False]], [[1, 7.693486957499, 7.693486957499, 1, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 15.40084608958, 7.70042304479, 1, 0, 7.707359132081, 2.001803106271, 0.006936087291, 1.000901553136, 0.0, 1.0, 0.0, 0.0], [4, 30.856654898513, 7.714163724628, 1, 0, 15.455808808933, 2.003568811677, 0.013740679838, 1.001784405838, 0.0, 1.0, 0.0, 0.0], [8, 61.92908859954, 7.741136074942, 1, 0, 31.072433701027, 2.006992942146, 0.026972350314, 1.003496471073, 0.0, 1.0, 0.0, 0.0], [16, 123.105754846877, 7.69410967793, 1, 0, 61.176666247338, 1.987850259559, -0.047026397013, 0.99392512978, 0.0, 1.0, 0.0, 0.0], [32, 226.846995223505, 7.088968600735, 2, 1, 103.741240376628, 1.842700168694, -0.605141077195, 0.921350084347, 1.0, 2.0, 1.0, 0.0], [64, 440.059945772328, 6.875936652693, 5, 4, 213.212950548823, 1.939897618387, -0.213031948042, 0.969948809194, 3.0, 2.5, 3.0, 4.0], [128, 886.068841998287, 6.922412828112, 8, 7, 446.008896225959, 2.013518500174, 0.046476175419, 1.006759250087, 3.0, 1.6, 3.0, 1.75], [256, 1938.186569417888, 7.571041286789, 13, 12, 1052.117727419601, 2.187399530997, 0.648628458677, 1.093699765498, 5.0, 1.625, 5.0, 1.714285714286], [1063, 11801.153584620093, 11.101743729652, 54, 53, 9862.967015202204, 6.088760375718, 3.530702442863, 1.466343044387, 41.0, 4.153846153846, 41.0, 4.416666666667]], [54, 53, 0.050799623706, [[7, 1], [8, 4], [10, 2], [11, 2], [12, 4], [13, 4], [14, 1], [15, 2], [16, 5], [18, 1], [19, 4], [20, 1], [21, 4], [23, 5], [24, 2], [25, 3], [27, 1], [30, 1], [32, 2], [33, 1], [39, 1], [40, 1], [43, 1], [46, 1]], [19.685185185185, 19.0, 9.083611767545, 7.0, 46.0], [['0', 0, 0.0], ['1', 0, 0.0], ['2', 0, 0.0], ['3-5', 0, 0.0], ['6-10', 7, 0.12962962963], ['>10', 47, 0.87037037037]], [24, 1039, 0.022577610536, 0.977422389464], 53, [[0, 53], [1, 456], [2, 106], [3, 61]], 1, 0.981481481481, 54, 1.0, [53, 21, 38.77487205572], [2294.22512794428, 42.485650517487, 41.245088861504, 16.962793492479, 127.5], [1.0, 0.018518518519, 5.588e-09, 0.0, 0.5], [[32, 46, 54.48139674624, 1.16e-10, 1, 32], [46, 43, 61.183623132126, 0.0, 1, 46], [36, 40, 64.03008729664, 7e-12, 1, 36], [12, 39, 59.074584960938, 0.000122070312, 1, 12], [17, 33, 52.408580780029, 3.814697e-06, 1, 17], [7, 32, 48.38671875, 0.00390625, 1, 7], [15, 32, 55.634323120117, 1.5258789e-05, 1, 15], [21, 30, 45.900536298752, 2.38419e-07, 1, 21], [19, 27, 49.602145195007, 9.53674e-07, 1, 19], [9, 25, 48.5966796875, 0.0009765625, 1, 9]], [[20, 7, 31.801072597504, 4.76837e-07, 1, 20], [25, 8, 27.618783518672, 1.4901e-08, 1, 25], [29, 8, 19.851173969917, 9.31e-10, 1, 29], [30, 8, 17.925586984958, 4.66e-10, 1, 30], [31, 8, 16.962793492479, 2.33e-10, 1, 31], [2, 10, 48.375, 0.125, 1, 2], [37, 10, 42.01504364832, 4e-12, 1, 37], [16, 11, 38.817161560059, 7.629395e-06, 1, 16], [28, 11, 23.702347939834, 1.863e-09, 1, 28], [27, 12, 25.404695879668, 3.725e-09, 1, 27]]], [['fixed', 8504.0, 3297.153584620093, 1.387717966207, -3297.153584620093], ['bytes8', 8504.0, 3297.153584620093, 1.387717966207, -3297.153584620093], ['huffman', 7606.0, 4195.153584620093, 1.55155845183, -4195.153584620093], ['arithmetic-ideal', 7576.473636285627, 4224.679948334467, 1.557605048357, -4224.679948334467], ['arithmetic-terminated', 7578.473636285627, 4222.679948334467, 1.557193987997, -4222.679948334467], ['lz78', 9533.0, 2268.153584620093, 1.237926527286, -2268.153584620093], ['bwt-mtf', 7236.36542113873, 4564.788163481363, 1.630812279069, -4564.788163481363], ['ppm', 7843.040885569138, 3958.112699050955, 1.50466557, -3958.112699050955], ['ctw', 7756.550548993906, 4044.603035626187, 1.521443521844, -4044.603035626187], ['repair', 8748.0, 3053.153584620093, 1.349011612325, -3053.153584620093]]], [[['alpha0-0.1', 1063, 207, 12203.222956010048, 11.479983966143, 4.352539341227, 54, 53, 0.378240236491, 1.034070344777], ['alpha0-1.0', 1063, 207, 11640.196748725064, 10.950326198236, 3.82288157332, 54, 53, -0.151417531416, 0.986360923554], ['alpha0-2.0', 1063, 207, 11485.584631803249, 10.804877358234, 3.677432733319, 54, 53, -0.296866371418, 0.973259482596], ['T-2', 1063, 207, 24575.711508818535, 23.11920179569, 15.991757170774, 161, 160, 12.017458066038, 2.082483829449], ['T-3', 1063, 207, 15526.911925058861, 14.606690428089, 7.479245803173, 86, 85, 3.504946698437, 1.315711367853], ['T-6', 1063, 207, 9171.822123209227, 8.62824282522, 1.500798200304, 27, 26, -2.473500904432, 0.777197081408], ['T-8', 1063, 207, 8463.157533157655, 7.961578112096, 0.83413348718, 18, 17, -3.140165617556, 0.717146630833], ['no-clone', 1063, 207, 7980.258434844292, 7.507298621679, 0.379853996763, 1, 0, -3.594445107973, 0.676226978797], ['beta-0.0', 1063, 207, 1759.834634922574, 1.65553587481, -5.471908750106, 54, 53, -9.446207854842, 0.149123949816], ['beta-0.25', 1063, 207, 18071.99200450515, 17.00093321214, 9.873488587224, 54, 53, 5.899189482488, 1.531375036764], ['beta-1.0', 1063, 207, 7980.258434844292, 7.507298621679, 0.379853996763, 54, 53, -3.594445107973, 0.676226978797], ['no-visits-guard', 1063, 207, 11801.153584620093, 11.101743729652, 3.974299104736, 54, 53, 0.0, 1.0], ['no-tc-reset', 1063, 207, 11801.153584620093, 11.101743729652, 3.974299104736, 54, 53, 0.0, 1.0], ['reversed', 1063, 207, 11697.553973590084, 11.004284076755, 3.876839451839, 54, 53, -0.097459652897, 0.991221230172], ['hapax-merged', 1063, 170, 10648.668760084323, 10.017562333099, 2.890117708183, 55, 54, -1.084181396553, 0.902341341779], ['hapax-removed', 1025, 169, 10381.10423913558, 10.127906574766, 3.00046194985, 54, 53, -0.973837154886, 0.91228070305], ['dis-merged', 1063, 130, 9875.852834112819, 9.290548291734, 2.163103666818, 64, 63, -1.811195437918, 0.836854868746], ['cap-2-overflow', 1063, 208, 11004.93333697724, 10.352712452472, 3.225267827556, 95, 94, -0.74903127718, 0.932530303759], ['cap-5-overflow', 1063, 208, 13605.210108143125, 12.798880628545, 5.671436003629, 95, 94, 1.697136898893, 1.152871201157], ['cap-10-overflow', 1063, 208, 11718.30956965529, 11.023809566938, 3.896364942022, 62, 61, -0.077934162714, 0.99298000705]], [['N-half', 22.203487459304, 11.101743729652, 2.0], ['N-double', 5.550871864826, -5.550871864826, 0.5], ['alpha0-1-over-V', 1063, 207, 13053.67260518125, 12.280030672795, 5.152586047879, 54, 53, 1.178286943143, 1.106135303772], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 11860.800971653516, 11.147369334261, 4.019924709345, 54, 53, 0.045625604609, 1.004109769215], ['remove-first-hapax', 1062, 206, 11747.06912343522, 11.06127036105, 3.933825736134, 54, 53, -0.040473368602, 0.996354323286]], [8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -4.184201955235, -3.824795385623, -4.031963549376, -3.828301565483, -3.868688216735, -3.974299104736, -3.885942144436, -4.171372340681, -3.822621430022, -4.1039232913, -3.920855480658, -4.00087429656, -4.097793368189, -3.827946484712, -3.834508334076, -3.843902498966, -3.803038989564, -3.797618801719, -3.793711357637, -3.796065971013, -4.479092348545, 0.623104076519, 0.655477961052, 0.636817094002, 0.655162138605, 0.651524273038, 0.642011273047, 0.649970109285, 0.624259716108, 0.655673782145, 0.63033525262, 0.646825257713, 0.639617487668, 0.630887411205, 0.65519412284, 0.654603058091, 0.65375686986, 0.657437688873, 0.657925917388, 0.658277884085, 0.658065790073, 0.5965415472, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -101.847242608061, -93.098963131621, -98.14162274991, -93.184306706032, -94.167354157415, -96.738018252351, -94.587330291282, -101.534958239374, -93.046047095107, -99.893187653363, -95.437152327233, -97.384882346875, -99.743979806107, -93.175663720389, -93.335385041504, -93.564047472445, -92.569392864371, -92.437460612452, -92.342349905654, -92.399663315079, -109.025140269685, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -1972.596657139359, -1973.500315675945, -1952.682405022708, -1954.641048169259, -1969.362572656848, -1982.972510797896, -1961.93359751845, -1830.230907483238, -1944.413487230407, -1962.646657139359, -1962.646657139359, -2168.086544808606, -2191.297680732796, -2197.451925248485, 0.102404997304, 0.101993803569, 0.111466623318, 0.110575377612, 0.103876609891, 0.097683649755, 0.107257032815, 0.167185998014, 0.115229247198, 0.106932567725, 0.106932567725, 0.013450803037, 0.002888988722, 8.8609281e-05], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.11507605385, 0.11507605385, 35.737636457871], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.134957557541, 0.250033611392, 19.908185799381], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.114140084003, 0.364173695394, 16.629440265164], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.095893608193, 0.460067303588, 12.300599979036], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.089408073487, 0.549475377075, 12.413157728591], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.050303730525, 0.5997791076, 12.367542704336], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.102043660649, 0.70182276825, 9.55740406078], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.032757006177, 0.734579774426, 9.664261521649], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.049585932822, 0.784165707248, 9.288431886766], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.020063115628, 0.804228822876, 7.892263630336], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.195771177124, 1.0, 6.079804549163]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 65.089710236887, 0.005515537932, 21.696570078962, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105837807452, 0.0040940778, 1.000368777906, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.068293047865, -0.033450681787, 0.996986898401, 54, 0, 1.0], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 64.730660720622, 0.005485112981, 21.576886906874, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105837807452, 0.0040940778, 1.000368777906, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.069118018588, -0.032625711064, 0.997061208414, 54, 0, 1.0], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 64.391679176572, 0.00545638854, 21.463893058857, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105837807452, 0.0040940778, 1.000368777906, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.069118018588, -0.032625711064, 0.997061208414, 54, 0, 1.0], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 64.561991715899, 0.005470820395, 21.5206639053, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105799043309, 0.004055313657, 1.000365286189, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.068329353529, -0.033414376123, 0.996990168668, 54, 0, 1.0], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 65.005799511122, 0.005508427549, 21.668599837041, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105799043309, 0.004055313657, 1.000365286189, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.068329353529, -0.033414376123, 0.996990168668, 54, 0, 1.0], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 64.007831850633, 0.005423862285, 21.335943950211, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105837807452, 0.0040940778, 1.000368777906, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.069118018588, -0.032625711064, 0.997061208414, 54, 0, 1.0], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 119.830246169992, 0.010154112927, 7.489390385625, 1, 15, 0.0625, 0.9375, 7.128412745045, 0.000968120129, 1.000135829905, 11.10579809517, 0.004054365518, 1.000365200784, 54, 0, 1.0, 7.121969723319, -0.005474901597, 0.999231856312, 11.133803891034, 0.032060161382, 1.002887849167, 54, 0, 1.0], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 91.80253068698, 0.007779114985, 10.200281187442, 2, 7, 0.222222222222, 0.777777777778, 7.127596063263, 0.000151438347, 1.000021247215, 11.107190228487, 0.005446498835, 1.000490598501, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.100271520979, -0.001472208673, 0.99986738942, 54, 0, 1.0], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 94.262800752092, 0.007987592067, 10.47364452801, 0, 9, 0.0, 1.0, 7.127596063263, 0.000151438347, 1.000021247215, 11.106362731575, 0.004619001923, 1.000416060939, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.093863901397, -0.007879828255, 0.999290217064, 54, 0, 1.0], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 80.688112326766, 0.006837307196, 8.965345814085, 1, 8, 0.111111111111, 0.888888888889, 7.127596063263, 0.000151438347, 1.000021247215, 11.105760818415, 0.004017088763, 1.000361843046, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.110438940534, 0.008695210882, 1.000783229292, 54, 0, 1.0], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 75.244077475351, 0.006375993409, 12.540679579225, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106042222364, 0.004298492712, 1.000387190771, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.08527355316, -0.016470176492, 0.998516433374, 54, 0, 1.0], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 33.803404343375, 0.002864415254, 11.267801447792, 2, 1, 0.666666666667, 0.333333333333, 7.125925218149, -0.001519406767, 0.99978682307, 11.106451815641, 0.004708085989, 1.00042408527, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.098529722999, -0.003214006653, 0.99971049533, 54, 0, 1.0], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 85.665071541501, 0.007259042171, 12.237867363072, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.106296351307, 0.004552621655, 1.000410081674, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.085625729452, -0.0161180002, 0.998548155984, 54, 0, 1.0], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 35.830921710875, 0.003036221964, 8.957730427719, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106030572169, 0.004286842517, 1.000386141369, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.104321410472, 0.00257768082, 1.000232187022, 54, 0, 1.0], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 34.176844863673, 0.002896059662, 11.392281621224, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106043527468, 0.004299797816, 1.000387308329, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.09658850059, -0.005155229062, 0.999535637897, 54, 0, 1.0], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 66.869616250521, 0.00566636268, 13.373923250104, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.105986582849, 0.004242853197, 1.000382178989, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.082667650249, -0.019076079404, 0.99828170422, 54, 0, 1.0], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 88.898377901502, 0.0075330244, 8.88983779015, 0, 10, 0.0, 1.0, 7.127747316486, 0.00030269157, 1.000042468456, 11.108298655046, 0.006554925394, 1.000590441065, 54, 0, 1.0, 7.117563894973, -0.009880729943, 0.99861370653, 11.111620416598, 0.009876686946, 1.000889651859, 54, 0, 1.0], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 138.678930329363, 0.011751302899, 6.303587742244, 0, 22, 0.0, 1.0, 7.128857367141, 0.001412742225, 1.000198211603, 11.106331715495, 0.004587985843, 1.000413267137, 54, 0, 1.0, 7.129669742183, 0.002225117267, 1.000312190046, 11.175698374618, 0.073954644966, 1.006661534149, 54, 0, 1.0], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 116.38395557411, 0.009862082951, 7.758930371607, 0, 15, 0.0, 1.0, 7.12832211318, 0.000877488264, 1.000123114007, 11.106611920422, 0.00486819077, 1.000438506859, 54, 0, 1.0, 7.120974321339, -0.006470303577, 0.999092198689, 11.128027292868, 0.026283563216, 1.002367516658, 54, 0, 1.0], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 93.099998751233, 0.007889059157, 7.758333229269, 0, 12, 0.0, 1.0, 7.128007058734, 0.000562433818, 1.000078911005, 11.105964186013, 0.004220456361, 1.000380161573, 54, 0, 1.0, 7.118584036956, -0.00886058796, 0.998756835244, 11.121277968512, 0.01953423886, 1.001759564924, 52, -2, 0.962962962963], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 43.637066323452, 0.003697694976, 14.545688774484, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106844857369, 0.005101127717, 1.000459488873, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.083758873756, -0.017984855896, 0.998379997203, 54, 0, 1.0], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 63.791966929531, 0.005405570436, 21.26398897651, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.107218359043, 0.005474629391, 1.000493132388, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.067912039705, -0.033831689947, 0.996952578733, 54, 0, 1.0], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 61.611235296184, 0.005220780736, 12.322247059237, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.10605277322, 0.004309043568, 1.000388141149, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.088856181629, -0.012887548023, 0.998839142, 54, 0, 1.0], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 72.498529048426, 0.006143342558, 9.062316131053, 0, 8, 0.0, 1.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 11.106862161202, 0.00511843155, 1.000461047532, 54, 0, 1.0, 7.117103515081, -0.010341109835, 0.99854911397, 11.02711065651, -0.074633073142, 0.993277355796, 53, -1, 0.981481481481], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 58.778373148336, 0.00498073114, 11.755674629667, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.107603190802, 0.00585946115, 1.00052779647, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.013460019483, -0.088283710169, 0.992047761836, 53, -1, 0.981481481481], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 83.946671130523, 0.007113429253, 11.992381590075, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.106532702836, 0.004788973184, 1.00043137126, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.08621309943, -0.015530630222, 0.998601063887, 54, 0, 1.0], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 93.190831848906, 0.007896756125, 7.168525526839, 0, 13, 0.0, 1.0, 7.12812039595, 0.000675771034, 1.000094812527, 11.107792398633, 0.006048668981, 1.000544839543, 54, 0, 1.0, 7.119274698795, -0.008169926121, 0.998853736991, 11.004413038604, -0.097330691049, 0.991232846531, 53, -1, 0.981481481481], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 96.309795048538, 0.008161049202, 6.879271074896, 0, 14, 0.0, 1.0, 7.128224996935, 0.000780372019, 1.000109488331, 11.107181316419, 0.005437586767, 1.000489795738, 54, 0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 11.13896630062, 0.037222570968, 1.003352858062, 54, 0, 1.0], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 71.460695480464, 0.006055399158, 11.910115913411, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106558358666, 0.004814629014, 1.000433682233, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.048638121635, -0.053105608017, 0.995216462449, 53, -1, 0.981481481481], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 52.897968556371, 0.004482440482, 17.632656185457, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106946741676, 0.005203012024, 1.000468666198, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.080289565529, -0.021454164123, 0.998067496004, 54, 0, 1.0], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 106.310188939712, 0.009008457366, 7.593584924265, 0, 14, 0.0, 1.0, 7.128224996935, 0.000780372019, 1.000109488331, 11.106795995619, 0.005052265967, 1.000455087605, 54, 0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 11.130287151782, 0.02854342213, 1.002571075574, 54, 0, 1.0], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 57.675978970318, 0.004887317037, 14.418994742579, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106282009869, 0.004538280217, 1.000408789856, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.083720497223, -0.018023232429, 0.9983765404, 54, 0, 1.0], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63.581299196366, 0.005387718984, 12.716259839273, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106045693091, 0.004301963439, 1.0003875034, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.088129051421, -0.013614678231, 0.998773645063, 54, 0, 1.0], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 85.148966631783, 0.007215308743, 12.164138090255, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107043439764, 0.005299710112, 1.000477376369, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.086769233164, -0.014974496488, 0.998651158156, 54, 0, 1.0], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 44.387972043448, 0.003761324834, 14.795990681149, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106045702826, 0.004301973174, 1.000387504277, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.087932188604, -0.013811541048, 0.99875591246, 54, 0, 1.0], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 85.398667094578, 0.00723646773, 12.19980958494, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107043440405, 0.005299710753, 1.000477376427, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.086501287785, -0.015242441867, 0.998627022724, 54, 0, 1.0], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 57.637577370834, 0.004884062982, 14.409394342709, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106045702831, 0.004301973179, 1.000387504277, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.084711842234, -0.017031887418, 0.998465836734, 54, 0, 1.0], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 22.883634534383, 0.001939101493, 7.627878178128, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106961599485, 0.005217869833, 1.000470004529, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.106760304248, 0.005016574596, 1.000451872671, 54, 0, 1.0], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 64.997670131591, 0.005507738686, 9.28538144737, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.10783794344, 0.006094213788, 1.000548942034, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.103668735852, 0.0019250062, 1.000173396743, 54, 0, 1.0], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 37.407258428719, 0.003169796763, 5.343894061246, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107933305308, 0.006189575656, 1.000557531844, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.128459010192, 0.02671528054, 1.002406404002, 54, 0, 1.0], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 46.942019706696, 0.003977748393, 6.706002815242, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107446770847, 0.005703041195, 1.000513706795, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.001766935041, -0.099976794611, 0.990994496266, 53, -1, 0.981481481481], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 82.095880053998, 0.006956597884, 10.26198500675, 0, 8, 0.0, 1.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 11.107843683167, 0.006099953515, 1.000549459046, 54, 0, 1.0, 7.117103515081, -0.010341109835, 0.99854911397, 11.098830987531, -0.002912742121, 0.999737632016, 54, 0, 1.0], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 39.503433937192, 0.00334742139, 9.875858484298, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106934147708, 0.005190418056, 1.000467531784, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.100048561559, -0.001695168093, 0.999847306141, 54, 0, 1.0], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 65.054639288687, 0.005512566108, 16.263659822172, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106557254308, 0.004813524656, 1.000433582757, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.075892942651, -0.025850787001, 0.997671466066, 54, 0, 1.0], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 33.488331790581, 0.0028377168, 8.372082947645, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106574590419, 0.004830860767, 1.000435144324, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.104549246619, 0.002805516967, 1.000252709577, 54, 0, 1.0], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 95.773482362458, 0.008115603418, 6.84096302589, 0, 14, 0.0, 1.0, 7.128224996935, 0.000780372019, 1.000109488331, 11.106691597134, 0.004947867482, 1.000445683813, 54, 0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 11.084409022797, -0.017334706855, 0.998438559989, 53, -1, 0.981481481481], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 56.518930538057, 0.00478927167, 14.129732634514, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106133412431, 0.004389682779, 1.000395404802, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.084532831379, -0.017210898273, 0.998449712163, 54, 0, 1.0], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 82.438319134126, 0.006985615308, 11.776902733447, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107324700787, 0.005580971135, 1.00050271122, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.088603437074, -0.013140292578, 0.998816375797, 54, 0, 1.0], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 27.835358735472, 0.002358698117, 9.278452911824, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106773916276, 0.005030186624, 1.000453098788, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.102410091054, 0.000666361402, 1.00006002313, 54, 0, 1.0], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 67.015940113455, 0.005678761795, 22.338646704485, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.10619384857, 0.004450118918, 1.000400848644, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.065763287878, -0.035980441774, 0.996759027892, 54, 0, 1.0], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 59.186715266208, 0.005015333022, 19.728905088736, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.107074035458, 0.005330305806, 1.000480132305, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.070970643132, -0.03077308652, 0.997228085311, 54, 0, 1.0], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 33.000913375392, 0.002796414193, 8.250228343848, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 10.975821165474, -0.125922564178, 0.988657406688, 53, -1, 0.981481481481, 7.118506160317, -0.008938464599, 0.998745908938, 10.974500753091, -0.127242976561, 0.988538469302, 53, -1, 0.981481481481], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 26.838451093351, 0.002274222677, 8.94615036445, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106593371464, 0.004849641812, 1.000436836044, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.102212858402, 0.00046912875, 1.000042257213, 54, 0, 1.0], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 57.218550425834, 0.004848555695, 14.304637606458, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106046345171, 0.004302615519, 1.000387562137, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.083543159746, -0.018200569906, 0.998360566561, 54, 0, 1.0], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 134.123406262876, 0.011365279276, 6.706170313144, 0, 20, 0.0, 1.0, 7.128724701803, 0.001280076887, 1.000179598293, 11.106880491286, 0.005136761634, 1.000462698632, 54, 0, 1.0, 7.126800514539, -0.000644110377, 0.99990962955, 11.158584757575, 0.056841027923, 1.00512000901, 54, 0, 1.0], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 76.889144689312, 0.006515392257, 9.611143086164, 0, 8, 0.0, 1.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 11.106291042559, 0.004547312907, 1.000409603484, 54, 0, 1.0, 7.117103515081, -0.010341109835, 0.99854911397, 11.044589891787, -0.057153837865, 0.99485181434, 53, -1, 0.981481481481], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 36.212134461151, 0.003068524971, 12.07071148705, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106281244887, 0.004537515235, 1.000408720949, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.093933066702, -0.00781066295, 0.999296447194, 54, 0, 1.0], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 60.127023797305, 0.005095012396, 6.012702379731, 0, 10, 0.0, 1.0, 7.127747316486, 0.00030269157, 1.000042468456, 11.107810747104, 0.006067017452, 1.000546492299, 54, 0, 1.0, 7.117563894973, -0.009880729943, 0.99861370653, 11.13580086737, 0.034057137718, 1.003067728687, 54, 0, 1.0], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 70.065452768538, 0.005937169809, 17.516363192134, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.107065601374, 0.005321871722, 1.000479372597, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.073038039534, -0.028705690118, 0.997414307985, 54, 0, 1.0], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 89.266926087986, 0.007564254244, 6.866686622153, 0, 13, 0.0, 1.0, 7.12812039595, 0.000675771034, 1.000094812527, 11.108054105998, 0.006310376346, 1.00056841308, 54, 0, 1.0, 7.119274698795, -0.008169926121, 0.998853736991, 11.130614358689, 0.028870629037, 1.002600549043, 54, 0, 1.0], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 162.497064703088, 0.013769591552, 5.603347058727, 4, 25, 0.137931034483, 0.862068965517, 7.129240306227, 0.001795681311, 1.000251939006, 11.110390578329, 0.008646848677, 1.000778873021, 54, 0, 1.0, 7.141710869809, 0.014266244893, 1.002001593228, 10.88963991846, -0.212103811192, 0.980894549869, 52, -2, 0.962962962963], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 34.122193736341, 0.002891428663, 6.824438747268, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.107443560294, 0.005699830642, 1.000513417602, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.113028258546, 0.011284528894, 1.001016464545, 54, 0, 1.0], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 59.255146111775, 0.005021131679, 11.851029222355, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.107592151334, 0.005848421682, 1.000526802079, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.017337884882, -0.084405844771, 0.992397064207, 53, -1, 0.981481481481], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 62.546329757093, 0.005300018283, 10.424388292849, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106884319465, 0.005140589813, 1.000463043459, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.095649997091, -0.006093732561, 0.999451101313, 54, 0, 1.0], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 79.002361991136, 0.006694460963, 15.800472398227, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.10699201734, 0.005248287688, 1.000472744446, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.074469188278, -0.027274541374, 0.997543220053, 54, 0, 1.0], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 29.062201773227, 0.002462657702, 7.265550443307, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.102919830242, 0.00117610059, 1.000105938366, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.105996085272, 0.00425235562, 1.000383034929, 54, 0, 1.0], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 88.392497251034, 0.007490157349, 9.821388583448, 0, 9, 0.0, 1.0, 7.127596063263, 0.000151438347, 1.000021247215, 11.10589431129, 0.004150581638, 1.000373867542, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.09986589022, -0.001877839432, 0.999830851848, 54, 0, 1.0], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 28.201292734418, 0.002389706441, 7.050323183605, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.107373082842, 0.00562935319, 1.000507069279, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.111174865067, 0.009431135415, 1.000849518386, 54, 0, 1.0], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 69.558811828467, 0.005894238333, 8.694851478558, 0, 8, 0.0, 1.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 11.106775529906, 0.005031800254, 1.000453244137, 54, 0, 1.0, 7.117103515081, -0.010341109835, 0.99854911397, 11.107804178421, 0.006060448769, 1.000545900619, 54, 0, 1.0], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 100.866561341409, 0.008547178089, 8.405546778451, 0, 12, 0.0, 1.0, 7.128007058734, 0.000562433818, 1.000078911005, 11.10729749243, 0.005553762778, 1.000500260402, 54, 0, 1.0, 7.118584036956, -0.00886058796, 0.998756835244, 10.989380571105, -0.112363158547, 0.989878782894, 53, -1, 0.981481481481], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 79.990726985824, 0.006778212521, 11.427246712261, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.108374772086, 0.006631042434, 1.000597297379, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.090015238638, -0.011728491014, 0.998943545149, 54, 0, 1.0], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 43.329303064076, 0.003671615894, 8.665860612815, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.107394973952, 0.0056512443, 1.000509041141, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.105967971194, 0.004224241542, 1.000380502527, 54, 0, 1.0], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 79.6843095323, 0.006752247478, 13.280718255383, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106592074321, 0.004848344669, 1.000436719203, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.080975796025, -0.020767933627, 0.998129308861, 54, 0, 1.0], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 67.780652566044, 0.0057435616, 9.682950366578, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107434884196, 0.005691154544, 1.000512636094, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.022316365225, -0.079427364427, 0.992845505502, 53, -1, 0.981481481481], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 70.49347738616, 0.005973439535, 10.070496769451, 1, 6, 0.142857142857, 0.857142857143, 7.127231076857, -0.000213548059, 0.999970038623, 11.105758538073, 0.004014808421, 1.000361637642, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.099374121597, -0.002369608055, 0.999786555327, 54, 0, 1.0], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 29.444429817786, 0.002495046743, 9.814809939262, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.10688423277, 0.005140503118, 1.000463035649, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.101803684314, 5.9954662e-05, 1.000005400473, 54, 0, 1.0], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 46.965810868612, 0.003979764396, 15.655270289537, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.10604634517, 0.004302615518, 1.000387562136, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.084555142441, -0.017188587211, 0.998451721853, 54, 0, 1.0], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 73.487884623916, 0.006227178055, 12.247980770653, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106914229562, 0.00517049991, 1.000465737639, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.085615198915, -0.016128530737, 0.998547207436, 54, 0, 1.0], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 68.483205296707, 0.005803094147, 13.696641059341, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106557916815, 0.004814187163, 1.000433642433, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.081268174433, -0.020475555219, 0.99815564512, 54, 0, 1.0], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 77.915547231306, 0.006602367021, 8.657283025701, 0, 9, 0.0, 1.0, 7.127596063263, 0.000151438347, 1.000021247215, 11.1081059134, 0.006362183748, 1.00057307968, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.111125581312, 0.00938185166, 1.000845079105, 54, 0, 1.0], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 94.715595413539, 0.008025960745, 7.892966284462, 0, 12, 0.0, 1.0, 7.128007058734, 0.000562433818, 1.000078911005, 11.102163900657, 0.000420171005, 1.000037847298, 54, 0, 1.0, 7.118584036956, -0.00886058796, 0.998756835244, 11.106440123175, 0.004696393523, 1.00042303206, 53, -1, 0.981481481481], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 60.43797534398, 0.005121361646, 20.145991781327, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106817923026, 0.005074193374, 1.000457062737, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.070466624219, -0.031277105433, 0.997182685334, 54, 0, 1.0], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 88.560205382453, 0.007504368513, 4.661063441182, 0, 19, 0.0, 1.0, 7.12865317034, 0.001208545425, 1.000169562233, 11.107964631165, 0.006220901513, 1.00056035355, 54, 0, 1.0, 7.125474049226, -0.001970575689, 0.999723522834, 10.911371977103, -0.190371752549, 0.982852085475, 52, -2, 0.962962962963], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 66.77477382128, 0.005658325971, 22.258257940427, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.107390166124, 0.005646436472, 1.000508608072, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.067241335367, -0.034502394285, 0.996892164409, 54, 0, 1.0], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 57.933525586414, 0.004909140888, 11.586705117283, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106024967796, 0.004281238144, 1.000385636549, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.009073439242, -0.09267029041, 0.991652636499, 53, -1, 0.981481481481], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 35.003989209666, 0.002966149789, 11.667996403222, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106939471433, 0.005195741781, 1.000468011324, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.094825748397, -0.006917981255, 0.999376856337, 54, 0, 1.0], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 35.937715851457, 0.00304527143, 8.984428962864, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106738329383, 0.004994599731, 1.000449893265, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.102989224169, 0.001245494517, 1.000112189089, 54, 0, 1.0], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 76.497869373043, 0.006482236573, 15.299573874609, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.107099001274, 0.005355271622, 1.000482381124, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.076333478943, -0.025410250709, 0.997711147787, 54, 0, 1.0], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 132.483339216414, 0.011226304129, 3.785238263326, 0, 35, 0.0, 1.0, 7.129499871151, 0.002055246235, 1.000288356675, 11.107146184453, 0.005402454801, 1.000486631194, 54, 0, 1.0, 7.154141406987, 0.026696782071, 1.003745631636, 10.735212348159, -0.366531381493, 0.966984341341, 49, -5, 0.907407407407], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 65.11909563842, 0.005518027977, 13.023819127684, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106666078992, 0.00492234934, 1.000443385243, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.084718623273, -0.017025106379, 0.998466447543, 54, 0, 1.0], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 76.316421334965, 0.006466861124, 10.902345904995, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107814397355, 0.006070667703, 1.000546821099, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.091360718089, -0.010383011563, 0.999064740475, 54, 0, 1.0], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 29.113204421694, 0.002466979538, 9.704401473898, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.10688423277, 0.005140503118, 1.000463035649, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.100903631554, -0.000840098098, 0.999924327374, 54, 0, 1.0], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 75.674641230585, 0.006412478296, 6.879512839144, 0, 11, 0.0, 1.0, 7.127883390799, 0.000438765883, 1.000061560055, 11.107515650268, 0.005771920616, 1.000519911174, 54, 0, 1.0, 7.118010407565, -0.009434217351, 0.998676353469, 11.123639866193, 0.021896136541, 1.001972315077, 54, 0, 1.0], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 84.349508301314, 0.007147564659, 12.049929757331, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.106859647131, 0.005115917479, 1.000460821075, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.087152357177, -0.014591372475, 0.998685668411, 54, 0, 1.0], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 85.528095245755, 0.007247435145, 10.691011905719, 0, 8, 0.0, 1.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 11.10772745706, 0.005983727408, 1.00053898987, 54, 0, 1.0, 7.117103515081, -0.010341109835, 0.99854911397, 11.095114518652, -0.006629211, 0.999402867589, 54, 0, 1.0], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 45.899962631621, 0.003889447104, 6.557137518803, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.103640034322, 0.00189630467, 1.000170811425, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.117643914254, 0.015900184602, 1.001432224071, 54, 0, 1.0], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 48.159757018889, 0.004080936382, 6.879965288413, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107361596131, 0.005617866479, 1.000506034603, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.119938232028, 0.018194502376, 1.001638886901, 54, 0, 1.0], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 69.671856877977, 0.005903817485, 7.741317430886, 1, 8, 0.111111111111, 0.888888888889, 7.127596063263, 0.000151438347, 1.000021247215, 11.105758032157, 0.004014302505, 1.000361592071, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.11803624001, 0.016292510358, 1.001467563182, 54, 0, 1.0], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 39.955735958121, 0.003385748323, 9.98893398953, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.10662713292, 0.004883403268, 1.000439877139, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.101592354338, -0.000151375314, 0.999986364726, 54, 0, 1.0], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63.731591672697, 0.005400454389, 12.746318334539, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106282016769, 0.004538287117, 1.000408790477, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.087029380474, -0.014714349178, 0.998674591169, 54, 0, 1.0], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63.55834019274, 0.005385773496, 12.711668038548, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106282000656, 0.004538271004, 1.000408789026, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.087700983271, -0.014042746381, 0.998735086422, 54, 0, 1.0], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63.811003157489, 0.005407183518, 12.762200631498, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.10628199949, 0.004538269838, 1.000408788921, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.086964117941, -0.014779611711, 0.998668712585, 54, 0, 1.0], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 49.690657132984, 0.004210660998, 12.422664283246, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106282011068, 0.004538281416, 1.000408789964, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.092104498493, -0.009639231159, 0.999131737194, 54, 0, 1.0], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 38.248276928461, 0.00324106255, 9.562069232115, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106985030111, 0.005241300459, 1.000472115065, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.10213005753, 0.000386327878, 1.000034798847, 54, 0, 1.0], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 109.974869340235, 0.009318993143, 7.855347810017, 1, 13, 0.071428571429, 0.928571428571, 7.128224996935, 0.000780372019, 1.000109488331, 11.105757874776, 0.004014145124, 1.000361577895, 54, 0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 11.126266604925, 0.024522875273, 1.002208921037, 54, 0, 1.0], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 69.577750973884, 0.005895843188, 17.394437743471, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.107368735174, 0.005625005522, 1.000506677659, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.071918528747, -0.029825200906, 0.997313466998, 54, 0, 1.0], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 49.984865807899, 0.0042355915, 3.570347557707, 0, 14, 0.0, 1.0, 7.128224996935, 0.000780372019, 1.000109488331, 11.107883541034, 0.006139811382, 1.00055304928, 54, 0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 11.012150656228, -0.089593073424, 0.991929819711, 53, -1, 0.981481481481], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 64.897176773429, 0.005499223132, 21.63239225781, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106005201673, 0.004261472021, 1.000383856097, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.067635322337, -0.034108407315, 0.996927653156, 54, 0, 1.0], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 57.558666895192, 0.004877376308, 14.389666723798, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.107587670615, 0.005843940963, 1.000526398474, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.082388341937, -0.019355387715, 0.998256545261, 54, 0, 1.0], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 65.442918738219, 0.00554546793, 13.088583747644, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106868731219, 0.005125001567, 1.000461639333, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.085134775058, -0.016608954594, 0.998503932806, 54, 0, 1.0], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 77.598908899696, 0.006575535887, 12.933151483283, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106914250917, 0.005170521265, 1.000465739562, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.081104534809, -0.020639194843, 0.998140905128, 54, 0, 1.0], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 63.99132847976, 0.005422463831, 12.798265695952, 0, 5, 0.0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 11.106868731219, 0.005125001567, 1.000461639333, 54, 0, 1.0, 7.117785598969, -0.009659025947, 0.998644812208, 11.085134775058, -0.016608954594, 0.998503932806, 54, 0, 1.0], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 48.371567640783, 0.004098884681, 12.092891910196, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106868746755, 0.005125017103, 1.000461640732, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.091565064715, -0.010178664937, 0.99908314719, 54, 0, 1.0], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 72.309492574328, 0.006127324084, 18.077373143582, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106331708201, 0.004587978549, 1.00041326648, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.07100917516, -0.030734554492, 0.997231556119, 54, 0, 1.0], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 143.840890334506, 0.012188714375, 5.532341935943, 0, 26, 0.0, 1.0, 7.129089192184, 0.001644567268, 1.000230737291, 11.106455479337, 0.004711749685, 1.000424415281, 54, 0, 1.0, 7.136196183528, 0.008751558613, 1.00122786764, 11.201535701958, 0.099791972306, 1.008988855691, 54, 0, 1.0], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 52.464770708733, 0.004445732388, 7.494967244105, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.105903926968, 0.004160197316, 1.000374733683, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.115534771229, 0.013791041577, 1.001242241031, 54, 0, 1.0], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 70.751539637371, 0.00599530708, 10.107362805339, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107105877291, 0.005362147639, 1.000483000488, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.098970993218, -0.002772736434, 0.99975024316, 54, 0, 1.0], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 144.886634570692, 0.012277328105, 6.036943107112, 0, 24, 0.0, 1.0, 7.128978219586, 0.00153359467, 1.000215167532, 11.105970619282, 0.00422688963, 1.000380741056, 54, 0, 1.0, 7.132808162422, 0.005363537506, 1.000752519001, 10.964742631128, -0.137001098524, 0.987659497295, 52, -2, 0.962962962963], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 87.742507211258, 0.007435078832, 8.774250721126, 0, 10, 0.0, 1.0, 7.127747316486, 0.00030269157, 1.000042468456, 11.10661350066, 0.004869771008, 1.0004386492, 54, 0, 1.0, 7.117563894973, -0.009880729943, 0.99861370653, 11.112087999179, 0.010344269527, 1.000931769799, 54, 0, 1.0], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 79.587336083534, 0.006744030193, 13.264556013922, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.106835202364, 0.005091472712, 1.00045861919, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.08158454501, -0.020159184643, 0.998184142497, 54, 0, 1.0], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 123.873299965964, 0.010496711112, 3.995912902128, 0, 31, 0.0, 1.0, 7.129332450024, 0.001887825108, 1.000264867033, 11.106707048606, 0.004963318954, 1.000447075619, 54, 0, 1.0, 7.145656044028, 0.018211419112, 1.002555111975, 11.039104363741, -0.062639365911, 0.994357700246, 52, -2, 0.962962962963], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 67.056934444949, 0.005682235551, 22.35231148165, 0, 3, 0.0, 1.0, 7.125925218149, -0.001519406767, 0.99978682307, 11.106395195861, 0.004651466209, 1.00041898519, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.065966065606, -0.035777664046, 0.996777293287, 54, 0, 1.0], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 61.208378308356, 0.005186643651, 15.302094577089, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.106282185542, 0.00453845589, 1.00040880568, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.080628272284, -0.021115457368, 0.998098005333, 54, 0, 1.0], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 74.03250795577, 0.006273328063, 12.338751325962, 0, 6, 0.0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 11.10701130517, 0.005267575518, 1.000474481815, 54, 0, 1.0, 7.117339793097, -0.010104831819, 0.998582264423, 11.086258916657, -0.015484812995, 0.998605190917, 54, 0, 1.0], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 46.835236301306, 0.003968699836, 15.611745433769, 1, 2, 0.333333333333, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 11.105758537395, 0.004014807743, 1.000361637581, 54, 0, 1.0, 7.119570541639, -0.007874083276, 0.998895244552, 11.084478372403, -0.017265357249, 0.99844480672, 54, 0, 1.0], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 37.575206441816, 0.003184028254, 9.393801610454, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 10.990390694902, -0.111353034751, 0.989969770744, 53, -1, 0.981481481481, 7.118506160317, -0.008938464599, 0.998745908938, 10.986279677194, -0.115464052458, 0.98959946696, 53, -1, 0.981481481481], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 36.081451287889, 0.003057451208, 5.154493041127, 0, 7, 0.0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 11.107648117775, 0.005904388123, 1.000531843309, 54, 0, 1.0, 7.117123199541, -0.010321425375, 0.998551875754, 11.131072436058, 0.029328706406, 1.002641810793, 54, 0, 1.0], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 82.437863740116, 0.006985576719, 9.159762637791, 0, 9, 0.0, 1.0, 7.127596063263, 0.000151438347, 1.000021247215, 11.106984069849, 0.005240340197, 1.000472028568, 54, 0, 1.0, 7.117256636676, -0.01018798824, 0.998570597349, 11.104787840944, 0.003044111292, 1.000274201185, 54, 0, 1.0], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 57.963524681951, 0.004911682936, 14.490881170488, 0, 4, 0.0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 11.108098743308, 0.006355013656, 1.000572433828, 54, 0, 1.0, 7.118506160317, -0.008938464599, 0.998745908938, 11.086636219231, -0.015107510421, 0.998639176801, 54, 0, 1.0]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.021179449718, -0.014779611711, -0.366531381493, 0.099791972306], [0.003044121867, 0.005030186624, -0.125922564178, 0.008646848677]])
        self.assertEqual(self.bands, [['fieldnames', 'int', 'list', 'path', 'r', 'thresholds', 'v'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Sequence', 'Thresholds', '_write_fixture', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'd', 'detail', 'directory', 'encoding', 'entry', 'exc', 'failed', 'final_outside_box', 'frozen', 'help', 'isolated', 'json', 'main', 'max_saturation_pct', 'missed', 'missing_events', 'name', 'ok', 'part', 'payload', 'pose', 'print', 'range', 'raw', 'results', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'warn_only'], ['Optional', 'Path', 'TORQUE_COLUMNS', '_runs', 'default', 'deltas', 'frozen_rows', 'join', 'len', 'missed_pick', 'positive', 'reader', 'results_dir', 'saturated', 'saturation_pct', 'taus'], ['SeedTriage', '_parse_finite', 'add_argument', 'column', 'cubes', 'dict', 'events', 'final', 'key', 'lengths', 'lines', 'max', 'missing', 'outcome', 'parser', 'previous', 'saturation_runs', 'verified'], ['DataError', 'anomalies', 'append', 'args', 'check', 'closure', 'current', 'float', 'get', 'i', 'isinstance', 'result', 'row', 'row_number', 'rows', 'seed', 'str', 'sum', 'times', 'value'], []])
        self.assertEqual(self.band_counts, [7, 68, 16, 18, 20, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 3.785238263326, -0.366531381493, 0.005402454801], ['triage', 31, 5.099729571144, 3.995912902128, -0.062639365911, 0.004963318954], ['int', 29, 5.195944886404, 5.603347058727, -0.212103811192, 0.008646848677], ['str', 26, 5.35348616339, 5.532341935943, 0.099791972306, 0.004711749685], ['thresholds', 24, 5.46896338081, 6.036943107112, -0.137001098524, 0.00422688963], ['anomalies', 22, 5.594494262894, 6.303587742244, 0.073954644966, 0.004587985843], ['float', 20, 5.731997786644, 6.706170313144, 0.056841027923, 0.005136761634], ['path', 19, 5.805998368088, 4.661063441182, -0.190371752549, 0.006220901513], ['DataError', 16, 6.053925881531, 7.489390385625, 0.032060161382, 0.004054365518], ['append', 15, 6.147035285923, 7.758930371607, 0.026283563216, 0.00486819077]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 21.696570078962, -0.033450681787, 0.0040940778], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 21.576886906874, -0.032625711064, 0.0040940778], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 21.463893058857, -0.032625711064, 0.0040940778], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 21.5206639053, -0.033414376123, 0.004055313657], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 21.668599837041, -0.033414376123, 0.004055313657], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 21.335943950211, -0.032625711064, 0.0040940778], ['TORQUE_COLUMNS', 3, 8.46896338081, 11.267801447792, -0.003214006653, 0.004708085989], ['_runs', 3, 8.46896338081, 11.392281621224, -0.005155229062, 0.004299797816], ['bad', 3, 8.46896338081, 14.545688774484, -0.017984855896, 0.005101127717], ['beside_script', 3, 8.46896338081, 21.26398897651, -0.033831689947, 0.005474629391]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-dmc" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

