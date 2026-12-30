"""Identifier-package-merge parity for kinematics.py (Issue #6740, static, no sim).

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
Primary length limit L=10, feasible iff V<=2^L; if infeasible the
flag is pinned False and smallest feasible L=ceil(log2 V) is used
(V==1: length 1). Deterministic package-merge: symbol items
(weight=f_i, kind=0, key=identifier); Q_L symbols sorted (weight
asc, identifier asc). For level=L down to 2: package consecutive
pairs of Q_level (1st+2nd, 3rd+4th, ...; odd last dropped) into
package items (weight=sum, kind=1, key=creation sequence at that
level, children=the pair); Q_{level-1} merge of symbol list and
packages sorted (weight asc, kind asc, key asc). First 2V-2 items
of Q_1 (all if V==1); l_i = recursive occurrence count of symbol
i in those items. B_pm=sum f_i*l_i, bits/token B_pm/N (primary).
Canonical codewords: symbols sorted (l_i asc, identifier asc),
standard canonical assignment.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,feasible,
L used,B_pm,B_pm/N,redundancy vs H_bits,ratio,efficiency
H_bits/(B_pm/N),Kraft sum 2^-l_i,slack 1-Kraft,length_dist,
len stats unweighted,len stats f-weighted,cap row,length-1 row,
top10,bottom10,first10,last10,prefix,decode_ok,consumed,
limit_profile,limit_summary,comparisons].
length_dist rows [l,type count,type share,token count,token
share] per distinct l. Len stats [mean,median,pop std,min,max]:
unweighted median type-7; f-weighted mean=B_pm/N, median smallest
l with cumulative token share>=0.5, pop std f-weighted. Cap /
length-1 rows [type count,type share,token count,token share]
for l_i==L / l_i==1.
top10/bottom10 rows [id,f_i,p_i,l_i,codeword,total bits,share]
top f desc id asc, bottom f asc id asc. first10/last10
occurrence rows [position 1-based,token,f_i,l_i,codeword].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,sum first-k lengths,per token,successive diff/ratio
of sum,of per-token] (first 0.0). Decode True: concatenated
canonical codewords prefix-decoded, decoded sequence equals
original, consumed == B_pm, no trailing bits.
limit_profile rows [L,feasible,B(L),B(L)/N,delta vs primary,
ratio,Kraft slack,cap count] for L in 4,5,6,7,8,9,10,11,12,16
(infeasible: zeros). limit_summary [smallest listed L achieving
unconstrained Huffman total or None, penalty B_pm-B_huffman,
penalty per token].
comparisons [[label,total,B_pm-total,B_pm/total,total-B_pm]]
vs Huffman total (heap (weight,height,min-identifier,
creation-seq), V==1 length 1), Shannon-length total sum
f_i*ceil(-log2 p_i) (0 if p_i==1), fixed N*ceil(log2 V) (0 if
V<=1), 8N, arithmetic L_ideal=N*H_bits, terminated +2, Golomb
m* total (m 1..64, ranks f desc id asc), tANS total (L=4096),
rANS total (M=4096), DMC total (alpha0=0.5,T=4,beta=0.5),
Re-Pair grammar total, CTW total (D=2 KT alpha=0.5), PPM total
(K=2 PPM-C), BWT-MTF total, LZ78 total as previously pinned.
variants rows [label,N',V',L used,B,B/N',decode_ok,Kraft slack,
B/N' delta vs primary,ratio] (transformed sequence own N'/V',
lengths rebuilt, L=10 rule unless L stated): L in 6,8,9,11,12,16
feasible only; tie-break packages before symbols (kind desc in
merges); symbol key identifier desc (all symbol sorts);
initial symbol list f desc id asc (Q_L order only, merges
normal); reversed (total invariant, prefix differs);
hapax-merged; hapax-removed; dis-merged (f_i<2 merged);
cap k=2,5,10 overflow symbol.
N/V rows: B_pm denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [Golomb bits/token,m*,tANS bits/token,E,rANS
bits/token,E,DMC bits/token,states,Re-Pair B_rep/N,G/N,CTW D=2
bits/token,PPM K=2 PPM-C bits/token,escapes/token,BWT-MTF
bits/token,R/M,LZ78 bits/token,normalized complexity,Huffman
L_huff,redundancy L_huff-H_bits,Shannon expected sum
p_i*ceil(-log2 p_i),fixed bits,arithmetic L_ideal/N,
(L_ideal+2)/N,adaptive arithmetic bits/token alpha=0.5 (known
alphabet V, counts start alpha, update after token),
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
vs B_pm/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_pm/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,package-merge bits share (sum
f_i*l_i over f_i==k / B_pm),cum,mean length/token in class,
mean l_i in class (type mean)] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,l_i,codeword,total bits,share B_pm,loo H_bits,delta,
ratio,B_pm/N',delta,ratio,L used',lot H_bits,delta,ratio,
B_pm/N',delta,ratio,L used'] loo=remove first occurrence lengths
rebuilt, lot=exclude all occurrences rebuilt.
Agg count+mean/median/min/max lot B_pm/N delta,loo B_pm/N delta;
lot B_pm/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),
[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl f_i,
self-information,l_i,lot/loo B_pm/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-package-merge anchors in repo Markdown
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
    comparators=([r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        vm=pm_full(tokens)
        return Hb,vm["bpt"],vm["L"]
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
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),L2])
    agg=[len(per_id),agg4([p[21] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[21]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[21]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[21]<0),
           sorted(p[0] for p in per_id if 0<=p[21]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[21]<0.1),
           sorted(p[0] for p in per_id if p[21]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[21],p[14]]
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


class TestKinematicsIdentPackageMerge(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, True, 10, 1082, 5.383084577114, 0.029927865946, 1.005590694904, 0.994440387195, 1.0, 0.0, [[3, 1, 0.01724137931, 26, 0.129353233831], [4, 2, 0.034482758621, 24, 0.119402985075], [5, 8, 0.137931034483, 46, 0.228855721393], [6, 19, 0.327586206897, 61, 0.303482587065], [7, 24, 0.413793103448, 40, 0.199004975124], [8, 4, 0.068965517241, 4, 0.019900497512]], [6.293103448276, 6.0, 1.01724137931, 3, 8], [5.383084577114, 6.0, 1.329913189779, 3, 8], [0, 0.0, 0, 0.0], [0, 0.0, 0, 0.0], [['np', 26, 0.129353233831, 3, '000', 78, 0.072088724584], ['p', 15, 0.074626865672, 4, '0011', 60, 0.055452865065], ['array', 9, 0.044776119403, 4, '0010', 36, 0.033271719039], ['phi', 8, 0.039800995025, 5, '01100', 40, 0.03696857671], ['u', 7, 0.034825870647, 5, '01111', 35, 0.032347504621], ['qs', 6, 0.029850746269, 5, '01101', 30, 0.027726432532], ['ValueError', 5, 0.024875621891, 5, '01000', 25, 0.023105360444], ['du', 5, 0.024875621891, 5, '01001', 25, 0.023105360444], ['dz', 5, 0.024875621891, 5, '01010', 25, 0.023105360444], ['h2', 5, 0.024875621891, 5, '01011', 25, 0.023105360444]], [['__name__', 1, 0.004975124378, 8, '11111100', 8, 0.007393715342], ['abs', 1, 0.004975124378, 8, '11111101', 8, 0.007393715342], ['arctan2', 1, 0.004975124378, 8, '11111110', 8, 0.007393715342], ['asarray', 1, 0.004975124378, 8, '11111111', 8, 0.007393715342], ['deg2rad', 1, 0.004975124378, 7, '1101100', 7, 0.006469500924], ['enumerate', 1, 0.004975124378, 7, '1101101', 7, 0.006469500924], ['float', 1, 0.004975124378, 7, '1101110', 7, 0.006469500924], ['key', 1, 0.004975124378, 7, '1110010', 7, 0.006469500924], ['linalg', 1, 0.004975124378, 7, '1110011', 7, 0.006469500924], ['norm', 1, 0.004975124378, 7, '1110101', 7, 0.006469500924]], [[1, 'Rb', 2, 7, '1100111'], [2, 'Rp', 3, 6, '100100'], [3, 'L1', 4, 6, '100001'], [4, 'L2', 3, 6, '100010'], [5, 'ZB', 2, 7, '1101000'], [6, 'PHIS', 3, 6, '100011'], [7, 'deg2rad', 1, 7, '1101100'], [8, 'np', 26, 3, '000'], [9, 'ik', 2, 7, '1110000'], [10, 'p', 15, 4, '0011']], [[192, 'u', 7, 5, '01111'], [193, 'print', 2, 7, '1110110'], [194, 'i', 3, 6, '101111'], [195, 'round', 2, 7, '1111001'], [196, 'norm', 1, 7, '1110101'], [197, 'linalg', 1, 7, '1110011'], [198, 'np', 26, 3, '000'], [199, 'e', 4, 6, '101101'], [200, 'i', 3, 6, '101111'], [201, 'A', 4, 6, '100000']], [[1, 7, 7.0, 0.0, 0.0, 0.0, 0.0], [2, 13, 6.5, 6.0, 1.857142857143, -0.5, 0.928571428571], [4, 25, 6.25, 12.0, 1.923076923077, -0.25, 0.961538461538], [8, 48, 6.0, 23.0, 1.92, -0.25, 0.96], [16, 92, 5.75, 44.0, 1.916666666667, -0.25, 0.958333333333], [32, 169, 5.28125, 77.0, 1.836956521739, -0.46875, 0.91847826087], [64, 331, 5.171875, 162.0, 1.958579881657, -0.109375, 0.979289940828], [128, 686, 5.359375, 355.0, 2.07250755287, 0.1875, 1.036253776435], [201, 1082, 5.383084577114, 396.0, 1.577259475219, 0.023709577114, 1.004423944418]], True, 1082, [[4, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [5, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [6, True, 1122, 5.582089552239, 0.199004975124, 1.03696857671, 0.0, 54], [7, True, 1083, 5.388059701493, 0.004975124378, 1.000924214418, 0.0, 26], [8, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 4], [9, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 0], [10, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 0], [11, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 0], [12, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 0], [16, True, 1082, 5.383084577114, 0.0, 1.0, 0.0, 0]], [8, 0, 0.0], [['huffman', 1082.0, 0.0, 1.0, 0.0], ['shannon-length', 1175.0, -93.0, 0.92085106383, 93.0], ['fixed', 1206.0, -124.0, 0.897180762852, 124.0], ['bytes8', 1608.0, -526.0, 0.672885572139, 526.0], ['arithmetic-ideal', 1075.984498944821, 6.015501055179, 1.005590694904, -6.015501055179], ['arithmetic-terminated', 1077.984498944821, 4.015501055179, 1.00372500816, -4.015501055179], ['golomb', 1110.0, -28.0, 0.974774774775, 28.0], ['tans', 1088.0, -6.0, 0.994485294118, 6.0], ['rans', 1104.0, -22.0, 0.980072463768, 22.0], ['dmc', 1248.536203670744, -166.536203670744, 0.866614838095, 166.536203670744], ['repair', 1274.0, -192.0, 0.849293563579, 192.0], ['ctw', 1099.429400507843, -17.429400507843, 0.984146867002, 17.429400507843], ['ppm', 1200.053111120161, -118.053111120161, 0.901626761327, 118.053111120161], ['bwt-mtf', 1038.47432397921, 43.52567602079, 1.041913097913, -43.52567602079], ['lz78', 1374.0, -292.0, 0.787481804949, 292.0]]], [[['L-6', 201, 58, 6, 1122, 5.582089552239, True, 0.0, 0.199004975124, 1.03696857671], ['L-8', 201, 58, 8, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['L-9', 201, 58, 9, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['L-11', 201, 58, 11, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['L-12', 201, 58, 12, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['L-16', 201, 58, 16, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['tie-packages-first', 201, 58, 10, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['symbol-key-id-desc', 201, 58, 10, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['initial-f-desc', 201, 58, 10, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['reversed', 201, 58, 10, 1082, 5.383084577114, True, 0.0, 0.0, 1.0], ['hapax-merged', 201, 47, 10, 1038, 5.164179104478, True, 0.0, -0.218905472637, 0.959334565619], ['hapax-removed', 189, 46, 10, 974, 5.153439153439, True, 0.0, -0.229645423675, 0.957339436083], ['dis-merged', 201, 47, 10, 1038, 5.164179104478, True, 0.0, -0.218905472637, 0.959334565619], ['cap-2-overflow', 201, 59, 10, 813, 4.044776119403, True, 0.0, -1.338308457711, 0.751386321627], ['cap-5-overflow', 201, 59, 10, 1063, 5.28855721393, True, 0.0, -0.094527363184, 0.982439926063], ['cap-10-overflow', 201, 59, 10, 1104, 5.492537313433, True, 0.0, 0.109452736318, 1.02033271719]], [['N-half', 10.766169154229, 5.383084577114, 2.0], ['N-double', 2.691542288557, -2.691542288557, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 59, 10, 1091, 5.40099009901, True, 0.0, 0.017905521895, 1.00332625684], ['remove-first-hapax', 200, 57, 10, 1073, 5.365, True, 0.0, -0.018084577114, 0.996640480591]], [5.522388059701, 14, 5.412935323383, 1076, 5.492537313433, 134, 6.211622903835, 9, 6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.407178901392, 0.049600304051, -0.336306441738, 0.120895225158, 0.058166066043, -0.029927865946, 0.109620080563, -0.252569353249, 0.183188935214, -0.213276933876, 0.004719023017, -0.088258241153, -0.197188448241, 0.188883445982, 0.174633371195, 0.158097533197, 0.249285735465, 0.162116876192, 0.287506013887, 0.241524366424, -0.661239762256, 0.924359557135, 1.009214104542, 0.937525328291, 1.022458355136, 1.010805341289, 0.994440387195, 1.020363804245, 0.953080924212, 1.034030476874, 0.960380162931, 1.000876639211, 0.983604522669, 0.963368874218, 1.035088329614, 1.032441134575, 1.029369319938, 1.046309087642, 1.030115981622, 1.053409157848, 1.044867280639, 0.877163408305, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -4.077373668239, 0.496683332517, -3.367677021848, 1.210610387689, 0.582458435979, -0.299689134526, 1.097704297716, -2.529157642554, 1.834401876424, -2.135694534408, 0.047254953841, -0.883792915719, -1.974589016745, 1.891425087056, 1.748728892559, 1.583143715615, 2.496276428315, 1.623392272788, 2.879003422015, 2.418556286995, -6.621466843681, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 20.767930026358, 20.150282967535, 28.208228533821, 24.327233508945, 23.650813468072, 19.950469708898, 20.598901008248, 70.736015132741, 33.232303924066, 28.267930026358, 28.267930026358, -30.984055105897, -37.641065401662, -41.443512759711, 1.497649170997, 1.482848873307, 1.675936481263, 1.582938577557, 1.566729938942, 1.478060870728, 1.493598832295, 2.695003750771, 1.796325318755, 1.677367071516, 1.677367071516, 0.257548088905, 0.098030233692, 0.006914519556], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.081330868762, 0.081330868762, 7.333333333333, 7.333333333333], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.207024029575, 0.288354898336, 7.0, 7.0], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.249537892791, 0.537892791128, 6.0, 6.0], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.088724584104, 0.626617375231, 6.0, 6.0], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.115526802218, 0.742144177449, 5.0, 5.0], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.027726432532, 0.769870609982, 5.0, 5.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.032347504621, 0.802218114603, 5.0, 5.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.03696857671, 0.839186691312, 5.0, 5.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.033271719039, 0.872458410351, 4.0, 4.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.872458410351, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.127541589649, 1.0, 3.365853658537, 3.5]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6, '100000', 24, 0.022181146026, 5.350697297353, -0.002459413815, 0.999540567566, 5.38, -0.003084577114, 0.999426987061, 10, 5.31810821041, -0.035048500758, 0.993452741504, 5.350253807107, -0.032830770008, 0.993901123132, 10], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6, '100001', 24, 0.022181146026, 5.350697297353, -0.002459413815, 0.999540567566, 5.38, -0.003084577114, 0.999426987061, 10, 5.31810821041, -0.035048500758, 0.993452741504, 5.350253807107, -0.032830770008, 0.993901123132, 10], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100010', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100011', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100100', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100101', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, '01000', 25, 0.023105360444, 5.352519937236, -0.000636773932, 0.999881047022, 5.385, 0.001915422886, 1.000355822551, 10, 5.31742795377, -0.035728757398, 0.99332566571, 5.352040816327, -0.031043760788, 0.994233090648, 10], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100110', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 4, '0010', 36, 0.033271719039, 5.357118359929, 0.003961648761, 1.000740058432, 5.39, 0.006915422886, 1.001284658041, 10, 5.327943927965, -0.025212783203, 0.995290109264, 5.364583333333, -0.018501243781, 0.996563077634, 10], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '100111', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101000', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101001', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101010', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6, '101011', 24, 0.022181146026, 5.350697297353, -0.002459413815, 0.999540567566, 5.38, -0.003084577114, 0.999426987061, 10, 5.31810821041, -0.035048500758, 0.993452741504, 5.350253807107, -0.032830770008, 0.993901123132, 10], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101100', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, '01001', 25, 0.023105360444, 5.352519937236, -0.000636773932, 0.999881047022, 5.385, 0.001915422886, 1.000355822551, 10, 5.31742795377, -0.035728757398, 0.99332566571, 5.352040816327, -0.031043760788, 0.994233090648, 10], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, '01010', 25, 0.023105360444, 5.352519937236, -0.000636773932, 0.999881047022, 5.385, 0.001915422886, 1.000355822551, 10, 5.31742795377, -0.035728757398, 0.99332566571, 5.352040816327, -0.031043760788, 0.994233090648, 10], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6, '101101', 24, 0.022181146026, 5.350697297353, -0.002459413815, 0.999540567566, 5.38, -0.003084577114, 0.999426987061, 10, 5.31810821041, -0.035048500758, 0.993452741504, 5.350253807107, -0.032830770008, 0.993901123132, 10], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101110', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, '01011', 25, 0.023105360444, 5.352519937236, -0.000636773932, 0.999881047022, 5.385, 0.001915422886, 1.000355822551, 10, 5.31742795377, -0.035728757398, 0.99332566571, 5.352040816327, -0.031043760788, 0.994233090648, 10], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '101111', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '110000', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 3, '000', 78, 0.072088724584, 5.365046874501, 0.011890163332, 1.00222114987, 5.395, 0.011915422886, 1.00221349353, 10, 5.510265635772, 0.157108924604, 1.029348837159, 5.554285714286, 0.171201137171, 1.031803538421, 10], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 4, '0011', 60, 0.055452865065, 5.360973684991, 0.007816973822, 1.001460254994, 5.39, 0.006915422886, 1.001284658041, 10, 5.371021542033, 0.017864830864, 1.003337251612, 5.408602150538, 0.025517573423, 1.004740325562, 10], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '110001', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 5, '01100', 40, 0.03696857671, 5.356214312592, 0.003057601424, 1.000571177268, 5.385, 0.001915422886, 1.000355822551, 10, 5.323664856013, -0.029491855155, 0.994490754382, 5.357512953368, -0.025571623747, 0.995249633666, 10], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5, '01101', 30, 0.027726432532, 5.353972407513, 0.000815696345, 1.000152376698, 5.385, 0.001915422886, 1.000355822551, 10, 5.31826818053, -0.034888530638, 0.993482624829, 5.353846153846, -0.029238423268, 0.99456846296, 10], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, '01110', 25, 0.023105360444, 5.352519937236, -0.000636773932, 0.999881047022, 5.385, 0.001915422886, 1.000355822551, 10, 5.31742795377, -0.035728757398, 0.99332566571, 5.352040816327, -0.031043760788, 0.994233090648, 10], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6, '110010', 18, 0.016635859519, 5.348246172375, -0.004910538793, 0.999082683535, 5.38, -0.003084577114, 0.999426987061, 10, 5.320659632807, -0.032497078361, 0.993929361662, 5.353535353535, -0.029549223579, 0.994510726489, 10], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5, '01111', 35, 0.032347504621, 5.355180282114, 0.002023570946, 1.000378014517, 5.385, 0.001915422886, 1.000355822551, 10, 5.320400437405, -0.032756273763, 0.993880942492, 5.355670103093, -0.027414474022, 0.994907292719, 10]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.021126243063, -0.029549223579, -0.032830770008, 0.171201137171], [-0.000584577114, -0.003084577114, -0.003084577114, 0.011915422886]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 3, 0.171201137171, 0.011915422886], ['p', 15, 3.74416109557, 4, 0.025517573423, 0.006915422886], ['array', 9, 4.481126689737, 4, -0.018501243781, 0.006915422886], ['phi', 8, 4.651051691179, 5, -0.025571623747, 0.001915422886], ['u', 7, 4.843696769121, 5, -0.027414474022, 0.001915422886], ['qs', 6, 5.066089190458, 5, -0.029238423268, 0.001915422886], ['ValueError', 5, 5.329123596292, 5, -0.031043760788, 0.001915422886], ['du', 5, 5.329123596292, 5, -0.031043760788, 0.001915422886], ['dz', 5, 5.329123596292, 5, -0.031043760788, 0.001915422886], ['h2', 5, 5.329123596292, 5, -0.031043760788, 0.001915422886]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['PHIS', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['Rp', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['S', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['a', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['b', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['base', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['c', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['cos', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114], ['dt', 3, 6.066089190458, 6, -0.029549223579, -0.003084577114]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-package-merge" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

