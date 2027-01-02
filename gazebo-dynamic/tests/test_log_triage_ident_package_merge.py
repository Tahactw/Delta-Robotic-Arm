"""Identifier-package-merge parity for log_triage.py (Issue #6741, static, no sim).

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


class TestLogTriageIdentPackageMerge(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, True, 10, 7606, 7.155221072437, 0.027776447521, 1.003897111655, 0.996118016866, 1.0, 0.0, [[5, 4, 0.019323671498, 121, 0.113828786453], [6, 13, 0.062801932367, 212, 0.199435559737], [7, 37, 0.178743961353, 306, 0.287864534337], [8, 62, 0.299516908213, 267, 0.251175917215], [9, 53, 0.256038647343, 119, 0.111947318909], [10, 38, 0.183574879227, 38, 0.035747883349]], [8.260869565217, 8.0, 1.235374424413, 5, 10], [7.155221072437, 7.0, 1.285049908452, 5, 10], [38, 0.183574879227, 38, 0.035747883349], [0, 0.0, 0, 0.0], [['r', 35, 0.032925682032, 5, '00001', 175, 0.023008151459], ['triage', 31, 0.029162746943, 5, '00011', 155, 0.020378648435], ['int', 29, 0.027281279398, 5, '00000', 145, 0.019063896923], ['str', 26, 0.024459078081, 5, '00010', 130, 0.017091769656], ['thresholds', 24, 0.022577610536, 6, '010100', 144, 0.018932421772], ['anomalies', 22, 0.020696142992, 6, '001001', 132, 0.017354719958], ['float', 20, 0.018814675447, 6, '001111', 120, 0.015777018144], ['path', 19, 0.017873941675, 6, '010001', 114, 0.014988167236], ['DataError', 16, 0.015051740357, 6, '001000', 96, 0.012621614515], ['append', 15, 0.014111006585, 6, '001010', 90, 0.011832763608]], [['ArgumentParser', 1, 0.000940733772, 10, '1111011010', 10, 0.001314751512], ['DictReader', 1, 0.000940733772, 10, '1111011011', 10, 0.001314751512], ['Error', 1, 0.000940733772, 10, '1111011100', 10, 0.001314751512], ['Exception', 1, 0.000940733772, 10, '1111011101', 10, 0.001314751512], ['JSONDecodeError', 1, 0.000940733772, 10, '1111011110', 10, 0.001314751512], ['TemporaryDirectory', 1, 0.000940733772, 10, '1111011111', 10, 0.001314751512], ['TypeError', 1, 0.000940733772, 10, '1111100000', 10, 0.001314751512], ['__doc__', 1, 0.000940733772, 10, '1111100001', 10, 0.001314751512], ['__file__', 1, 0.000940733772, 10, '1111100010', 10, 0.001314751512], ['__name__', 1, 0.000940733772, 10, '1111100011', 10, 0.001314751512]], [[1, 'DEFAULT_TORQUE_CAP', 3, 9, '110111101'], [2, 'DEFAULT_CLOSURE_WARN_MM', 3, 9, '110111010'], [3, 'DEFAULT_CLOSURE_FAIL_MM', 3, 9, '110111001'], [4, 'DEFAULT_BURST_ROWS', 3, 9, '110111000'], [5, 'DEFAULT_MAX_SATURATION_PCT', 3, 9, '110111011'], [6, 'DEFAULT_STALE_GAP_FACTOR', 3, 9, '110111100'], [7, 'TORQUE_COLUMNS', 3, 9, '111000001'], [8, 'FROZEN_COLUMNS', 2, 9, '110111110'], [9, 'REQUIRED_COLUMNS', 2, 9, '111000000'], [10, 'TORQUE_COLUMNS', 3, 9, '111000001']], [[1054, 'thresholds', 24, 6, '010100'], [1055, 'any', 2, 9, '111000111'], [1056, 'anomalies', 22, 6, '001001'], [1057, 'r', 35, 5, '00001'], [1058, 'r', 35, 5, '00001'], [1059, 'results', 7, 7, '1000101'], [1060, '__name__', 1, 10, '1111100011'], [1061, 'exit', 1, 10, '1111101010'], [1062, 'sys', 2, 9, '111100011'], [1063, 'main', 7, 7, '0111110']], [[1, 9, 9.0, 0.0, 0.0, 0.0, 0.0], [2, 18, 9.0, 9.0, 2.0, 0.0, 1.0], [4, 36, 9.0, 18.0, 2.0, 0.0, 1.0], [8, 72, 9.0, 36.0, 2.0, 0.0, 1.0], [16, 133, 8.3125, 61.0, 1.847222222222, -0.6875, 0.923611111111], [32, 240, 7.5, 107.0, 1.804511278195, -0.8125, 0.902255639098], [64, 459, 7.171875, 219.0, 1.9125, -0.328125, 0.95625], [128, 917, 7.1640625, 458.0, 1.997821350763, -0.0078125, 0.998910675381], [256, 1858, 7.2578125, 941.0, 2.026172300981, 0.09375, 1.013086150491], [1063, 7606, 7.155221072437, 5748.0, 4.093649085038, -0.102591427563, 0.985864690282]], True, 7606, [[4, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [5, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [6, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [7, False, 0, 0.0, 0.0, 0.0, 0.0, 0], [8, True, 7808, 7.34524929445, 0.190028222013, 1.026557980542, 0.0, 178], [9, True, 7627, 7.174976481656, 0.019755409219, 1.002760978175, 0.0, 102], [10, True, 7606, 7.155221072437, 0.0, 1.0, 0.0, 38], [11, True, 7606, 7.155221072437, 0.0, 1.0, 0.0, 0], [12, True, 7606, 7.155221072437, 0.0, 1.0, 0.0, 0], [16, True, 7606, 7.155221072437, 0.0, 1.0, 0.0, 0]], [10, 0, 0.0], [['huffman', 7606.0, 0.0, 1.0, 0.0], ['shannon-length', 8237.0, -631.0, 0.923394439723, 631.0], ['fixed', 8504.0, -898.0, 0.894402634055, 898.0], ['bytes8', 8504.0, -898.0, 0.894402634055, 898.0], ['arithmetic-ideal', 7576.473636285627, 29.526363714373, 1.003897111655, -29.526363714373], ['arithmetic-terminated', 7578.473636285627, 27.526363714373, 1.003632177802, -27.526363714373], ['golomb', 7701.0, -95.0, 0.987663939748, 95.0], ['tans', 7594.0, 12.0, 1.001580194891, -12.0], ['rans', 7608.0, -2.0, 0.999737118822, 2.0], ['dmc', 11801.153584620093, -4195.153584620093, 0.644513262662, 4195.153584620093], ['repair', 8748.0, -1142.0, 0.869455875629, 1142.0], ['ctw', 7756.550548993906, -150.550548993906, 0.98059052822, 150.550548993906], ['ppm', 7843.040885569138, -237.040885569138, 0.969776915736, 237.040885569138], ['bwt-mtf', 7236.36542113873, 369.63457886127, 1.051080142772, -369.63457886127], ['lz78', 9533.0, -1927.0, 0.797860065037, 1927.0]]], [[['L-8', 1063, 207, 8, 7808, 7.34524929445, True, 0.0, 0.190028222013, 1.026557980542], ['L-9', 1063, 207, 9, 7627, 7.174976481656, True, 0.0, 0.019755409219, 1.002760978175], ['L-11', 1063, 207, 11, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['L-12', 1063, 207, 12, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['L-16', 1063, 207, 16, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['tie-packages-first', 1063, 207, 10, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['symbol-key-id-desc', 1063, 207, 10, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['initial-f-desc', 1063, 207, 10, 7607, 7.156161806209, True, 0.0, 0.000940733772, 1.000131475151], ['reversed', 1063, 207, 10, 7606, 7.155221072437, True, 0.0, 0.0, 1.0], ['hapax-merged', 1063, 170, 10, 7407, 6.96801505174, True, 0.0, -0.187206020696, 0.973836444912], ['hapax-removed', 1025, 169, 10, 7169, 6.994146341463, True, 0.0, -0.161074730973, 0.977488503941], ['dis-merged', 1063, 170, 10, 7407, 6.96801505174, True, 0.0, -0.187206020696, 0.973836444912], ['cap-2-overflow', 1063, 208, 10, 3973, 3.737535277516, True, 0.0, -3.41768579492, 0.522350775703], ['cap-5-overflow', 1063, 208, 10, 6231, 5.861712135466, True, 0.0, -1.293508936971, 0.819221667105], ['cap-10-overflow', 1063, 208, 10, 7276, 6.844778927563, True, 0.0, -0.310442144873, 0.956613200105]], [['N-half', 14.310442144873, 7.155221072437, 2.0], ['N-double', 3.577610536218, -3.577610536218, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 10, 7618, 7.15977443609, True, 0.0, 0.004553363654, 1.000636369388], ['remove-first-hapax', 1062, 206, 10, 7595, 7.151600753296, True, 0.0, -0.003620319141, 0.999494031127]], [7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.23767929802, 0.121727271593, -0.08544089216, 0.118221091732, 0.07783444048, -0.027776447521, 0.06058051278, -0.224849683466, 0.123901227193, -0.157400634084, 0.025667176558, -0.054351639345, -0.151270710973, 0.118576172503, 0.112014323139, 0.10262015825, 0.143483667652, 0.148903855497, 0.152811299578, 0.150456686202, -0.53256969133, 0.966782396293, 1.017012370458, 0.988058944469, 1.016522353472, 1.010877992405, 0.996118016866, 1.008466616498, 0.968575438664, 1.017316198331, 0.978001988689, 1.003587195462, 0.992403918929, 0.978858695009, 1.016571978881, 1.015654907375, 1.014341996873, 1.020053002723, 1.020810517801, 1.021356614706, 1.021027538448, 0.925569079426, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -5.785328095367, 2.962951381073, -2.079708237216, 2.877607806662, 1.894560355278, -0.676103739658, 1.474584221411, -5.473043726681, 3.015867417586, -3.831273140669, 0.624762185461, -1.322967834182, -3.682065293414, 2.886250792305, 2.726529471189, 2.497867040249, 3.492521648322, 3.624453900242, 3.71956460704, 3.662251197615, -12.963225756992, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 82.510192347801, 81.606533811216, 102.424444464452, 100.465801317902, 85.744276830313, 72.134338689265, 93.173251968711, 224.875942003923, 110.693362256754, 92.460192347801, 92.460192347801, -112.979695321445, -136.190831245635, -142.345075761324, 1.578857188787, 1.572517496378, 1.718567298157, 1.704826272553, 1.601546180275, 1.506064515432, 1.653664779709, 2.577636070287, 1.77657858587, 1.648662250011, 1.648662250011, 0.207381452365, 0.044541777565, 0.001366157946], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.049960557455, 0.049960557455, 10.0, 10.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.094662108861, 0.144622666316, 9.0, 9.0], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.090323428872, 0.234946095188, 8.481481481481, 8.481481481481], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.096765711281, 0.331711806469, 8.0, 8.0], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.089403102814, 0.421114909282, 8.0, 8.0], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.050486458059, 0.471601367342, 8.0, 8.0], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115961083355, 0.587562450697, 7.0, 7.0], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.036813042335, 0.624375493032, 7.0, 7.0], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057980541678, 0.682356034709, 7.0, 7.0], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027609781751, 0.709965816461, 7.0, 7.0], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.290034183539, 1.0, 5.805263157895, 6.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111000', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111001', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111010', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111011', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111100', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '110111101', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 6, '001000', 96, 0.012621614515, 7.128412745045, 0.000968120129, 1.000135829905, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.121969723319, -0.005474901597, 0.999231856312, 7.149952244508, -0.005268827928, 0.999263638695, 10], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '0101010', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '0101011', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '0101100', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '10011110', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111000001', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0101101', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10011111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111000100', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10100000', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, '0101110', 70, 0.009203260584, 7.127747316486, 0.00030269157, 1.000042468456, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117563894973, -0.009880729943, 0.99861370653, 7.145299145299, -0.009921927137, 0.998613330457, 10], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 6, '001001', 132, 0.017354719958, 7.128857367141, 0.001412742225, 1.000198211603, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.129669742183, 0.002225117267, 1.000312190046, 7.156580211335, 0.001359138899, 1.000189950651, 10], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 6, '001010', 90, 0.011832763608, 7.12832211318, 0.000877488264, 1.000123114007, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120974321339, -0.006470303577, 0.999092198689, 7.148854961832, -0.006366110604, 0.999110284568, 10], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, '0101111', 84, 0.0110439127, 7.128007058734, 0.000562433818, 1.000078911005, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.118584036956, -0.00886058796, 0.998756835244, 7.145575642245, -0.009645430191, 0.998651973141, 10], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111001010', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111001011', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10100001', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, '0110000', 56, 0.007362608467, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117103515081, -0.010341109835, 0.99854911397, 7.145023696682, -0.010197375754, 0.998574834285, 10], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10100010', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110001', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 6, '001011', 78, 0.010255061793, 7.12812039595, 0.000675771034, 1.000094812527, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.119274698795, -0.008169926121, 0.998853736991, 7.146666666667, -0.00855440577, 0.998804452625, 10], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, '001100', 84, 0.0110439127, 7.128224996935, 0.000780372019, 1.000109488331, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120073884529, -0.007370740387, 0.998965864938, 7.147759771211, -0.007461301226, 0.998957222824, 10], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '10100011', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111001110', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, '001101', 84, 0.0110439127, 7.128224996935, 0.000780372019, 1.000109488331, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120073884529, -0.007370740387, 0.998965864938, 7.147759771211, -0.007461301226, 0.998957222824, 10], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10100100', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10100101', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110010', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111001111', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110011', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10100110', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9, '111010000', 27, 0.003549829082, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110100', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110101', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0110110', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, '0110111', 56, 0.007362608467, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117103515081, -0.010341109835, 0.99854911397, 7.145023696682, -0.010197375754, 0.998574834285, 10], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10100111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10101000', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10101001', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, '001110', 84, 0.0110439127, 7.128224996935, 0.000780372019, 1.000109488331, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120073884529, -0.007370740387, 0.998965864938, 7.147759771211, -0.007461301226, 0.998957222824, 10], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10101010', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0111000', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10101011', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10101100', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10101101', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10101110', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10101111', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10110000', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 6, '001111', 120, 0.015777018144, 7.128724701803, 0.001280076887, 1.000179598293, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.126800514539, -0.000644110377, 0.99990962955, 7.154362416107, -0.000858656329, 0.999879995835, 10], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, '0111001', 56, 0.007362608467, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117103515081, -0.010341109835, 0.99854911397, 7.145023696682, -0.010197375754, 0.998574834285, 10], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10110001', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, '0111010', 70, 0.009203260584, 7.127747316486, 0.00030269157, 1.000042468456, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117563894973, -0.009880729943, 0.99861370653, 7.145299145299, -0.009921927137, 0.998613330457, 10], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10110010', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 6, '010000', 78, 0.010255061793, 7.12812039595, 0.000675771034, 1.000094812527, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.119274698795, -0.008169926121, 0.998853736991, 7.146666666667, -0.00855440577, 0.998804452625, 10], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 5, '00000', 145, 0.019063896923, 7.129240306227, 0.001795681311, 1.000251939006, 7.15725047081, 0.002029398373, 1.000283624832, 10, 7.141710869809, 0.014266244893, 1.002001593228, 7.169245647969, 0.014024575533, 1.001960047829, 10], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10110011', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10110100', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '10110101', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10110110', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10110111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '0111011', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '10111000', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, '0111100', 56, 0.007362608467, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117103515081, -0.010341109835, 0.99854911397, 7.145023696682, -0.010197375754, 0.998574834285, 10], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, '0111101', 84, 0.0110439127, 7.128007058734, 0.000562433818, 1.000078911005, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.118584036956, -0.00886058796, 0.998756835244, 7.145575642245, -0.009645430191, 0.998651973141, 10], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0111110', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10111001', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '10111010', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '0111111', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1000000', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10111011', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10111100', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '10111101', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '10111110', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '1000001', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, '1000010', 84, 0.0110439127, 7.128007058734, 0.000562433818, 1.000078911005, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.118584036956, -0.00886058796, 0.998756835244, 7.145575642245, -0.009645430191, 0.998651973141, 10], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '10111111', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 6, '010001', 114, 0.014988167236, 7.12865317034, 0.001208545425, 1.000169562233, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.125474049226, -0.001970575689, 0.999723522834, 7.153256704981, -0.001964367456, 0.999725463765, 10], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11000000', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11000001', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11000010', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11000011', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11000100', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 5, '00001', 175, 0.023008151459, 7.129499871151, 0.002055246235, 1.000288356675, 7.15725047081, 0.002029398373, 1.000283624832, 10, 7.154141406987, 0.026696782071, 1.003745631636, 7.181906614786, 0.026685542349, 1.003729520315, 10], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11000101', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1000011', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11000110', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 7, '1000100', 77, 0.010123586642, 7.127883390799, 0.000438765883, 1.000061560055, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.118010407565, -0.009434217351, 0.998676353469, 7.145437262357, -0.009783810079, 0.998632633432, 10], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1000101', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, '1000110', 56, 0.007362608467, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117103515081, -0.010341109835, 0.99854911397, 7.145023696682, -0.010197375754, 0.998574834285, 10], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1000111', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1001000', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '1001001', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11000111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11001000', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11001001', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11001010', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11001011', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11001100', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, '010010', 84, 0.0110439127, 7.128224996935, 0.000780372019, 1.000109488331, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120073884529, -0.007370740387, 0.998965864938, 7.147759771211, -0.007461301226, 0.998957222824, 10], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11001101', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, '010011', 84, 0.0110439127, 7.128224996935, 0.000780372019, 1.000109488331, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.120073884529, -0.007370740387, 0.998965864938, 7.147759771211, -0.007461301226, 0.998957222824, 10], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11001110', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11001111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11010000', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '11010001', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8, '11010010', 40, 0.005259006048, 7.126730070289, -0.000714554627, 0.999899746029, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117785598969, -0.009659025947, 0.998644812208, 7.145557655955, -0.009663416482, 0.998649459411, 10], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11010011', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11010100', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 5, '00010', 130, 0.017091769656, 7.129089192184, 0.001644567268, 1.000230737291, 7.15725047081, 0.002029398373, 1.000283624832, 10, 7.136196183528, 0.008751558613, 1.00122786764, 7.162970106075, 0.007749033639, 1.001082990108, 10], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1001010', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1001011', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 6, '010100', 144, 0.018932421772, 7.128978219586, 0.00153359467, 1.000215167532, 7.156308851224, 0.001087778788, 1.000152025881, 10, 7.132808162422, 0.005363537506, 1.000752519001, 7.158806544755, 0.003585472318, 1.000501098748, 10], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7, '1001100', 70, 0.009203260584, 7.127747316486, 0.00030269157, 1.000042468456, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117563894973, -0.009880729943, 0.99861370653, 7.145299145299, -0.009921927137, 0.998613330457, 10], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '11010101', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 5, '00011', 155, 0.020378648435, 7.129332450024, 0.001887825108, 1.000264867033, 7.15725047081, 0.002029398373, 1.000283624832, 10, 7.145656044028, 0.018211419112, 1.002555111975, 7.173449612403, 0.018228539967, 1.002547585851, 10], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11010110', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11010111', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8, '11011000', 48, 0.006310807257, 7.127003605181, -0.000441019735, 0.999938123723, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.117339793097, -0.010104831819, 0.998582264423, 7.144749290445, -0.010471781992, 0.998536483795, 10], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8, '11011001', 24, 0.003155403629, 7.125925218149, -0.001519406767, 0.99978682307, 7.153483992467, -0.001737079969, 0.999757229029, 10, 7.119570541639, -0.007874083276, 0.998895244552, 7.147169811321, -0.008051261116, 0.998874771159, 10], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11011010', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, '1001101', 49, 0.006442282409, 7.127231076857, -0.000213548059, 0.999970038623, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117123199541, -0.010321425375, 0.998551875754, 7.144886363636, -0.0103347088, 0.998555640882, 10], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, '1001110', 63, 0.008282934525, 7.127596063263, 0.000151438347, 1.000021247215, 7.155367231638, 0.000146159202, 1.00002042693, 10, 7.117256636676, -0.01018798824, 0.998570597349, 7.145161290323, -0.010059782114, 0.998594064109, 10], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8, '11011011', 32, 0.004207204838, 7.126386823606, -0.00105780131, 0.999851587579, 7.154425612053, -0.000795460384, 0.999888827979, 10, 7.118506160317, -0.008938464599, 0.998745908938, 7.146364494806, -0.00885657763, 0.998762221664, 10]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.008079803435, -0.00885657763, -0.010471781992, 0.026685542349], [-0.000445090305, -0.000795460384, -0.001737079969, 0.002029398373]])
        self.assertEqual(self.bands, [[], ['Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'breach', 'burst_rows', 'checks', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'entry', 'frozen', 'join', 'len', 'lines', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'raw', 'results', 'results_dir', 'row', 'row_number', 'rows', 'stale_gap_factor', 'sum', 'taus', 'torque_cap', 'type', 'value', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'burst', 'c', 'check', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'json', 'key', 'lengths', 'list', 'max', 'missing', 'missing_events', 'ok', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'reader', 'result', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'times', 'triage_seed', 'tuple', 'unsorted', 'v', 'warn_only'], ['anomalies', 'str', 'thresholds'], ['int', 'r', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 38, 85, 3, 3, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 5, 0.026685542349, 0.002029398373], ['triage', 31, 5.099729571144, 5, 0.018228539967, 0.002029398373], ['int', 29, 5.195944886404, 5, 0.014024575533, 0.002029398373], ['str', 26, 5.35348616339, 5, 0.007749033639, 0.002029398373], ['thresholds', 24, 5.46896338081, 6, 0.003585472318, 0.001087778788], ['anomalies', 22, 5.594494262894, 6, 0.001359138899, 0.001087778788], ['float', 20, 5.731997786644, 6, -0.000858656329, 0.001087778788], ['path', 19, 5.805998368088, 6, -0.001964367456, 0.001087778788], ['DataError', 16, 6.053925881531, 6, -0.005268827928, 0.001087778788], ['append', 15, 6.147035285923, 6, -0.006366110604, 0.001087778788]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['TORQUE_COLUMNS', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['_runs', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['bad', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969], ['beside_script', 3, 8.46896338081, 9, -0.008051261116, -0.001737079969]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-package-merge" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

