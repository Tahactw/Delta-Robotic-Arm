"""Identifier-context-tree-weighting parity for kinematics.py (Issue #6560, static, no sim).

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
Primary: online context-tree weighting, max depth D=2,
Krichevsky-Trofimov alpha=0.5 over V-symbol alphabet, node prior
weight 0.5. Nodes are contexts root () depth 0, order-1
(x_{t-1},), order-2 (x_{t-2},x_{t-1}) leaves; in general
depth-d context is tuple of previous d symbols. Node s counts
c_s(a), total T_s; log P_e(s) accumulates log((c_s(a)+alpha)/
(T_s+alpha*V)) before increment (0 if V==0). Leaf log P_w=log P_e;
internal log P_w=logaddexp(log(0.5)+log P_e, log(0.5)+sum over
all V children a of log P_w(child a+s)), unseen child 0 (child
prepends older symbol a). Coding x_t: snapshot root log P_w,
tentatively add x_t along available path root->order-1 (t>=2)
->order-2 (t>=3), update log P_e on path, recompute log P_w
bottom-up (off-path children unchanged, child sums maintained
incrementally), p_t=exp(root log P_w after-before),
bits_t=-log2 p_t, then commit count increments.
B_ctw=sum bits_t. Per-depth KT-only: q_s(x_t)=(c_s(x_t)+alpha)/
(T_s+alpha*V) in available context of that depth (root when
unavailable), counts updated after coding. Root posterior
w_e=0.5*P_e(root)/P_w(root), children weight 1-w_e; node w_e in
inventory likewise (depth-2 leaves 1.0).
PPM comparator: online max order K=2 PPM-C escape, no exclusion,
contexts previous K..0 symbols, counts empty, updated orders
0..K after coding (orders above t-1 unavailable, escape factor 1,
not updated); descend: seen c>0 multiply c/(T+D) stop, else
escape D/(T+D), unseen context escape 1; order -1 prob 1/V.
Indices [core,prefix,[variants,N/V rows],sens,comparators,
pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_ctw,
B_ctw/N,redundancy vs H_bits,ratio,efficiency H_bits/(B_ctw/N),
comparisons [[label,total,B_ctw-total,B_ctw/total,total-B_ctw]...]
vs fixed N*ceil(log2 V) (0 if V<=1),8N,Huffman total,arithmetic
L_ideal=N*H_bits,terminated +2,LZ78 bits,BWT MTF total (sentinel
BWT, MTF order-0 arithmetic as previously pinned),PPM total,
per-depth KT rows [depth,B,bits/token,delta vs B_ctw/N,ratio]
depths 0,1,2,root w_e,1-w_e,total tree nodes,bits_t mean,median
type-7,population std,min,max,p_t mean,median,population std,
min,max,floor-bits distribution [[floor,count]...],first-10
[symbol,bits],last-10,max-bits symbol count,symbols sorted capped
10,min-bits count,symbols capped 10,tree inventory per depth
0,1,2 [depth,node count,mean T_s,max T_s,mean distinct
successors,max distinct successors,share nodes T_s==1,top-10
contexts [[context,T_s,distinct,w_e]...] T_s desc context
lexicographic],lnV,Huffman L_huff (heap (weight,height,
min-identifier,creation-seq), V==1 length 1),Huffman total,
Shannon expected sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed
bits,LZ78 c,B_lz78,bits/token,normalized c*log2(N)/N,BWT MTF
total,bits/token,BWT runs R,R/M].
LZ78: dictionary empty, longest known prefix plus one symbol =
new phrase; trailing known remainder incomplete; bits complete
phrase ceil(log2(max(dict size before adding,1)))+
ceil(log2(max(V,1))), incomplete ceil(log2(max(dict size,1))).
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,cumulative bits,bits/token,successive cumulative
diff,ratio,bits/token diff,ratio] from primary bits_t.
variants rows [label,N',B,bits/token,redundancy vs H_bits,
bits/token delta vs primary,ratio]: max depth D=0,1,3,4; KT
alpha 0.1,0.25,1,2,1/V; node prior w=0.25,0.75 (log P_w=
logaddexp(log w+log P_e, log(1-w)+sum children)); reversed;
hapax-merged (hapax types one symbol); hapax-removed; dis-merged
(f_i<=2 one symbol); cap k=2,5,10 (occurrences beyond cap per
type -> one overflow symbol); KT alphabet V replaced V_1 /
V+V_1 / 2V. Transformed sequences use own final distinct count
as alphabet unless replacement stated.
N/V rows: B_ctw denominator N/2,2N [label,value,delta vs
B_ctw/N,ratio]; fixed-length total V replaced V_1 / V-V_1
[label,total,delta vs fixed total,ratio].
sens rows same format: append one new hapax occurrence; remove
sole occurrence of alphabetically first hapax type (identity if
V_1==0); CTW rebuilt.
comparators [PPM bits/token,escapes/token,BWT MTF bits/token,
R/M,LZ78 bits/token,normalized complexity,Huffman L_huff,
redundancy L_huff-H_bits,Shannon expected,fixed bits,arithmetic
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
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (formulas as previously defined;
entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_ctw/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_ctw/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin
term share,cum,CTW codelength share (occurrences of types
f_i==k),cum,mean CTW bits those occurrences,mean
self-information] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,mean CTW bits over occurrences,loo H_bits,delta,ratio,
B_ctw/N',delta,ratio,lot H_bits,delta,ratio,B_ctw/N',delta,
ratio] loo=remove first occurrence rebuilt, lot=exclude all
occurrences rebuilt.
Agg count+mean/median/min/max lot B_ctw/N delta,loo B_ctw/N
delta; lot B_ctw/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),
[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl
f_i,self-information,mean CTW bits,lot/loo B_ctw/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-context-tree-weighting anchors in repo Markdown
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
    z=ctw(seq); B_ctw=z["B"]; bpt0=z["bpt"]
    bits_list=z["bits"]; probs=z["probs"]
    zp=ppm(seq); ppm_total=zp["B"]; ppm_bpt=zp["bpt"]; ppm_esc_pt=zp["esc_pt"]
    kt_rows=[]
    for d in (0,1,2):
        kb,kbpt=kt_depth(seq,d)
        kt_rows.append([d,r(kb),r(kbpt),r(kbpt-bpt0),r(div(kbpt,bpt0))])
    bwt_total,bwt_bpt,bwt_R,bwt_RM=bwt_mtf(seq)
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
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
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total))]
    comparisons=[[lab,r(tot),r(B_ctw-tot),r(div(B_ctw,tot)),r(tot-B_ctw)]
                 for lab,tot in comp_totals]
    bit_dist=[[k,v] for k,v in sorted(collections.Counter(
        math.floor(b) for b in bits_list).items())]
    maxbits=max(bits_list) if bits_list else 0.0
    minbits=min(bits_list) if bits_list else 0.0
    max_syms=sorted({seq[i] for i,b in enumerate(bits_list) if b==maxbits})
    min_syms=sorted({seq[i] for i,b in enumerate(bits_list) if b==minbits})
    inv=[]
    for d in (0,1,2):
        ctxs={ctx:nd for ctx,nd in z["nodes"].items() if len(ctx)==d}
        tots=[nd[1] for nd in ctxs.values()]
        succ=[len(nd[0]) for nd in ctxs.values()]
        once=sum(1 for t in tots if t==1)
        def node_we(nd,d=d):
            if d==2: return 1.0
            return math.exp(math.log(0.5)+nd[2]-nd[3])
        top=sorted(([list(ctx),nd[1],len(nd[0]),r(node_we(nd))]
                    for ctx,nd in ctxs.items()),
                   key=lambda x:(-x[1],x[0]))[:10]
        inv.append([d,len(ctxs),r(mean(tots)),max(tots) if tots else 0,
                    r(mean(succ)),max(succ) if succ else 0,
                    r(div(once,len(ctxs))),top])
    total_nodes=len(z["nodes"])
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(B_ctw),r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          r(div(Hbits,bpt0)),comparisons,
          kt_rows,r(z["w_e"]),r(1-z["w_e"]),total_nodes,
          r(mean(bits_list)),r(q(bits_list,0.5)),r(pstd(bits_list)),
          r(minbits),r(maxbits),
          r(mean(probs)),r(q(probs,0.5)),r(pstd(probs)),
          r(min(probs) if probs else 0.0),r(max(probs) if probs else 0.0),
          bit_dist,
          [[seq[i],r(bits_list[i])] for i in range(min(10,total))],
          [[seq[i],r(bits_list[i])]
           for i in range(max(0,total-10),total)],
          len(max_syms),max_syms[:10],len(min_syms),min_syms[:10],
          inv,r(lnV),r(Lhuff),huff_total,r(exp_sh),fixed,
          lz_c,lz_bits,r(lz_bpt),r(lz_norm),
          r(bwt_total),r(bwt_bpt),bwt_R,r(bwt_RM)]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0.0; cum_list=[]
    for b in bits_list:
        cum+=b; cum_list.append(cum)
    for k in ks:
        cb=cum_list[k-1]; bptk=div(cb,k)
        prefix.append([k,r(cb),r(bptk),
                       r(cb-prev[0]) if prev else 0.0,
                       r(div(cb,prev[0])) if prev else 0.0,
                       r(bptk-prev[1]) if prev else 0.0,
                       r(div(bptk,prev[1])) if prev else 0.0])
        prev=(cb,bptk)
    def variant_row(label,tokens,**kw):
        zk=ctw(tokens,**kw)
        return [label,zk["N"],r(zk["B"]),r(zk["bpt"]),r(zk["bpt"]-Hbits),
                r(zk["bpt"]-bpt0),r(div(zk["bpt"],bpt0))]
    variants=[]
    for D in (0,1,3,4):
        variants.append(variant_row(f"max-depth-{D}",seq,D=D))
    for a in (0.1,0.25,1,2):
        variants.append(variant_row(f"kt-alpha-{a}",seq,alpha=a))
    variants.append(variant_row("kt-alpha-1/V",seq,alpha=div(1,n)))
    for w in (0.25,0.75):
        variants.append(variant_row(f"node-prior-{w}",seq,w=w))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [("\x00hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",[t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [("\x00dis" if freq[t]<=2 else t) for t in seq]))
    for cap in (2,5,10):
        seen=collections.Counter(); toks=[]
        for t in seq:
            seen[t]+=1
            toks.append(t if seen[t]<=cap else "\x00overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    variants.append(variant_row("kt-alphabet-V=V1",seq,Vx=V1))
    variants.append(variant_row("kt-alphabet-V=V+V1",seq,Vx=n+V1))
    variants.append(variant_row("kt-alphabet-V=2V",seq,Vx=2*n))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ctw,Nx)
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
    comparators=([r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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

    indices=[core,prefix,[variants,nv_rows],sens,comparators,pairs_vs,shares]
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        occ=[i for i,t in enumerate(seq) if freq[t]==k]
        bsum=sum(bits_list[i] for i in occ)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=bsum
        sis=[-math.log(ps[x],2) for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(bsum,B_ctw)),r(div(cum[3],B_ctw)),
                         r(mean([bits_list[i] for i in occ])),r(mean(sis))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    occ_gt=[i for i,t in enumerate(seq) if freq[t]>10]
    bsum_gt=sum(bits_list[i] for i in occ_gt)
    sis_gt=[-math.log(ps[x],2) for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(bsum_gt,B_ctw)),r(div(cum[3]+bsum_gt,B_ctw)),
                     r(mean([bits_list[i] for i in occ_gt])),r(mean(sis_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        zk=ctw(tokens)
        return Hb,zk["bpt"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        meanbits=mean([bits_list[i] for i,t in enumerate(seq) if t==v])
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1=seq_quantities(loo_tokens)
        Hb2,bpt2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),r(meanbits),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0))])
    agg=[len(per_id),agg4([p[17] for p in per_id]),
         agg4([p[11] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[17]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[17]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[17]<0),
           sorted(p[0] for p in per_id if 0<=p[17]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[17]<0.1),
           sorted(p[0] for p in per_id if p[17]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[17],p[11]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[17],p[11]]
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


class TestKinematicsIdentContextTreeWeighting(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 1099.429400507843, 5.469798012477, 0.116641301309, 1.021789255873, 0.978675391478, [['fixed', 1206.0, -106.570599492157, 0.911633002079, 106.570599492157], ['bytes8', 1608.0, -508.570599492157, 0.68372475156, 508.570599492157], ['huffman', 1082.0, 17.429400507843, 1.016108503242, -17.429400507843], ['arithmetic-ideal', 1075.984498944821, 23.444901563022, 1.021789255873, -23.444901563022], ['arithmetic-terminated', 1077.984498944821, 21.444901563022, 1.019893515708, -21.444901563022], ['lz78', 1374.0, -274.570599492157, 0.800166958157, 274.570599492157], ['bwt-mtf', 1038.47432397921, 60.955076528633, 1.058696758428, -60.955076528633], ['ppm', 1200.053111120161, -100.623710612318, 0.916150618935, 100.623710612318]], [[0, 1172.826640297512, 5.83495840944, 0.365160396964, 1.066759393332], [1, 1104.263515105119, 5.493848333856, 0.024050321379, 1.00439693044], [2, 1149.787580657342, 5.720336222176, 0.250538209699, 1.045803923495]], 0.0, 1.0, 211, 5.469798012477, 5.85805572765, 1.002830139334, 0.975337945766, 7.221157089875, 0.033542616009, 0.017240486219, 0.057008225486, 0.006702164955, 0.508620689655, [[0, 2], [2, 6], [3, 14], [4, 23], [5, 129], [6, 26], [7, 1]], [['Rb', 0.975337945766], ['Rp', 0.999185148218], ['L1', 5.858033552324], ['L2', 5.858052443137], ['ZB', 5.858064716489], ['PHIS', 5.858070262225], ['deg2rad', 5.858069757604], ['np', 5.858064420396], ['ik', 5.85805572765], ['p', 5.85804516002]], [['u', 4.344986263419], ['print', 6.1066311843], ['i', 5.882228541374], ['round', 5.882228541374], ['norm', 5.882228541374], ['linalg', 5.857980995128], ['np', 5.857980995128], ['e', 6.51564800703], ['i', 5.92368241731], ['A', 5.904471858124]], 1, ['dt'], 1, ['Rb'], [[0, 1, 201.0, 201, 58.0, 58, 0.0, [[[], 201, 58, 0.0]]], [1, 58, 3.448275862069, 26, 2.637931034483, 15, 0.206896551724, [[['np'], 26, 15, 0.669934255342], [['p'], 15, 12, 0.171853253778], [['array'], 9, 1, 0.999998775074], [['phi'], 8, 7, 0.400285578296], [['u'], 7, 4, 0.890950955189], [['qs'], 6, 5, 0.412699970556], [['ValueError'], 5, 1, 0.998532813212], [['du'], 5, 2, 0.986948510687], [['dz'], 5, 4, 0.467741935484], [['h2'], 5, 5, 0.426940919037]]], [2, 152, 1.309210526316, 9, 1.184210526316, 7, 0.828947368421, [[['array', 'np'], 9, 7, 1.0], [['np', 'phi'], 6, 5, 1.0], [['ValueError', 'p'], 5, 3, 1.0], [['du', 'dz'], 4, 3, 1.0], [['cos', 'np'], 3, 1, 1.0], [['np', 'p'], 3, 3, 1.0], [['np', 'qs'], 3, 3, 1.0], [['sin', 'np'], 3, 1, 1.0], [['u', 'array'], 3, 1, 1.0], [['PHIS', 'u'], 2, 1, 1.0]]]], 4.060443010546, 5.383084577114, 1082, 5.845771144279, 6, 116, 1374, 6.835820895522, 4.415532319287, 1038.47432397921, 5.16653892527, 167, 0.826732673267], [[1, 0.975337945766, 0.975337945766, 0.0, 0.0, 0.0, 0.0], [2, 1.974523093984, 0.987261546992, 0.999185148218, 2.024450194475, 0.011923601226, 1.012225097237], [4, 13.690609089445, 3.422652272361, 11.716085995461, 6.933628242261, 2.435390725369, 3.46681412113], [8, 37.12287824616, 4.64035978077, 23.432269156715, 2.71155782797, 1.217707508409, 1.355778913985], [16, 84.080895139951, 5.255055946247, 46.958016893791, 2.264934700979, 0.614696165477, 1.13246735049], [32, 177.372362610606, 5.542886331581, 93.291467470655, 2.109544175468, 0.287830385334, 1.054772087734], [64, 351.065134229211, 5.485392722331, 173.692771618605, 1.979254992504, -0.05749360925, 0.989627496252], [128, 710.761311964349, 5.552822749721, 359.696177735138, 2.024585305302, 0.06743002739, 1.012292652651], [201, 1099.429400507844, 5.469798012477, 388.668088543495, 1.546833489669, -0.083024737245, 0.985048192426]], [[['max-depth-0', 201, 1172.826640297513, 5.83495840944, 0.481801698272, 0.365160396964, 1.066759393332], ['max-depth-1', 201, 1099.405534109992, 5.469679274179, 0.116522563011, -0.000118738298, 0.999978292014], ['max-depth-3', 201, 1097.070661283989, 5.458062991463, 0.104906280294, -0.011735021014, 0.997854578727], ['max-depth-4', 201, 1094.13818600805, 5.443473562229, 0.090316851061, -0.026324450248, 0.995187308528], ['kt-alpha-0.1', 201, 1054.1653848627, 5.24460390479, -0.108552806379, -0.225194107687, 0.958829538646], ['kt-alpha-0.25', 201, 1078.451151067934, 5.365428612278, 0.01227190111, -0.104369400199, 0.980918966302], ['kt-alpha-1', 201, 1119.451701285471, 5.569411449181, 0.216254738013, 0.099613436705, 1.018211538429], ['kt-alpha-2', 201, 1136.660851365172, 5.65502911127, 0.301872400101, 0.185231098793, 1.033864339848], ['kt-alpha-1/V', 201, 1050.172453579877, 5.224738575024, -0.128418136144, -0.245059437453, 0.955197717193], ['node-prior-0.25', 201, 1104.094770603871, 5.493008808974, 0.139852097806, 0.023210796498, 1.004243446731], ['node-prior-0.75', 201, 1098.099354065781, 5.463180865999, 0.110024154831, -0.006617146478, 0.998790239336], ['reversed', 201, 1101.179712127295, 5.478506030484, 0.125349319316, 0.008708018007, 1.001592018204], ['hapax-merged', 201, 1033.029048983094, 5.139448004891, -0.213708706277, -0.330350007586, 0.939604715415], ['hapax-removed', 189, 967.750072811829, 5.120370755618, -0.23278595555, -0.349427256859, 0.936116972499], ['dis-merged', 201, 888.292681490655, 4.41936657458, -0.933790136588, -1.050431437896, 0.807957910786], ['cap-2-overflow', 201, 904.943588927724, 4.502206910088, -0.85094980108, -0.967591102389, 0.823102955506], ['cap-5-overflow', 201, 1124.635985403607, 5.595203907481, 0.242047196312, 0.125405895004, 1.022926970012], ['cap-10-overflow', 201, 1131.163467726245, 5.627678943912, 0.274522232743, 0.157880931435, 1.028864124612], ['kt-alphabet-V=V1', 201, 680.202382886902, 3.384091457149, -1.96906525402, -2.085706555328, 0.61868673202], ['kt-alphabet-V=V+V1', 201, 1150.400416329556, 5.723385155868, 0.3702284447, 0.253587143392, 1.046361335979], ['kt-alphabet-V=2V', 201, 1247.252181280131, 6.205234732737, 0.852078021569, 0.73543672026, 1.134454091099]], [['N-half', 10.939596024954, 5.469798012477, 2.0], ['N-double', 2.734899006238, -2.734899006238, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 1110.005961636561, 5.495079018003, 0.141922306835, 0.025281005526, 1.004621926709], ['remove-first-hapax', 200, 1088.886969913838, 5.444434849569, 0.091278138401, -0.025363162908, 0.995363053105]], [5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.493892336755, -0.037113131311, -0.4230198771, 0.034181789795, -0.028547369319, -0.116641301309, 0.022906645201, -0.339282788612, 0.096475499852, -0.299990369239, -0.081994412345, -0.174971676515, -0.283901883604, 0.10217001062, 0.087919935832, 0.071384097834, 0.162572300103, 0.07540344083, 0.200792578524, 0.154810931061, -0.747953197619, 0.909705562138, 0.993214899119, 0.922662614573, 1.006249186847, 0.994780909779, 0.978675391478, 1.00418784115, 0.937971605562, 1.017637854201, 0.945155128479, 0.985009608735, 0.968011309354, 0.948096459329, 1.01867893666, 1.016073707956, 1.013050591205, 1.029721810519, 1.013785415962, 1.036709322367, 1.028302860674, 0.863257620133, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -4.945697338302, -0.371640337545, -4.23600069191, 0.342286717626, -0.285865234084, -1.168012804589, 0.229380627654, -3.397481312616, 0.966078206361, -3.004018204471, -0.821068716222, -1.752116585781, -2.842912686807, 1.023101416994, 0.880405222497, 0.714820045552, 1.627952758252, 0.755068602725, 2.010679751952, 1.550232616932, -7.489790513744, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 18.182702190381, 17.565055131558, 25.623000697844, 21.742005672968, 21.065585632095, 17.365241872921, 18.013673172271, 68.150787296764, 30.647076088088, 25.682702190381, 25.682702190381, -33.569282941875, -40.226293237639, -44.028740595689, 1.410284541005, 1.396347611423, 1.578171548453, 1.490598631856, 1.475335516226, 1.391838914627, 1.406470476825, 2.537792028511, 1.691537562144, 1.579518685925, 1.579518685925, 0.242524147431, 0.092311688081, 0.006511164448], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.065156394937, 0.065156394937, 5.969571352052, 7.651051691179], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.167688647093, 0.23284504203, 5.761307148296, 6.651051691179], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.235144940974, 0.467989983004, 5.745005810836, 6.066089190458], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.086048132917, 0.554038115921, 5.912740449243, 5.651051691179], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.129494271751, 0.683532387672, 5.694792382407, 5.329123596292], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.029629767979, 0.713162155651, 5.429306341099, 5.066089190458], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.033841495515, 0.747003651166, 5.315190732306, 4.843696769121], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.034822692295, 0.781826343461, 4.785636464297, 4.651051691179], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.045410452765, 0.827236796226, 5.547287428875, 4.481126689737], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.827236796226, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.172763203774, 1.0, 4.632705989148, 3.347386534304]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6.054301611864, 5.350697297353, -0.002459413815, 0.999540567566, 5.467624643249, -0.002173369228, 0.999602660057, 5.31810821041, -0.035048500758, 0.993452741504, 5.437914391495, -0.031883620982, 0.994170969219], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.881255489806, 5.350697297353, -0.002459413815, 0.999540567566, 5.467528590453, -0.002269422024, 0.999585099483, 5.31810821041, -0.035048500758, 0.993452741504, 5.437815630629, -0.031982381848, 0.994152913549], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.848515302922, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.849283320723, 5.348246172375, -0.004910538793, 0.999082683535, 5.467502465508, -0.002295546969, 0.999580323265, 5.320659632807, -0.032497078361, 0.993929361662, 5.445554644458, -0.024243368019, 0.995567776367], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 4.173425932731, 5.348246172375, -0.004910538793, 0.999082683535, 5.46762056899, -0.002177443487, 0.999601915193, 5.320659632807, -0.032497078361, 0.993929361662, 5.448021742742, -0.021776269735, 0.996018816474], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.985603403182, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.939223997711, 5.352519937236, -0.000636773932, 0.999881047022, 5.484140345035, 0.014342332558, 1.002622095464, 5.31742795377, -0.035728757398, 0.99332566571, 5.482865024649, 0.013067012172, 1.002388938704], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.896046505859, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 5.547287428875, 5.357118359929, 0.003961648761, 1.000740058432, 5.499157742127, 0.02935972965, 1.005367607649, 5.327943927965, -0.025212783203, 0.995290109264, 5.544906050273, 0.075108037796, 1.013731409757], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.051645653791, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.426690925387, -0.04310708709, 0.992119071492], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.893866978481, 5.348246172375, -0.004910538793, 0.999082683535, 5.467502465508, -0.002295546969, 0.999580323265, 5.320659632807, -0.032497078361, 0.993929361662, 5.444878764466, -0.024919248011, 0.995444210562], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.02525924958, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.586400693781, 5.348246172375, -0.004910538793, 0.999082683535, 5.488338121943, 0.018540109467, 1.003389541885, 5.320659632807, -0.032497078361, 0.993929361662, 5.458228735328, -0.011569277149, 0.99788488037], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.675013100524, 5.350697297353, -0.002459413815, 0.999540567566, 5.47377703525, 0.003979022773, 1.000727453329, 5.31810821041, -0.035048500758, 0.993452741504, 5.448902256784, -0.020895755693, 0.996179793907], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.299328246302, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 6.172011711694, 5.352519937236, -0.000636773932, 0.999881047022, 5.480105784207, 0.01030777173, 1.001884488551, 5.31742795377, -0.035728757398, 0.99332566571, 5.44749496186, -0.022303050617, 0.995922509284], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.00856923065, 5.352519937236, -0.000636773932, 0.999881047022, 5.480535248567, 0.01073723609, 1.00196300413, 5.31742795377, -0.035728757398, 0.99332566571, 5.44749496186, -0.022303050617, 0.995922509284], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 6.040391594776, 5.350697297353, -0.002459413815, 0.999540567566, 5.467528590453, -0.002269422024, 0.999585099483, 5.31810821041, -0.035048500758, 0.993452741504, 5.437815630629, -0.031982381848, 0.994152913549], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.404426777106, 5.348246172375, -0.004910538793, 0.999082683535, 5.475422071222, 0.005624058745, 1.001028202272, 5.320659632807, -0.032497078361, 0.993929361662, 5.448021742742, -0.021776269735, 0.996018816474], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.710699706689, 5.352519937236, -0.000636773932, 0.999881047022, 5.475235782272, 0.005437769795, 1.000994144534, 5.31742795377, -0.035728757398, 0.99332566571, 5.443320664923, -0.026477347553, 0.99515935552], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.89604650002, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 6.164101277107, 5.348246172375, -0.004910538793, 0.999082683535, 5.467624643249, -0.002173369228, 0.999602660057, 5.320659632807, -0.032497078361, 0.993929361662, 5.440147861035, -0.029650151442, 0.994579296827], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 4.431646414707, 5.365046874501, 0.011890163332, 1.00222114987, 5.464568762504, -0.005229249973, 0.9990439775, 5.510265635772, 0.157108924604, 1.029348837159, 5.583156672894, 0.113358660417, 1.020724469196], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 4.981209251514, 5.360973684991, 0.007816973822, 1.001460254994, 5.467282173535, -0.002515838941, 0.999540049023, 5.371021542033, 0.017864830864, 1.003337251612, 5.475309826685, 0.005511814208, 1.001007681489], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.591297411709, 5.348246172375, -0.004910538793, 0.999082683535, 5.46762056899, -0.002177443487, 0.999601915193, 5.320659632807, -0.032497078361, 0.993929361662, 5.444878764466, -0.024919248011, 0.995444210562], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 4.785636464297, 5.356214312592, 0.003057601424, 1.000571177268, 5.46719177479, -0.002606237687, 0.999523522134, 5.323664856013, -0.029491855155, 0.994490754382, 5.460919728295, -0.008878284182, 0.998376853375], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5.429306341099, 5.353972407513, 0.000815696345, 1.000152376698, 5.482948392742, 0.013150380265, 1.002404180234, 5.31826818053, -0.034888530638, 0.993482624829, 5.453902184721, -0.015895827756, 0.99709389127], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.643457265293, 5.352519937236, -0.000636773932, 0.999881047022, 5.462634573775, -0.007163438702, 0.99869036504, 5.31742795377, -0.035728757398, 0.99332566571, 5.438418370459, -0.031379642017, 0.994263107715], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.509839909242, 5.348246172375, -0.004910538793, 0.999082683535, 5.488338121943, 0.018540109467, 1.003389541885, 5.320659632807, -0.032497078361, 0.993929361662, 5.458228735328, -0.011569277149, 0.99788488037], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5.315190732306, 5.355180282114, 0.002023570946, 1.000378014517, 5.482597182165, 0.012799169688, 1.002339971176, 5.320400437405, -0.032756273763, 0.993880942492, 5.459433229732, -0.010364782744, 0.998105088575]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.014624390209, -0.024581308015, -0.04310708709, 0.113358660417], [0.00307525923, -0.002173369228, -0.007163438702, 0.02935972965]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'qs', 'r2', 'sin', 'u'], ['phi'], ['p'], ['ValueError', 'array'], ['np']])
        self.assertEqual(self.band_counts, [0, 25, 1, 1, 2, 1])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 4.431646414707, 0.113358660417, -0.005229249973], ['p', 15, 3.74416109557, 4.981209251514, 0.005511814208, -0.002515838941], ['array', 9, 4.481126689737, 5.547287428875, 0.075108037796, 0.02935972965], ['phi', 8, 4.651051691179, 4.785636464297, -0.008878284182, -0.002606237687], ['u', 7, 4.843696769121, 5.315190732306, -0.010364782744, 0.012799169688], ['qs', 6, 5.066089190458, 5.429306341099, -0.015895827756, 0.013150380265], ['ValueError', 5, 5.329123596292, 5.939223997711, 0.013067012172, 0.014342332558], ['du', 5, 5.329123596292, 6.172011711694, -0.022303050617, 0.01030777173], ['dz', 5, 5.329123596292, 5.00856923065, -0.022303050617, 0.01073723609], ['h2', 5, 5.329123596292, 5.710699706689, -0.026477347553, 0.005437769795]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 5.848515302922, -0.029650151442, -0.002173369228], ['PHIS', 3, 6.066089190458, 5.849283320723, -0.024243368019, -0.002295546969], ['Rp', 3, 6.066089190458, 4.173425932731, -0.021776269735, -0.002177443487], ['S', 3, 6.066089190458, 5.985603403182, -0.029650151442, -0.002173369228], ['a', 3, 6.066089190458, 5.896046505859, -0.029650151442, -0.002173369228], ['b', 3, 6.066089190458, 6.051645653791, -0.04310708709, -0.002173369228], ['base', 3, 6.066089190458, 5.893866978481, -0.024919248011, -0.002295546969], ['c', 3, 6.066089190458, 6.02525924958, -0.029650151442, -0.002173369228], ['cos', 3, 6.066089190458, 5.586400693781, -0.011569277149, 0.018540109467], ['dt', 3, 6.066089190458, 6.299328246302, -0.029650151442, -0.002173369228]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-context-tree-weighting" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

