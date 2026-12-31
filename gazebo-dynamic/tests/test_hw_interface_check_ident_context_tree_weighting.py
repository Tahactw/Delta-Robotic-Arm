"""Identifier-context-tree-weighting parity for hw_interface_check.py (Issue #6559, static, no sim).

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


class TestHwInterfaceCheckIdentContextTreeWeighting(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 1076.150363622628, 5.380751818113, -0.066261342348, 0.987835288736, 1.012314513768, [['fixed', 1200.0, -123.849636377372, 0.896791969686, 123.849636377372], ['bytes8', 1600.0, -523.849636377372, 0.672593977264, 523.849636377372], ['huffman', 1099.0, -22.849636377372, 0.979208702113, 22.849636377372], ['arithmetic-ideal', 1089.402632092141, -13.252268469513, 0.987835288736, 13.252268469513], ['arithmetic-terminated', 1091.402632092141, -15.252268469513, 0.986025076337, 15.252268469513], ['lz78', 1426.0, -349.849636377372, 0.754663649104, 349.849636377372], ['bwt-mtf', 1025.936659513045, 50.213704109583, 1.048944253667, -50.213704109583], ['ppm', 1153.608215267324, -77.457851644697, 0.932856015916, 77.457851644697]], [[0, 1187.163949708891, 5.935819748544, 0.555067930431, 1.103158062143], [1, 1080.86108042405, 5.40430540212, 0.023553584007, 1.004377377884], [2, 1132.153858001913, 5.66076929001, 0.280017471896, 1.052040584915]], 0.0, 1.0, 203, 5.380751818113, 5.882643049362, 1.153110819787, 0.975752453753, 7.858877861992, 0.036667683591, 0.016949152542, 0.057002651008, 0.004307666088, 0.508474576271, [[0, 2], [2, 6], [3, 17], [4, 39], [5, 107], [6, 19], [7, 10]], [['EXPECTED', 0.975752453753], ['PID', 0.999211857374], ['REQUIRED_SIGNALS', 5.882693077365], ['check', 5.882711167201], ['contract', 5.882723032622], ['errors', 5.882728543619], ['names', 5.882728307835], ['get', 5.882723446099], ['s', 5.882715333682], ['s', 5.882296915422]], [['errors', 5.882643049362], ['print', 6.010907881578], ['e', 5.928397492673], ['print', 5.906489791316], ['errors', 5.947368311955], ['errors', 5.56372426135], ['__name__', 6.105410929496], ['exit', 5.882643049362], ['sys', 5.882643049362], ['main', 5.928397492673]], 1, ['walk'], 1, ['EXPECTED'], [[0, 1, 200.0, 200, 59.0, 59, 0.0, [[[], 200, 59, 0.0]]], [1, 59, 3.372881355932, 16, 2.440677966102, 13, 0.28813559322, [[['get'], 16, 5, 0.999988413102], [['errors'], 15, 13, 0.30197113139], [['append'], 9, 1, 0.999999253014], [['key'], 8, 2, 0.981047175998], [['path'], 8, 7, 0.563253415291], [['limits'], 7, 3, 0.713709677419], [['v'], 7, 6, 0.630158256174], [['contract'], 6, 6, 0.405988447716], [['parent'], 6, 2, 0.911127180452], [['want'], 6, 4, 0.5]]], [2, 143, 1.384615384615, 9, 1.195804195804, 8, 0.79020979021, [[['append', 'errors'], 9, 8, 1.0], [['get', 'limits'], 6, 3, 1.0], [['key', 'want'], 6, 4, 1.0], [['limits', 'key'], 4, 1, 1.0], [['Path', '__file__'], 3, 2, 1.0], [['get', 'contract'], 3, 3, 1.0], [['get', 'get'], 3, 1, 1.0], [['get', 'suction'], 3, 2, 1.0], [['isinstance', 'v'], 3, 3, 1.0], [['parent', 'parent'], 3, 1, 1.0]]]], 4.077537443906, 5.495, 1099, 5.93, 6, 120, 1426, 7.13, 4.586313713865, 1025.936659513045, 5.129683297565, 161, 0.800995024876], [[1, 0.975752453753, 0.975752453753, 0.0, 0.0, 0.0, 0.0], [2, 1.974964311127, 0.987482155564, 0.999211857374, 2.024042372151, 0.01172970181, 1.012021186076], [4, 13.740368555693, 3.435092138923, 11.765404244566, 6.957274355935, 2.44760998336, 3.478637177967], [8, 37.271271885868, 4.658908985733, 23.530903330175, 2.712538003242, 1.22381684681, 1.356269001621], [16, 84.432601377162, 5.277037586073, 47.161329491295, 2.26535337017, 0.618128600339, 1.132676685085], [32, 176.688558524558, 5.521517453892, 92.255957147396, 2.092657997534, 0.24447986782, 1.046328998767], [64, 320.765826345856, 5.011966036654, 144.077267821297, 1.815430659599, -0.509551417238, 0.9077153298], [128, 674.981540441428, 5.273293284699, 354.215714095572, 2.104281332369, 0.261327248045, 1.052140666184], [200, 1076.150363622627, 5.380751818113, 401.168823181199, 1.594340436212, 0.107458533414, 1.020377879176]], [[['max-depth-0', 200, 1187.16394970889, 5.935819748544, 0.488806588084, 0.555067930431, 1.103158062143], ['max-depth-1', 200, 1075.978437374688, 5.379892186873, -0.067120973587, -0.00085963124, 0.999840239567], ['max-depth-3', 200, 1072.915203862397, 5.364576019312, -0.082437141149, -0.016175798801, 0.996993766048], ['max-depth-4', 200, 1070.15035499984, 5.350751774999, -0.096261385462, -0.030000043114, 0.994424562937], ['kt-alpha-0.1', 200, 1020.327863365479, 5.101639316827, -0.345373843633, -0.279112501286, 0.948127601733], ['kt-alpha-0.25', 200, 1048.80383764558, 5.244019188228, -0.202993972233, -0.136732629885, 0.974588564106], ['kt-alpha-1', 200, 1103.158413991341, 5.515792069957, 0.068778909496, 0.135040251844, 1.025096911437], ['kt-alpha-2', 200, 1126.000678205834, 5.630003391029, 0.182990230568, 0.249251572916, 1.04632281535], ['kt-alpha-1/V', 200, 1014.557717771879, 5.072788588859, -0.374224571601, -0.307963229254, 0.942765762172], ['node-prior-0.25', 200, 1080.265649347282, 5.401328246736, -0.045684913724, 0.020576428623, 1.003824080597], ['node-prior-0.75', 200, 1074.977482489074, 5.374887412445, -0.072125748015, -0.005864405668, 0.998910114076], ['reversed', 200, 1078.326083937306, 5.391630419687, -0.055382740774, 0.010878601573, 1.002021762375], ['hapax-merged', 200, 986.826915002078, 4.93413457501, -0.51287858545, -0.446617243103, 0.916997241612], ['hapax-removed', 184, 903.866429893763, 4.91231755377, -0.53469560669, -0.468434264343, 0.912942599812], ['dis-merged', 200, 870.125955966533, 4.350629779833, -1.096383380628, -1.03012203828, 0.808554255409], ['cap-2-overflow', 200, 894.733974562474, 4.473669872812, -0.973343287648, -0.907081945301, 0.831420965701], ['cap-5-overflow', 200, 1095.032538795054, 5.475162693975, 0.028149533515, 0.094410875862, 1.017546037999], ['cap-10-overflow', 200, 1089.329377119277, 5.446646885596, -0.000366274864, 0.065895067483, 1.012246442451], ['kt-alphabet-V=V1', 200, 737.065083933803, 3.685325419669, -1.761687740792, -1.695426398444, 0.684909013507], ['kt-alphabet-V=V+V1', 200, 1141.207029254487, 5.706035146272, 0.259021985812, 0.325283328159, 1.060453137248], ['kt-alphabet-V=2V', 200, 1261.959098434112, 6.309795492171, 0.86278233171, 0.929043674057, 1.172660569649]], [['N-half', 10.761503636226, 5.380751818113, 2.0], ['N-double', 2.690375909057, -2.690375909057, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 1086.616000448989, 5.406049753478, -0.040963406983, 0.025297935364, 1.004701561458], ['remove-first-hapax', 199, 1065.683060965946, 5.355191261135, -0.091821899325, -0.025560556978, 0.995249630936]], [5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.351266768581, 0.260241726601, -0.143966087822, 0.235392561778, 0.147101484992, 0.066261342348, 0.164745808372, -0.234414343253, 0.340021768019, -0.120865709999, 0.083977143269, -0.002471515487, -0.105374790426, 0.277116582609, 0.275452123276, 0.257586153335, 0.311460802172, 0.316859487687, 0.359430381925, 0.354022398786, -0.34333785647, 0.9347179018, 1.048365309421, 0.973244243056, 1.043747150907, 1.027338463093, 1.012314513768, 1.030617618865, 0.956434648693, 1.06319224144, 0.977537393642, 1.015606953472, 0.999540674692, 0.980416344409, 1.051501461501, 1.051192125671, 1.04787177741, 1.057884253484, 1.058887586419, 1.066799286433, 1.065794225557, 0.936191471364, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -3.977783851678, 2.947006179338, -1.630287947932, 2.665611480498, 1.665793533277, 0.750350790783, 1.865599808431, -2.654534025401, 3.850444217957, -1.368696707058, 0.95096648554, -0.027987715523, -1.193275815481, 3.13809892062, 3.119250398507, 2.916934173104, 3.527016672587, 3.588151986208, 4.070229514735, 4.008988913784, -3.887995971416, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 26.478211119538, 25.33535397668, 33.25535397668, 35.305002217886, 25.694085798929, 22.465788759289, 29.74438245297, 67.618804680906, 33.601809125772, 18.33535397668, 18.33535397668, -30.71777440589, -37.492716014319, -41.36964602332, 1.635507886104, 1.60807798445, 1.79816720291, 1.847361146381, 1.616687965729, 1.539205079211, 1.713899799756, 2.622930017048, 1.806482529744, 1.440069836821, 1.440069836821, 0.262737660397, 0.100131176121, 0.007080343364], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.093278648483, 0.093278648483, 6.273865717702, 7.643856189775], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.141697397353, 0.234976045836, 5.44598948878, 6.643856189775], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.142550285547, 0.377526331383, 5.681686726867, 6.058893689054], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.194094978332, 0.571621309715, 5.802093930826, 5.643856189775], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.026640474498, 0.598261784213, 5.733831263643, 5.321928094887], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.087064455124, 0.685326239337, 5.205246946698, 5.058893689054], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.068237122451, 0.753563361788, 5.245243152719, 4.836501267717], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.078705006001, 0.832268367789, 5.293651301669, 4.643856189775], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.042655736648, 0.874924104437, 5.100442944974, 4.473931188332], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.874924104437, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.125075895563, 1.0, 4.341950660972, 3.69041089197]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 4.973945954714, 5.445049277001, -0.00196388346, 0.999639456818, 5.40379912526, 0.023047307147, 1.004283287527, 5.413849610121, -0.033163550339, 0.993911608186, 5.36633480101, -0.014417017103, 0.997320631467], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 4.635132877174, 5.442585834812, -0.004427325649, 0.99918720122, 5.397264958535, 0.016513140422, 1.003068928094, 5.41589081255, -0.031122347911, 0.994286346114, 5.369182054089, -0.011569764024, 0.997849786718], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 5.100442944974, 5.451502606223, 0.004489445762, 1.000824203216, 5.395773299773, 0.01502148166, 1.002791706841, 5.426437828822, -0.020575331639, 0.996222639632, 5.444981615932, 0.064229797819, 1.011936956022], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.905717306674, 5.445049277001, -0.00196388346, 0.999639456818, 5.367191346002, -0.013560472111, 0.997479818328, 5.413849610121, -0.033163550339, 0.993911608186, 5.335925704475, -0.044826113638, 0.991669172793], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.65906876313, 5.445049277001, -0.00196388346, 0.999639456818, 5.377718609823, -0.00303320829, 0.999436285413, 5.413849610121, -0.033163550339, 0.993911608186, 5.35145571961, -0.029296098503, 0.994555389378], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 5.733831263643, 5.446881075878, -0.000132084582, 0.999975751007, 5.377820683442, -0.002931134671, 0.999455255553, 5.413694593809, -0.033318566651, 0.993883149229, 5.351745815875, -0.029006002238, 0.994609303083], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 6.458913714166, 5.442585834812, -0.004427325649, 0.99918720122, 5.370035196871, -0.010716621242, 0.998008341287, 5.41589081255, -0.031122347911, 0.994286346114, 5.341682226654, -0.039069591459, 0.992739008826], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.580569319427, 5.448340845001, 0.001327684541, 1.000243745426, 5.377747301511, -0.003004516602, 0.999441617695, 5.415073507865, -0.031939652596, 0.99413629972, 5.360322277619, -0.020429540494, 0.996203218215], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 4.773917869245, 5.455377304777, 0.008364144317, 1.001535546926, 5.377258824339, -0.003492993774, 0.999350835368, 5.473190936578, 0.026177776117, 1.004805895515, 5.42487621814, 0.044124400027, 1.008200415392], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 6.131080548024, 5.442585834812, -0.004427325649, 0.99918720122, 5.377999829799, -0.002751988314, 0.99948854948, 5.41589081255, -0.031122347911, 0.994286346114, 5.349727718611, -0.031024099502, 0.994234244479], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 3.936981403215, 5.455860978348, 0.008847817887, 1.001624343035, 5.375249426263, -0.00550239185, 0.998977393488, 5.483515185064, 0.036502024603, 1.006701291796, 5.427373728093, 0.04662190998, 1.00866457171], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.526532776888, 5.445049277001, -0.00196388346, 0.999639456818, 5.377718609823, -0.00303320829, 0.999436285413, 5.413849610121, -0.033163550339, 0.993911608186, 5.354502866705, -0.026248951408, 0.995121694459], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 6.477228702232, 5.445049277001, -0.00196388346, 0.999639456818, 5.377904499049, -0.002847319065, 0.999470832486, 5.413849610121, -0.033163550339, 0.993911608186, 5.346799378312, -0.033952439801, 0.99369001936], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 6.149680526046, 5.442585834812, -0.004427325649, 0.99918720122, 5.391912301065, 0.011160482952, 1.002074149362, 5.41589081255, -0.031122347911, 0.994286346114, 5.365339319183, -0.01541249893, 0.997135623524], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.694982279406, 5.442585834812, -0.004427325649, 0.99918720122, 5.385838657999, 0.005086839886, 1.000945377162, 5.41589081255, -0.031122347911, 0.994286346114, 5.357643889143, -0.02310792897, 0.995705446051], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.56128298043, 5.442585834812, -0.004427325649, 0.99918720122, 5.377995869283, -0.00275594883, 0.999487813428, 5.41589081255, -0.031122347911, 0.994286346114, 5.357643889143, -0.02310792897, 0.995705446051], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 4.589152441719, 5.450594015935, 0.003580855474, 1.000657397985, 5.395698482757, 0.014946664644, 1.002777802276, 5.421584345186, -0.025428815275, 0.995331603849, 5.393201322782, 0.012449504669, 1.002313711], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 4.709007577883, 5.449554789324, 0.002541628863, 1.000466609642, 5.382272207023, 0.001520388909, 1.000282560683, 5.417756926344, -0.029256234117, 0.994628940071, 5.394662220954, 0.01391040284, 1.00258521547], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.885274531734, 5.442585834812, -0.004427325649, 0.99918720122, 5.377999829799, -0.002751988314, 0.99948854948, 5.41589081255, -0.031122347911, 0.994286346114, 5.349727718611, -0.031024099502, 0.994234244479], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.443027869376, 5.448340845001, 0.001327684541, 1.000243745426, 5.388818893544, 0.00806707543, 1.00149924689, 5.415073507865, -0.031939652596, 0.99413629972, 5.379053317107, -0.001698501006, 0.999684337605], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5.998150161619, 5.450594015935, 0.003580855474, 1.000657397985, 5.382031787992, 0.001279969879, 1.000237879375, 5.421584345186, -0.025428815275, 0.995331603849, 5.346741591638, -0.034010226475, 0.993679279843], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.987406492074, 5.445049277001, -0.00196388346, 0.999639456818, 5.377904499049, -0.002847319065, 0.999470832486, 5.413849610121, -0.033163550339, 0.993911608186, 5.341934759358, -0.038817058755, 0.992785941432], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 4.698024042298, 5.442585834812, -0.004427325649, 0.99918720122, 5.404943006554, 0.024191188441, 1.00449587516, 5.41589081255, -0.031122347911, 0.994286346114, 5.369182054089, -0.011569764024, 0.997849786718], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.924958647736, 5.445049277001, -0.00196388346, 0.999639456818, 5.374770118074, -0.005981700039, 0.998888315194, 5.413849610121, -0.033163550339, 0.993911608186, 5.348843827511, -0.031907990602, 0.994069975409], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.920809042524, 5.442585834812, -0.004427325649, 0.99918720122, 5.37167468731, -0.009077130803, 0.998313036708, 5.41589081255, -0.031122347911, 0.994286346114, 5.343344065679, -0.037407752434, 0.993047857679], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5.781478727556, 5.449554789324, 0.002541628863, 1.000466609642, 5.377355472021, -0.003396346092, 0.999368797111, 5.417756926344, -0.029256234117, 0.994628940071, 5.360549380313, -0.020202437801, 0.996245424713], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 6.242360892682, 5.445049277001, -0.00196388346, 0.999639456818, 5.377898673559, -0.002853144555, 0.999469749832, 5.413849610121, -0.033163550339, 0.993911608186, 5.354749824699, -0.026001993414, 0.995167591018], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 4.592143651292, 5.448340845001, 0.001327684541, 1.000243745426, 5.401059337054, 0.020307518941, 1.003774104368, 5.415073507865, -0.031939652596, 0.99413629972, 5.403836811175, 0.023084993062, 1.004290291365], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.521625841302, 5.445049277001, -0.00196388346, 0.999639456818, 5.377898673559, -0.002853144555, 0.999469749832, 5.413849610121, -0.033163550339, 0.993911608186, 5.354749824699, -0.026001993414, 0.995167591018]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.01364444083, -0.02310792897, -0.044826113638, 0.064229797819], [0.001991430409, -0.002847319065, -0.013560472111, 0.024191188441]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'missing', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'x'], ['parent'], [], ['append', 'errors', 'get', 'key', 'limits', 'want'], []])
        self.assertEqual(self.band_counts, [0, 22, 1, 0, 6, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 3.936981403215, 0.04662190998, -0.00550239185], ['errors', 15, 3.736965594166, 4.773917869245, 0.044124400027, -0.003492993774], ['append', 9, 4.473931188332, 5.100442944974, 0.064229797819, 0.01502148166], ['key', 8, 4.643856189775, 4.589152441719, 0.012449504669, 0.014946664644], ['path', 8, 4.643856189775, 5.998150161619, -0.034010226475, 0.001279969879], ['limits', 7, 4.836501267717, 4.709007577883, 0.01391040284, 0.001520388909], ['v', 7, 4.836501267717, 5.781478727556, -0.020202437801, -0.003396346092], ['contract', 6, 5.058893689054, 5.580569319427, -0.020429540494, -0.003004516602], ['parent', 6, 5.058893689054, 5.443027869376, -0.001698501006, 0.00806707543], ['want', 6, 5.058893689054, 4.592143651292, 0.023084993062, 0.020307518941]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 4.635132877174, -0.011569764024, 0.016513140422], ['cols', 3, 6.058893689054, 6.458913714166, -0.039069591459, -0.010716621242], ['freeze', 3, 6.058893689054, 6.131080548024, -0.031024099502, -0.002751988314], ['isinstance', 3, 6.058893689054, 6.149680526046, -0.01541249893, 0.011160482952], ['items', 3, 6.058893689054, 5.694982279406, -0.02310792897, 0.005086839886], ['json', 3, 6.058893689054, 5.56128298043, -0.02310792897, -0.00275594883], ['missing', 3, 6.058893689054, 5.885274531734, -0.031024099502, -0.002751988314], ['resolve', 3, 6.058893689054, 4.698024042298, -0.011569764024, 0.024191188441], ['sys', 3, 6.058893689054, 5.920809042524, -0.037407752434, -0.009077130803], ['Path', 4, 5.643856189775, 4.973945954714, -0.014417017103, 0.023047307147]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-context-tree-weighting" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

