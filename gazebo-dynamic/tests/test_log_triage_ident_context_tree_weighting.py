"""Identifier-context-tree-weighting parity for log_triage.py (Issue #6561, static, no sim).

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


class TestLogTriageIdentContextTreeWeighting(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 7756.550548993906, 7.29684905832, 0.169404433404, 1.023767905935, 0.976783892328, [['fixed', 8504.0, -747.449451006094, 0.91210613229, 747.449451006094], ['bytes8', 8504.0, -747.449451006094, 0.91210613229, 747.449451006094], ['huffman', 7606.0, 150.550548993906, 1.019793656192, -150.550548993906], ['arithmetic-ideal', 7576.473636285627, 180.076912708279, 1.023767905935, -180.076912708279], ['arithmetic-terminated', 7578.473636285627, 178.076912708279, 1.023497728072, -178.076912708279], ['lz78', 9533.0, -1776.449451006094, 0.813652632854, 1776.449451006094], ['bwt-mtf', 7236.36542113873, 520.185127855176, 1.071884861748, -520.185127855176], ['ppm', 7843.040885569138, -86.490336575233, 0.988972346589, 86.490336575233]], [[0, 7980.258434844292, 7.507298621679, 0.210449563359, 1.028841156186], [1, 7731.182063638376, 7.272984067393, -0.023864990927, 0.996729411457], [2, 8008.014819621784, 7.533409990237, 0.236560931917, 1.032419600574]], 0.0, 1.0, 1023, 7.29684905832, 7.622051819456, 1.464007403385, 0.993047239358, 10.824585526898, 0.011408579896, 0.005076142132, 0.024881459193, 0.000551410543, 0.502415458937, [[0, 2], [3, 15], [4, 64], [5, 115], [6, 193], [7, 409], [8, 136], [9, 82], [10, 47]], [['DEFAULT_TORQUE_CAP', 0.993047239358], ['DEFAULT_CLOSURE_WARN_MM', 0.999933627997], ['DEFAULT_CLOSURE_FAIL_MM', 7.693488215708], ['DEFAULT_BURST_ROWS', 7.69348879165], ['DEFAULT_MAX_SATURATION_PCT', 7.693489312041], ['DEFAULT_STALE_GAP_FACTOR', 7.693489765051], ['TORQUE_COLUMNS', 7.693490141962], ['FROZEN_COLUMNS', 7.693490437361], ['REQUIRED_COLUMNS', 7.693490649149], ['TORQUE_COLUMNS', 7.693402900968]], [['thresholds', 7.733300619276], ['any', 7.978925136378], ['anomalies', 7.700406371439], ['r', 4.792226710029], ['r', 6.670887578513], ['results', 5.352278966677], ['__name__', 7.753567988549], ['exit', 7.693486957499], ['sys', 7.693486957499], ['main', 7.700406371439]], 1, ['stale'], 1, ['DEFAULT_TORQUE_CAP'], [[0, 1, 1063.0, 1063, 207.0, 207, 0.0, [[[], 1063, 207, 0.0]]], [1, 207, 5.130434782609, 35, 3.942028985507, 28, 0.183574879227, [[['r'], 35, 26, 0.948497184243], [['triage'], 31, 13, 0.999999999982], [['int'], 29, 28, 0.083797822115], [['str'], 26, 21, 0.153623586979], [['thresholds'], 24, 19, 0.984511702952], [['anomalies'], 22, 15, 0.999769941232], [['float'], 20, 16, 0.168456538448], [['path'], 19, 12, 0.981311996469], [['DataError'], 16, 7, 0.99999991483], [['append'], 15, 8, 0.990124967807]]], [2, 815, 1.301840490798, 10, 1.188957055215, 8, 0.826993865031, [[['add_argument', 'parser'], 10, 4, 1.0], [['DataError', 'path'], 9, 6, 1.0], [['check', 'anomalies'], 8, 8, 1.0], [['triage', 'sum'], 7, 6, 1.0], [['parser', 'type'], 6, 2, 1.0], [['thresholds', 'Thresholds'], 6, 5, 1.0], [['_write_fixture', 'directory'], 5, 5, 1.0], [['anomalies', 'r'], 5, 3, 1.0], [['check', 'main'], 5, 1, 1.0], [['float', 'default'], 5, 5, 1.0]]]], 5.332718793265, 7.155221072437, 7606, 7.748824082785, 8, 587, 9533, 8.96801505174, 5.551885693752, 7236.36542113873, 6.807493340676, 914, 0.859022556391], [[1, 0.993047239358, 0.993047239358, 0.0, 0.0, 0.0, 0.0], [2, 1.992980867355, 0.996490433678, 0.999933627997, 2.006934603276, 0.003443194319, 1.003467301638], [4, 17.379957874714, 4.344989468678, 15.386977007358, 8.720584406702, 3.348499035001, 4.360292203351], [8, 48.153917531129, 6.019239691391, 30.773959656415, 2.770657896771, 1.674250222713, 1.385328948386], [16, 109.708717186272, 6.856794824142, 61.554799655143, 2.278292666746, 0.837555132751, 1.139146333373], [32, 226.832375744019, 7.088511742001, 117.123658557747, 2.067587531435, 0.231716917859, 1.033793765717], [64, 443.399659878836, 6.928119685607, 216.567284134817, 1.954745915015, -0.160392056394, 0.977372957508], [128, 880.299631530434, 6.877340871332, 436.899971651598, 1.98534124219, -0.050778814275, 0.992670621095], [256, 1817.918069231145, 7.101242457934, 937.618437700711, 2.065112836717, 0.223901586603, 1.032556418359], [1063, 7756.550548993907, 7.29684905832, 5938.632479762762, 4.266721740807, 0.195606600386, 1.027545405124]], [[['max-depth-0', 1063, 7980.258434844301, 7.507298621679, 0.379853996763, 0.210449563359, 1.028841156186], ['max-depth-1', 1063, 7724.488576680885, 7.266687278157, 0.139242653241, -0.030161780163, 0.995866465111], ['max-depth-3', 1063, 7755.263898730971, 7.295638662964, 0.168194038048, -0.001210395356, 0.999834120818], ['max-depth-4', 1063, 7751.574800041372, 7.292168203237, 0.164723578321, -0.004680855082, 0.999358510085], ['kt-alpha-0.1', 1063, 7448.783594726327, 7.007322290429, -0.120122334487, -0.28952676789, 0.960321672331], ['kt-alpha-0.25', 1063, 7615.618546709493, 7.164269564167, 0.036824939251, -0.132579494153, 0.981830582887], ['kt-alpha-1', 1063, 7886.546489718127, 7.419140630026, 0.291696005111, 0.122291571707, 1.0167595041], ['kt-alpha-2', 1063, 7903.841266471982, 7.435410410604, 0.307965785688, 0.138561352284, 1.018989203583], ['kt-alpha-1/V', 1063, 7459.655322692286, 7.017549692091, -0.109894932825, -0.279299366229, 0.961723291246], ['node-prior-0.25', 1063, 7792.771066447809, 7.33092292234, 0.203478297424, 0.034073864021, 1.004669668202], ['node-prior-0.75', 1063, 7734.936232662456, 7.276515740981, 0.149071116065, -0.020333317339, 0.997213411272], ['reversed', 1063, 7759.269263524588, 7.299406644896, 0.17196201998, 0.002557586576, 1.000350505616], ['hapax-merged', 1063, 7437.353471486464, 6.996569587476, -0.13087503744, -0.300279470844, 0.958848063261], ['hapax-removed', 1025, 7169.256029538241, 6.994396126379, -0.133048498537, -0.302452931941, 0.958550200296], ['dis-merged', 1063, 6904.297291953775, 6.495105636833, -0.632338988083, -0.801743421486, 0.890124707928], ['cap-2-overflow', 1063, 4283.278173793673, 4.029424434425, -3.098020190491, -3.267424623895, 0.55221430541], ['cap-5-overflow', 1063, 6557.617413178849, 6.168972166678, -0.958472458238, -1.127876891642, 0.845429598087], ['cap-10-overflow', 1063, 7649.289708647293, 7.195945163356, 0.06850053844, -0.100903894964, 0.986171579793], ['kt-alphabet-V=V1', 1063, 5306.988667414747, 4.992463468876, -2.13498115604, -2.304385589444, 0.684194428167], ['kt-alphabet-V=V+V1', 1063, 8006.889050593802, 7.532350941292, 0.404906316376, 0.235501882973, 1.032274462729], ['kt-alphabet-V=2V', 1063, 8292.132323198908, 7.800688921165, 0.67324429625, 0.503839862846, 1.069048963302]], [['N-half', 14.59369811664, 7.29684905832, 2.0], ['N-double', 3.64842452916, -3.64842452916, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 7771.433637989476, 7.303978983073, 0.176534358157, 0.007129924753, 1.000977123783], ['remove-first-hapax', 1062, 7741.686642093603, 7.28972376845, 0.162279143534, -0.00712528987, 0.999023511407]], [7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.379307283903, -0.01990071429, -0.227068878043, -0.023406894151, -0.063793545403, -0.169404433404, -0.081047473104, -0.366477669349, -0.01772675869, -0.299028619967, -0.115960809325, -0.195979625228, -0.292898696857, -0.02305181338, -0.029613662744, -0.039007827634, 0.001855681768, 0.007275869613, 0.011183313695, 0.008828700319, -0.674197677213, 0.948017660654, 0.997272697553, 0.968881242269, 0.996792191539, 0.991257384538, 0.976783892328, 0.988892812164, 0.94977590102, 0.997570628288, 0.959019486688, 0.984108098112, 0.97314188307, 0.959859564791, 0.996840853744, 0.995941582112, 0.994654154509, 1.000254312752, 1.000997124862, 1.001532622315, 1.001209933253, 0.907604272498, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -9.232680778786, -0.484401302345, -5.527060920634, -0.569744876756, -1.55279232814, -4.123456423076, -1.972768462007, -8.920396410099, -0.431485265832, -7.278625824087, -2.822590497957, -4.7703205176, -7.129417976832, -0.561101891113, -0.720823212229, -0.949485643169, 0.045168964904, 0.177101216824, 0.272211923622, 0.214898514197, -16.41057844041, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 67.807318847684, 66.903660311099, 87.721570964335, 85.762927817784, 71.041403330196, 57.431465189147, 78.470378468594, 210.173068503805, 95.990488756637, 77.757318847684, 77.757318847684, -127.682568821563, -150.893704745752, -157.047949261441, 1.431227185588, 1.425480281949, 1.557873793053, 1.545417613013, 1.451794657847, 1.365240943288, 1.499039941914, 2.33661590456, 1.610460773457, 1.494505170466, 1.494505170466, 0.187990386033, 0.040376927944, 0.001238416246], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.042338655422, 0.042338655422, 8.642155814734, 10.053925881531], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.090030659232, 0.132369314655, 8.729091991171, 9.053925881531], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.082629071262, 0.214998385917, 7.91255022297, 8.46896338081], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.095683091003, 0.310681476919, 8.067073174416, 8.053925881531], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.088346312671, 0.39902778959, 8.06191341232, 7.731997786644], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.046742750693, 0.445770540283, 7.553385594828, 7.46896338081], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.120006080822, 0.565776621105, 7.387565333978, 7.246570959473], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.039418781727, 0.605195402832, 7.643844326136, 7.053925881531], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.060514402055, 0.665709804887, 7.450524102851, 6.884000880089], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.027648352777, 0.693358157664, 7.14852819708, 6.731997786644], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.306641842336, 1.0, 6.259165659252, 5.967496665756]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.464972465365, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.456429053476, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 5.212833391835, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.479453227712, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.491339040837, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 5.197952080656, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 6.086320561361, 7.128412745045, 0.000968120129, 1.000135829905, 7.296291719172, -0.000557339148, 0.999923619203, 7.121969723319, -0.005474901597, 0.999231856312, 7.308850258792, 0.012001200472, 1.00164470998], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.264614436398, 7.127596063263, 0.000151438347, 1.000021247215, 7.298975657736, 0.002126599416, 1.000291440785, 7.117256636676, -0.01018798824, 0.998570597349, 7.29547879375, -0.00137026457, 0.999812211468], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.487397000832, 7.127596063263, 0.000151438347, 1.000021247215, 7.298485603843, 0.001636545523, 1.000224281126, 7.117256636676, -0.01018798824, 0.998570597349, 7.289239180202, -0.007609878117, 0.99895710079], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.012401753429, 7.127596063263, 0.000151438347, 1.000021247215, 7.297682941652, 0.000833883332, 1.000114279921, 7.117256636676, -0.01018798824, 0.998570597349, 7.293646220323, -0.003202837997, 0.999561065609], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.738168869189, 7.127003605181, -0.000441019735, 0.999938123723, 7.296422994097, -0.000426064222, 0.999941609835, 7.117339793097, -0.010104831819, 0.998582264423, 7.289344595243, -0.007504463076, 0.998971547442], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.634197627071, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.227662481637, 7.127231076857, -0.000213548059, 0.999970038623, 7.297356574715, 0.000507516395, 1.000069552815, 7.117123199541, -0.010321425375, 0.998551875754, 7.298227525581, 0.001378467261, 1.000188912673], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.857929942713, 7.126386823606, -0.00105780131, 0.999851587579, 7.296439286069, -0.000409772251, 0.999943842575, 7.118506160317, -0.008938464599, 0.998745908938, 7.291361741471, -0.005487316849, 0.999247988165], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.348278651099, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.452461893128, 7.126730070289, -0.000714554627, 0.999899746029, 7.299367608818, 0.002518550498, 1.000345155899, 7.117785598969, -0.009659025947, 0.998644812208, 7.296481254243, -0.000367804077, 0.999949594123], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.387028875005, 7.127747316486, 0.00030269157, 1.000042468456, 7.300298978977, 0.003449920657, 1.000472795947, 7.117563894973, -0.009880729943, 0.99861370653, 7.313703158598, 0.016854100278, 1.002309777843], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 6.524192042166, 7.128857367141, 0.001412742225, 1.000198211603, 7.29775231683, 0.000903258511, 1.000123787474, 7.129669742183, 0.002225117267, 1.000312190046, 7.318458545283, 0.021609486963, 1.002961481975], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 6.592693325566, 7.12832211318, 0.000877488264, 1.000123114007, 7.298431639139, 0.001582580819, 1.000216885509, 7.120974321339, -0.006470303577, 0.999092198689, 7.295359730915, -0.001489327405, 0.999795894448], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.613551592219, 7.128007058734, 0.000562433818, 1.000078911005, 7.296425537076, -0.000423521244, 0.999941958338, 7.118584036956, -0.00886058796, 0.998756835244, 7.283362891314, -0.013486167006, 0.998151782105], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.166963246117, 7.125925218149, -0.001519406767, 0.99978682307, 7.296456170155, -0.000392888164, 0.999946156463, 7.119570541639, -0.007874083276, 0.998895244552, 7.289885502677, -0.006963555643, 0.999045676348], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.728541877898, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.138470066158, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450802167, -0.000398256153, 0.999945420804, 7.117785598969, -0.009659025947, 0.998644812208, 7.286323918716, -0.010525139604, 0.998557577453], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.849322033546, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.294938040713, -0.001911017607, 0.999738103722, 7.117103515081, -0.010341109835, 0.99854911397, 7.283222595086, -0.013626463233, 0.998132555145], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.818701886551, 7.126730070289, -0.000714554627, 0.999899746029, 7.295266338795, -0.001582719525, 0.999783095482, 7.117785598969, -0.009659025947, 0.998644812208, 7.285121964834, -0.011727093486, 0.998392855136], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.436437368893, 7.127231076857, -0.000213548059, 0.999970038623, 7.296420564152, -0.000428494167, 0.999941276822, 7.117123199541, -0.010321425375, 0.998551875754, 7.289713853968, -0.007135204352, 0.999022152672], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 6.904501291818, 7.12812039595, 0.000675771034, 1.000094812527, 7.298039205052, 0.001190146732, 1.000163104201, 7.119274698795, -0.008169926121, 0.998853736991, 7.281572367333, -0.015276690987, 0.997906398931], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.57295837332, 7.128224996935, 0.000780372019, 1.000109488331, 7.296314842871, -0.000534215449, 0.999926788201, 7.120073884529, -0.007370740387, 0.998965864938, 7.314229328709, 0.017380270389, 1.002381887065], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 8.25959206728, 7.127003605181, -0.000441019735, 0.999938123723, 7.296445279175, -0.000403779145, 0.999944663903, 7.117339793097, -0.010104831819, 0.998582264423, 7.28374911058, -0.01309994774, 0.9982047117], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.417368684456, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462638399, -0.000386419921, 0.999947042906, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955707078, -0.007893351242, 0.998918252087], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.116018087313, 7.128224996935, 0.000780372019, 1.000109488331, 7.29633944779, -0.00050961053, 0.999930160193, 7.120073884529, -0.007370740387, 0.998965864938, 7.289397205662, -0.007451852658, 0.998978757461], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.129962512377, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456492603, -0.000392565717, 0.999946200653, 7.118506160317, -0.008938464599, 0.998745908938, 7.287271904297, -0.009577154023, 0.998687494568], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.876566212016, 7.126730070289, -0.000714554627, 0.999899746029, 7.296437693266, -0.000411365054, 0.999943624289, 7.117785598969, -0.009659025947, 0.998644812208, 7.286877774167, -0.009971284152, 0.998633480825], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.392789775339, 7.127231076857, -0.000213548059, 0.999970038623, 7.296420564152, -0.000428494167, 0.999941276822, 7.117123199541, -0.010321425375, 0.998551875754, 7.289713853968, -0.007135204352, 0.999022152672], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.052719182783, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288125045708, -0.008724012612, 0.998804413721], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.383785034468, 7.127231076857, -0.000213548059, 0.999970038623, 7.29640793695, -0.00044112137, 0.999939546321, 7.117123199541, -0.010321425375, 0.998551875754, 7.289884263428, -0.006964794891, 0.999045506514], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.028946679732, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.286427363214, -0.010421695105, 0.998571754051], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.616429993466, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462638399, -0.000386419921, 0.999947042906, 7.119570541639, -0.007874083276, 0.998895244552, 7.290444206179, -0.006404852141, 0.999122244123], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.439331812114, 7.127231076857, -0.000213548059, 0.999970038623, 7.297621894355, 0.000772836035, 1.000105913666, 7.117123199541, -0.010321425375, 0.998551875754, 7.293111821806, -0.003737236514, 0.999487828721], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.649788219952, 7.127231076857, -0.000213548059, 0.999970038623, 7.296404436305, -0.000444622015, 0.999939066574, 7.117123199541, -0.010321425375, 0.998551875754, 7.29306309455, -0.003785963769, 0.999481150872], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.666987044646, 7.127231076857, -0.000213548059, 0.999970038623, 7.300635718175, 0.003786659855, 1.000518944523, 7.117123199541, -0.010321425375, 0.998551875754, 7.294494298477, -0.002354759843, 0.999677290866], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 6.508387694373, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.29748190085, 0.00063284253, 1.000086728193, 7.117103515081, -0.010341109835, 0.99854911397, 7.292014414566, -0.004834643754, 0.999337434047], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.411932116968, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456306906, -0.000392751414, 0.999946175204, 7.118506160317, -0.008938464599, 0.998745908938, 7.289823047981, -0.007026010339, 0.999037117216], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.827561487077, 7.126386823606, -0.00105780131, 0.999851587579, 7.295558448778, -0.001290609542, 0.999823127828, 7.118506160317, -0.008938464599, 0.998745908938, 7.291330035688, -0.005519022632, 0.999243643032], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.77000785987, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.28856108287, -0.008287975449, 0.998864170633], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6.888168733372, 7.128224996935, 0.000780372019, 1.000109488331, 7.300504563832, 0.003655505513, 1.000500970417, 7.120073884529, -0.007370740387, 0.998965864938, 7.30526674982, 0.0084176915, 1.001153606362], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.310310129426, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.28856108287, -0.008287975449, 0.998864170633], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.790697754645, 7.127231076857, -0.000213548059, 0.999970038623, 7.296440373622, -0.000408684698, 0.99994399162, 7.117123199541, -0.010321425375, 0.998551875754, 7.286765504762, -0.010083553557, 0.998618094814], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.167226634606, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.336965601581, 7.125925218149, -0.001519406767, 0.99978682307, 7.297948523277, 0.001099464957, 1.000150676675, 7.119570541639, -0.007874083276, 0.998895244552, 7.290444206179, -0.006404852141, 0.999122244123], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.781686195487, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.919316560129, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.287626750887, -0.009222307433, 0.998736124681], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.096316306069, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.903361402392, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.286427363214, -0.010421695105, 0.998571754051], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 5.81387122651, 7.128724701803, 0.001280076887, 1.000179598293, 7.29643420293, -0.00041485539, 0.999943145954, 7.126800514539, -0.000644110377, 0.99990962955, 7.292657122145, -0.004191936174, 0.999425514199], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.94129194857, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.296436246522, -0.000412811798, 0.999943426019, 7.117103515081, -0.010341109835, 0.99854911397, 7.284620924244, -0.012228134076, 0.998324189801], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.609023510516, 7.125925218149, -0.001519406767, 0.99978682307, 7.297387817632, 0.000538759312, 1.000073834515, 7.119570541639, -0.007874083276, 0.998895244552, 7.289882394249, -0.006966664071, 0.999045250352], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 6.660261160866, 7.127747316486, 0.00030269157, 1.000042468456, 7.298427251058, 0.001578192739, 1.000216284142, 7.117563894973, -0.009880729943, 0.99861370653, 7.297726207748, 0.000877149428, 1.000120209343], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.053312277426, 7.126386823606, -0.00105780131, 0.999851587579, 7.299365348408, 0.002516290088, 1.00034484612, 7.118506160317, -0.008938464599, 0.998745908938, 7.293020090926, -0.003828967394, 0.999475257421], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 7.34601507797, 7.12812039595, 0.000675771034, 1.000094812527, 7.299310568896, 0.002461510577, 1.000337338837, 7.119274698795, -0.008169926121, 0.998853736991, 7.301146356643, 0.004297298324, 1.000588925204], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 5.120128827377, 7.129240306227, 0.001795681311, 1.000251939006, 7.298047979192, 0.001198920872, 1.000164306657, 7.141710869809, 0.014266244893, 1.002001593228, 7.289633463025, -0.007215595295, 0.999011135459], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.375455763938, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450678501, -0.000398379819, 0.999945403856, 7.117785598969, -0.009659025947, 0.998644812208, 7.288147682988, -0.008701375331, 0.998807516058], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.839545939208, 7.126730070289, -0.000714554627, 0.999899746029, 7.295221621378, -0.001627436942, 0.999776967164, 7.117785598969, -0.009659025947, 0.998644812208, 7.286570762845, -0.010278295475, 0.998591406319], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.976480513486, 7.127003605181, -0.000441019735, 0.999938123723, 7.296428856831, -0.000420201489, 0.999942413296, 7.117339793097, -0.010104831819, 0.998582264423, 7.289574399398, -0.007274658922, 0.999003041057], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.887003766484, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450678501, -0.000398379819, 0.999945403856, 7.117785598969, -0.009659025947, 0.998644812208, 7.289094972364, -0.007754085956, 0.998937337761], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.59859703848, 7.126386823606, -0.00105780131, 0.999851587579, 7.297942253093, 0.001093194773, 1.000149817375, 7.118506160317, -0.008938464599, 0.998745908938, 7.290399703272, -0.006449355048, 0.999116145202], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.812218573992, 7.127596063263, 0.000151438347, 1.000021247215, 7.296387317294, -0.000461741026, 0.999936720491, 7.117256636676, -0.01018798824, 0.998570597349, 7.289459654921, -0.007389403399, 0.998987315848], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.40847479849, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456492603, -0.000392565717, 0.999946200653, 7.118506160317, -0.008938464599, 0.998745908938, 7.290050987542, -0.006798070778, 0.999068355296], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.866307763307, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.296434773393, -0.000414284927, 0.999943224134, 7.117103515081, -0.010341109835, 0.99854911397, 7.293738786193, -0.003110272126, 0.999573751341], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 6.481377911857, 7.128007058734, 0.000562433818, 1.000078911005, 7.299316191573, 0.002467133253, 1.000338109399, 7.118584036956, -0.00886058796, 0.998756835244, 7.288818930686, -0.008030127634, 0.998899507504], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.813440022715, 7.127231076857, -0.000213548059, 0.999970038623, 7.304263827829, 0.007414769509, 1.001016160462, 7.117123199541, -0.010321425375, 0.998551875754, 7.296660035803, -0.000189022517, 0.999974095323], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.646041035897, 7.126730070289, -0.000714554627, 0.999899746029, 7.301592249077, 0.004743190757, 1.000650032736, 7.117785598969, -0.009659025947, 0.998644812208, 7.297435481979, 0.00058642366, 1.000080366697], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.748971637891, 7.127003605181, -0.000441019735, 0.999938123723, 7.296428978854, -0.000420079466, 0.999942430018, 7.117339793097, -0.010104831819, 0.998582264423, 7.286452619257, -0.010396439063, 0.998575215277], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 8.205388269662, 7.127231076857, -0.000213548059, 0.999970038623, 7.297312825046, 0.000463766726, 1.000063557122, 7.117123199541, -0.010321425375, 0.998551875754, 7.286932599962, -0.009916458357, 0.998640994451], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.432815668728, 7.127231076857, -0.000213548059, 0.999970038623, 7.296400952111, -0.000448106208, 0.999938589081, 7.117123199541, -0.010321425375, 0.998551875754, 7.290369003964, -0.006480054356, 0.999111938002], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.304336473503, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.918090459701, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.286823906016, -0.010025152304, 0.99862609844], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.919834618099, 7.127003605181, -0.000441019735, 0.999938123723, 7.297838418607, 0.000989360287, 1.000135587331, 7.117339793097, -0.010104831819, 0.998582264423, 7.292827749473, -0.004021308847, 0.999448897899], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.891881277072, 7.126730070289, -0.000714554627, 0.999899746029, 7.29609329247, -0.00075576585, 0.999896425725, 7.117785598969, -0.009659025947, 0.998644812208, 7.291477147951, -0.005371910369, 0.999263804099], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 8.057154324443, 7.127596063263, 0.000151438347, 1.000021247215, 7.29638764402, -0.0004614143, 0.999936765267, 7.117256636676, -0.01018798824, 0.998570597349, 7.288945985938, -0.007903072381, 0.998916919849], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 5.390256632904, 7.128007058734, 0.000562433818, 1.000078911005, 7.296411858153, -0.000437200167, 0.999940083704, 7.118584036956, -0.00886058796, 0.998756835244, 7.312727280439, 0.015878222119, 1.002176038176], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.710989173446, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 5.556858067461, 7.12865317034, 0.001208545425, 1.000169562233, 7.298355737609, 0.00150667929, 1.000206483549, 7.125474049226, -0.001970575689, 0.999723522834, 7.310975511082, 0.014126452762, 1.001935966148], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.782912155954, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288955612729, -0.007893445591, 0.998918239157], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.650139368946, 7.126730070289, -0.000714554627, 0.999899746029, 7.29643759711, -0.00041146121, 0.999943611111, 7.117785598969, -0.009659025947, 0.998644812208, 7.289068636886, -0.007780421433, 0.998933728604], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.800505471815, 7.125925218149, -0.001519406767, 0.99978682307, 7.296641180468, -0.000207877852, 0.999971511285, 7.119570541639, -0.007874083276, 0.998895244552, 7.287645866962, -0.009203191358, 0.998738744452], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.147335406928, 7.126386823606, -0.00105780131, 0.999851587579, 7.297381702611, 0.000532644292, 1.000072996479, 7.118506160317, -0.008938464599, 0.998745908938, 7.289488739538, -0.007360318781, 0.998991301763], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.750916147218, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450802167, -0.000398256153, 0.999945420804, 7.117785598969, -0.009659025947, 0.998644812208, 7.288159977123, -0.008689081197, 0.998809200913], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 6.034836607575, 7.129499871151, 0.002055246235, 1.000288356675, 7.296107111348, -0.000741946972, 0.99989831954, 7.154141406987, 0.026696782071, 1.003745631636, 7.296165405718, -0.000683652602, 0.999906308518], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.522789074856, 7.126730070289, -0.000714554627, 0.999899746029, 7.297597355783, 0.000748297464, 1.000102550766, 7.117785598969, -0.009659025947, 0.998644812208, 7.295583629321, -0.001265428998, 0.999826578707], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.453880680404, 7.127231076857, -0.000213548059, 0.999970038623, 7.296440373622, -0.000408684698, 0.99994399162, 7.117123199541, -0.010321425375, 0.998551875754, 7.287339258391, -0.009509799929, 0.998696725141], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.292858899678, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288038607721, -0.008810450599, 0.998792567788], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 6.471596494839, 7.127883390799, 0.000438765883, 1.000061560055, 7.296391932861, -0.000457125458, 0.999937353034, 7.118010407565, -0.009434217351, 0.998676353469, 7.292729207027, -0.004119851293, 0.999435393105], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.669912001574, 7.127231076857, -0.000213548059, 0.999970038623, 7.297370838278, 0.000521779958, 1.000071507572, 7.117123199541, -0.010321425375, 0.998551875754, 7.290817643488, -0.006031414832, 0.999173422009], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8.053912190884, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.298783465075, 0.001934406756, 1.000265101654, 7.117103515081, -0.010341109835, 0.99854911397, 7.292617148793, -0.004231909527, 0.999420036033], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.375917924386, 7.127231076857, -0.000213548059, 0.999970038623, 7.296439464856, -0.000409593463, 0.999943867077, 7.117123199541, -0.010321425375, 0.998551875754, 7.292261939602, -0.004587118717, 0.999371356228], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.976260140447, 7.127231076857, -0.000213548059, 0.999970038623, 7.296087461684, -0.000761596636, 0.999895626642, 7.117123199541, -0.010321425375, 0.998551875754, 7.293055142606, -0.003793915713, 0.999480061094], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 6.91947940001, 7.127596063263, 0.000151438347, 1.000021247215, 7.29643209349, -0.000416964829, 0.999942856865, 7.117256636676, -0.01018798824, 0.998570597349, 7.28618368442, -0.0106653739, 0.99853835898], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.191038096552, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.28856108287, -0.008287975449, 0.998864170633], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.896808319123, 7.126730070289, -0.000714554627, 0.999899746029, 7.296437693266, -0.000411365054, 0.999943624289, 7.117785598969, -0.009659025947, 0.998644812208, 7.286936423787, -0.009912634533, 0.998641518489], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.945603746086, 7.126730070289, -0.000714554627, 0.999899746029, 7.296437693266, -0.000411365054, 0.999943624289, 7.117785598969, -0.009659025947, 0.998644812208, 7.284742037763, -0.012107020556, 0.998340787858], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 8.072937731881, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450802167, -0.000398256153, 0.999945420804, 7.117785598969, -0.009659025947, 0.998644812208, 7.285192103628, -0.011656954692, 0.998402467339], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.017331406296, 7.126386823606, -0.00105780131, 0.999851587579, 7.296247143723, -0.000601914597, 0.99991751034, 7.118506160317, -0.008938464599, 0.998745908938, 7.28715453403, -0.00969452429, 0.998671409507], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.338758114571, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.286427363214, -0.010421695105, 0.998571754051], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6.950008125816, 7.128224996935, 0.000780372019, 1.000109488331, 7.299267371123, 0.002418312803, 1.000331418779, 7.120073884529, -0.007370740387, 0.998965864938, 7.292510427667, -0.004338630653, 0.999405410388], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.769204274708, 7.126386823606, -0.00105780131, 0.999851587579, 7.296456585876, -0.000392472444, 0.999946213435, 7.118506160317, -0.008938464599, 0.998745908938, 7.28856108287, -0.008287975449, 0.998864170633], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 5.213801141989, 7.128224996935, 0.000780372019, 1.000109488331, 7.296381551945, -0.000467506375, 0.999935930376, 7.120073884529, -0.007370740387, 0.998965864938, 7.289505786144, -0.007343272176, 0.998993637923], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 8.683056774962, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.288229699162, -0.008619359157, 0.998818756002], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.711683024241, 7.126386823606, -0.00105780131, 0.999851587579, 7.295549434733, -0.001299623587, 0.999821892494, 7.118506160317, -0.008938464599, 0.998745908938, 7.287297377813, -0.009551680507, 0.998690985598], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.651070028048, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450802167, -0.000398256153, 0.999945420804, 7.117785598969, -0.009659025947, 0.998644812208, 7.286024240719, -0.010824817601, 0.998516507945], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.741341717383, 7.127003605181, -0.000441019735, 0.999938123723, 7.296428978854, -0.000420079466, 0.999942430018, 7.117339793097, -0.010104831819, 0.998582264423, 7.288648923659, -0.008200134661, 0.998876208813], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.63613575283, 7.126730070289, -0.000714554627, 0.999899746029, 7.296450802167, -0.000398256153, 0.999945420804, 7.117785598969, -0.009659025947, 0.998644812208, 7.286024240719, -0.010824817601, 0.998516507945], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.599192337283, 7.126386823606, -0.00105780131, 0.999851587579, 7.296527976716, -0.000321081604, 0.999955997226, 7.118506160317, -0.008938464599, 0.998745908938, 7.286497780193, -0.010351278127, 0.998581404378], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.190845298843, 7.126386823606, -0.00105780131, 0.999851587579, 7.296446780992, -0.000402277327, 0.999944869721, 7.118506160317, -0.008938464599, 0.998745908938, 7.285159438224, -0.011689620096, 0.998397990694], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 6.495989486261, 7.129089192184, 0.001644567268, 1.000230737291, 7.297907842378, 0.001058784058, 1.000145101543, 7.136196183528, 0.008751558613, 1.00122786764, 7.286131002204, -0.010718056116, 0.998531139122], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.496385071999, 7.127231076857, -0.000213548059, 0.999970038623, 7.299883429051, 0.003034370731, 1.000415846718, 7.117123199541, -0.010321425375, 0.998551875754, 7.303336683924, 0.006487625604, 1.000889099603], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 8.198555773871, 7.127231076857, -0.000213548059, 0.999970038623, 7.296420415627, -0.000428642693, 0.999941256467, 7.117123199541, -0.010321425375, 0.998551875754, 7.285202304704, -0.011646753616, 0.99840386535], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 6.54495804592, 7.128978219586, 0.00153359467, 1.000215167532, 7.301541390067, 0.004692331747, 1.00064306274, 7.132808162422, 0.005363537506, 1.000752519001, 7.295505985639, -0.001343072681, 0.999815937993], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.398294555369, 7.127747316486, 0.00030269157, 1.000042468456, 7.296365741835, -0.000483316485, 0.999933763672, 7.117563894973, -0.009880729943, 0.99861370653, 7.291175180329, -0.00567387799, 0.999222420809], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.505427440978, 7.127003605181, -0.000441019735, 0.999938123723, 7.297347714965, 0.000498656645, 1.000068338627, 7.117339793097, -0.010104831819, 0.998582264423, 7.289571894479, -0.007277163841, 0.99900269777], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 5.435608437013, 7.129332450024, 0.001887825108, 1.000264867033, 7.300262533351, 0.003413475031, 1.000467801239, 7.145656044028, 0.018211419112, 1.002555111975, 7.320921735334, 0.024072677014, 1.003299050977], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 9.021542996006, 7.125925218149, -0.001519406767, 0.99978682307, 7.297394396035, 0.000545337715, 1.000074736055, 7.119570541639, -0.007874083276, 0.998895244552, 7.28988901758, -0.00696004074, 0.999046158049], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.045822016798, 7.126386823606, -0.00105780131, 0.999851587579, 7.299893810003, 0.003044751683, 1.00041726938, 7.118506160317, -0.008938464599, 0.998745908938, 7.289402227641, -0.007446830679, 0.998979445701], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 5.53726789432, 7.127003605181, -0.000441019735, 0.999938123723, 7.30446087153, 0.00761181321, 1.001043164406, 7.117339793097, -0.010104831819, 0.998582264423, 7.300275576209, 0.003426517889, 1.000469588703], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.865866844099, 7.125925218149, -0.001519406767, 0.99978682307, 7.296462700896, -0.000386357424, 0.999947051471, 7.119570541639, -0.007874083276, 0.998895244552, 7.286823906016, -0.010025152304, 0.99862609844], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 8.254354733301, 7.126386823606, -0.00105780131, 0.999851587579, 7.297376490732, 0.000527432413, 1.000072282215, 7.118506160317, -0.008938464599, 0.998745908938, 7.289483481729, -0.00736557659, 0.998990581204], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6.36614096613, 7.127231076857, -0.000213548059, 0.999970038623, 7.29784302095, 0.000993962631, 1.000136218061, 7.117123199541, -0.010321425375, 0.998551875754, 7.289643625457, -0.007205432863, 0.999012528174], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.600403230856, 7.127596063263, 0.000151438347, 1.000021247215, 7.296387533988, -0.000461524331, 0.999936750188, 7.117256636676, -0.01018798824, 0.998570597349, 7.282490948529, -0.014358109791, 0.998032286309], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 9.05740549696, 7.126386823606, -0.00105780131, 0.999851587579, 7.295523236179, -0.00132582214, 0.999818302101, 7.118506160317, -0.008938464599, 0.998745908938, 7.287267338301, -0.009581720019, 0.998686868819]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005715945102, -0.007754085956, -0.015276690987, 0.024072677014], [0.000306284956, -0.000386419921, -0.001911017607, 0.00761181321]])
        self.assertEqual(self.bands, [[], ['args', 'bool', 'breach', 'burst', 'c', 'checks', 'closure_warn_rows', 'entry', 'final_outside_box', 'frozen', 'isolated', 'max_saturation_pct', 'missing_events', 'rows', 'saturation_bursts', 'saturation_max_run', 'saturation_runs', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'taus', 'unsorted', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'append', 'bad', 'beside_script', 'burst_rows', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'float', 'frozen_rows', 'help', 'int', 'isinstance', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'missed', 'missed_pick', 'missing', 'name', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'saturated', 'saturated_rows', 'saturation_pct', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_gap_factor', 'thresholds', 'times', 'torque_cap', 'triage_seed', 'tuple', 'v', 'value', 'warn_only'], ['Thresholds', 'directory', 'get', 'i', 'max', 'sum', 'type'], ['DataError', 'add_argument', 'anomalies', 'check', 'parser', 'path', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 25, 90, 7, 7, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 6.034836607575, -0.000683652602, -0.000741946972], ['triage', 31, 5.099729571144, 5.435608437013, 0.024072677014, 0.003413475031], ['int', 29, 5.195944886404, 5.120128827377, -0.007215595295, 0.001198920872], ['str', 26, 5.35348616339, 6.495989486261, -0.010718056116, 0.001058784058], ['thresholds', 24, 5.46896338081, 6.54495804592, -0.001343072681, 0.004692331747], ['anomalies', 22, 5.594494262894, 6.524192042166, 0.021609486963, 0.000903258511], ['float', 20, 5.731997786644, 5.81387122651, -0.004191936174, -0.00041485539], ['path', 19, 5.805998368088, 5.556858067461, 0.014126452762, 0.00150667929], ['DataError', 16, 6.053925881531, 6.086320561361, 0.012001200472, -0.000557339148], ['append', 15, 6.147035285923, 6.592693325566, -0.001489327405, 0.001582580819]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 7.464972465365, -0.007893445591, -0.000386357424], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 7.456429053476, -0.007893445591, -0.000386357424], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 5.212833391835, -0.007893445591, -0.000386357424], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 7.479453227712, -0.007893445591, -0.000386357424], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 7.491339040837, -0.007893445591, -0.000386357424], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 5.197952080656, -0.007893445591, -0.000386357424], ['TORQUE_COLUMNS', 3, 8.46896338081, 7.634197627071, -0.007893445591, -0.000386357424], ['_runs', 3, 8.46896338081, 8.348278651099, -0.007893445591, -0.000386357424], ['bad', 3, 8.46896338081, 9.166963246117, -0.006963555643, -0.000392888164], ['beside_script', 3, 8.46896338081, 7.728541877898, -0.007893445591, -0.000386357424]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-context-tree-weighting" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

