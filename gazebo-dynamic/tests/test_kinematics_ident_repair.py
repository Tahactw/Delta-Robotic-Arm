"""Identifier-repair parity for kinematics.py (Issue #6590, static, no sim).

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
Primary: deterministic Re-Pair over tagged symbols, terminal
('T',identifier), nonterminal ('R',k) k=1,2,... creation order.
Start S=terminals of x_1..x_N, rules empty. Repeat: count adjacent
pairs in S with overlapping occurrences; stop if |S|<=1 or max
pair count <2; select highest overlapping count, tie-break
lexicographically smallest repr(pair) (implemented via symbol key
R:(0,str(k)+')'), T:(1,id+"'"), order-equivalent to repr(pair)
lexicographic); create next R with RHS selected pair; replace
left-to-right non-overlapping (skip both consumed symbols).
Grammar size G=M+2*R_count (M=final |S|). Alphabet A=V+R_count;
fixed grammar bits B_fixed=G*ceil(log2 A) (0 if A<=1), primary
B_rep/N=B_fixed/N. Entropy-coded B_ent=Gsz*H_grammar, H_grammar
plugin entropy (bits) of grammar symbol frequencies (final S +
all rule RHSs). B_dict=B_fixed+8*sum(len(id) distinct ids).
Rule yield=terminal expansion length, depth terminal 0 else
1+max child depth, use count occurrences in final S plus all RHSs.
Indices [core,prefix,[variants,N/V rows],sens,comparators,
pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,R_count,M,G,
M/N,G/N,savings 1-G/N,1-M/N,mean replacements/round,total
replacements,replacements distribution [[count,rounds]...],
first-10 rounds,last-10 rounds [round,pair repr,overlapping
count before,replacements,|S| before,|S| after,new-rule yield],
max-replacements [value,round count,rounds cap10],min likewise,
expansion(final S)==original bool,total terminal yield,
yield/depth/use distributions [[value,rule count]...],
yield/depth/use [mean,median type-7,population std,min,max],
use bands 0/1/2/>=3 [label,count,share],yield bands
2/3/4/5-8/9-16/>16,top-10 rules yield desc k asc [k,yield,
depth,use],top-10 use desc k asc,bottom-10 yield asc k asc,
final terminal count,nonterminal count,shares,distinct symbols
final S,distinct symbols whole grammar,symbol frequency-of-
frequencies over grammar [[freq,symbol count]...],alphabet A,
code rows [B,B/N,redundancy vs H_bits,ratio B/N / H_bits,
efficiency H_bits/(B/N)] for B_fixed,H_grammar,B_ent,B_dict,
comparisons [[label,total,B_fixed-total,B_fixed/total,
total-B_fixed]...] vs fixed N*ceil(log2 V) (0 if V<=1),8N,
Huffman total,arithmetic L_ideal=N*H_bits,terminated +2,LZ78
bits,BWT MTF total (sentinel BWT, MTF order-0 entropy total as
previously pinned),PPM total (K=2 PPM-C, no exclusion, contexts
previous K..0, update orders 0..K after coding, order -1 prob
1/V),CTW total (D=2, KT alpha=0.5, node prior 0.5, as previously
pinned),lnV,Huffman L_huff (heap (weight,height,min-identifier,
creation-seq), V==1 length 1),Huffman total,Shannon expected
sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits,LZ78 c,B_lz78
(dictionary empty, longest known prefix+1 symbol phrase, trailing
known remainder incomplete; complete bits ceil(log2(max(dict
before,1)))+ceil(log2(max(V,1))), incomplete ceil(log2(max(dict,
1)))),LZ78 bits/token,normalized c*log2(N)/N,BWT MTF total,
bits/token,runs R,R/M,PPM total,bits/token,escapes/token,CTW
total,bits/token].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N, Re-Pair rebuilt on prefix: [k,R_count,M,G,G/k,B_rep/k,
successive diff/ratio pairs for R_count,M,G,G/k,B_rep/k in order]
(first row diffs/ratios 0.0).
variants rows [label,N',V',R_count,M,G,G/N',B_rep/N',redundancy
vs H_bits,B_rep/N' delta vs primary,ratio] (transformed sequence
own N'/V', alphabet V'+R_count): tie-break lexicographically
largest repr(pair); tie-break earliest first-occurrence position
then repr; pair selection by non-overlapping (greedy) count tie
repr (replacement still left-to-right non-overlapping); stop
threshold max pair count <3,<4; round caps 1,2,4,8,16; reversed;
hapax-merged (hapax types one symbol); hapax-removed; dis-merged
(f_i<=2 one symbol); cap k=2,5,10 occurrences beyond cap per type
-> one overflow symbol.
N/V rows: B_fixed denominator N/2,2N [label,value,delta vs
B_rep/N,ratio]; alphabet A replaced V / V+R_count+V_1 / 2A
[label,B,value B/N,delta,ratio]; fixed-length charge V replaced
V_1 / V-V_1 [label,total,delta vs fixed total,ratio].
sens rows variant format: append one new hapax occurrence; remove
sole occurrence of alphabetically first hapax type (identity if
V_1==0); Re-Pair rebuilt.
comparators [CTW D=2 bits/token,PPM K=2 PPM-C bits/token,
escapes/token,BWT-MTF bits/token,R/M,LZ78 bits/token,normalized
complexity,Huffman L_huff,redundancy L_huff-H_bits,Shannon
expected,fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive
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
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (formulas as previously defined;
entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_rep/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_rep/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,bare-terminal yield share
(terminal symbols in final S of types f_i==k, over N),cum]
cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,occurrences covered by nonterminals in final S
expansion,bare terminal occurrences in final S,coverage share
covered/f_i,loo H_bits,delta,ratio,B_rep/N',delta,ratio,G/N',
delta,ratio,lot H_bits,delta,ratio,B_rep/N',delta,ratio,G/N',
delta,ratio] loo=remove first occurrence rebuilt, lot=exclude
all occurrences rebuilt.
Agg count+mean/median/min/max lot B_rep/N delta,loo B_rep/N
delta; lot B_rep/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),
[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl
f_i,self-information,coverage share,lot/loo B_rep/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-repair anchors in repo Markdown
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

    zc=ctw(seq); ctw_total=zc["B"]; ctw_bpt=zc["bpt"]
    zp=ppm(seq); ppm_total=zp["B"]; ppm_bpt=zp["bpt"]; ppm_esc_pt=zp["esc_pt"]
    bwt_total,bwt_bpt,bwt_R,bwt_RM=bwt_mtf(seq)
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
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
    prim=rep_metrics(seq); res=prim["res"]; Rc=prim["Rc"]; M=prim["M"]
    Gsz=prim["G"]; A=prim["A"]; B_fixed=prim["B"]; bpt0=prim["bpt"]
    rounds=res["rounds"]; rules=res["rules"]; S=res["S"]
    total_repl=sum(x[3] for x in rounds)
    repl_dist=[[k,v] for k,v in sorted(collections.Counter(x[3] for x in rounds).items())]
    def repl_extreme(fn):
        if not rounds: return [0,0,[]]
        val=fn(x[3] for x in rounds)
        lst=[x[0] for x in rounds if x[3]==val]
        return [val,len(lst),lst[:10]]
    exp_ok=(expand(S,rules)==list(seq))
    yield_total=sum(res["yield_len"].get(sym,1) for sym in S)
    use=collections.Counter()
    for sym in S: use[sym]+=1
    for a,b in rules: use[a]+=1; use[b]+=1
    rule_rows=[]
    for k,pr in enumerate(rules,1):
        R=('R',k)
        rule_rows.append([k,res["yield_len"][R],res["depth"][R],use.get(R,0)])
    def dist(vals):
        return [[k,v] for k,v in sorted(collections.Counter(vals).items())]
    def stats4(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),min(vals),max(vals)]
    yvals=[x[1] for x in rule_rows]; dvals=[x[2] for x in rule_rows]
    uvals=[x[3] for x in rule_rows]
    use_bands=[[lab,sum(1 for u in uvals if pred(u)),
                r(div(sum(1 for u in uvals if pred(u)),Rc))]
               for lab,pred in [("0",lambda u:u==0),("1",lambda u:u==1),
                                ("2",lambda u:u==2),(">=3",lambda u:u>=3)]]
    yield_bands=[[lab,sum(1 for y in yvals if pred(y)),
                  r(div(sum(1 for y in yvals if pred(y)),Rc))]
                 for lab,pred in [("2",lambda y:y==2),("3",lambda y:y==3),
                                  ("4",lambda y:y==4),("5-8",lambda y:5<=y<=8),
                                  ("9-16",lambda y:9<=y<=16),(">16",lambda y:y>16)]]
    top_yield=sorted(rule_rows,key=lambda x:(-x[1],x[0]))[:10]
    top_use=sorted(rule_rows,key=lambda x:(-x[3],x[0]))[:10]
    bot_yield=sorted(rule_rows,key=lambda x:(x[1],x[0]))[:10]
    fin_term=sum(1 for sym in S if sym[0]=='T'); fin_non=M-fin_term
    grammar_syms=list(S)+[sym for pr in rules for sym in pr]
    gfreq=collections.Counter(grammar_syms)
    H_grammar=entropy(gfreq)/LN2 if gfreq else 0.0
    B_ent=Gsz*H_grammar; bpt_ent=div(B_ent,total)
    B_dict=B_fixed+8*sum(len(v) for v in freq); bpt_dict=div(B_dict,total)
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total)),
                 ("ctw",float(ctw_total))]
    comparisons=[[lab,r(tot),r(B_fixed-tot),r(div(B_fixed,tot)),r(tot-B_fixed)]
                 for lab,tot in comp_totals]
    def code_row(Bx):
        b=div(Bx,total)
        return [r(Bx),r(b),r(b-Hbits),r(div(b,Hbits)),r(div(Hbits,b))]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          Rc,M,Gsz,r(div(M,total)),r(div(Gsz,total)),r(1-div(Gsz,total)),
          r(1-div(M,total)),r(div(total_repl,Rc)),total_repl,repl_dist,
          rounds[:10],rounds[-10:],repl_extreme(max),repl_extreme(min),
          exp_ok,yield_total,
          dist(yvals),dist(dvals),dist(uvals),
          stats4(yvals),stats4(dvals),stats4(uvals),
          use_bands,yield_bands,top_yield,top_use,bot_yield,
          fin_term,fin_non,r(div(fin_term,M)),r(div(fin_non,M)),
          len(set(S)),len(gfreq),dist(list(gfreq.values())),
          A,code_row(B_fixed),r(H_grammar),code_row(B_ent),code_row(B_dict),
          comparisons,r(lnV),r(Lhuff),huff_total,r(exp_sh),fixed,
          lz_c,lz_bits,r(lz_bpt),r(lz_norm),
          r(bwt_total),r(bwt_bpt),bwt_R,r(bwt_RM),
          r(ppm_total),r(ppm_bpt),r(ppm_esc_pt),r(ctw_total),r(ctw_bpt)]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        pm=rep_metrics(seq[:k])
        row=[k,pm["Rc"],pm["M"],pm["G"],r(div(pm["G"],k)),r(pm["bpt"])]
        cur=[pm["Rc"],pm["M"],pm["G"],div(pm["G"],k),pm["bpt"]]
        if prev is None:
            row+= [0.0]*10
        else:
            for a,b in zip(cur,prev):
                row+=[r(a-b),r(div(a,b))]
        prefix.append(row); prev=cur
    def variant_row(label,tokens,**kw):
        vm=rep_metrics(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["Rc"],vm["M"],vm["G"],r(vm["Gn"]),
                r(vm["bpt"]),r(vm["bpt"]-Hbits),r(vm["bpt"]-bpt0),
                r(div(vm["bpt"],bpt0))]
    variants=[]
    variants.append(variant_row("tie-largest",seq,tie="large"))
    variants.append(variant_row("tie-earliest",seq,tie="earliest"))
    variants.append(variant_row("nonoverlap-count",seq,mode="nonoverlap"))
    for th in (3,4):
        variants.append(variant_row(f"stop-threshold-{th}",seq,thresh=th))
    for cap in (1,2,4,8,16):
        variants.append(variant_row(f"round-cap-{cap}",seq,cap=cap))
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
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_fixed,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Ax in [("A=V",n),("A=V+Rc+V1",n+Rc+V1),("A=2A",2*A)]:
        Bx=Gsz*clog2(Ax) if Ax>1 else 0; val=div(Bx,total)
        nv_rows.append([lab,Bx,r(val),r(val-bpt0),r(div(val,bpt0))])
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
    comparators=([r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    bare=collections.Counter(sym[1] for sym in S if sym[0]=='T')
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        cov=sum(bare[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=cov
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(cov,total)),r(div(cum[3],total))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    cov_gt=sum(bare[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(cov_gt,total)),r(div(cum[3]+cov_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    covered=collections.Counter()
    for sym in S:
        if sym[0]=='R':
            for t in expand([sym],rules): covered[t]+=1
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=rep_metrics(tokens)
        return Hb,vm["bpt"],vm["Gn"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        cov=covered.get(v,0); bare_n=bare.get(v,0)
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,gn1=seq_quantities(loo_tokens)
        Hb2,bpt2,gn2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),cov,bare_n,
                       r(div(cov,f)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(gn1),r(gn1-prim["Gn"]),r(div(gn1,prim["Gn"])),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       r(gn2),r(gn2-prim["Gn"]),r(div(gn2,prim["Gn"]))])
    agg=[len(per_id),agg4([p[22] for p in per_id]),
         agg4([p[13] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[22]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[22]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[22]<0),
           sorted(p[0] for p in per_id if 0<=p[22]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[22]<0.1),
           sorted(p[0] for p in per_id if p[22]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[8],p[22],p[13]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[8],p[22],p[13]]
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


class TestKinematicsIdentRepair(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 24, 134, 182, 0.666666666667, 0.905472636816, 0.094527363184, 0.333333333333, 2.791666666667, 67, [[2, 17], [3, 3], [4, 1], [5, 1], [6, 1], [9, 1]], [[1, "(('T', 'array'), ('T', 'np'))", 9, 9, 201, 192, 2], [2, "(('T', 'np'), ('T', 'phi'))", 6, 6, 192, 186, 2], [3, "(('T', 'ValueError'), ('T', 'p'))", 5, 5, 186, 181, 2], [4, "(('T', 'du'), ('T', 'dz'))", 4, 4, 181, 177, 2], [5, "(('T', 'cos'), ('R', 2))", 3, 3, 177, 174, 3], [6, "(('T', 'sin'), ('R', 2))", 3, 3, 174, 171, 3], [7, "(('T', 'u'), ('R', 1))", 3, 3, 171, 168, 3], [8, "(('R', 1), ('T', 'qs'))", 2, 2, 168, 166, 3], [9, "(('R', 3), ('T', 'h2'))", 2, 2, 166, 164, 3], [10, "(('R', 3), ('T', 'qs'))", 2, 2, 164, 162, 3]], [[15, "(('T', 'PHIS'), ('R', 14))", 2, 2, 154, 152, 10], [16, "(('T', 'Rp'), ('T', 'u'))", 2, 2, 152, 150, 2], [17, "(('T', 'all'), ('T', 'np'))", 2, 2, 150, 148, 2], [18, "(('R', 17), ('T', 'isfinite'))", 2, 2, 148, 146, 3], [19, "(('R', 18), ('T', 'np'))", 2, 2, 146, 144, 4], [20, "(('T', 'base'), ('T', 'perp'))", 2, 2, 144, 142, 2], [21, "(('T', 'd'), ('T', 't'))", 2, 2, 142, 140, 2], [22, "(('T', 'ik'), ('T', 'p'))", 2, 2, 140, 138, 2], [23, "(('T', 'p'), ('R', 16))", 2, 2, 138, 136, 3], [24, "(('T', 'sqrt'), ('T', 'np'))", 2, 2, 136, 134, 2]], [9, 1, [1]], [2, 17, [8, 9, 10, 11, 12, 13, 14, 15, 16, 17]], True, 201, [[2, 10], [3, 9], [4, 2], [6, 1], [9, 1], [10, 1]], [[1, 10], [2, 9], [3, 3], [4, 1], [5, 1]], [[1, 6], [2, 15], [3, 2], [6, 1]], [3.333333333333, 3.0, 2.074983266331, 2, 10], [1.916666666667, 2.0, 1.037491633166, 1, 5], [2.0, 2.0, 1.0, 1, 6], [['0', 0, 0.0], ['1', 6, 0.25], ['2', 15, 0.625], ['>=3', 3, 0.125]], [['2', 10, 0.416666666667], ['3', 9, 0.375], ['4', 2, 0.083333333333], ['5-8', 1, 0.041666666667], ['9-16', 2, 0.083333333333], ['>16', 0, 0.0]], [[15, 10, 5, 2], [14, 9, 4, 1], [13, 6, 3, 1], [11, 4, 3, 2], [19, 4, 3, 2], [5, 3, 2, 2], [6, 3, 2, 2], [7, 3, 2, 2], [8, 3, 2, 2], [9, 3, 2, 2]], [[1, 2, 1, 6], [3, 2, 1, 3], [4, 2, 1, 3], [2, 2, 1, 2], [5, 3, 2, 2], [6, 3, 2, 2], [7, 3, 2, 2], [8, 3, 2, 2], [9, 3, 2, 2], [11, 4, 3, 2]], [[1, 2, 1, 6], [2, 2, 1, 2], [3, 2, 1, 3], [4, 2, 1, 3], [16, 2, 1, 1], [17, 2, 1, 1], [20, 2, 1, 2], [21, 2, 1, 2], [22, 2, 1, 2], [24, 2, 1, 2]], 102, 32, 0.761194029851, 0.238805970149, 66, 82, [[1, 27], [2, 33], [3, 12], [4, 7], [6, 1], [9, 1], [10, 1]], 82, [1274.0, 6.338308457711, 0.985151746543, 1.184031927272, 0.844571820208], 6.099459305077, [1110.10159352402, 5.52289350012, 0.169736788951, 1.031707793758, 0.969266691645], [2866.0, 14.258706467662, 8.905549756493, 2.663607145652, 0.375430739339], [['fixed', 1206.0, 68.0, 1.056384742952, -68.0], ['bytes8', 1608.0, -334.0, 0.792288557214, 334.0], ['huffman', 1082.0, 192.0, 1.177449168207, -192.0], ['arithmetic-ideal', 1075.984498944821, 198.015501055179, 1.184031927272, -198.015501055179], ['arithmetic-terminated', 1077.984498944821, 196.015501055179, 1.181835175967, -196.015501055179], ['lz78', 1374.0, -100.0, 0.927219796215, 100.0], ['bwt-mtf', 1038.47432397921, 235.52567602079, 1.226799710481, -235.52567602079], ['ppm', 1200.053111120161, 73.946888879839, 1.061619680158, -73.946888879839], ['ctw', 1099.429400507843, 174.570599492157, 1.158782909945, -174.570599492157]], 4.060443010546, 5.383084577114, 1082, 5.845771144279, 6, 116, 1374, 6.835820895522, 4.415532319287, 1038.47432397921, 5.16653892527, 167, 0.826732673267, 1200.053111120161, 5.97041348816, 1.960199004975, 1099.429400507843, 5.469798012477], [[1, 0, 1, 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 2, 2, 1.0, 1.0, 0.0, 0.0, 1.0, 2.0, 1.0, 2.0, 0.0, 1.0, 1.0, 0.0], [4, 0, 4, 4, 1.0, 2.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0, 0.0, 1.0, 1.0, 2.0], [8, 0, 8, 8, 1.0, 3.0, 0.0, 0.0, 4.0, 2.0, 4.0, 2.0, 0.0, 1.0, 1.0, 1.5], [16, 0, 16, 16, 1.0, 4.0, 0.0, 0.0, 8.0, 2.0, 8.0, 2.0, 0.0, 1.0, 1.0, 1.333333333333], [32, 1, 30, 32, 1.0, 5.0, 1.0, 0.0, 14.0, 1.875, 16.0, 2.0, 0.0, 1.0, 1.0, 1.25], [64, 7, 47, 61, 0.953125, 5.71875, 6.0, 7.0, 17.0, 1.566666666667, 29.0, 1.90625, -0.046875, 0.953125, 0.71875, 1.14375], [128, 13, 93, 119, 0.9296875, 5.578125, 6.0, 1.857142857143, 46.0, 1.978723404255, 58.0, 1.950819672131, -0.0234375, 0.975409836066, -0.140625, 0.975409836066], [201, 24, 134, 182, 0.905472636816, 6.338308457711, 11.0, 1.846153846154, 41.0, 1.440860215054, 63.0, 1.529411764706, -0.024214863184, 0.973953760609, 0.760183457711, 1.136279387377]], [[['tie-largest', 201, 58, 23, 136, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['tie-earliest', 201, 58, 24, 134, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['nonoverlap-count', 201, 58, 24, 134, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['stop-threshold-3', 201, 58, 7, 168, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['stop-threshold-4', 201, 58, 4, 177, 185, 0.92039800995, 5.522388059701, 0.169231348533, -0.81592039801, 0.871271585557], ['round-cap-1', 201, 58, 1, 192, 194, 0.965174129353, 5.791044776119, 0.437888064951, -0.547263681592, 0.913657770801], ['round-cap-2', 201, 58, 2, 186, 190, 0.945273631841, 5.671641791045, 0.318485079877, -0.666666666667, 0.894819466248], ['round-cap-4', 201, 58, 4, 177, 185, 0.92039800995, 5.522388059701, 0.169231348533, -0.81592039801, 0.871271585557], ['round-cap-8', 201, 58, 8, 166, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['round-cap-16', 201, 58, 16, 150, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['reversed', 201, 58, 23, 136, 182, 0.905472636816, 6.338308457711, 0.985151746543, 0.0, 1.0], ['hapax-merged', 201, 47, 26, 127, 179, 0.890547263682, 6.233830845771, 0.880674134603, -0.10447761194, 0.983516483516], ['hapax-removed', 189, 46, 26, 118, 170, 0.899470899471, 6.296296296296, 0.943139585128, -0.042012161415, 0.993371707657], ['dis-merged', 201, 31, 26, 114, 166, 0.825870646766, 4.955223880597, -0.397932830571, -1.383084577114, 0.781789638932], ['cap-2-overflow', 201, 59, 15, 129, 159, 0.791044776119, 5.537313432836, 0.184156721668, -0.800995024876, 0.873626373626], ['cap-5-overflow', 201, 59, 17, 154, 188, 0.935323383085, 6.547263681592, 1.194106970424, 0.208955223881, 1.032967032967], ['cap-10-overflow', 201, 59, 19, 152, 190, 0.945273631841, 6.616915422886, 1.263758711717, 0.278606965174, 1.043956043956]], [['N-half', 12.676616915423, 6.338308457711, 2.0], ['N-double', 3.169154228856, -3.169154228856, 0.5], ['A=V', 1092, 5.432835820896, -0.905472636816, 0.857142857143], ['A=V+Rc+V1', 1274, 6.338308457711, 0.0, 1.0], ['A=2A', 1456, 7.243781094527, 0.905472636816, 1.142857142857], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 59, 24, 135, 183, 0.905940594059, 6.341584158416, 0.988427447248, 0.003275700704, 1.000516809923], ['remove-first-hapax', 200, 57, 24, 133, 181, 0.905, 6.335, 0.981843288832, -0.003308457711, 0.999478021978]], [5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -1.362402781989, -0.905623576546, -1.291530322335, -0.834328655439, -0.897057814554, -0.985151746543, -0.845603800034, -1.207793233846, -0.772034945383, -1.168500814473, -0.95050485758, -1.04348212175, -1.152412328838, -0.766340434615, -0.780590509402, -0.7971263474, -0.705938145132, -0.793107004405, -0.66771786671, -0.713699514173, -1.616463642853, 0.785052622308, 0.857119043261, 0.79623422701, 0.868367300044, 0.858470470388, 0.844571820208, 0.866588411455, 0.809445494503, 0.878195428554, 0.815644690966, 0.850038087619, 0.835368990211, 0.818182984226, 0.879093856077, 0.876845610369, 0.874236737969, 0.888623573649, 0.874870872931, 0.894653617576, 0.887399056241, 0.744969236881, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -13.642713828793, -9.068656828036, -12.933017182401, -8.354729772865, -8.982881724575, -9.865029295079, -8.467635862837, -12.094497803107, -7.73093828413, -11.701034694962, -9.518085206713, -10.449133076272, -11.539929177298, -7.673915073497, -7.816611267994, -7.982196444939, -7.069063732239, -7.941947887766, -6.686336738539, -7.146783873559, -16.186807004235, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, -18.413496290672, -19.031143349495, -10.973197783209, -14.854192808085, -15.530612848958, -19.230956608132, -18.582525308782, 31.554588815711, -5.949122392965, -10.913496290672, -10.913496290672, -70.165481422928, -76.822491718692, -80.624939076742, 0.772429852437, 0.764796428013, 0.864383591289, 0.816418848659, 0.808059056141, 0.762326960399, 0.770340843485, 1.389979302122, 0.926475524286, 0.86512143473, 0.86512143473, 0.132833400613, 0.050560224926, 0.003566243299], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.059701492537, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.109452736318, 0.169154228856], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.144278606965, 0.313432835821], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.069651741294, 0.383084577114], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.039800995025, 0.422885572139], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.009950248756, 0.432835820896], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.009950248756, 0.442786069652], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.009950248756, 0.452736318408], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.0, 0.452736318408], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.452736318408], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.054726368159, 0.507462686567]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 0, 4, 0.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31810821041, -0.035048500758, 0.993452741504, 6.324873096447, -0.013435361265, 0.997880292297, 0.903553299492, -0.001919337324, 0.997880292297], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 0, 4, 0.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31810821041, -0.035048500758, 0.993452741504, 6.324873096447, -0.013435361265, 0.997880292297, 0.903553299492, -0.001919337324, 0.997880292297], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 2, 1, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 2, 1, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5, 0, 1.0, 5.352519937236, -0.000636773932, 0.999881047022, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.31742795377, -0.035728757398, 0.99332566571, 6.428571428571, 0.09026297086, 1.01424086118, 0.918367346939, 0.012894710123, 1.01424086118], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 9, 0, 1.0, 5.357118359929, 0.003961648761, 1.000740058432, 6.405, 0.066691542289, 1.010521978022, 0.915, 0.009527363184, 1.010521978022, 5.327943927965, -0.025212783203, 0.995290109264, 6.489583333333, 0.151274875622, 1.023866758242, 0.927083333333, 0.021610696517, 1.023866758242], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.292929292929, -0.045379164782, 0.99284049284, 0.89898989899, -0.006482737826, 0.99284049284], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 2, 1, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.320659632807, -0.032497078361, 0.993929361662, 6.363636363636, 0.025327905925, 1.003996003996, 0.909090909091, 0.003618272275, 1.003996003996], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 2, 2, 0.5, 5.350697297353, -0.002459413815, 0.999540567566, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31810821041, -0.035048500758, 0.993452741504, 6.324873096447, -0.013435361265, 0.997880292297, 0.903553299492, -0.001919337324, 0.997880292297], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 4, 1, 0.8, 5.352519937236, -0.000636773932, 0.999881047022, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.31742795377, -0.035728757398, 0.99332566571, 6.357142857143, 0.018834399431, 1.002971518278, 0.908163265306, 0.00269062849, 1.002971518278], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 4, 1, 0.8, 5.352519937236, -0.000636773932, 0.999881047022, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.31742795377, -0.035728757398, 0.99332566571, 6.357142857143, 0.018834399431, 1.002971518278, 0.908163265306, 0.00269062849, 1.002971518278], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 0, 4, 0.0, 5.350697297353, -0.002459413815, 0.999540567566, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31810821041, -0.035048500758, 0.993452741504, 6.324873096447, -0.013435361265, 0.997880292297, 0.903553299492, -0.001919337324, 0.997880292297], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 2, 1, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 2, 3, 0.4, 5.352519937236, -0.000636773932, 0.999881047022, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31742795377, -0.035728757398, 0.99332566571, 6.321428571429, -0.016879886283, 0.997336846827, 0.90306122449, -0.002411412326, 0.997336846827], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 0, 3, 0.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 21, 5, 0.807692307692, 5.365046874501, 0.011890163332, 1.00222114987, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.510265635772, 0.157108924604, 1.029348837159, 6.68, 0.341691542289, 1.053908948195, 0.954285714286, 0.04881307747, 1.053908948195], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 9, 6, 0.6, 5.360973684991, 0.007816973822, 1.001460254994, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.371021542033, 0.017864830864, 1.003337251612, 6.397849462366, 0.059541004654, 1.009393831974, 0.913978494624, 0.008505857808, 1.009393831974], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 2, 1, 0.666666666667, 5.348246172375, -0.004910538793, 0.999082683535, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.320659632807, -0.032497078361, 0.993929361662, 6.328282828283, -0.010025629429, 0.998418248418, 0.90404040404, -0.001432232776, 0.998418248418], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 6, 2, 0.75, 5.356214312592, 0.003057601424, 1.000571177268, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.323664856013, -0.029491855155, 0.994490754382, 6.455958549223, 0.117650091511, 1.018561749132, 0.922279792746, 0.01680715593, 1.018561749132], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 4, 2, 0.666666666667, 5.353972407513, 0.000815696345, 1.000152376698, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31826818053, -0.034888530638, 0.993482624829, 6.317948717949, -0.020359739763, 0.996787827557, 0.902564102564, -0.002908534252, 0.996787827557], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 2, 3, 0.4, 5.352519937236, -0.000636773932, 0.999881047022, 6.335, -0.003308457711, 0.999478021978, 0.905, -0.000472636816, 0.999478021978, 5.31742795377, -0.035728757398, 0.99332566571, 6.321428571429, -0.016879886283, 0.997336846827, 0.90306122449, -0.002411412326, 0.997336846827], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 3, 0, 1.0, 5.348246172375, -0.004910538793, 0.999082683535, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.320659632807, -0.032497078361, 0.993929361662, 6.363636363636, 0.025327905925, 1.003996003996, 0.909090909091, 0.003618272275, 1.003996003996], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5, 2, 0.714285714286, 5.355180282114, 0.002023570946, 1.000378014517, 6.37, 0.031691542289, 1.005, 0.91, 0.004527363184, 1.005, 5.320400437405, -0.032756273763, 0.993880942492, 6.350515463918, 0.012207006206, 1.001925909142, 0.907216494845, 0.001743858029, 1.001925909142]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.019580147551, -0.010025629429, -0.045379164782, 0.341691542289], [0.006024875622, -0.003308457711, -0.003308457711, 0.066691542289]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'a', 'b', 'base', 'c', 'd', 'dt', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'qs', 'r2'], [], [], ['ValueError', 'cos', 'du', 'dz', 'p', 'sin', 'u'], ['array', 'np', 'phi']])
        self.assertEqual(self.band_counts, [0, 20, 0, 0, 7, 3])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 0.807692307692, 0.341691542289, -0.003308457711], ['p', 15, 3.74416109557, 0.6, 0.059541004654, -0.003308457711], ['array', 9, 4.481126689737, 1.0, 0.151274875622, 0.066691542289], ['phi', 8, 4.651051691179, 0.75, 0.117650091511, -0.003308457711], ['u', 7, 4.843696769121, 0.714285714286, 0.012207006206, 0.031691542289], ['qs', 6, 5.066089190458, 0.666666666667, -0.020359739763, -0.003308457711], ['ValueError', 5, 5.329123596292, 1.0, 0.09026297086, 0.031691542289], ['du', 5, 5.329123596292, 0.8, 0.018834399431, 0.031691542289], ['dz', 5, 5.329123596292, 0.8, 0.018834399431, 0.031691542289], ['h2', 5, 5.329123596292, 0.4, -0.016879886283, -0.003308457711]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 0.0, -0.010025629429, -0.003308457711], ['PHIS', 3, 6.066089190458, 0.666666666667, -0.010025629429, -0.003308457711], ['Rp', 3, 6.066089190458, 0.666666666667, -0.010025629429, -0.003308457711], ['S', 3, 6.066089190458, 0.0, -0.010025629429, -0.003308457711], ['a', 3, 6.066089190458, 0.0, -0.010025629429, -0.003308457711], ['b', 3, 6.066089190458, 0.0, -0.045379164782, -0.003308457711], ['base', 3, 6.066089190458, 0.666666666667, -0.010025629429, -0.003308457711], ['c', 3, 6.066089190458, 0.0, -0.010025629429, -0.003308457711], ['cos', 3, 6.066089190458, 1.0, 0.025327905925, 0.031691542289], ['dt', 3, 6.066089190458, 0.0, -0.010025629429, -0.003308457711]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-repair" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

