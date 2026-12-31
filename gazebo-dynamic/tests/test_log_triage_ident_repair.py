"""Identifier-repair parity for log_triage.py (Issue #6591, static, no sim).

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


class TestLogTriageIdentRepair(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 108, 756, 972, 0.711194731891, 0.914393226717, 0.085606773283, 0.288805268109, 2.842592592593, 307, [[1, 4], [2, 64], [3, 16], [4, 9], [5, 9], [6, 2], [7, 1], [8, 1], [9, 1], [10, 1]], [[1, "(('T', 'add_argument'), ('T', 'parser'))", 10, 10, 1063, 1053, 2], [2, "(('T', 'DataError'), ('T', 'path'))", 9, 9, 1053, 1044, 2], [3, "(('T', 'check'), ('T', 'anomalies'))", 8, 8, 1044, 1036, 2], [4, "(('T', 'triage'), ('T', 'sum'))", 7, 7, 1036, 1029, 2], [5, "(('R', 1), ('T', 'type'))", 6, 6, 1029, 1023, 3], [6, "(('T', 'thresholds'), ('T', 'Thresholds'))", 6, 6, 1023, 1017, 2], [7, "(('R', 5), ('T', 'float'))", 5, 5, 1017, 1012, 4], [8, "(('R', 7), ('T', 'default'))", 5, 5, 1012, 1007, 5], [9, "(('T', '_write_fixture'), ('T', 'directory'))", 5, 5, 1007, 1002, 2], [10, "(('T', 'anomalies'), ('T', 'r'))", 5, 5, 1002, 997, 2]], [[99, "(('T', 'render_text'), ('T', 'results'))", 2, 2, 774, 772, 2], [100, "(('T', 'result'), ('T', 'result'))", 2, 1, 772, 771, 2], [101, "(('T', 'results_dir'), ('T', 'args'))", 2, 2, 771, 769, 2], [102, "(('T', 'saturation_pct'), ('T', 'triage'))", 2, 2, 769, 767, 2], [103, "(('T', 'stale_gap_factor'), ('T', 'thresholds'))", 2, 2, 767, 765, 2], [104, "(('T', 'taus'), ('T', 'taus'))", 2, 1, 765, 764, 2], [105, "(('T', 'times'), ('R', 42))", 2, 2, 764, 762, 5], [106, "(('T', 'torque_cap'), ('T', 'thresholds'))", 2, 2, 762, 760, 2], [107, "(('T', 'v'), ('T', 'closure'))", 2, 2, 760, 758, 2], [108, "(('T', 'write_text'), ('R', 80))", 2, 2, 758, 756, 3]], [10, 1, [1]], [1, 4, [45, 95, 100, 104]], True, 1063, [[2, 65], [3, 24], [4, 11], [5, 5], [6, 2], [8, 1]], [[1, 65], [2, 27], [3, 9], [4, 6], [5, 1]], [[1, 22], [2, 65], [3, 10], [4, 6], [5, 3], [6, 1], [7, 1]], [2.694444444444, 2.0, 1.092553357739, 2, 8], [1.62037037037, 1.0, 0.920120690479, 1, 5], [2.166666666667, 2.0, 1.058475493514, 1, 7], [['0', 0, 0.0], ['1', 22, 0.203703703704], ['2', 65, 0.601851851852], ['>=3', 21, 0.194444444444]], [['2', 65, 0.601851851852], ['3', 24, 0.222222222222], ['4', 11, 0.101851851852], ['5-8', 8, 0.074074074074], ['9-16', 0, 0.0], ['>16', 0, 0.0]], [[45, 8, 4, 1], [46, 6, 4, 2], [62, 6, 5, 2], [8, 5, 4, 5], [60, 5, 4, 1], [61, 5, 4, 2], [94, 5, 3, 2], [105, 5, 4, 2], [7, 4, 3, 1], [13, 4, 3, 4]], [[4, 2, 1, 7], [2, 2, 1, 6], [3, 2, 1, 5], [6, 2, 1, 5], [8, 5, 4, 5], [1, 2, 1, 4], [9, 2, 1, 4], [10, 2, 1, 4], [13, 4, 3, 4], [17, 2, 1, 4]], [[1, 2, 1, 4], [2, 2, 1, 6], [3, 2, 1, 5], [4, 2, 1, 7], [6, 2, 1, 5], [9, 2, 1, 4], [10, 2, 1, 4], [11, 2, 1, 1], [14, 2, 1, 2], [15, 2, 1, 3]], 571, 185, 0.755291005291, 0.244708994709, 279, 315, [[1, 74], [2, 109], [3, 46], [4, 23], [5, 32], [6, 7], [7, 9], [8, 3], [9, 4], [11, 3], [13, 1], [14, 1], [21, 2], [23, 1]], 315, [8748.0, 8.229539040452, 1.102094415536, 1.154626864681, 0.866080662584], 7.900253253751, [7679.04616264579, 7.223938064577, 0.096493439661, 1.01353829384, 0.986642543333], [21972.0, 20.669802445908, 13.542357820992, 2.900029889205, 0.344824032236], [['fixed', 8504.0, 244.0, 1.028692380056, -244.0], ['bytes8', 8504.0, 244.0, 1.028692380056, -244.0], ['huffman', 7606.0, 1142.0, 1.150144622666, -1142.0], ['arithmetic-ideal', 7576.473636285627, 1171.526363714373, 1.154626864681, -1171.526363714373], ['arithmetic-terminated', 7578.473636285627, 1169.526363714373, 1.154322152434, -1169.526363714373], ['lz78', 9533.0, -785.0, 0.917654463443, 785.0], ['bwt-mtf', 7236.36542113873, 1511.63457886127, 1.2088941742, -1511.63457886127], ['ppm', 7843.040885569138, 904.959114430862, 1.11538370482, -904.959114430862], ['ctw', 7756.550548993906, 991.449451006094, 1.127820923069, -991.449451006094]], 5.332718793265, 7.155221072437, 7606, 7.748824082785, 8, 587, 9533, 8.96801505174, 5.551885693752, 7236.36542113873, 6.807493340676, 914, 0.859022556391, 7843.040885569138, 7.378213438917, 1.876763875823, 7756.550548993906, 7.29684905832], [[1, 0, 1, 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 0, 2, 2, 1.0, 1.0, 0.0, 0.0, 1.0, 2.0, 1.0, 2.0, 0.0, 1.0, 1.0, 0.0], [4, 0, 4, 4, 1.0, 2.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0, 0.0, 1.0, 1.0, 2.0], [8, 0, 8, 8, 1.0, 3.0, 0.0, 0.0, 4.0, 2.0, 4.0, 2.0, 0.0, 1.0, 1.0, 1.5], [16, 0, 16, 16, 1.0, 4.0, 0.0, 0.0, 8.0, 2.0, 8.0, 2.0, 0.0, 1.0, 1.0, 1.333333333333], [32, 1, 28, 30, 0.9375, 4.6875, 1.0, 0.0, 12.0, 1.75, 14.0, 1.875, -0.0625, 0.9375, 0.6875, 1.171875], [64, 2, 58, 62, 0.96875, 5.8125, 1.0, 2.0, 30.0, 2.071428571429, 32.0, 2.066666666667, 0.03125, 1.033333333333, 1.125, 1.24], [128, 8, 110, 126, 0.984375, 6.890625, 6.0, 4.0, 52.0, 1.896551724138, 64.0, 2.032258064516, 0.015625, 1.016129032258, 1.078125, 1.185483870968], [256, 25, 198, 248, 0.96875, 6.78125, 17.0, 3.125, 88.0, 1.8, 122.0, 1.968253968254, -0.015625, 0.984126984127, -0.109375, 0.984126984127], [1063, 108, 756, 972, 0.914393226717, 8.229539040452, 83.0, 4.32, 558.0, 3.818181818182, 724.0, 3.91935483871, -0.054356773283, 0.943889782417, 1.448289040452, 1.213572577394]], [[['tie-largest', 1063, 207, 105, 761, 971, 0.913452492944, 8.2210724365, 1.093627811585, -0.008466603951, 0.998971193416], ['tie-earliest', 1063, 207, 108, 755, 971, 0.913452492944, 8.2210724365, 1.093627811585, -0.008466603951, 0.998971193416], ['nonoverlap-count', 1063, 207, 106, 756, 968, 0.910630291627, 8.195672624647, 1.068227999731, -0.033866415804, 0.995884773663], ['stop-threshold-3', 1063, 207, 42, 884, 968, 0.910630291627, 7.28504233302, 0.157597708104, -0.944496707432, 0.885230909922], ['stop-threshold-4', 1063, 207, 24, 936, 984, 0.925682031985, 7.40545625588, 0.278011630964, -0.824082784572, 0.899862825789], ['round-cap-1', 1063, 207, 1, 1053, 1055, 0.992474129821, 7.93979303857, 0.812348413654, -0.289746001881, 0.964791952446], ['round-cap-2', 1063, 207, 2, 1044, 1048, 0.985888993415, 7.887111947319, 0.759667322403, -0.342427093133, 0.958390489255], ['round-cap-4', 1063, 207, 4, 1029, 1037, 0.975540921919, 7.804327375353, 0.676882750437, -0.425211665099, 0.948331047096], ['round-cap-8', 1063, 207, 8, 1007, 1023, 0.962370649106, 7.69896519285, 0.571520567934, -0.530573847601, 0.935528120713], ['round-cap-16', 1063, 207, 16, 968, 1000, 0.940733772342, 7.525870178739, 0.398425553823, -0.703668861712, 0.914494741655], ['reversed', 1063, 207, 106, 760, 972, 0.914393226717, 8.229539040452, 1.102094415536, 0.0, 1.0], ['hapax-merged', 1063, 170, 113, 740, 966, 0.908748824083, 8.178739416745, 1.051294791829, -0.050799623706, 0.993827160494], ['hapax-removed', 1025, 169, 110, 714, 934, 0.911219512195, 8.200975609756, 1.07353098484, -0.028563430695, 0.996529157884], ['dis-merged', 1063, 130, 115, 701, 931, 0.875823142051, 7.006585136406, -0.12085948851, -1.222953904045, 0.851394604481], ['cap-2-overflow', 1063, 208, 38, 523, 599, 0.563499529633, 4.507996237065, -2.619448387851, -3.721542803387, 0.547782350251], ['cap-5-overflow', 1063, 208, 100, 690, 890, 0.837253057385, 7.535277516463, 0.407832891547, -0.694261523989, 0.915637860082], ['cap-10-overflow', 1063, 208, 104, 769, 977, 0.919096895579, 8.271872060207, 1.144427435291, 0.042333019755, 1.005144032922]], [['N-half', 16.459078080903, 8.229539040452, 2.0], ['N-double', 4.114769520226, -4.114769520226, 0.5], ['A=V', 7776, 7.315145813735, -0.914393226717, 0.888888888889], ['A=V+Rc+V1', 8748, 8.229539040452, 0.0, 1.0], ['A=2A', 9720, 9.143932267168, 0.914393226717, 1.111111111111], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 108, 757, 973, 0.914473684211, 8.230263157895, 1.102818532979, 0.000724117443, 1.000087990037], ['remove-first-hapax', 1062, 206, 108, 755, 971, 0.914312617702, 8.228813559322, 1.101368934406, -0.00072548113, 0.999911844257]], [7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -1.311997266035, -0.952590696422, -1.159758860175, -0.956096876283, -0.996483527535, -1.102094415536, -1.013737455235, -1.299167651481, -0.950416740822, -1.231718602099, -1.048650791457, -1.12866960736, -1.225588678988, -0.955741795512, -0.962303644876, -0.971697809765, -0.930834300363, -0.925414112518, -0.921506668437, -0.923861281813, -1.606887659345, 0.840574634911, 0.884247381082, 0.859073654736, 0.883821332935, 0.87891381004, 0.866080662584, 0.87681722509, 0.842133606136, 0.884511546011, 0.850329575442, 0.8725747838, 0.86285141831, 0.851074443785, 0.883864480038, 0.883067126829, 0.881925609079, 0.886891076671, 0.887549702606, 0.888024509768, 0.887738392482, 0.804741474407, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -31.935194640344, -23.186915163904, -28.229574782193, -23.272258738315, -24.255306189698, -26.825970284635, -24.675282323566, -31.622910271657, -23.13399912739, -29.981139685646, -25.525104359516, -27.472834379159, -29.83193183839, -23.263615752672, -23.423337073787, -23.651999504728, -22.657344896654, -22.525412644735, -22.430301937937, -22.487615347362, -39.113092301968, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -75.099829964815, -76.0034885014, -55.185577848164, -57.144220994714, -71.865745482303, -85.475683623351, -64.436770343905, 67.265919691306, -46.916660055862, -65.149829964815, -65.149829964815, -270.589717634062, -293.800853558251, -299.95509807394, 0.749792195539, 0.746781504056, 0.816139899681, 0.809614348269, 0.760567095804, 0.715223281541, 0.78531798485, 1.224107805422, 0.843689199953, 0.782942305939, 0.782942305939, 0.098484521328, 0.021152690332, 0.000648782279], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.035747883349, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.058325493885, 0.094073377234], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.066792097836, 0.160865475071], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.056444026341, 0.217309501411], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.058325493885, 0.275634995296], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.022577610536, 0.298212605833], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.050799623706, 0.349012229539], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.020696142992, 0.369708372531], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.030103480715, 0.399811853246], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.005644402634, 0.40545625588], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.131702728128, 0.537158984008]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 11, 5, 0.6875, 7.128412745045, 0.000968120129, 1.000135829905, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.121969723319, -0.005474901597, 0.999231856312, 8.260744985673, 0.031205945222, 1.003791943275, 0.917860553964, 0.003467327247, 1.003791943275], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, 2, 0.777777777778, 7.127596063263, 0.000151438347, 1.000021247215, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117256636676, -0.01018798824, 0.998570597349, 8.240037950664, 0.010498910213, 1.001275759209, 0.915559772296, 0.001166545579, 1.001275759209], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 5, 4, 0.555555555556, 7.127596063263, 0.000151438347, 1.000021247215, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117256636676, -0.01018798824, 0.998570597349, 8.231499051233, 0.001960010782, 1.000238167748, 0.914611005693, 0.000217778976, 1.000238167748], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 5, 0.444444444444, 7.127596063263, 0.000151438347, 1.000021247215, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117256636676, -0.01018798824, 0.998570597349, 8.240037950664, 0.010498910213, 1.001275759209, 0.915559772296, 0.001166545579, 1.001275759209], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 3, 3, 0.5, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.225165562914, -0.004373477538, 0.999468563486, 0.913907284768, -0.000485941949, 0.999468563486], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 1, 0.857142857143, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.258522727273, 0.028983686821, 1.003521908904, 0.917613636364, 0.003220409647, 1.003521908904], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 0.75, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.235127478754, 0.005588438302, 1.000679070635, 0.915014164306, 0.000620937589, 1.000679070635], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117785598969, -0.009659025947, 0.998644812208, 8.251417769376, 0.021878728925, 1.002658560682, 0.916824196597, 0.002430969881, 1.002658560682], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 0, 1.0, 7.127747316486, 0.00030269157, 1.000042468456, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117563894973, -0.009880729943, 0.99861370653, 8.290598290598, 0.061059250147, 1.007419522509, 0.921177587844, 0.006784361127, 1.007419522509], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 21, 1, 0.954545454545, 7.128857367141, 0.001412742225, 1.000198211603, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.129669742183, 0.002225117267, 1.000312190046, 8.308357348703, 0.078818308252, 1.009577487617, 0.923150816523, 0.008757589806, 1.009577487617], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 12, 3, 0.8, 7.12832211318, 0.000877488264, 1.000123114007, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.120974321339, -0.006470303577, 0.999092198689, 8.24427480916, 0.014735768709, 1.001790594666, 0.916030534351, 0.001637307634, 1.001790594666], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 2, 10, 0.166666666667, 7.128007058734, 0.000562433818, 1.000078911005, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118584036956, -0.00886058796, 0.998756835244, 8.220742150333, -0.008796890119, 0.998931059191, 0.913415794481, -0.000977432235, 0.998931059191], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.217391304348, -0.012147736104, 0.998523886205, 0.913043478261, -0.001349748456, 0.998523886205], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 2, 6, 0.25, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117103515081, -0.010341109835, 0.99854911397, 8.223696682464, -0.005842357987, 0.999290074698, 0.913744075829, -0.000649150887, 0.999290074698], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 6, 7, 0.461538461538, 7.12812039595, 0.000675771034, 1.000094812527, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.119274698795, -0.008169926121, 0.998853736991, 8.211428571429, -0.018110469023, 0.997799333725, 0.912380952381, -0.002012274336, 0.997799333725], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 13, 1, 0.928571428571, 7.128224996935, 0.000780372019, 1.000109488331, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.120073884529, -0.007370740387, 0.998965864938, 8.296472831268, 0.066933790816, 1.008133358441, 0.921830314585, 0.007437087868, 1.008133358441], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 4, 0.333333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.225165562914, -0.004373477538, 0.999468563486, 0.913907284768, -0.000485941949, 0.999468563486], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, 6, 0.571428571429, 7.128224996935, 0.000780372019, 1.000109488331, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.120073884529, -0.007370740387, 0.998965864938, 8.227836034318, -0.001703006133, 0.999793061783, 0.914204003813, -0.000189222904, 0.999793061783], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 4, 0.428571428571, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.232954545455, 0.003415505003, 1.000415029929, 0.914772727273, 0.000379500556, 1.000415029929], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 1, 0.857142857143, 7.127231076857, -0.000213548059, 0.999970038623, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117123199541, -0.010321425375, 0.998551875754, 8.241477272727, 0.011938232276, 1.001450656254, 0.91571969697, 0.001326470253, 1.001450656254], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7, 1, 0.875, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117103515081, -0.010341109835, 0.99854911397, 8.249289099526, 0.019750059075, 1.002399898582, 0.916587677725, 0.002194451008, 1.002399898582], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 0.75, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.235127478754, 0.005588438302, 1.000679070635, 0.915014164306, 0.000620937589, 1.000679070635], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 0.75, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.235127478754, 0.005588438302, 1.000679070635, 0.915014164306, 0.000620937589, 1.000679070635], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 12, 2, 0.857142857143, 7.128224996935, 0.000780372019, 1.000109488331, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.120073884529, -0.007370740387, 0.998965864938, 8.270734032412, 0.04119499196, 1.005005747194, 0.918970448046, 0.004577221329, 1.005005747194], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 5, 0.285714285714, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 9, 11, 0.45, 7.128724701803, 0.001280076887, 1.000179598293, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.126800514539, -0.000644110377, 0.99990962955, 8.240651965484, 0.011112925033, 1.001350370291, 0.915627996165, 0.001234769448, 1.001350370291], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 0, 8, 0.0, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117103515081, -0.010341109835, 0.99854911397, 8.223696682464, -0.005842357987, 0.999290074698, 0.913744075829, -0.000649150887, 0.999290074698], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 8, 2, 0.8, 7.127747316486, 0.00030269157, 1.000042468456, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117563894973, -0.009880729943, 0.99861370653, 8.25641025641, 0.026871215959, 1.003265215199, 0.917378917379, 0.002985690662, 1.003265215199], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 10, 3, 0.769230769231, 7.12812039595, 0.000675771034, 1.000094812527, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.119274698795, -0.008169926121, 0.998853736991, 8.262857142857, 0.033318102406, 1.004048598863, 0.918095238095, 0.003702011378, 1.004048598863], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 12, 17, 0.413793103448, 7.129240306227, 0.001795681311, 1.000251939006, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.141710869809, 0.014266244893, 1.002001593228, 8.242746615087, 0.013207574635, 1.001604898473, 0.91586073501, 0.001467508293, 1.001604898473], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 3, 0.4, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 4, 0.333333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.225165562914, -0.004373477538, 0.999468563486, 0.913907284768, -0.000485941949, 0.999468563486], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 3, 0.4, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 1.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7, 2, 0.777777777778, 7.127596063263, 0.000151438347, 1.000021247215, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117256636676, -0.01018798824, 0.998570597349, 8.231499051233, 0.001960010782, 1.000238167748, 0.914611005693, 0.000217778976, 1.000238167748], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 4, 4, 0.5, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117103515081, -0.010341109835, 0.99854911397, 8.232227488152, 0.0026884477, 1.000326682659, 0.914691943128, 0.000298716411, 1.000326682659], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7, 5, 0.583333333333, 7.128007058734, 0.000562433818, 1.000078911005, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118584036956, -0.00886058796, 0.998756835244, 8.229305423406, -0.000233617045, 0.999971612378, 0.914367269267, -2.5957449e-05, 0.999971612378], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 5, 2, 0.714285714286, 7.127231076857, -0.000213548059, 0.999970038623, 8.245762711864, 0.016223671413, 1.001971394914, 0.916195856874, 0.001802630157, 1.001971394914, 7.117123199541, -0.010321425375, 0.998551875754, 8.25, 0.020460959548, 1.002486282579, 0.916666666667, 0.00227343995, 1.002486282579], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 1.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.245762711864, 0.016223671413, 1.001971394914, 0.916195856874, 0.001802630157, 1.001971394914, 7.117785598969, -0.009659025947, 0.998644812208, 8.251417769376, 0.021878728925, 1.002658560682, 0.916824196597, 0.002430969881, 1.002658560682], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 4, 0.333333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.21665089877, -0.012888141681, 0.99843391694, 0.912961210974, -0.001432015742, 0.99843391694], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 0, 7, 0.0, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 3, 4, 0.428571428571, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.232954545455, 0.003415505003, 1.000415029929, 0.914772727273, 0.000379500556, 1.000415029929], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 5, 1, 0.833333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.233680227058, 0.004141186606, 1.000503210032, 0.914853358562, 0.000460131845, 1.000503210032], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 3, 2, 0.6, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.234404536862, 0.00486549641, 1.000591223444, 0.914933837429, 0.000540610712, 1.000591223444], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 5, 0.444444444444, 7.127596063263, 0.000151438347, 1.000021247215, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117256636676, -0.01018798824, 0.998570597349, 8.222960151803, -0.006578888649, 0.999200576288, 0.913662239089, -0.000730987628, 0.999200576288], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 10, 2, 0.833333333333, 7.128007058734, 0.000562433818, 1.000078911005, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118584036956, -0.00886058796, 0.998756835244, 8.289248334919, 0.059709294468, 1.007255484684, 0.921027592769, 0.006634366052, 1.007255484684], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 16, 3, 0.842105263158, 7.12865317034, 0.001208545425, 1.000169562233, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.125474049226, -0.001970575689, 0.999723522834, 8.275862068966, 0.046323028514, 1.005628872806, 0.919540229885, 0.005147003168, 1.005628872806], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 2, 3, 0.4, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.217391304348, -0.012147736104, 0.998523886205, 0.913043478261, -0.001349748456, 0.998523886205], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 1, 0.666666666667, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 18, 17, 0.514285714286, 7.129499871151, 0.002055246235, 1.000288356675, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.154141406987, 0.026696782071, 1.003745631636, 8.255836575875, 0.026297535424, 1.003195505276, 0.917315175097, 0.00292194838, 1.003195505276], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 1, 0.8, 7.126730070289, -0.000714554627, 0.999899746029, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117785598969, -0.009659025947, 0.998644812208, 8.242911153119, 0.013372112668, 1.001624892063, 0.915879017013, 0.001485790296, 1.001624892063], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 2, 5, 0.285714285714, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 6, 5, 0.545454545455, 7.127883390799, 0.000438765883, 1.000061560055, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118010407565, -0.009434217351, 0.998676353469, 8.230038022814, 0.000498982362, 1.000060633088, 0.914448669202, 5.5442485e-05, 1.000060633088], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 1, 0.857142857143, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.232954545455, 0.003415505003, 1.000415029929, 0.914772727273, 0.000379500556, 1.000415029929], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 5, 3, 0.625, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117103515081, -0.010341109835, 0.99854911397, 8.232227488152, 0.0026884477, 1.000326682659, 0.914691943128, 0.000298716411, 1.000326682659], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.241477272727, 0.011938232276, 1.001450656254, 0.91571969697, 0.001326470253, 1.001450656254], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 4, 5, 0.444444444444, 7.127596063263, 0.000151438347, 1.000021247215, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117256636676, -0.01018798824, 0.998570597349, 8.222960151803, -0.006578888649, 0.999200576288, 0.913662239089, -0.000730987628, 0.999200576288], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 8, 6, 0.571428571429, 7.128224996935, 0.000780372019, 1.000109488331, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.120073884529, -0.007370740387, 0.998965864938, 8.236415633937, 0.006876593486, 1.000835598865, 0.91515729266, 0.000764065943, 1.000835598865], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 6, 8, 0.428571428571, 7.128224996935, 0.000780372019, 1.000109488331, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.120073884529, -0.007370740387, 0.998965864938, 8.2192564347, -0.010282605752, 0.998750524701, 0.913250714967, -0.00114251175, 0.998750524701], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 4, 0.333333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.225165562914, -0.004373477538, 0.999468563486, 0.913907284768, -0.000485941949, 0.999468563486], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 0, 5, 0.0, 7.126730070289, -0.000714554627, 0.999899746029, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117785598969, -0.009659025947, 0.998644812208, 8.225897920605, -0.003641119847, 0.999557554824, 0.913988657845, -0.000404568872, 0.999557554824], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 7, 19, 0.269230769231, 7.129089192184, 0.001644567268, 1.000230737291, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.136196183528, 0.008751558613, 1.00122786764, 8.227579556413, -0.001959484039, 0.999761896258, 0.914175506268, -0.000217720449, 0.999761896258], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 1.0, 7.127231076857, -0.000213548059, 0.999970038623, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117123199541, -0.010321425375, 0.998551875754, 8.267045454545, 0.037506414094, 1.004557535229, 0.918560606061, 0.004167379344, 1.004557535229], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.198863636364, -0.030675404088, 0.996272524629, 0.910984848485, -0.003408378232, 0.996272524629], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 18, 6, 0.75, 7.128978219586, 0.00153359467, 1.000215167532, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.132808162422, 0.005363537506, 1.000752519001, 8.246390760346, 0.016851719895, 1.002047711277, 0.916265640038, 0.001872413322, 1.002047711277], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 6, 4, 0.6, 7.127747316486, 0.00030269157, 1.000042468456, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117563894973, -0.009880729943, 0.99861370653, 8.222222222222, -0.007316818229, 0.99911090789, 0.913580246914, -0.000812979803, 0.99911090789], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 2, 4, 0.333333333333, 7.127003605181, -0.000441019735, 0.999938123723, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117339793097, -0.010104831819, 0.998582264423, 8.225165562914, -0.004373477538, 0.999468563486, 0.913907284768, -0.000485941949, 0.999468563486], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 28, 3, 0.903225806452, 7.129332450024, 0.001887825108, 1.000264867033, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.145656044028, 0.018211419112, 1.002555111975, 8.302325581395, 0.072786540944, 1.008844546528, 0.922480620155, 0.008087393438, 1.008844546528], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 3, 1, 0.75, 7.126386823606, -0.00105780131, 0.999851587579, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 1.0, 7.127003605181, -0.000441019735, 0.999938123723, 8.237288135593, 0.007749095142, 1.000941619586, 0.915254237288, 0.000861010571, 1.000941619586, 7.117339793097, -0.010104831819, 0.998582264423, 8.259224219489, 0.029685179038, 1.00360714967, 0.917691579943, 0.003298353226, 1.00360714967], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 0, 3, 0.0, 7.125925218149, -0.001519406767, 0.99978682307, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.119570541639, -0.007874083276, 0.998895244552, 8.227358490566, -0.002180549886, 0.999735033776, 0.914150943396, -0.000242283321, 0.999735033776], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 2, 2, 0.5, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 4, 3, 0.571428571429, 7.127231076857, -0.000213548059, 0.999970038623, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117123199541, -0.010321425375, 0.998551875754, 8.224431818182, -0.00510722227, 0.999379403604, 0.913825757576, -0.000567469141, 0.999379403604], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 0, 9, 0.0, 7.127596063263, 0.000151438347, 1.000021247215, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.117256636676, -0.01018798824, 0.998570597349, 8.214421252372, -0.01511778808, 0.998162984828, 0.912713472486, -0.001679754231, 0.998162984828], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 0, 4, 0.0, 7.126386823606, -0.00105780131, 0.999851587579, 8.228813559322, -0.00072548113, 0.999911844257, 0.914312617702, -8.0609014e-05, 0.999911844257, 7.118506160317, -0.008938464599, 0.998745908938, 8.226628895184, -0.002910145267, 0.999646378096, 0.914069877243, -0.000323349474, 0.999646378096]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.003955988402, -0.002180549886, -0.030675404088, 0.078818308252], [0.000719795444, -0.00072548113, -0.00072548113, 0.016223671413]])
        self.assertEqual(self.bands, [[], ['bool', 'c', 'max_saturation_pct', 'pose', 'self', 'taus', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Sequence', 'TORQUE_COLUMNS', '_runs', 'args', 'bad', 'beside_script', 'breach', 'burst', 'burst_rows', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'current', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'lengths', 'list', 'missed', 'missing', 'missing_events', 'outcome', 'part', 'payload', 'positive', 'previous', 'print', 'raw', 'reader', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'times', 'torque_cap', 'triage_seed', 'tuple', 'unsorted', 'v', 'value', 'warn_only'], ['Path', '_parse_finite', 'cubes', 'deltas', 'detail', 'len', 'lines', 'missed_pick', 'name', 'ok', 'result', 'results', 'results_dir', 'seed'], ['DataError', 'Optional', 'SeedTriage', 'Thresholds', '_write_fixture', 'add_argument', 'anomalies', 'append', 'check', 'd', 'default', 'directory', 'float', 'get', 'i', 'int', 'main', 'max', 'parser', 'path', 'r', 'range', 'row', 'sum', 'thresholds', 'triage', 'type'], []])
        self.assertEqual(self.band_counts, [0, 7, 81, 14, 27, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 0.514285714286, 0.026297535424, -0.00072548113], ['triage', 31, 5.099729571144, 0.903225806452, 0.072786540944, 0.007749095142], ['int', 29, 5.195944886404, 0.413793103448, 0.013207574635, 0.007749095142], ['str', 26, 5.35348616339, 0.269230769231, -0.001959484039, -0.00072548113], ['thresholds', 24, 5.46896338081, 0.75, 0.016851719895, 0.007749095142], ['anomalies', 22, 5.594494262894, 0.954545454545, 0.078818308252, -0.00072548113], ['float', 20, 5.731997786644, 0.45, 0.011112925033, -0.00072548113], ['path', 19, 5.805998368088, 0.842105263158, 0.046323028514, 0.007749095142], ['DataError', 16, 6.053925881531, 0.6875, 0.031205945222, -0.00072548113], ['append', 15, 6.147035285923, 0.8, 0.014735768709, -0.00072548113]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['TORQUE_COLUMNS', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['_runs', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113], ['bad', 3, 8.46896338081, 0.666666666667, -0.002180549886, -0.00072548113], ['beside_script', 3, 8.46896338081, 0.0, -0.002180549886, -0.00072548113]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-repair" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

