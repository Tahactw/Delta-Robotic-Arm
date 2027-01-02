"""Identifier-adaptive-huffman parity for log_triage.py (Issue #6801, static, no sim).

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
Primary online adaptive Huffman, deterministic rebuild before
every token: counts c_i occurrences strictly before current token;
leaves every seen identifier weight c_i plus one NYT leaf weight
1.0 while any distinct identifier remains unseen (omit NYT once
all V seen; N==0 no tree). Huffman heap key (weight,height,
min-identifier with NYT sorting after every identifier,
creation-seq: symbol index for leaves, V for NYT, increasing for
internal nodes); pop a then b, a left branch 0, b right branch 1,
parent weight a+b, height max+1, min-identifier min(a,b).
Single-leaf tree empty path. Seen x_t emits current path; unseen
emits NYT path plus fixed-width index of x_t in distinct
identifiers sorted ascending, width ceil(log2 V) bits (0 if
V<=1), zero-padded binary. Then increment c for x_t.
B_ah total emitted bits, bits/token B_ah/N.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_ah,B_ah/N,
redundancy B_ah/N-H_bits,ratio,efficiency H_bits/(B_ah/N),excess
B_ah-N*H_bits,new-symbol count,repeat count,bits split
[new-NYT-path bits,share,new-fixed-index bits,share,repeat-path
bits,share],mean emitted bits new tokens,mean repeat tokens,
emitted-length distribution [length,count,share],emitted length
stats [mean,median type-7,pop std,min,max],top10,bottom10,
first10,last10,prefix,decode,final-tree profile,comparisons].
top10/bottom10 rows [id,f_i,p_i,first-emission position,
first-emission bits,total attributed emitted bits,share,final
count,final-tree path,final-tree depth] top f desc id asc,
bottom f asc id asc. first10/last10 rows [position 1-based,
token,seen-before flag,count-before,emitted codeword,emitted
length,cumulative bits].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,sum first-k emitted lengths,per token,successive
diff/ratio of sum,of per-token] (first 0.0).
decode [ok,consumed]: decoder simulates same counts/rebuild rule
consuming emitted bitstring token by token (NYT then fixed index
for unseen), decoded sequence equals original, consumed == B_ah,
no trailing bits, pinned True.
final-tree profile [f-weighted mean leaf depth,unweighted mean,
min,max,median type-7,pop std,Kraft sum,depth distribution
[depth,type count,type share,token count,token share],mean
absolute depth vs static-Huffman length difference,max absolute
difference,Pearson correlation depth vs static length (0.0 if
undefined)] final tree counts=f_i, NYT omitted, static lengths
heap (weight,height,min-identifier,creation-seq), V==1 length 1.
comparisons [[label,total,B_ah-total,B_ah/total,total-B_ah]] vs
Elias delta/gamma/omega totals (frequency-desc/id-asc 1-based
ranks), package-merge L=10 total, Golomb m* total (m 1..64,
0-based ranks), static Huffman total, Shannon-length sum
f_i*ceil(-log2 p_i) (0 if p_i==1), fixed N*ceil(log2 V) (0 if
V<=1), 8N, arithmetic L_ideal=N*H_bits, terminated +2, tANS
(L=4096), rANS (M=4096), DMC (alpha0=0.5,T=4,beta=0.5), Re-Pair
grammar, CTW (D=2 KT alpha=0.5), PPM (K=2 PPM-C), BWT-MTF, LZ78
as previously pinned.
variants rows [label,N',V',B_ah',B_ah'/N',delta vs primary
B_ah/N,ratio,decode ok]: NYT weight 0.5/2.0/4.0; NYT retained
after all seen; fixed index first-occurrence order; fixed width
ceil(log2(V+1)); update-before-coding (counts include current
token, non-causal comparator, decode False not applicable);
initial counts alpha=0.5 every distinct identifier plus NYT
weight 1.0 while unseen, no fixed index, first emission ordinary
path; reversed; hapax-merged; hapax-removed; dis-merged
(f_i<2 merged); cap k=2,5,10 overflow symbol.
N/V rows: B_ah denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [Elias delta bits/token,gamma bits/token,omega
bits/token,package-merge L=10 bits/token,Golomb bits/token,m*,
tANS bits/token,E,rANS bits/token,E,DMC bits/token,states,
Re-Pair B_rep/N,G/N,CTW D=2 bits/token,PPM K=2 PPM-C
bits/token,escapes/token,BWT-MTF bits/token,R/M,LZ78
bits/token,normalized complexity,Huffman L_huff,redundancy
L_huff-H_bits,Shannon expected sum p_i*ceil(-log2 p_i),fixed
bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive arithmetic
bits/token alpha=0.5 (known alphabet V, counts start alpha,
update after token),simple-good-turing H_sgt,H_full,
stupid-backoff H_sb K0=5 alpha0=0.4,Katz H_katz K0=5 d0=0.75,
Jelinek-Mercer lambda0=0.1,Kneser-Ney D=0.75,modified H_mkn,
Witten-Bell H_wb,H_full_wb,Perks a0=1/V,Laplace a0=1,Jeffreys
a0=1/2,Wolpert-Wolf beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va,NSB alpha grid
10^(-3+0.25j) j=0..16,Miller-Madow,Panzeri-Treves,Grassberger,
Hausser-Strimmer,Chao-Shen,jackknife entropy,Renyi-2,Basharin
sd_b,Var_b,Simpson S2,Gini-Simpson,Berger-Parker,richness Chao1,
Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge S_cb(10),Chao-Lee,Efron-Thisted/Good-Toulmin
S_10(1.0),Margalef,Menhinick,TTR] (formulas as previously
defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_ah/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_ah/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,adaptive-Huffman bits share
(sum attributed emitted bits over f_i==k / B_ah),cum,mean emitted
bits/token in class,mean first-emission position in class]
cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,first-emission position,first-emission bits,total
attributed emitted bits,share B_ah,loo H_bits,delta,ratio,
B_ah/N',delta,ratio,B' loo,lot H_bits,delta,ratio,B_ah/N',
delta,ratio,B' lot] loo=remove first occurrence adaptive coding
rerun, lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_ah/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
first-emission position,first-emission bits,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-adaptive-huffman anchors in repo Markdown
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
    pm_B=B_pm; pm_bpt=bpt0
    def gamma_cw(nn):
        fl=nn.bit_length()-1
        return "0"*fl+format(nn,f"0{fl+1}b")
    def delta_cw(nn):
        fl=nn.bit_length()-1
        return gamma_cw(fl+1)+(format(nn-(1<<fl),f"0{fl}b") if fl else "")
    def omega_cw(nn):
        if nn==1: return "0"
        groups=[]
        while nn>1:
            b=format(nn,"b"); groups.append(b); nn=len(b)-1
        return "".join(reversed(groups))+"0"
    def fib_cw(nn):
        fibs=[1,2]
        while fibs[-1]<=nn: fibs.append(fibs[-1]+fibs[-2])
        bits=[]; rem=nn
        for f in reversed(fibs[:-1]):
            if f<=rem: bits.append("1"); rem-=f
            else: bits.append("0")
        # bits high-to-low; reversed (F2 first) + terminating 1
        return "".join(reversed(bits))+"1"
    def unary_cw(nn): return "0"*(nn-1)+"1"
    CW={"delta":delta_cw,"gamma":gamma_cw,"omega":omega_cw,
        "fib":fib_cw,"unary":unary_cw}
    def decode_bits(bits,kind,rank2id):
        pos=0; out=[]
        while pos<len(bits):
            if kind=="gamma":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                val=(1<<z)+(int(bits[pos:pos+z],2) if z else 0); pos+=z
            elif kind=="delta":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                fl=(1<<z)+(int(bits[pos:pos+z],2) if z else 0)-1; pos+=z
                if pos+fl>len(bits): return out,pos,False
                val=(1<<fl)+(int(bits[pos:pos+fl],2) if fl else 0); pos+=fl
            else:  # omega
                val=1
                while True:
                    if pos>=len(bits): return out,pos,False
                    if bits[pos]=="0": pos+=1; break
                    take=val+1
                    if pos+take>len(bits): return out,pos,False
                    val=int(bits[pos:pos+take],2); pos+=take
            if val not in rank2id: return out,pos,False
            out.append(rank2id[val])
        return out,pos,True
    def elias_full(tokens,order="primary",shift=0):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        if order=="id-asc": ids=sorted(fr)
        elif order=="freq-asc": ids=sorted(fr,key=lambda a:(fr[a],a))
        elif order=="first-occ":
            seen=[]
            for t in tokens:
                if t not in seen: seen.append(t)
            ids=seen
        else: ids=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i+1+shift for i,a in enumerate(ids)}
        totals={}; cws={}
        for kind,fn in CW.items():
            cw={a:fn(rank[a]) for a in fr}; cws[kind]=cw
            totals[kind]=sum(fr[a]*len(cw[a]) for a in fr)
        dec={}
        for kind in ("delta","gamma","omega"):
            bits="".join(cws[kind][t] for t in tokens)
            rank2id={rank[a]:a for a in fr}
            out,pos,ok=decode_bits(bits,kind,rank2id)
            dec[kind]=[bool(ok and out==tokens and pos==len(bits)==totals[kind]),pos]
        return dict(N=N,V=V,fr=fr,rank=rank,totals=totals,cws=cws,
                    B=totals["delta"],bpt=div(totals["delta"],N),
                    dec=dec,
                    bpts={k:div(v,N) for k,v in totals.items()})
    prim_e=elias_full(seq)
    B_elias=prim_e["B"]; bpt_e=prim_e["bpt"]
    rankmap=prim_e["rank"]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    lenmap={a:len(prim_e["cws"]["delta"][a]) for a in freq}
    cwmap=prim_e["cws"]["delta"]
    dist_rows=[]
    for l in sorted(set(lenmap.values())):
        ids=[a for a in freq if lenmap[a]==l]
        toks=sum(freq[a] for a in ids)
        dist_rows.append([l,len(ids),r(div(len(ids),n)),toks,
                          r(div(toks,total))])
    def stats_u2(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),
                min(vals),max(vals)]
    def stats_w2():
        if total==0: return [0.0,0.0,0.0,0,0]
        m=bpt_e
        var=sum(freq[a]*(lenmap[a]-m)**2 for a in freq)/total
        cum=0; med=0
        for l in sorted(set(lenmap.values())):
            cum+=sum(freq[a] for a in freq if lenmap[a]==l)
            if cum>=total/2:
                med=l; break
        return [r(m),r(float(med)),r(math.sqrt(var)),
                min(lenmap.values()),max(lenmap.values())]
    # unary-prefix vs suffix shares gamma/delta (token-weighted)
    g_pre=g_suf=d_pre=d_suf=0
    for a in freq:
        fl=rankmap[a].bit_length()-1
        g_pre+=freq[a]*(fl+1); g_suf+=freq[a]*fl
        d_pre+=freq[a]*len(gamma_cw(fl+1)); d_suf+=freq[a]*fl
    prefix_share=[g_pre,r(div(g_pre,prim_e["totals"]["gamma"])),
                  g_suf,r(div(g_suf,prim_e["totals"]["gamma"])),
                  d_pre,r(div(d_pre,B_elias)),
                  d_suf,r(div(d_suf,B_elias))]
    def sym_row_e(a):
        row=[a,freq[a],r(div(freq[a],total)),rankmap[a]]
        for kind in ("gamma","delta","omega","fib","unary"):
            cw=prim_e["cws"][kind][a]; row+=[cw,len(cw)]
        row+=[freq[a]*lenmap[a],r(div(freq[a]*lenmap[a],B_elias))]
        return row
    top10=[sym_row_e(a) for a in ranked_ids[:10]]
    bot10=[sym_row_e(a) for a in bottom_ids[:10]]
    def occ_row_e(i):
        t=seq[i]
        return [i+1,t,freq[t],rankmap[t],cwmap[t],lenmap[t]]
    first10=[occ_row_e(i) for i in range(min(10,total))]
    last10=[occ_row_e(i) for i in range(max(0,total-10),total)]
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
    bands_r=[]
    for lo,hi in [(1,1),(2,3),(4,7),(8,15),(16,31),(32,63),
                  (64,127),(128,None)]:
        ids=[a for a in freq if rankmap[a]>=lo
             and (hi is None or rankmap[a]<=hi)]
        toks=sum(freq[a] for a in ids)
        bits=sum(freq[a]*lenmap[a] for a in ids)
        bands_r.append([lo,hi,len(ids),r(div(len(ids),n)),toks,
                        r(div(toks,total)),bits,r(div(bits,B_elias)),
                        r(div(toks,len(ids)))])
    smallest_rank=[]
    for l in sorted(set(lenmap.values())):
        smallest_rank.append([l,min(rankmap[a] for a in freq
                                    if lenmap[a]==l)])
    mean_rank_tok=div(sum(freq[a]*rankmap[a] for a in freq),total)
    mean_rank_typ=div(sum(rankmap.values()),n)
    geom=[r(mean_rank_tok),r(mean_rank_typ),
          r(div(1,mean_rank_tok))]
    kinds=["delta","gamma","omega","fib","unary"]
    pairwise=[]
    for i in range(len(kinds)):
        for j in range(i+1,len(kinds)):
            a,b=kinds[i],kinds[j]
            pairwise.append([a,b,
                r(prim_e["bpts"][a]-prim_e["bpts"][b]),
                r(div(prim_e["totals"][a],prim_e["totals"][b]))])
    best=min(kinds,key=lambda k:prim_e["totals"][k])
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_elias-tot),r(div(B_elias,tot)),
                  r(tot-B_elias)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_elias,r(bpt_e),
          prim_e["totals"]["gamma"],r(prim_e["bpts"]["gamma"]),
          prim_e["totals"]["omega"],r(prim_e["bpts"]["omega"]),
          prim_e["totals"]["fib"],r(prim_e["bpts"]["fib"]),
          prim_e["totals"]["unary"],r(prim_e["bpts"]["unary"]),
          r(bpt_e-Hbits),r(div(bpt_e,Hbits)),r(div(Hbits,bpt_e)),
          pairwise,best,dist_rows,
          stats_u2(list(lenmap.values())),stats_w2(),prefix_share,
          top10,bot10,first10,last10,prefix,
          [prim_e["dec"]["delta"],prim_e["dec"]["gamma"],
           prim_e["dec"]["omega"]],
          bands_r,smallest_rank,geom,comparisons]
    def variant_row_e(label,tokens,**kw):
        vm=elias_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpts"]["gamma"]),r(vm["bpts"]["omega"]),
                vm["dec"]["delta"][0],vm["dec"]["gamma"][0],
                vm["dec"]["omega"][0],
                r(vm["bpt"]-bpt_e),r(div(vm["bpt"],bpt_e))]
    variants=[
        variant_row_e("rank-id-asc",seq,order="id-asc"),
        variant_row_e("rank-freq-asc-id-asc",seq,order="freq-asc"),
        variant_row_e("zero-based-r-plus-1",seq,shift=0),
        variant_row_e("zero-based-r-plus-2",seq,shift=1),
        variant_row_e("first-occurrence",seq,order="first-occ"),
        variant_row_e("reversed",list(reversed(seq))),
        variant_row_e("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_e("hapax-removed",
            [t for t in seq if freq[t]>=2]),
        variant_row_e("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_e(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_elias,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_e),r(div(val,bpt_e))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_e("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_e("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_elias; bpt0=bpt_e
    # ---- identifier-adaptive-huffman primary (overrides elias) ----
    import bisect as _bisect
    def _ah_tree(counts, seen_list, V, nyt_present, nyt_weight,
                 init_alpha=None):
        # leaves: seen symbols (or all symbols if init_alpha) with
        # weight count (+init_alpha), plus NYT leaf index V.
        # heap key (weight,height,min-index NYT last,creation-seq);
        # creation-seq = symbol index for leaves, V for NYT, then
        # increasing for internal nodes (leaves before internal).
        heap=[]
        if init_alpha is not None:
            for i in range(V):
                heap.append((counts[i]+init_alpha,0,i,i,i,None,None))
        else:
            for i in seen_list:
                heap.append((float(counts[i]),0,i,i,i,None,None))
        if nyt_present:
            heap.append((float(nyt_weight),0,V,V,V,None,None))
        if not heap:
            return {}
        if len(heap)==1:
            return {heap[0][4]:""}
        heapq.heapify(heap); seqn=V+1
        while len(heap)>1:
            a=heapq.heappop(heap); b=heapq.heappop(heap)
            node=(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),seqn,-1,a,b)
            seqn+=1; heapq.heappush(heap,node)
        paths={}; stack=[(heap[0],"")]
        while stack:
            node,p=stack.pop()
            if node[4]>=0:
                paths[node[4]]=p
            else:
                stack.append((node[6],p+"1"))
                stack.append((node[5],p+"0"))
        return paths
    def ah_full(tokens, nyt_weight=1.0, retain_nyt=False,
                index_order="id-asc", width_plus1=False,
                update_before=False, init_alpha=None):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens)); V=len(alpha)
        idx={a:i for i,a in enumerate(alpha)}
        if index_order=="first-occ":
            order=[]
            for t in tokens:
                if t not in order: order.append(t)
        else:
            order=list(alpha)
        pos_in_order={a:i for i,a in enumerate(order)}
        if width_plus1:
            width=clog2(V+1)
        else:
            width=clog2(V)
        counts=[0]*V; seen_list=[]; records=[]; bits_parts=[]
        B=0; nyt_bits=0; fixed_bits=0; repeat_bits=0
        new_count=0; repeat_count=0
        first_pos={}; first_bits={}; attr={}
        for pos,tok in enumerate(tokens,1):
            x=idx[tok]; count_before=counts[x]
            is_new=(count_before==0)
            if update_before:
                counts[x]+=1
                if is_new: _bisect.insort(seen_list,x)
                nyt_present=(len(seen_list)<V)
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                kind="repeat"
            elif init_alpha is not None:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight,init_alpha=init_alpha)
                code=paths.get(x,"")
                kind="new" if is_new else "repeat"
            elif is_new:
                nyt_present=True
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                nyt_path=paths.get(V,"")
                fixed=(format(pos_in_order[tok],f"0{width}b")
                       if width>0 else "")
                code=nyt_path+fixed
                nyt_bits+=len(nyt_path); fixed_bits+=width
                kind="new"
            else:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                repeat_bits+=len(code)
                kind="repeat"
            if init_alpha is not None or update_before:
                # split not pinned for these variants; attribute all
                # to repeat bucket for internal consistency
                repeat_bits+=len(code)
            if is_new:
                new_count+=1; first_pos[tok]=pos
                first_bits[tok]=len(code)
            else:
                repeat_count+=1
            B+=len(code); bits_parts.append(code)
            attr[tok]=attr.get(tok,0)+len(code)
            records.append([pos,tok,bool(not is_new),count_before,
                            code,len(code),B])
            if not update_before:
                if is_new: _bisect.insort(seen_list,x)
                counts[x]+=1
        bitstring="".join(bits_parts)
        # decode simulation (not applicable update-before: non-causal)
        if update_before:
            dec=[False,0]
        elif N==0:
            dec=[True,0]
        else:
            dcounts=[0]*V; dseen=[]; dpos=0; dout=[]; ok=True
            for _ in range(N):
                if init_alpha is not None:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight,init_alpha=init_alpha)
                else:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight)
                rev={p:s for s,p in paths.items()}
                cur=""
                while cur not in rev:
                    if dpos>=len(bitstring):
                        ok=False; break
                    cur+=bitstring[dpos]; dpos+=1
                    if len(cur)>64:
                        ok=False; break
                if not ok:
                    break
                sym=rev[cur]
                if sym==V:
                    if width>0:
                        if dpos+width>len(bitstring):
                            ok=False; break
                        ix=int(bitstring[dpos:dpos+width],2)
                        dpos+=width
                    else:
                        ix=0
                    if ix>=len(order):
                        ok=False; break
                    tok=order[ix]
                else:
                    tok=alpha[sym]
                dout.append(tok)
                xi=idx[tok]
                if dcounts[xi]==0: _bisect.insort(dseen,xi)
                dcounts[xi]+=1
            dec=[bool(ok and dout==tokens and dpos==len(bitstring)==B),
                 dpos]
        return dict(N=N,V=V,alpha=alpha,B=B,bpt=div(B,N),
                    records=records,bitstring=bitstring,dec=dec,
                    new_count=new_count,repeat_count=repeat_count,
                    nyt_bits=nyt_bits,fixed_bits=fixed_bits,
                    repeat_bits=repeat_bits,first_pos=first_pos,
                    first_bits=first_bits,attr=attr,width=width)
    def ah_total_fast(tokens):
        # primary-rule total only: depth of target leaf (NYT if new)
        # tracked through merges; exact same heap key as ah_full.
        alpha=sorted(set(tokens)); idx={a:i for i,a in enumerate(alpha)}
        V=len(alpha); width=clog2(V)
        counts=[0]*V; seen_list=[]; B=0
        hp=heapq.heappop; hpush=heapq.heappush; heapify=heapq.heapify
        for tok in tokens:
            x=idx[tok]; is_new=(counts[x]==0)
            target=V if is_new else x
            heap=[(counts[i],0,i,i,1 if i==target else 0,0)
                  for i in seen_list]
            if len(seen_list)<V:
                heap.append((1,0,V,V,1 if target==V else 0,0))
            if len(heap)<=1:
                d=0
            else:
                heapify(heap); seqn=V+1
                while len(heap)>1:
                    a=hp(heap); b=hp(heap)
                    cont=a[4] or b[4]
                    dep=((a[5] if a[4] else b[5])+1) if cont else 0
                    hpush(heap,(a[0]+b[0],max(a[1],b[1])+1,
                                a[2] if a[2]<b[2] else b[2],
                                seqn,cont,dep))
                    seqn+=1
                d=heap[0][5]
            B+=d+(width if is_new else 0)
            if is_new: _bisect.insort(seen_list,x)
            counts[x]+=1
        return B
    prim_ah=ah_full(seq)
    B_ah=prim_ah["B"]; bpt_ah=prim_ah["bpt"]
    attr_bits={a:prim_ah["attr"].get(a,0) for a in freq}
    first_pos_map={a:prim_ah["first_pos"].get(a,0) for a in freq}
    first_bits_map={a:prim_ah["first_bits"].get(a,0) for a in freq}
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    # final tree (all seen, NYT omitted)
    _alpha_sorted=sorted(freq); _aidx={a:i for i,a in enumerate(_alpha_sorted)}
    _fcounts=[freq[a] for a in _alpha_sorted]
    _fpaths=_ah_tree(_fcounts,list(range(n)),n,False,1.0) if n else {}
    final_path={a:_fpaths.get(_aidx[a],"") for a in freq}
    final_depth={a:len(final_path[a]) for a in freq}
    def sym_row_ah(a):
        return [a,freq[a],r(div(freq[a],total)),first_pos_map[a],
                first_bits_map[a],attr_bits[a],
                r(div(attr_bits[a],B_ah)),freq[a],
                final_path[a],final_depth[a]]
    top10=[sym_row_ah(a) for a in ranked_ids[:10]]
    bot10=[sym_row_ah(a) for a in bottom_ids[:10]]
    first10=prim_ah["records"][:10]
    last10=prim_ah["records"][-10:] if total else []
    lengths_tok=[rec[5] for rec in prim_ah["records"]]
    dist_c=collections.Counter(lengths_tok)
    length_dist=[[l,dist_c[l],r(div(dist_c[l],total))]
                 for l in sorted(dist_c)]
    emitted_stats=[r(mean(lengths_tok)),r(q(lengths_tok,0.5)),
                   r(pstd(lengths_tok)),
                   min(lengths_tok) if lengths_tok else 0,
                   max(lengths_tok) if lengths_tok else 0]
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
    # final-tree profile
    depths=[final_depth[a] for a in freq]
    wmean=div(sum(freq[a]*final_depth[a] for a in freq),total)
    kraft=sum(2.0**(-final_depth[a]) for a in freq) if freq else 0.0
    depth_dist=[]
    for d in sorted(set(depths)):
        ids=[a for a in freq if final_depth[a]==d]
        toks=sum(freq[a] for a in ids)
        depth_dist.append([d,len(ids),r(div(len(ids),n)),toks,
                           r(div(toks,total))])
    diffs=[abs(final_depth[a]-lengths[a]) for a in freq]
    if freq and pstd(depths)>0 and pstd([lengths[a] for a in freq])>0:
        md=mean(depths); ml=mean([lengths[a] for a in freq])
        corr=div(sum((final_depth[a]-md)*(lengths[a]-ml)
                     for a in freq)/len(freq),
                 pstd(depths)*pstd([lengths[a] for a in freq]))
    else:
        corr=0.0
    final_profile=[r(wmean),r(mean(depths)),
                   min(depths) if depths else 0,
                   max(depths) if depths else 0,
                   r(q(depths,0.5)),r(pstd(depths)),r(kraft),
                   depth_dist,r(mean(diffs)),
                   max(diffs) if diffs else 0,r(corr)]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("elias-delta",float(prim_e["totals"]["delta"])),
                 ("elias-gamma",float(prim_e["totals"]["gamma"])),
                 ("elias-omega",float(prim_e["totals"]["omega"])),
                 ("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_ah-tot),r(div(B_ah,tot)),
                  r(tot-B_ah)] for lab,tot in comp_totals]
    split=[prim_ah["nyt_bits"],r(div(prim_ah["nyt_bits"],B_ah)),
           prim_ah["fixed_bits"],r(div(prim_ah["fixed_bits"],B_ah)),
           prim_ah["repeat_bits"],r(div(prim_ah["repeat_bits"],B_ah))]
    new_bits_total=prim_ah["nyt_bits"]+prim_ah["fixed_bits"]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_ah,r(bpt_ah),r(bpt_ah-Hbits),r(div(bpt_ah,Hbits)),
          r(div(Hbits,bpt_ah)),r(B_ah-total*Hbits),
          prim_ah["new_count"],prim_ah["repeat_count"],split,
          r(div(new_bits_total,prim_ah["new_count"])),
          r(div(prim_ah["repeat_bits"],prim_ah["repeat_count"])),
          length_dist,emitted_stats,top10,bot10,first10,last10,
          prefix,prim_ah["dec"],final_profile,comparisons]
    def variant_row_ah(label,tokens,**kw):
        vm=ah_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpt"]-bpt_ah),r(div(vm["bpt"],bpt_ah)),
                vm["dec"][0]]
    variants=[
        variant_row_ah("nyt-weight-0.5",seq,nyt_weight=0.5),
        variant_row_ah("nyt-weight-2",seq,nyt_weight=2.0),
        variant_row_ah("nyt-weight-4",seq,nyt_weight=4.0),
        variant_row_ah("nyt-retained",seq,retain_nyt=True),
        variant_row_ah("index-first-occurrence",seq,
                       index_order="first-occ"),
        variant_row_ah("width-ceil-log2-V-plus-1",seq,
                       width_plus1=True),
        variant_row_ah("update-before-coding-noncausal",seq,
                       update_before=True),
        variant_row_ah("init-alpha-0.5",seq,init_alpha=0.5),
        variant_row_ah("reversed",list(reversed(seq))),
        variant_row_ah("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_ah("hapax-removed",
                       [t for t in seq if freq[t]>=2]),
        variant_row_ah("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_ah(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ah,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_ah),r(div(val,bpt_ah))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_ah("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_ah("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_ah; bpt0=bpt_ah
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
    comparators=([r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        db=sum(attr_bits[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(first_pos_map[x] for x in vs),v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(attr_bits[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(first_pos_map[x] for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        Bx=ah_total_fast(tokens)
        return Hb,div(Bx,len(tokens)),Bx
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        tot=attr_bits[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,L1=seq_quantities(loo_tokens)
        Hb2,bpt2,L2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       first_pos_map[v],first_bits_map[v],tot,r(div(tot,B_pm)),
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
    top_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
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


class TestLogTriageIdentAdaptiveHuffman(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 9051, 8.514581373471, 1.387136748555, 1.194619084616, 0.837086911533, 1474.526363714373, 207, 856, [1490, 0.164622693625, 1656, 0.182963208485, 5905, 0.65241409789], 15.19806763285, 6.898364485981, [[2, 7, 0.006585136406], [3, 19, 0.017873941675], [4, 23, 0.021636876764], [5, 102, 0.095954844779], [6, 166, 0.156161806209], [7, 212, 0.199435559737], [8, 217, 0.204139228598], [9, 88, 0.082784571966], [10, 29, 0.027281279398], [11, 7, 0.006585136406], [12, 8, 0.007525870179], [13, 18, 0.016933207902], [14, 19, 0.017873941675], [15, 41, 0.038570084666], [16, 39, 0.036688617121], [17, 56, 0.052681091251], [18, 12, 0.011288805268]], [8.514581373471, 8.0, 3.677692534572, 2, 18], [['r', 35, 0.032925682032, 423, 16, 210, 0.023201856148, 35, '10110', 5], ['triage', 31, 0.029162746943, 180, 15, 166, 0.01834051486, 31, '01100', 5], ['int', 29, 0.027281279398, 16, 12, 107, 0.011821898133, 29, '01010', 5], ['str', 26, 0.024459078081, 56, 13, 163, 0.018009059772, 26, '00010', 5], ['thresholds', 24, 0.022577610536, 264, 15, 152, 0.01679372445, 24, '111010', 6], ['anomalies', 22, 0.020696142992, 54, 13, 144, 0.015909844216, 22, '111001', 6], ['float', 20, 0.018814675447, 33, 12, 112, 0.012374323279, 20, '110010', 6], ['path', 19, 0.017873941675, 125, 14, 107, 0.011821898133, 19, '110000', 6], ['DataError', 16, 0.015051740357, 11, 11, 92, 0.010164622694, 16, '011011', 6], ['append', 15, 0.014111006585, 168, 15, 104, 0.011490443045, 15, '010111', 6]], [['ArgumentParser', 1, 0.000940733772, 910, 17, 17, 0.001878245498, 1, '1010001100', 10], ['DictReader', 1, 0.000940733772, 276, 15, 15, 0.001657275439, 1, '1010001101', 10], ['Error', 1, 0.000940733772, 300, 16, 16, 0.001767760468, 1, '1010001110', 10], ['Exception', 1, 0.000940733772, 12, 11, 11, 0.001215335322, 1, '1010001111', 10], ['JSONDecodeError', 1, 0.000940733772, 192, 15, 15, 0.001657275439, 1, '1010010000', 10], ['TemporaryDirectory', 1, 0.000940733772, 722, 17, 17, 0.001878245498, 1, '1010010001', 10], ['TypeError', 1, 0.000940733772, 137, 15, 15, 0.001657275439, 1, '1010010010', 10], ['__doc__', 1, 0.000940733772, 914, 17, 17, 0.001878245498, 1, '1010010011', 10], ['__file__', 1, 0.000940733772, 986, 17, 17, 0.001878245498, 1, '1010010100', 10], ['__name__', 1, 0.000940733772, 1060, 18, 18, 0.001988730527, 1, '1010010101', 10]], [[1, 'DEFAULT_TORQUE_CAP', False, 0, '00000110', 8, 8], [2, 'DEFAULT_CLOSURE_WARN_MM', False, 0, '100000011', 9, 17], [3, 'DEFAULT_CLOSURE_FAIL_MM', False, 0, '000000010', 9, 26], [4, 'DEFAULT_BURST_ROWS', False, 0, '1100000001', 10, 36], [5, 'DEFAULT_MAX_SATURATION_PCT', False, 0, '1000000100', 10, 46], [6, 'DEFAULT_STALE_GAP_FACTOR', False, 0, '0100000101', 10, 56], [7, 'TORQUE_COLUMNS', False, 0, '0000010011', 10, 66], [8, 'FROZEN_COLUMNS', False, 0, '11100001011', 11, 77], [9, 'REQUIRED_COLUMNS', False, 0, '11000010000', 11, 88], [10, 'TORQUE_COLUMNS', True, 1, '100', 3, 91]], [[1054, 'thresholds', True, 23, '111010', 6, 8964], [1055, 'any', True, 1, '1010011001', 10, 8974], [1056, 'anomalies', True, 21, '111000', 6, 8980], [1057, 'r', True, 33, '10101', 5, 8985], [1058, 'r', True, 34, '10101', 5, 8990], [1059, 'results', True, 6, '11111000', 8, 8998], [1060, '__name__', False, 0, '110000101100011011', 18, 9016], [1061, 'exit', False, 0, '01010110001010011', 17, 9033], [1062, 'sys', True, 1, '1110000100', 10, 9043], [1063, 'main', True, 6, '11110101', 8, 9051]], [[1, 8, 8.0, 0.0, 0.0, 0.0, 0.0], [2, 17, 8.5, 9.0, 2.125, 0.5, 1.0625], [4, 36, 9.0, 19.0, 2.117647058824, 0.5, 1.058823529412], [8, 77, 9.625, 41.0, 2.138888888889, 0.625, 1.069444444444], [16, 158, 9.875, 81.0, 2.051948051948, 0.25, 1.025974025974], [32, 276, 8.625, 118.0, 1.746835443038, -1.25, 0.873417721519], [64, 562, 8.78125, 286.0, 2.036231884058, 0.15625, 1.018115942029], [128, 1072, 8.375, 510.0, 1.907473309609, -0.40625, 0.953736654804], [256, 2198, 8.5859375, 1126.0, 2.050373134328, 0.2109375, 1.025186567164], [1063, 9051, 8.514581373471, 6853.0, 4.117834394904, -0.071356126529, 0.991689186355]], [True, 9051], [7.155221072437, 8.260869565217, 5, 10, 8.0, 1.235374424413, 1.0, [[5, 4, 0.019323671498, 121, 0.113828786453], [6, 13, 0.062801932367, 212, 0.199435559737], [7, 37, 0.178743961353, 306, 0.287864534337], [8, 62, 0.299516908213, 267, 0.251175917215], [9, 53, 0.256038647343, 119, 0.111947318909], [10, 38, 0.183574879227, 38, 0.035747883349]], 0.0, 0, 1.0], [['elias-delta', 9832.0, -781.0, 0.920565500407, 781.0], ['elias-gamma', 10489.0, -1438.0, 0.862903994661, 1438.0], ['elias-omega', 11008.0, -1957.0, 0.822220203488, 1957.0], ['package-merge', 7606.0, 1445.0, 1.189981593479, -1445.0], ['golomb', 7701.0, 1350.0, 1.175301908843, -1350.0], ['huffman', 7606.0, 1445.0, 1.189981593479, -1445.0], ['shannon-length', 8237.0, 814.0, 1.098822386791, -814.0], ['fixed', 8504.0, 547.0, 1.064322671684, -547.0], ['bytes8', 8504.0, 547.0, 1.064322671684, -547.0], ['arithmetic-ideal', 7576.473636285627, 1474.526363714373, 1.194619084616, -1474.526363714373], ['arithmetic-terminated', 7578.473636285627, 1472.526363714373, 1.194303818207, -1472.526363714373], ['tans', 7594.0, 1457.0, 1.191861996313, -1457.0], ['rans', 7608.0, 1443.0, 1.189668769716, -1443.0], ['dmc', 11801.153584620093, -2750.153584620093, 0.766958919321, 2750.153584620093], ['repair', 8748.0, 303.0, 1.03463648834, -303.0], ['ctw', 7756.550548993906, 1294.449451006094, 1.166884679321, -1294.449451006094], ['ppm', 7843.040885569138, 1207.959114430862, 1.154016679507, -1207.959114430862], ['bwt-mtf', 7236.36542113873, 1814.63457886127, 1.25076602317, -1814.63457886127], ['lz78', 9533.0, -482.0, 0.949438791566, 482.0]]], [[['nyt-weight-0.5', 1063, 207, 9251, 8.70272812794, 0.188146754468, 1.022097005856, True], ['nyt-weight-2', 1063, 207, 8961, 8.42991533396, -0.084666039511, 0.990056347365, True], ['nyt-weight-4', 1063, 207, 8789, 8.268109125118, -0.246472248354, 0.971052922329, True], ['nyt-retained', 1063, 207, 9051, 8.514581373471, 0.0, 1.0, True], ['index-first-occurrence', 1063, 207, 9051, 8.514581373471, 0.0, 1.0, True], ['width-ceil-log2-V-plus-1', 1063, 207, 9051, 8.514581373471, 0.0, 1.0, True], ['update-before-coding-noncausal', 1063, 207, 7141, 6.717779868297, -1.796801505174, 0.788973594078, False], ['init-alpha-0.5', 1063, 207, 8003, 7.528692380056, -0.985888993415, 0.884211689316, True], ['reversed', 1063, 207, 9048, 8.511759172154, -0.002822201317, 0.999668544912, True], ['hapax-merged', 1063, 170, 8625, 8.113828786453, -0.400752587018, 0.952933377527, True], ['hapax-removed', 1025, 169, 8373, 8.168780487805, -0.345800885666, 0.959387212301, True], ['dis-merged', 1063, 170, 8625, 8.113828786453, -0.400752587018, 0.952933377527, True], ['cap-2-overflow', 1063, 208, 5260, 4.948259642521, -3.56632173095, 0.581151254005, True], ['cap-5-overflow', 1063, 208, 7672, 7.217309501411, -1.29727187206, 0.847641144625, True], ['cap-10-overflow', 1063, 208, 8731, 8.213546566322, -0.30103480715, 0.964644790631, True]], [['N-half', 17.029162746943, 8.514581373471, 2.0], ['N-double', 4.257290686736, -4.257290686736, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 9068, 8.522556390977, 0.007975017506, 1.000936630605, True], ['remove-first-hapax', 1062, 206, 9031, 8.503766478343, -0.010814895129, 0.998729838303, True]], [9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -1.597039599054, -1.237633029442, -1.444801193195, -1.241139209303, -1.281525860554, -1.387136748555, -1.298779788255, -1.5842099845, -1.235459073841, -1.516760935119, -1.333693124477, -1.41371194038, -1.510631012008, -1.240784128532, -1.247345977895, -1.256740142785, -1.215876633383, -1.210456445538, -1.206549001457, -1.208903614833, -1.891929992365, 0.812434748227, 0.854645463452, 0.830314477034, 0.854233678103, 0.849490444175, 0.837086911533, 0.847464046524, 0.813941529828, 0.854900784942, 0.821863122966, 0.843363629287, 0.833965772553, 0.822583055379, 0.854275380772, 0.853504720528, 0.852401417326, 0.857200656139, 0.857837233277, 0.858296145338, 0.85801960639, 0.777801173143, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -38.873381648337, -30.125102171897, -35.167761790186, -30.210445746308, -31.193493197691, -33.764157292628, -31.613469331559, -38.56109727965, -30.072186135383, -36.919326693639, -32.463291367509, -34.411021387152, -36.770118846383, -30.201802760665, -30.36152408178, -30.590186512721, -29.595531904647, -29.463599652728, -29.36848894593, -29.425802355355, -46.051279309961, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -140.666364532196, -141.570023068781, -120.752112415545, -122.710755562096, -137.432280049684, -151.042218190733, -130.003304911286, 1.699385123925, -112.483194623244, -130.716364532196, -130.716364532196, -336.156252201443, -359.367388125632, -365.521632641321, 0.615367595836, 0.61289666857, 0.669820319443, 0.664464685032, 0.624210745326, 0.586996282258, 0.644524233753, 1.004646729785, 0.692430513009, 0.642574472435, 0.642574472435, 0.080827972707, 0.017360383681, 0.000532466987], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.067727322948, 0.067727322948, 16.131578947368, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.108054358634, 0.175781681582, 12.225, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.090155783891, 0.265937465473, 10.074074074074, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.099326041321, 0.365263506795, 9.771739130435, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.088719478511, 0.453982985305, 9.447058823529, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.047840017678, 0.501823002983, 9.020833333333, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.115014915479, 0.616837918462, 8.261904761905, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.039001215335, 0.655839133797, 8.825, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.053253784112, 0.70909291791, 7.650793650794, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026516407027, 0.735609324936, 8.0, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.264390675064, 1.0, 6.297368421053, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 4, 10, 26, 0.002872610761, 7.125925218149, -0.001519406767, 0.99978682307, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.119570541639, -0.007874083276, 0.998895244552, 8.5, -0.014581373471, 0.998287482046, 9010], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 9, 24, 0.002651640703, 7.125925218149, -0.001519406767, 0.99978682307, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.119570541639, -0.007874083276, 0.998895244552, 8.500943396226, -0.013637977245, 0.998398279769, 9011], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 2, 9, 24, 0.002651640703, 7.125925218149, -0.001519406767, 0.99978682307, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.119570541639, -0.007874083276, 0.998895244552, 8.500943396226, -0.013637977245, 0.998398279769, 9011], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 5, 10, 26, 0.002872610761, 7.125925218149, -0.001519406767, 0.99978682307, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.119570541639, -0.007874083276, 0.998895244552, 8.5, -0.014581373471, 0.998287482046, 9010], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 6, 10, 26, 0.002872610761, 7.125925218149, -0.001519406767, 0.99978682307, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.119570541639, -0.007874083276, 0.998895244552, 8.5, -0.014581373471, 0.998287482046, 9010], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1, 8, 23, 0.002541155673, 7.125925218149, -0.001519406767, 0.99978682307, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.119570541639, -0.007874083276, 0.998895244552, 8.500943396226, -0.013637977245, 0.998398279769, 9011], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 11, 11, 92, 0.010164622694, 7.128412745045, 0.000968120129, 1.000135829905, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.121969723319, -0.005474901597, 0.999231856312, 8.518624641834, 0.004043268363, 1.000474864023, 8919], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 20, 12, 54, 0.005966191581, 7.127596063263, 0.000151438347, 1.000021247215, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.117256636676, -0.01018798824, 0.998570597349, 8.507590132827, -0.006991240644, 0.999178909645, 8967], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 126, 15, 73, 0.008065407137, 7.127596063263, 0.000151438347, 1.000021247215, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117256636676, -0.01018798824, 0.998570597349, 8.507590132827, -0.006991240644, 0.999178909645, 8967], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 14, 11, 66, 0.007292011932, 7.127596063263, 0.000151438347, 1.000021247215, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117256636676, -0.01018798824, 0.998570597349, 8.504743833017, -0.009837540454, 0.998844624295, 8964], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 155, 15, 55, 0.00607667661, 7.127003605181, -0.000441019735, 0.999938123723, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.117339793097, -0.010104831819, 0.998582264423, 8.505203405866, -0.009377967606, 0.998898599098, 8990], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7, 10, 21, 0.002320185615, 7.125925218149, -0.001519406767, 0.99978682307, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.119570541639, -0.007874083276, 0.998895244552, 8.504716981132, -0.009864392339, 0.99884147066, 9015], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 72, 14, 59, 0.006518616727, 7.127231076857, -0.000213548059, 0.999970038623, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117123199541, -0.010321425375, 0.998551875754, 8.506628787879, -0.007952585593, 0.999066003924, 8983], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 122, 14, 37, 0.004087946083, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.500472143532, -0.01410922994, 0.99834293322, 9002], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 153, 15, 32, 0.003535520937, 7.125925218149, -0.001519406767, 0.99978682307, 8.507532956685, -0.007048416786, 0.999172194559, 9035, 7.119570541639, -0.007874083276, 0.998895244552, 8.499056603774, -0.015524769698, 0.998176684323, 9009], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 615, 16, 50, 0.005524251464, 7.126730070289, -0.000714554627, 0.999899746029, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 915, 18, 89, 0.009833167606, 7.127747316486, 0.00030269157, 1.000042468456, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117563894973, -0.009880729943, 0.99861370653, 8.50522317189, -0.009358201581, 0.99890092053, 8956], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 54, 13, 144, 0.015909844216, 7.128857367141, 0.001412742225, 1.000198211603, 8.522598870056, 0.008017496585, 1.000941619586, 9051, 7.129669742183, 0.002225117267, 1.000312190046, 8.538904899135, 0.024323525664, 1.002856690728, 8889], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 168, 15, 104, 0.011490443045, 7.12832211318, 0.000877488264, 1.000123114007, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.120974321339, -0.006470303577, 0.999092198689, 8.514312977099, -0.000268396372, 0.999968478031, 8923], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 968, 18, 104, 0.011490443045, 7.128007058734, 0.000562433818, 1.000078911005, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118584036956, -0.00886058796, 0.998756835244, 8.511893434824, -0.002687938647, 0.99968431347, 8946], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 599, 17, 34, 0.003756490995, 7.125925218149, -0.001519406767, 0.99978682307, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.119570541639, -0.007874083276, 0.998895244552, 8.502830188679, -0.011751184792, 0.998619875214, 9013], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 981, 17, 36, 0.003977461054, 7.125925218149, -0.001519406767, 0.99978682307, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.119570541639, -0.007874083276, 0.998895244552, 8.502830188679, -0.011751184792, 0.998619875214, 9013], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 156, 15, 47, 0.005192796376, 7.126730070289, -0.000714554627, 0.999899746029, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117785598969, -0.009659025947, 0.998644812208, 8.502835538752, -0.011745834719, 0.998620503557, 8996], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 387, 16, 70, 0.007733952049, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117103515081, -0.010341109835, 0.99854911397, 8.506161137441, -0.008420236031, 0.999011080444, 8974], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 779, 17, 51, 0.005634736493, 7.126730070289, -0.000714554627, 0.999899746029, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 82, 14, 57, 0.006297646669, 7.127231076857, -0.000213548059, 0.999970038623, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117123199541, -0.010321425375, 0.998551875754, 8.504734848485, -0.009846524986, 0.998843569102, 8981], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 283, 16, 92, 0.010164622694, 7.12812039595, 0.000675771034, 1.000094812527, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.119274698795, -0.008169926121, 0.998853736991, 8.506666666667, -0.007914706805, 0.99907045262, 8932], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 708, 17, 110, 0.012153353221, 7.128224996935, 0.000780372019, 1.000109488331, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.120073884529, -0.007370740387, 0.998965864938, 8.519542421354, 0.004961047882, 1.000582653176, 8937], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 702, 17, 58, 0.006408131698, 7.127003605181, -0.000441019735, 0.999938123723, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.117339793097, -0.010104831819, 0.998582264423, 8.502365184484, -0.012216188987, 0.998565262524, 8987], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 737, 17, 34, 0.003756490995, 7.125925218149, -0.001519406767, 0.99978682307, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.119570541639, -0.007874083276, 0.998895244552, 8.502830188679, -0.011751184792, 0.998619875214, 9013], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 311, 16, 104, 0.011490443045, 7.128224996935, 0.000780372019, 1.000109488331, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.120073884529, -0.007370740387, 0.998965864938, 8.514775977121, 0.00019460365, 1.00002285534, 8932], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 38, 13, 38, 0.004198431113, 7.126386823606, -0.00105780131, 0.999851587579, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.118506160317, -0.008938464599, 0.998745908938, 8.504249291785, -0.010332081687, 0.99878654261, 9006], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 36, 13, 45, 0.004971826318, 7.126730070289, -0.000714554627, 0.999899746029, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 79, 14, 56, 0.00618716164, 7.127231076857, -0.000213548059, 0.999970038623, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.117123199541, -0.010321425375, 0.998551875754, 8.505681818182, -0.008899555289, 0.998954786513, 8982], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 31, 13, 29, 0.003204065849, 7.125925218149, -0.001519406767, 0.99978682307, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.119570541639, -0.007874083276, 0.998895244552, 8.504716981132, -0.009864392339, 0.99884147066, 9015], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 76, 14, 56, 0.00618716164, 7.127231076857, -0.000213548059, 0.999970038623, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.117123199541, -0.010321425375, 0.998551875754, 8.505681818182, -0.008899555289, 0.998954786513, 8982], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 34, 12, 36, 0.003977461054, 7.126386823606, -0.00105780131, 0.999851587579, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.118506160317, -0.008938464599, 0.998745908938, 8.505193578848, -0.009387794623, 0.998897444958, 9007], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 127, 14, 27, 0.002983095791, 7.125925218149, -0.001519406767, 0.99978682307, 8.510357815443, -0.004223558029, 0.999503961752, 9038, 7.119570541639, -0.007874083276, 0.998895244552, 8.500943396226, -0.013637977245, 0.998398279769, 9011], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 214, 15, 57, 0.006297646669, 7.127231076857, -0.000213548059, 0.999970038623, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117123199541, -0.010321425375, 0.998551875754, 8.503787878788, -0.010793494683, 0.998732351691, 8980], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 162, 15, 51, 0.005634736493, 7.127231076857, -0.000213548059, 0.999970038623, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.117123199541, -0.010321425375, 0.998551875754, 8.504734848485, -0.009846524986, 0.998843569102, 8981], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 439, 16, 59, 0.006518616727, 7.127231076857, -0.000213548059, 0.999970038623, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117123199541, -0.010321425375, 0.998551875754, 8.505681818182, -0.008899555289, 0.998954786513, 8982], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 918, 17, 74, 0.008175892167, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117103515081, -0.010341109835, 0.99854911397, 8.502369668246, -0.012211705225, 0.998565789122, 8970], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 428, 16, 40, 0.004419401171, 7.126386823606, -0.00105780131, 0.999851587579, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 713, 17, 43, 0.004750856259, 7.126386823606, -0.00105780131, 0.999851587579, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118506160317, -0.008938464599, 0.998745908938, 8.501416430595, -0.013164942876, 0.998453835568, 9003], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 199, 15, 37, 0.004087946083, 7.126386823606, -0.00105780131, 0.999851587579, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.118506160317, -0.008938464599, 0.998745908938, 8.498583569405, -0.015997804066, 0.998121128525, 9000], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 616, 17, 109, 0.012042868191, 7.128224996935, 0.000780372019, 1.000109488331, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.120073884529, -0.007370740387, 0.998965864938, 8.519542421354, 0.004961047882, 1.000582653176, 8937], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 189, 15, 39, 0.004308916142, 7.126386823606, -0.00105780131, 0.999851587579, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.118506160317, -0.008938464599, 0.998745908938, 8.500472143532, -0.01410922994, 0.99834293322, 9002], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 239, 15, 62, 0.006850071815, 7.127231076857, -0.000213548059, 0.999970038623, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.117123199541, -0.010321425375, 0.998551875754, 8.5, -0.014581373471, 0.998287482046, 8976], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 247, 16, 31, 0.003425035908, 7.125925218149, -0.001519406767, 0.99978682307, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.119570541639, -0.007874083276, 0.998895244552, 8.499056603774, -0.015524769698, 0.998176684323, 9009], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 196, 15, 32, 0.003535520937, 7.125925218149, -0.001519406767, 0.99978682307, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.119570541639, -0.007874083276, 0.998895244552, 8.5, -0.014581373471, 0.998287482046, 9010], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 862, 17, 36, 0.003977461054, 7.125925218149, -0.001519406767, 0.99978682307, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.119570541639, -0.007874083276, 0.998895244552, 8.5, -0.014581373471, 0.998287482046, 9010], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 279, 16, 38, 0.004198431113, 7.126386823606, -0.00105780131, 0.999851587579, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118506160317, -0.008938464599, 0.998745908938, 8.501416430595, -0.013164942876, 0.998453835568, 9003], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 230, 15, 30, 0.003314550878, 7.125925218149, -0.001519406767, 0.99978682307, 8.509416195857, -0.005165177614, 0.999393372688, 9037, 7.119570541639, -0.007874083276, 0.998895244552, 8.499056603774, -0.015524769698, 0.998176684323, 9009], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 25, 12, 36, 0.003977461054, 7.126386823606, -0.00105780131, 0.999851587579, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.118506160317, -0.008938464599, 0.998745908938, 8.503305004721, -0.01127636875, 0.998675640263, 9005], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 33, 12, 112, 0.012374323279, 7.128724701803, 0.001280076887, 1.000179598293, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.126800514539, -0.000644110377, 0.99990962955, 8.534036433365, 0.019455059894, 1.002284910912, 8901], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 71, 14, 68, 0.007512981991, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.521657250471, 0.007075877, 1.000831030522, 9050, 7.117103515081, -0.010341109835, 0.99854911397, 8.510900473934, -0.003680899538, 0.999567694596, 8979], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 317, 16, 32, 0.003535520937, 7.125925218149, -0.001519406767, 0.99978682307, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.119570541639, -0.007874083276, 0.998895244552, 8.502830188679, -0.011751184792, 0.998619875214, 9013], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 204, 15, 71, 0.007844437079, 7.127747316486, 0.00030269157, 1.000042468456, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.117563894973, -0.009880729943, 0.99861370653, 8.500474833808, -0.014106539663, 0.998343249181, 8951], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 919, 18, 45, 0.004971826318, 7.126386823606, -0.00105780131, 0.999851587579, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.118506160317, -0.008938464599, 0.998745908938, 8.500472143532, -0.01410922994, 0.99834293322, 9002], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 641, 17, 101, 0.011158987957, 7.12812039595, 0.000675771034, 1.000094812527, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.119274698795, -0.008169926121, 0.998853736991, 8.51619047619, 0.001609102719, 1.000188982012, 8942], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 16, 12, 107, 0.011821898133, 7.129240306227, 0.001795681311, 1.000251939006, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.141710869809, 0.014266244893, 1.002001593228, 8.55415860735, 0.039577233879, 1.00464817143, 8845], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 197, 15, 41, 0.0045298862, 7.126730070289, -0.000714554627, 0.999899746029, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.117785598969, -0.009659025947, 0.998644812208, 8.501890359168, -0.012691014303, 0.998509496387, 8995], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 792, 17, 51, 0.005634736493, 7.126730070289, -0.000714554627, 0.999899746029, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 291, 16, 54, 0.005966191581, 7.127003605181, -0.000441019735, 0.999938123723, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117339793097, -0.010104831819, 0.998582264423, 8.503311258278, -0.011270115193, 0.998676374715, 8988], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 186, 15, 46, 0.005082311347, 7.126730070289, -0.000714554627, 0.999899746029, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117785598969, -0.009659025947, 0.998644812208, 8.500945179584, -0.013636193887, 0.998398489216, 8994], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 202, 15, 36, 0.003977461054, 7.126386823606, -0.00105780131, 0.999851587579, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 257, 15, 73, 0.008065407137, 7.127596063263, 0.000151438347, 1.000021247215, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.117256636676, -0.01018798824, 0.998570597349, 8.509487666034, -0.005093707437, 0.999401766545, 8969], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 159, 15, 35, 0.003866976025, 7.126386823606, -0.00105780131, 0.999851587579, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 528, 16, 69, 0.00762346702, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.117103515081, -0.010341109835, 0.99854911397, 8.509004739336, -0.005576634135, 0.999345048935, 8977], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 55, 13, 78, 0.008617832284, 7.128007058734, 0.000562433818, 1.000078911005, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.118584036956, -0.00886058796, 0.998756835244, 8.514747859182, 0.00016648571, 1.000019553012, 8949], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 836, 17, 67, 0.007402496962, 7.127231076857, -0.000213548059, 0.999970038623, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.117123199541, -0.010321425375, 0.998551875754, 8.503787878788, -0.010793494683, 0.998732351691, 8980], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 222, 15, 44, 0.004861341288, 7.126730070289, -0.000714554627, 0.999899746029, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117785598969, -0.009659025947, 0.998644812208, 8.501890359168, -0.012691014303, 0.998509496387, 8995], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 85, 14, 53, 0.005855706552, 7.127003605181, -0.000441019735, 0.999938123723, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.117339793097, -0.010104831819, 0.998582264423, 8.503311258278, -0.011270115193, 0.998676374715, 8988], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 543, 16, 63, 0.006960556845, 7.127231076857, -0.000213548059, 0.999970038623, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117123199541, -0.010321425375, 0.998551875754, 8.506628787879, -0.007952585593, 0.999066003924, 8983], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 19, 12, 57, 0.006297646669, 7.127231076857, -0.000213548059, 0.999970038623, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117123199541, -0.010321425375, 0.998551875754, 8.503787878788, -0.010793494683, 0.998732351691, 8980], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 282, 15, 30, 0.003314550878, 7.125925218149, -0.001519406767, 0.99978682307, 8.511299435028, -0.003281938443, 0.999614550816, 9039, 7.119570541639, -0.007874083276, 0.998895244552, 8.499056603774, -0.015524769698, 0.998176684323, 9009], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 28, 13, 29, 0.003204065849, 7.125925218149, -0.001519406767, 0.99978682307, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.119570541639, -0.007874083276, 0.998895244552, 8.501886792453, -0.012694581018, 0.998509077492, 9012], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 93, 14, 52, 0.005745221522, 7.127003605181, -0.000441019735, 0.999938123723, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117339793097, -0.010104831819, 0.998582264423, 8.504257332072, -0.010324041399, 0.998787486907, 8989], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 711, 17, 51, 0.005634736493, 7.126730070289, -0.000714554627, 0.999899746029, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117785598969, -0.009659025947, 0.998644812208, 8.501890359168, -0.012691014303, 0.998509496387, 8995], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 728, 17, 78, 0.008617832284, 7.127596063263, 0.000151438347, 1.000021247215, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117256636676, -0.01018798824, 0.998570597349, 8.509487666034, -0.005093707437, 0.999401766545, 8969], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 909, 17, 101, 0.011158987957, 7.128007058734, 0.000562433818, 1.000078911005, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.118584036956, -0.00886058796, 0.998756835244, 8.510941960038, -0.003639413433, 0.999572566956, 8945], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 891, 17, 36, 0.003977461054, 7.125925218149, -0.001519406767, 0.99978682307, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.119570541639, -0.007874083276, 0.998895244552, 8.500943396226, -0.013637977245, 0.998398279769, 9011], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 125, 14, 107, 0.011821898133, 7.12865317034, 0.001208545425, 1.000169562233, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.125474049226, -0.001970575689, 0.999723522834, 8.525862068966, 0.011280695494, 1.001324867894, 8901], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 1031, 17, 36, 0.003977461054, 7.125925218149, -0.001519406767, 0.99978682307, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.119570541639, -0.007874083276, 0.998895244552, 8.503773584906, -0.010807788566, 0.998730672937, 9014], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 682, 17, 50, 0.005524251464, 7.126730070289, -0.000714554627, 0.999899746029, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 442, 16, 33, 0.003646005966, 7.125925218149, -0.001519406767, 0.99978682307, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.119570541639, -0.007874083276, 0.998895244552, 8.503773584906, -0.010807788566, 0.998730672937, 9014], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 318, 16, 38, 0.004198431113, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.501416430595, -0.013164942876, 0.998453835568, 9003], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 871, 18, 53, 0.005855706552, 7.126730070289, -0.000714554627, 0.999899746029, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117785598969, -0.009659025947, 0.998644812208, 8.502835538752, -0.011745834719, 0.998620503557, 8996], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 423, 16, 210, 0.023201856148, 7.129499871151, 0.002055246235, 1.000288356675, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.154141406987, 0.026696782071, 1.003745631636, 8.577821011673, 0.063239638202, 1.007427216375, 8818], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 643, 17, 50, 0.005524251464, 7.126730070289, -0.000714554627, 0.999899746029, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117785598969, -0.009659025947, 0.998644812208, 8.503780718336, -0.010800655135, 0.998731510727, 8997], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 123, 14, 55, 0.00607667661, 7.127231076857, -0.000213548059, 0.999970038623, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117123199541, -0.010321425375, 0.998551875754, 8.506628787879, -0.007952585593, 0.999066003924, 8983], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 275, 16, 31, 0.003425035908, 7.125925218149, -0.001519406767, 0.99978682307, 8.510357815443, -0.004223558029, 0.999503961752, 9038, 7.119570541639, -0.007874083276, 0.998895244552, 8.499056603774, -0.015524769698, 0.998176684323, 9009], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 184, 15, 73, 0.008065407137, 7.127883390799, 0.000438765883, 1.000061560055, 8.510357815443, -0.004223558029, 0.999503961752, 9038, 7.118010407565, -0.009434217351, 0.998676353469, 8.50855513308, -0.006026240391, 0.999292244665, 8951], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 522, 16, 65, 0.007181526903, 7.127231076857, -0.000213548059, 0.999970038623, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.117123199541, -0.010321425375, 0.998551875754, 8.506628787879, -0.007952585593, 0.999066003924, 8983], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 498, 17, 72, 0.007954922108, 7.127425809527, -1.8815389e-05, 0.999997360149, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117103515081, -0.010341109835, 0.99854911397, 8.506161137441, -0.008420236031, 0.999011080444, 8974], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 322, 16, 57, 0.006297646669, 7.127231076857, -0.000213548059, 0.999970038623, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117123199541, -0.010321425375, 0.998551875754, 8.502840909091, -0.01174046438, 0.998621134279, 8979], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 129, 14, 53, 0.005855706552, 7.127231076857, -0.000213548059, 0.999970038623, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.117123199541, -0.010321425375, 0.998551875754, 8.500946969697, -0.013634403774, 0.998398699457, 8977], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 17, 12, 65, 0.007181526903, 7.127596063263, 0.000151438347, 1.000021247215, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117256636676, -0.01018798824, 0.998570597349, 8.503795066414, -0.010786307058, 0.998733195846, 8963], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 314, 16, 39, 0.004308916142, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 40, 13, 46, 0.005082311347, 7.126730070289, -0.000714554627, 0.999899746029, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117785598969, -0.009659025947, 0.998644812208, 8.504725897921, -0.009855475551, 0.998842517897, 8998], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 46, 13, 46, 0.005082311347, 7.126730070289, -0.000714554627, 0.999899746029, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117785598969, -0.009659025947, 0.998644812208, 8.503780718336, -0.010800655135, 0.998731510727, 8997], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 44, 13, 46, 0.005082311347, 7.126730070289, -0.000714554627, 0.999899746029, 8.520715630885, 0.006134257414, 1.000720441457, 9049, 7.117785598969, -0.009659025947, 0.998644812208, 8.505671077505, -0.008910295967, 0.998953525068, 8999], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 42, 13, 38, 0.004198431113, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 402, 16, 40, 0.004419401171, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 15, 11, 99, 0.010938017899, 7.128224996935, 0.000780372019, 1.000109488331, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.120073884529, -0.007370740387, 0.998965864938, 8.519542421354, 0.004961047882, 1.000582653176, 8937], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 889, 17, 44, 0.004861341288, 7.126386823606, -0.00105780131, 0.999851587579, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 62, 13, 65, 0.007181526903, 7.128224996935, 0.000780372019, 1.000109488331, 8.518832391714, 0.004251018242, 1.000499263329, 9047, 7.120073884529, -0.007370740387, 0.998965864938, 8.522402287893, 0.007820914422, 1.000918531878, 8940], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 700, 17, 36, 0.003977461054, 7.125925218149, -0.001519406767, 0.99978682307, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.119570541639, -0.007874083276, 0.998895244552, 8.501886792453, -0.012694581018, 0.998509077492, 9012], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 805, 17, 43, 0.004750856259, 7.126386823606, -0.00105780131, 0.999851587579, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 52, 13, 43, 0.004750856259, 7.126730070289, -0.000714554627, 0.999899746029, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117785598969, -0.009659025947, 0.998644812208, 8.507561436673, -0.007019936798, 0.999175539408, 9001], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 88, 14, 51, 0.005634736493, 7.127003605181, -0.000441019735, 0.999938123723, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117339793097, -0.010104831819, 0.998582264423, 8.504257332072, -0.010324041399, 0.998787486907, 8989], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 50, 13, 43, 0.004750856259, 7.126730070289, -0.000714554627, 0.999899746029, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117785598969, -0.009659025947, 0.998644812208, 8.507561436673, -0.007019936798, 0.999175539408, 9001], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 48, 13, 35, 0.003866976025, 7.126386823606, -0.00105780131, 0.999851587579, 8.516949152542, 0.002367779071, 1.000278085201, 9045, 7.118506160317, -0.008938464599, 0.998745908938, 8.505193578848, -0.009387794623, 0.998897444958, 9007], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 61, 13, 38, 0.004198431113, 7.126386823606, -0.00105780131, 0.999851587579, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118506160317, -0.008938464599, 0.998745908938, 8.505193578848, -0.009387794623, 0.998897444958, 9007], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 56, 13, 163, 0.018009059772, 7.129089192184, 0.001644567268, 1.000230737291, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.136196183528, 0.008751558613, 1.00122786764, 8.549662487946, 0.035081114475, 1.004120122051, 8866], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 238, 16, 58, 0.006408131698, 7.127231076857, -0.000213548059, 0.999970038623, 8.5131826742, -0.001398699272, 0.999835728944, 9041, 7.117123199541, -0.010321425375, 0.998551875754, 8.502840909091, -0.01174046438, 0.998621134279, 8979], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 625, 17, 63, 0.006960556845, 7.127231076857, -0.000213548059, 0.999970038623, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117123199541, -0.010321425375, 0.998551875754, 8.507575757576, -0.007005615896, 0.999177221335, 8984], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 264, 15, 152, 0.01679372445, 7.128978219586, 0.00153359467, 1.000215167532, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.132808162422, 0.005363537506, 1.000752519001, 8.537054860443, 0.022473486971, 1.00263941185, 8870], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 308, 16, 80, 0.008838802342, 7.127747316486, 0.00030269157, 1.000042468456, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117563894973, -0.009880729943, 0.99861370653, 8.509021842355, -0.005559531116, 0.999347057609, 8960], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 73, 14, 50, 0.005524251464, 7.127003605181, -0.000441019735, 0.999938123723, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.117339793097, -0.010104831819, 0.998582264423, 8.503311258278, -0.011270115193, 0.998676374715, 8988], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 180, 15, 166, 0.01834051486, 7.129332450024, 0.001887825108, 1.000264867033, 8.519774011299, 0.005192637828, 1.000609852393, 9048, 7.145656044028, 0.018211419112, 1.002555111975, 8.553294573643, 0.038713200172, 1.004546694485, 8827], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 497, 16, 34, 0.003756490995, 7.125925218149, -0.001519406767, 0.99978682307, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.119570541639, -0.007874083276, 0.998895244552, 8.503773584906, -0.010807788566, 0.998730672937, 9014], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 666, 17, 43, 0.004750856259, 7.126386823606, -0.00105780131, 0.999851587579, 8.515065913371, 0.0004845399, 1.000056907073, 9043, 7.118506160317, -0.008938464599, 0.998745908938, 8.502360717658, -0.012220655813, 0.998564737915, 9004], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 926, 18, 60, 0.006629101757, 7.127003605181, -0.000441019735, 0.999938123723, 8.512241054614, -0.002340318857, 0.99972513988, 9040, 7.117339793097, -0.010104831819, 0.998582264423, 8.501419110691, -0.013162262781, 0.998454150333, 8986], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 22, 12, 28, 0.00309358082, 7.125925218149, -0.001519406767, 0.99978682307, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.119570541639, -0.007874083276, 0.998895244552, 8.501886792453, -0.012694581018, 0.998509077492, 9012], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 382, 16, 39, 0.004308916142, 7.126386823606, -0.00105780131, 0.999851587579, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.118506160317, -0.008938464599, 0.998745908938, 8.500472143532, -0.01410922994, 0.99834293322, 9002], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 94, 14, 46, 0.005082311347, 7.127231076857, -0.000213548059, 0.999970038623, 8.517890772128, 0.003309398657, 1.000388674265, 9046, 7.117123199541, -0.010321425375, 0.998551875754, 8.506628787879, -0.007952585593, 0.999066003924, 8983], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 216, 15, 73, 0.008065407137, 7.127596063263, 0.000151438347, 1.000021247215, 8.516007532957, 0.001426159485, 1.000167496137, 9044, 7.117256636676, -0.01018798824, 0.998570597349, 8.507590132827, -0.006991240644, 0.999178909645, 8967], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 745, 17, 42, 0.00464037123, 7.126386823606, -0.00105780131, 0.999851587579, 8.514124293785, -0.000457079686, 0.999946318008, 9042, 7.118506160317, -0.008938464599, 0.998745908938, 8.503305004721, -0.01127636875, 0.998675640263, 9005]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.007295012553, -0.010793494683, -0.015997804066, 0.063239638202], [0.000995496264, 0.001426159485, -0.007048416786, 0.008017496585]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', '_parse_finite', '_runs', 'bad', 'beside_script', 'bool', 'checks', 'clean', 'closure_breach_episodes', 'column', 'cubes', 'default', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'get', 'help', 'isinstance', 'join', 'json', 'key', 'lengths', 'main', 'max', 'max_saturation_pct', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'part', 'payload', 'positive', 'previous', 'print', 'range', 'reader', 'row', 'row_number', 'rows', 'saturated', 'saturation_bursts', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_gap_factor', 'sum', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'warn_only'], ['Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_write_fixture', 'add_argument', 'append', 'args', 'breach', 'burst', 'burst_rows', 'c', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'current', 'd', 'frozen', 'isolated', 'len', 'lines', 'missed', 'outcome', 'parser', 'pose', 'raw', 'result', 'results', 'results_dir', 'saturated_rows', 'saturation_max_run', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'taus', 'times', 'value', 'verified'], ['DataError', 'check', 'closure', 'directory', 'i', 'list', 'seed', 'self'], ['anomalies', 'float', 'int', 'path', 'r', 'str', 'thresholds', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 70, 43, 8, 8, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 423, 16, 0.063239638202, 0.004251018242], ['triage', 31, 5.099729571144, 180, 15, 0.038713200172, 0.005192637828], ['int', 29, 5.195944886404, 16, 12, 0.039577233879, -0.003281938443], ['str', 26, 5.35348616339, 56, 13, 0.035081114475, 0.003309398657], ['thresholds', 24, 5.46896338081, 264, 15, 0.022473486971, 0.003309398657], ['anomalies', 22, 5.594494262894, 54, 13, 0.024323525664, 0.008017496585], ['float', 20, 5.731997786644, 33, 12, 0.019455059894, 0.004251018242], ['path', 19, 5.805998368088, 125, 14, 0.011280695494, 0.005192637828], ['DataError', 16, 6.053925881531, 11, 11, 0.004043268363, 0.001426159485], ['append', 15, 6.147035285923, 168, 15, -0.000268396372, -0.001398699272]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 4, 10, -0.014581373471, 0.001426159485], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 9, -0.013637977245, 0.002367779071], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 2, 9, -0.013637977245, 0.002367779071], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 5, 10, -0.014581373471, 0.001426159485], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 6, 10, -0.014581373471, 0.001426159485], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 1, 8, -0.013637977245, 0.002367779071], ['TORQUE_COLUMNS', 3, 8.46896338081, 7, 10, -0.009864392339, -0.003281938443], ['_runs', 3, 8.46896338081, 153, 15, -0.015524769698, -0.007048416786], ['bad', 3, 8.46896338081, 599, 17, -0.011751184792, -0.003281938443], ['beside_script', 3, 8.46896338081, 981, 17, -0.011751184792, -0.001398699272]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-adaptive-huffman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

