"""Identifier-lzw parity for log_triage.py (Issue #6861, static, no sim).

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
Primary LZW: initial dictionary distinct identifiers sorted
ascending codes 0..V-1 one-symbol phrases, next_code=V. N=0 no
codes. Else w=(x_1,); each next c: w+(c,) in dictionary extends w,
else emit code(w), add w+(c,) at next_code++, w=(c,). End emit
code(w), no addition. Width_i=max(1,ceil(log2(next_code at
emission))) before triggered addition; V<=1 width 1. B_lzw sum.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_lzw,
B_lzw/N,redundancy B_lzw/N-H_bits,ratio,efficiency
H_bits/(B_lzw/N),excess B_lzw-N*H_bits,emitted count,additions,
final dictionary size,next_code,phrase-length distribution
[length,emissions,share,covered positions,covered share],
phrase-length stats [mean,median type-7,min,max,pop std],width
stats,code-value stats,singleton emissions,reused (>1) emissions,
shares,addition-length distribution [length,count,share],max
phrase length,first max emission,width distribution [width,
emissions,share,bits,bits share],first10,last10 emissions
[index,start,code,phrase,length,width,cumulative bits,
next_code_at_emission],first10,last10 additions [code,phrase,
length,trigger emission index],prefix,savings,decode,comparisons].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap
k<=N plus k=N: [k,emissions fully within first k positions (end
<=k; crossing emission counted in first prefix >= its end),
bits,bits/k,successive diff/ratio of bits,of bits/k] (first 0.0).
savings [[label,total,saving total-B_lzw,saving/total,
B_lzw/total]] vs fixed-length N*ceil(log2 V), literal-only
N*(1+ceil(log2 V)), 8N.
decode [ok,covered,bits,KwKwK count,decoder final size]: standard
LZW decode of codes alone (sorted initial dictionary, KwKwK
code==decoder_next_code -> prev+(prev[0],), then add
prev+(current[0],)) equals original, pinned True.
comparisons [[label,total,B_lzw-total,B_lzw/total,total-B_lzw]]
vs LZ77 (W=64,Lmax=16,min-match 2), adaptive-Huffman, Elias
delta/gamma/omega, package-merge L=10, Golomb m* (1..64),
static Huffman, Shannon-length, fixed, 8N, arithmetic ideal/+2,
tANS L=4096, rANS M=4096, DMC, Re-Pair, CTW D=2, PPM K=2 PPM-C,
BWT-MTF, LZ78 as previously pinned.
variants rows [label,N',V',B',B'/N',delta vs primary B_lzw/N,
ratio,decode ok,emitted count,final dictionary size]:
fixed-final width ceil(log2(max(2,final size))); initial-fixed
max(1,ceil(log2 V)); code-value width max(1,bit_length(code))
diagnostic; cap 256/512/1024/4096 freeze additions at cap;
cap 256/512/1024/4096 reset (checked before processing each next
symbol when next_code>=cap: reset to initial dictionary, continue
w only if one-symbol else w=its last symbol -- labelled rule,
decode pinned as computed); init freq-desc/id-asc; init
first-occurrence; codes offset +1 width on next_code+1; max
phrase 2/4/8/16 (force emission when len(w)==cap before
extending, still add w+(c,)); reversed; hapax-merged;
hapax-removed; dis-merged; cap k=2,5,10 overflow symbol.
N/V rows: B_lzw denominator N/2,2N [label,value,delta,ratio];
initial width V replaced V_1 / V-V_1: recomputed total sum
max(1,ceil(log2(next_code_at_emission-V+Vx))) [label,total,
delta vs B_lzw,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1=0).
comparators [LZ77 bits/token,adaptive-Huffman bits/token,Elias
delta/gamma/omega bits/token,package-merge L=10 bits/token,
Golomb bits/token,m*,tANS bits/token,E,rANS bits/token,E,DMC
bits/token,states,Re-Pair B_rep/N,G/N,CTW D=2 bits/token,PPM
K=2 PPM-C bits/token,escapes/token,BWT-MTF bits/token,R/M,LZ78
bits/token,normalized complexity,Huffman L_huff,redundancy,
Shannon expected,fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,
adaptive arithmetic alpha=0.5,simple-good-turing H_sgt,H_full,
stupid-backoff,Katz,Jelinek-Mercer,Kneser-Ney,modified,Witten-
Bell H_wb,H_full_wb,Perks,Laplace,Jeffreys,Wolpert-Wolf,NSB,
Miller-Madow,Panzeri-Treves,Grassberger,Hausser-Strimmer,
Chao-Shen,jackknife,Renyi-2,Basharin sd_b,Var_b,Simpson,
Gini-Simpson,Berger-Parker,Chao1,Chao1_bc,jack1,jack2,bootstrap,
Good-Turing V/C,Zelterman,Chao-Bunge,Chao-Lee,Efron-Thisted/
Good-Toulmin S_10(1.0),Margalef,Menhinick,TTR] (as previously
defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_lzw/N, Basharin sd units vs both; richness diffs/ratios vs
exp(H) and vs 2^(B_lzw/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,LZW bits share (each emission
charge allocated equally across covered positions, allocated
bits summed over f_i==k / B_lzw),cum,mean allocated bits/token
in class,mean first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,emissions containing type,covered occurrences in
multi-symbol phrases,allocated LZW bits,share B_lzw,loo H_bits,
delta,ratio,B_lzw/N',delta,ratio,B' loo,lot H_bits,delta,ratio,
B_lzw/N',delta,ratio,B' lot] loo=remove first occurrence LZW
rerun, lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_lzw/N delta,loo delta; lot
bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
emissions containing,multi-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-lzw anchors in repo Markdown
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
    # ---- identifier-lzw primary (overrides lz77) ----
    import bisect as _bisect3
    def _lz77_total(tokens):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        lit=1+clog2(V); pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        B=0; i=0
        while i<N:
            best_ell=0
            if i>0 and i+1<N:
                cand=pair_pos.get((tokens[i],tokens[i+1]),[])
                lo=_bisect3.bisect_left(cand,max(0,i-64))
                hi=_bisect3.bisect_left(cand,i)
                maxell=min(16,N-i)
                for ci in range(hi-1,lo-1,-1):
                    s=cand[ci]; ell=2
                    while ell<maxell and tokens[i+ell]==tokens[s+ell]:
                        ell+=1
                    if ell>best_ell:
                        best_ell=ell
                        if best_ell>=maxell: break
            if best_ell>=2:
                B+=11; i+=best_ell
            else:
                B+=lit; i+=1
        return B
    def _lzw_encode(tokens, init_order="sorted", width_mode="primary",
                    cap_freeze=None, cap_reset=None, max_phrase=None,
                    collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        if init_order=="freq":
            init=sorted(fr,key=lambda a:(-fr[a],a))
        elif init_order=="first":
            init=[]; seen=set()
            for t in tokens:
                if t not in seen:
                    seen.add(t); init.append(t)
        else:
            init=sorted(fr)
        def fresh():
            return {(a,):i for i,a in enumerate(init)},V
        dictionary,next_code=fresh()
        emissions=[]; additions=[]; pos=1
        if N==0:
            return dict(N=0,V=V,B=0,bpt=0.0,emissions=[],additions=[],
                        final_size=V,next_code=V,dec_ok=True,kwkwk=0,
                        dec_final=V,attr={},emit_contains={},
                        multi_cov={})
        w=(tokens[0],); w_start=1
        def emit(phrase,start):
            code=dictionary[phrase]+(1 if width_mode=="offset1" else 0)
            nc=next_code+(1 if width_mode=="offset1" else 0)
            if width_mode=="code_value":
                width=max(1,code.bit_length())
            elif width_mode=="initial_fixed":
                width=max(1,clog2(V))
            elif width_mode=="fixed_final":
                width=0  # filled after encode
            else:
                width=1 if V<=1 else max(1,clog2(nc))
            emissions.append([len(emissions)+1,start,code,list(phrase),
                              len(phrase),width,0,next_code])
        for idx in range(1,N):
            c=tokens[idx]
            if cap_reset is not None and next_code>=cap_reset:
                dictionary,next_code=fresh()
                if len(w)>1:
                    w=(w[-1],); w_start=idx  # start of last symbol (1-based idx)
            if w+(c,) in dictionary and not (
                    max_phrase is not None and len(w)>=max_phrase):
                w=w+(c,)
            else:
                emit(w,w_start)
                if cap_freeze is None or next_code<cap_freeze:
                    additions.append([next_code,list(w+(c,)),
                                      len(w)+1,len(emissions)])
                    dictionary[w+(c,)]=next_code; next_code+=1
                w=(c,); w_start=idx+1
        emit(w,w_start)
        if width_mode=="fixed_final":
            fw=clog2(max(2,next_code))
            for e in emissions: e[5]=fw
        B=0
        for e in emissions:
            B+=e[5]; e[6]=B
        # decode from codes alone
        dec_dict={i:(a,) for i,a in enumerate(init)}
        dec_next=V; out=[]; prev=None; kwkwk=0; ok=True
        for e in emissions:
            code=e[2]-(1 if width_mode=="offset1" else 0)
            if cap_reset is not None and prev is not None and dec_next>=cap_reset:
                dec_dict={i:(a,) for i,a in enumerate(init)}
                dec_next=V; prev=None
            if code in dec_dict:
                cur=dec_dict[code]
            elif prev is not None and code==dec_next:
                cur=prev+(prev[0],); kwkwk+=1
            else:
                ok=False; break
            out.extend(cur)
            if prev is not None:
                if cap_freeze is None or dec_next<cap_freeze:
                    dec_dict[dec_next]=prev+(cur[0],); dec_next+=1
            prev=cur
        dec_ok=bool(ok and out==tokens and len(out)==N)
        attr={}; emit_contains={}; multi_cov={}
        if collect:
            for e in emissions:
                for t in e[3]:
                    attr[t]=attr.get(t,0.0)+e[5]/e[4]
                    if e[4]>1:
                        multi_cov[t]=multi_cov.get(t,0)+1
                for t in set(e[3]):
                    emit_contains[t]=emit_contains.get(t,0)+1
        return dict(N=N,V=V,B=B,bpt=div(B,N),emissions=emissions,
                    additions=additions,final_size=next_code,
                    next_code=next_code,dec_ok=dec_ok,kwkwk=kwkwk,
                    dec_final=dec_next,attr=attr,
                    emit_contains=emit_contains,multi_cov=multi_cov)
    def lzw_total_fast(tokens):
        return _lzw_encode(tokens,collect=False)["B"]
    prim_zw=_lzw_encode(seq)
    B_zw=prim_zw["B"]; bpt_zw=prim_zw["bpt"]
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim_zw["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim_zw["emit_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim_zw["multi_cov"].get(a,0) for a in freq}
    _ems=prim_zw["emissions"]; _adds=prim_zw["additions"]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _plens=[e[4] for e in _ems]; _widths=[e[5] for e in _ems]
    _codes=[e[2] for e in _ems]
    _pld=collections.Counter(_plens)
    phrase_len_dist=[[l,_pld[l],r(div(_pld[l],len(_ems))),
                      l*_pld[l],r(div(l*_pld[l],total))]
                     for l in sorted(_pld)]
    _ald=collections.Counter(a[2] for a in _adds)
    addition_len_dist=[[l,_ald[l],r(div(_ald[l],len(_adds)))]
                       for l in sorted(_ald)]
    _wd=collections.Counter(_widths)
    width_dist=[[wd,_wd[wd],r(div(_wd[wd],len(_ems))),
                 wd*_wd[wd],r(div(wd*_wd[wd],B_zw))]
                for wd in sorted(_wd)]
    _sing=sum(1 for e in _ems if e[4]==1)
    _maxlen=max(_plens) if _plens else 0
    _maxfirst=[e for e in _ems if e[4]==_maxlen][0] if _ems else []
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        in_pref=[e for e in _ems if e[1]+e[4]-1<=k]
        bits=sum(e[5] for e in in_pref)
        cur=[float(bits),div(bits,k)]
        row=[k,len(in_pref),bits,r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n); _lit_only=total*(1+clog2(n))
    savings=[[lab,tot,tot-B_zw,r(div(tot-B_zw,tot)),r(div(B_zw,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("lz77",float(B_lz77tot)),
                 ("adaptive-huffman",float(B_ah)),
                 ("elias-delta",float(prim_e["totals"]["delta"])),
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
    comparisons=[[lab,r(tot),r(B_zw-tot),r(div(B_zw,tot)),
                  r(tot-B_zw)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_zw,r(bpt_zw),r(bpt_zw-Hbits),r(div(bpt_zw,Hbits)),
          r(div(Hbits,bpt_zw)),r(B_zw-total*Hbits),
          len(_ems),len(_adds),prim_zw["final_size"],
          prim_zw["next_code"],phrase_len_dist,
          _stats5(_plens),_stats5(_widths),_stats5(_codes),
          _sing,len(_ems)-_sing,r(div(_sing,len(_ems))),
          r(div(len(_ems)-_sing,len(_ems))),
          addition_len_dist,_maxlen,_maxfirst,width_dist,
          _ems[:10],_ems[-10:] if total else [],
          _adds[:10],_adds[-10:] if _adds else [],
          prefix,savings,
          [prim_zw["dec_ok"],total,B_zw,prim_zw["kwkwk"],
           prim_zw["dec_final"]],comparisons]
    def variant_row_zw(label,tokens,**kw):
        vm=_lzw_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpt"]-bpt_zw),r(div(vm["bpt"],bpt_zw)),
                vm["dec_ok"],len(vm["emissions"]),vm["final_size"]]
    variants=[]
    variants.append(variant_row_zw("fixed-final-width",seq,
                                   width_mode="fixed_final"))
    variants.append(variant_row_zw("initial-fixed-width",seq,
                                   width_mode="initial_fixed"))
    variants.append(variant_row_zw("code-value-width",seq,
                                   width_mode="code_value"))
    for cap in (256,512,1024,4096):
        variants.append(variant_row_zw(f"cap-{cap}-freeze",seq,
                                       cap_freeze=cap))
    for cap in (256,512,1024,4096):
        variants.append(variant_row_zw(f"cap-{cap}-reset",seq,
                                       cap_reset=cap))
    variants.append(variant_row_zw("init-freq-desc",seq,
                                   init_order="freq"))
    variants.append(variant_row_zw("init-first-occurrence",seq,
                                   init_order="first"))
    variants.append(variant_row_zw("codes-offset-plus1",seq,
                                   width_mode="offset1"))
    for cap in (2,4,8,16):
        variants.append(variant_row_zw(f"max-phrase-{cap}",seq,
                                       max_phrase=cap))
    variants.append(variant_row_zw("reversed",list(reversed(seq))))
    variants.append(variant_row_zw("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_zw("hapax-removed",
                                   [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_zw("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_zw(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_zw,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_zw),r(div(val,bpt_zw))])
    for lab,Vx in [("V=V1-initial-width",V1),
                   ("V=V-V1-initial-width",n-V1)]:
        tot=sum(max(1,clog2(e[7]-n+Vx)) for e in _ems)
        nv_rows.append([lab,r(float(tot)),r(tot-B_zw),r(div(tot,B_zw))])
    sens=[variant_row_zw("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_zw("remove-first-hapax",rm))
    B_pm=B_zw; bpt0=bpt_zw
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
    comparators=([r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
        Bx=lzw_total_fast(tokens)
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
                       lit_count_map[v],cov_count_map[v],r(tot),r(div(tot,B_pm)),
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


class TestLogTriageIdentLzw(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 8451, 7.950141110066, 0.82269648515, 1.115426569892, 0.896518002164, 874.526363714373, 875, 874, 1081, 1081, [[1, 713, 0.814857142857, 713, 0.67074317968], [2, 142, 0.162285714286, 284, 0.267168391345], [3, 16, 0.018285714286, 48, 0.045155221072], [4, 2, 0.002285714286, 8, 0.007525870179], [5, 2, 0.002285714286, 10, 0.009407337723]], [1.214857142857, 1.0, 1, 5, 0.496394839553], [9.658285714286, 10.0, 8, 11, 0.685213150213], [200.333714285714, 138.0, 0, 1005, 216.584923774034], 713, 162, 0.814857142857, 0.185142857143, [[2, 712, 0.814645308924], [3, 142, 0.162471395881], [4, 16, 0.018306636156], [5, 2, 0.002288329519], [6, 2, 0.002288329519]], 5, [783, 948, 982, ['add_argument', 'parser', 'type', 'float', 'default'], 5, 10, 7474, 989], [[8, 50, 0.057142857143, 400, 0.047331676725], [9, 256, 0.292571428571, 2304, 0.272630457934], [10, 512, 0.585142857143, 5120, 0.605845462075], [11, 57, 0.065142857143, 627, 0.074192403266]], [[1, 1, 6, ['DEFAULT_TORQUE_CAP'], 1, 8, 8, 207], [2, 2, 3, ['DEFAULT_CLOSURE_WARN_MM'], 1, 8, 16, 208], [3, 3, 2, ['DEFAULT_CLOSURE_FAIL_MM'], 1, 8, 24, 209], [4, 4, 1, ['DEFAULT_BURST_ROWS'], 1, 8, 32, 210], [5, 5, 4, ['DEFAULT_MAX_SATURATION_PCT'], 1, 8, 40, 211], [6, 6, 5, ['DEFAULT_STALE_GAP_FACTOR'], 1, 8, 48, 212], [7, 7, 19, ['TORQUE_COLUMNS'], 1, 8, 56, 213], [8, 8, 11, ['FROZEN_COLUMNS'], 1, 8, 64, 214], [9, 9, 16, ['REQUIRED_COLUMNS'], 1, 8, 72, 215], [10, 10, 19, ['TORQUE_COLUMNS'], 1, 8, 80, 216]], [[866, 1051, 143, ['print'], 1, 11, 8352, 1072], [867, 1052, 646, ['render_text', 'results'], 2, 11, 8363, 1073], [868, 1054, 187, ['thresholds'], 1, 11, 8374, 1074], [869, 1055, 37, ['any'], 1, 11, 8385, 1075], [870, 1056, 667, ['anomalies', 'r'], 2, 11, 8396, 1076], [871, 1058, 659, ['r', 'results'], 2, 11, 8407, 1077], [872, 1060, 27, ['__name__'], 1, 11, 8418, 1078], [873, 1061, 83, ['exit'], 1, 11, 8429, 1079], [874, 1062, 182, ['sys'], 1, 11, 8440, 1080], [875, 1063, 116, ['main'], 1, 11, 8451, 1081]], [[207, ['DEFAULT_TORQUE_CAP', 'DEFAULT_CLOSURE_WARN_MM'], 2, 1], [208, ['DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_CLOSURE_FAIL_MM'], 2, 2], [209, ['DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_BURST_ROWS'], 2, 3], [210, ['DEFAULT_BURST_ROWS', 'DEFAULT_MAX_SATURATION_PCT'], 2, 4], [211, ['DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR'], 2, 5], [212, ['DEFAULT_STALE_GAP_FACTOR', 'TORQUE_COLUMNS'], 2, 6], [213, ['TORQUE_COLUMNS', 'FROZEN_COLUMNS'], 2, 7], [214, ['FROZEN_COLUMNS', 'REQUIRED_COLUMNS'], 2, 8], [215, ['REQUIRED_COLUMNS', 'TORQUE_COLUMNS'], 2, 9], [216, ['TORQUE_COLUMNS', 'DataError'], 2, 10]], [[1071, ['indent', 'print'], 2, 865], [1072, ['print', 'render_text'], 2, 866], [1073, ['render_text', 'results', 'thresholds'], 3, 867], [1074, ['thresholds', 'any'], 2, 868], [1075, ['any', 'anomalies'], 2, 869], [1076, ['anomalies', 'r', 'r'], 3, 870], [1077, ['r', 'results', '__name__'], 3, 871], [1078, ['__name__', 'exit'], 2, 872], [1079, ['exit', 'sys'], 2, 873], [1080, ['sys', 'main'], 2, 874]], [[1, 1, 8, 8.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 16, 8.0, 8.0, 2.0, 0.0, 1.0], [4, 4, 32, 8.0, 16.0, 2.0, 0.0, 1.0], [8, 8, 64, 8.0, 32.0, 2.0, 0.0, 1.0], [16, 16, 128, 8.0, 64.0, 2.0, 0.0, 1.0], [32, 29, 232, 7.25, 104.0, 1.8125, -0.75, 0.90625], [64, 60, 490, 7.65625, 258.0, 2.112068965517, 0.40625, 1.056034482759], [128, 120, 1030, 8.046875, 540.0, 2.102040816327, 0.390625, 1.051020408163], [256, 226, 1984, 7.75, 954.0, 1.926213592233, -0.296875, 0.963106796117], [1063, 875, 8451, 7.950141110066, 6467.0, 4.259576612903, 0.200141110066, 1.025824659363]], [['fixed-length', 8504, 53, 0.006232361242, 0.993767638758], ['literal-only', 9567, 1116, 0.11665098777, 0.88334901223], ['bytes8', 8504, 53, 0.006232361242, 0.993767638758]], [True, 1063, 8451, 3, 1081], [['lz77', 8198.0, 253.0, 1.030861185655, -253.0], ['adaptive-huffman', 9051.0, -600.0, 0.933708982433, 600.0], ['elias-delta', 9832.0, -1381.0, 0.859540276648, 1381.0], ['elias-gamma', 10489.0, -2038.0, 0.805701210792, 2038.0], ['elias-omega', 11008.0, -2557.0, 0.767714389535, 2557.0], ['package-merge', 7606.0, 845.0, 1.111096502761, -845.0], ['golomb', 7701.0, 750.0, 1.097389949357, -750.0], ['huffman', 7606.0, 845.0, 1.111096502761, -845.0], ['shannon-length', 8237.0, 214.0, 1.025980332645, -214.0], ['fixed', 8504.0, -53.0, 0.993767638758, 53.0], ['bytes8', 8504.0, -53.0, 0.993767638758, 53.0], ['arithmetic-ideal', 7576.473636285627, 874.526363714373, 1.115426569892, -874.526363714373], ['arithmetic-terminated', 7578.473636285627, 872.526363714373, 1.115132202814, -872.526363714373], ['tans', 7594.0, 857.0, 1.112852251778, -857.0], ['rans', 7608.0, 843.0, 1.110804416404, -843.0], ['dmc', 11801.153584620093, -3350.153584620093, 0.716116432127, 3350.153584620093], ['repair', 8748.0, -297.0, 0.966049382716, 297.0], ['ctw', 7756.550548993906, 694.449451006094, 1.089530706545, -694.449451006094], ['ppm', 7843.040885569138, 607.959114430862, 1.077515739533, -607.959114430862], ['bwt-mtf', 7236.36542113873, 1214.63457886127, 1.167851470755, -1214.63457886127], ['lz78', 9533.0, -1082.0, 0.886499527956, 1082.0]]], [[['fixed-final-width', 1063, 207, 9625, 9.054562558796, 1.10442144873, 1.138918471187, True, 875, 1081], ['initial-fixed-width', 1063, 207, 7000, 6.585136406397, -1.365004703669, 0.828304342681, True, 875, 1081], ['code-value-width', 1063, 207, 6508, 6.122295390405, -1.827845719661, 0.77008638031, True, 875, 1081], ['cap-256-freeze', 1063, 207, 8448, 7.947318908749, -0.002822201317, 0.999645012425, True, 1056, 256], ['cap-512-freeze', 1063, 207, 8878, 8.351834430856, 0.40169332079, 1.050526564904, True, 992, 512], ['cap-1024-freeze', 1063, 207, 8394, 7.896519285042, -0.053621825024, 0.993255236067, True, 875, 1024], ['cap-4096-freeze', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['cap-256-reset', 1063, 207, 7640, 7.187206020696, -0.76293508937, 0.904035025441, False, 955, 230], ['cap-512-reset', 1063, 207, 8004, 7.529633113829, -0.420507996237, 0.94710685126, False, 906, 502], ['cap-1024-reset', 1063, 207, 8340, 7.845719661336, -0.10442144873, 0.986865459709, False, 881, 270], ['cap-4096-reset', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['init-freq-desc', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['init-first-occurrence', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['codes-offset-plus1', 1063, 207, 8454, 7.952963311383, 0.002822201317, 1.000354987575, True, 875, 1081], ['max-phrase-2', 1063, 207, 8660, 8.146754468485, 0.19661335842, 1.024730801089, True, 894, 1100], ['max-phrase-4', 1063, 207, 8473, 7.970837253057, 0.020696142992, 1.00260324222, True, 877, 1083], ['max-phrase-8', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['max-phrase-16', 1063, 207, 8451, 7.950141110066, 0.0, 1.0, True, 875, 1081], ['reversed', 1063, 207, 8572, 8.063969896519, 0.113828786453, 1.014317832209, True, 886, 1092], ['hapax-merged', 1063, 170, 8175, 7.690498588899, -0.259642521167, 0.96734114306, True, 860, 1029], ['hapax-removed', 1025, 169, 7928, 7.734634146341, -0.215506963724, 0.972892686967, True, 836, 1004], ['dis-merged', 1063, 170, 8175, 7.690498588899, -0.259642521167, 0.96734114306, True, 860, 1029], ['cap-2-overflow', 1063, 208, 5176, 4.869238005644, -3.080903104421, 0.612471896817, True, 553, 760], ['cap-5-overflow', 1063, 208, 7506, 7.061147695202, -0.888993414864, 0.888178913738, True, 786, 993], ['cap-10-overflow', 1063, 208, 8366, 7.870178739417, -0.079962370649, 0.989942018696, True, 867, 1074]], [['N-half', 15.900282220132, 7.950141110066, 2.0], ['N-double', 3.975070555033, -3.975070555033, 0.5], ['V=V1-initial-width', 7938.0, -513.0, 0.939297124601], ['V=V-V1-initial-width', 8337.0, -114.0, 0.986510472133]]], [['append-hapax', 1064, 208, 8465, 7.955827067669, 0.005685957603, 1.000715202098, True, 876, 1083], ['remove-first-hapax', 1062, 206, 8437, 7.944444444444, -0.005696665621, 0.999283451005, True, 874, 1079]], [7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -1.032599335649, -0.673192766036, -0.880360929789, -0.676698945897, -0.717085597149, -0.82269648515, -0.73433952485, -1.019769721095, -0.671018810436, -0.952320671713, -0.769252861071, -0.849271676974, -0.946190748603, -0.676343865126, -0.68290571449, -0.69229987938, -0.651436369978, -0.646016182133, -0.642108738051, -0.644463351427, -1.327489728959, 0.870115596522, 0.915323167637, 0.889264741644, 0.914882146552, 0.909802154802, 0.896518002164, 0.907631887952, 0.871729355872, 0.915596616318, 0.880213362439, 0.903240351282, 0.893175270072, 0.880984408264, 0.914926810007, 0.9141014348, 0.912919799813, 0.918059772656, 0.918741545189, 0.919233038865, 0.918936866339, 0.833023123668, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -25.134397474094, -16.386117997653, -21.428777615942, -16.471461572064, -17.454509023448, -20.025173118384, -17.874485157315, -24.822113105407, -16.33320196114, -23.180342519395, -18.724307193265, -20.672037212908, -23.03113467214, -16.462818586421, -16.622539907537, -16.851202338477, -15.856547730404, -15.724615478484, -15.629504771686, -15.686818181111, -32.312295135718, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -22.253887826067, -23.157546362653, -2.339635709416, -4.298278855967, -19.019803343555, -32.629741484604, -11.590828205158, 120.111861830054, 5.929282082885, -12.303887826067, -12.303887826067, -217.743775495314, -240.954911419504, -247.109155935192, 0.910013999288, 0.906359958324, 0.990539430132, 0.982619444871, 0.923091369445, 0.868058113556, 0.95313123337, 1.485685295471, 1.023975692962, 0.950247899723, 0.950247899723, 0.119529509182, 0.025672772322, 0.000787419448], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.04378180097, 0.04378180097, 9.736842105263, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.083067092652, 0.126848893622, 8.775, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.086380310022, 0.213229203645, 9.012345679012, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.093637833787, 0.306867037431, 8.601449275362, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.086222537767, 0.393089575198, 8.572549019608, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.044965092888, 0.438054668087, 7.916666666667, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.113872125587, 0.551926793673, 7.637566137566, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.040054431428, 0.591981225102, 8.4625, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.056778290538, 0.648759515639, 7.616402116402, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.021614799038, 0.670374314677, 6.088888888889, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.329625685323, 1.0, 7.330701754386, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 16, 10, 98.5, 0.011655425393, 7.128412745045, 0.000968120129, 1.000135829905, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.121969723319, -0.005474901597, 0.999231856312, 7.995224450812, 0.045083340746, 1.005670759817, 8371], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 5, 57.0, 0.006744763933, 7.127596063263, 0.000151438347, 1.000021247215, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117256636676, -0.01018798824, 0.998570597349, 7.962998102467, 0.012856992401, 1.001617203044, 8393], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 5, 61.5, 0.007277245296, 7.127596063263, 0.000151438347, 1.000021247215, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117256636676, -0.01018798824, 0.998570597349, 7.931688804554, -0.018452305512, 0.997678996479, 8360], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 4, 64.333333333333, 0.00761251134, 7.127596063263, 0.000151438347, 1.000021247215, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117256636676, -0.01018798824, 0.998570597349, 7.942125237192, -0.008015872874, 0.998991732, 8371], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 3, 44.0, 0.00520648444, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.929990539262, -0.020150570804, 0.997465381995, 8382], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 26.0, 0.003076558987, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 46.333333333333, 0.005482585887, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.96875, 0.018608889934, 1.002340699326, 8415], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 25.5, 0.003017394391, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.925401322002, -0.024739788064, 0.996888132208, 8393], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 29.0, 0.003431546563, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 4, 30.0, 0.003549875754, 7.126730070289, -0.000714554627, 0.999899746029, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117785598969, -0.009659025947, 0.998644812208, 7.974480151229, 0.024339041163, 1.003061460272, 8437], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 9, 43.166666666667, 0.00510787678, 7.127747316486, 0.00030269157, 1.000042468456, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117563894973, -0.009880729943, 0.99861370653, 8.001899335233, 0.051758225167, 1.006510353018, 8426], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 22, 16, 134.833333333333, 0.015954719363, 7.128857367141, 0.001412742225, 1.000198211603, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.129669742183, 0.002225117267, 1.000312190046, 8.051873198847, 0.101732088781, 1.012796262025, 8382], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 15, 8, 102.5, 0.012128742161, 7.12832211318, 0.000877488264, 1.000123114007, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.120974321339, -0.006470303577, 0.999092198689, 7.966603053435, 0.016461943369, 1.002070647947, 8349], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 1, 122.0, 0.014436161401, 7.128007058734, 0.000562433818, 1.000078911005, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118584036956, -0.00886058796, 0.998756835244, 7.90199809705, -0.048143013015, 0.993944382578, 8305], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 25.0, 0.002958229795, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003549875754, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 48.0, 0.005679801207, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.922495274102, -0.027645835964, 0.99652259808, 8382], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 1, 75.0, 0.008874689386, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117103515081, -0.010341109835, 0.99854911397, 7.903317535545, -0.046823574521, 0.994110346738, 8338], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005916459591, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.922495274102, -0.027645835964, 0.99652259808, 8382], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 59.5, 0.007040586913, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.9375, -0.012641110066, 0.998409951485, 8382], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 11, 4, 105.0, 0.01242456514, 7.12812039595, 0.000675771034, 1.000094812527, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.119274698795, -0.008169926121, 0.998853736991, 7.92, -0.030141110066, 0.996208732694, 8316], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 11, 79.166666666667, 0.009367727685, 7.128224996935, 0.000780372019, 1.000109488331, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.120073884529, -0.007370740387, 0.998965864938, 7.990467111535, 0.040326001469, 1.005072362982, 8382], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 55.0, 0.00650810555, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.929990539262, -0.020150570804, 0.997465381995, 8382], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 25.0, 0.002958229795, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.949056603774, -0.001084506292, 0.999863586535, 8426], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 5, 111.333333333333, 0.013173983355, 7.128224996935, 0.000780372019, 1.000109488331, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.120073884529, -0.007370740387, 0.998965864938, 7.938036224976, -0.01210488509, 0.99847739997, 8327], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 33.0, 0.00390486333, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 43.0, 0.005088155248, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 59.5, 0.007040586913, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.9375, -0.012641110066, 0.998409951485, 8382], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 28.0, 0.003313217371, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 58.5, 0.006922257721, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.9375, -0.012641110066, 0.998409951485, 8382], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 38.0, 0.004496509289, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 22.5, 0.002662406816, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.949056603774, -0.001084506292, 0.999863586535, 8426], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 50.5, 0.005975624186, 7.127231076857, -0.000213548059, 0.999970038623, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117123199541, -0.010321425375, 0.998551875754, 7.958333333333, 0.008192223267, 1.001030450045, 8404], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 4, 45.0, 0.005324813632, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.947916666667, -0.002224443399, 0.999720200765, 8393], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 48.333333333333, 0.005719244271, 7.127231076857, -0.000213548059, 0.999970038623, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117123199541, -0.010321425375, 0.998551875754, 7.947916666667, -0.002224443399, 0.999720200765, 8393], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 4, 54.0, 0.006389776358, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117103515081, -0.010341109835, 0.99854911397, 7.934597156398, -0.015543953668, 0.998044820406, 8371], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 30.0, 0.003549875754, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 33.333333333333, 0.003944306394, 7.126386823606, -0.00105780131, 0.999851587579, 7.936911487759, -0.013229622307, 0.998335926102, 8429, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004259850905, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 8, 97.5, 0.011537096202, 7.128224996935, 0.000780372019, 1.000109488331, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.120073884529, -0.007370740387, 0.998965864938, 7.979980934223, 0.029839824157, 1.00375337038, 8371], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 38.0, 0.004496509289, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 71.0, 0.008401372619, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.927083333333, -0.023057776733, 0.997099702205, 8371], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 23.0, 0.002721571412, 7.125925218149, -0.001519406767, 0.99978682307, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.119570541639, -0.007874083276, 0.998895244552, 7.949056603774, -0.001084506292, 0.999863586535, 8426], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003549875754, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 36.0, 0.004259850905, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.925401322002, -0.024739788064, 0.996888132208, 8393], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 37.0, 0.004378180097, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 20, 6, 149.0, 0.01763104958, 7.128724701803, 0.001280076887, 1.000179598293, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.126800514539, -0.000644110377, 0.99990962955, 7.941514860978, -0.008626249088, 0.998914956481, 8283], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 79.0, 0.009348006153, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117103515081, -0.010341109835, 0.99854911397, 7.913744075829, -0.036397034236, 0.995421837961, 8349], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 24.0, 0.002839900603, 7.125925218149, -0.001519406767, 0.99978682307, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.119570541639, -0.007874083276, 0.998895244552, 7.949056603774, -0.001084506292, 0.999863586535, 8426], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 6, 61.5, 0.007277245296, 7.127747316486, 0.00030269157, 1.000042468456, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117563894973, -0.009880729943, 0.99861370653, 7.949667616334, -0.000473493732, 0.999940442097, 8371], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 3, 25.0, 0.002958229795, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.966949952786, 0.01680884272, 1.002114282311, 8437], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 10, 9, 81.666666666667, 0.009663550665, 7.12812039595, 0.000675771034, 1.000094812527, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.119274698795, -0.008169926121, 0.998853736991, 7.972380952381, 0.022239842315, 1.002797414789, 8371], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 29, 7, 223.0, 0.026387409774, 7.129240306227, 0.001795681311, 1.000251939006, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.141710869809, 0.014266244893, 1.002001593228, 7.925531914894, -0.024609195172, 0.996904558695, 8195], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 39.0, 0.004614838481, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.006851885113, 0.999138142956, 8404], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 50.0, 0.005916459591, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.922495274102, -0.027645835964, 0.99652259808, 8382], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 53.0, 0.006271447166, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.940397350993, -0.009743759072, 0.998774391682, 8393], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 44.5, 0.005265649036, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.006851885113, 0.999138142956, 8404], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 30.0, 0.003549875754, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 4, 69.0, 0.008164714235, 7.127596063263, 0.000151438347, 1.000021247215, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117256636676, -0.01018798824, 0.998570597349, 7.952561669829, 0.002420559763, 1.000304467522, 8382], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 31.5, 0.003727369542, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 2, 70.0, 0.008283043427, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117103515081, -0.010341109835, 0.99854911397, 7.945023696682, -0.005117413383, 0.999356311629, 8382], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 4, 92.0, 0.010886285647, 7.128007058734, 0.000562433818, 1.000078911005, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118584036956, -0.00886058796, 0.998756835244, 7.933396764986, -0.01674434508, 0.997893830456, 8338], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 46.833333333333, 0.005541750483, 7.127231076857, -0.000213548059, 0.999970038623, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117123199541, -0.010321425375, 0.998551875754, 7.947916666667, -0.002224443399, 0.999720200765, 8393], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 4, 26.5, 0.003135723583, 7.126730070289, -0.000714554627, 0.999899746029, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117785598969, -0.009659025947, 0.998644812208, 7.974480151229, 0.024339041163, 1.003061460272, 8437], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 55.0, 0.00650810555, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.940397350993, -0.009743759072, 0.998774391682, 8393], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 65.0, 0.007691397468, 7.127231076857, -0.000213548059, 0.999970038623, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117123199541, -0.010321425375, 0.998551875754, 7.916666666667, -0.033474443399, 0.995789452925, 8360], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 47.0, 0.005561472015, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.96875, 0.018608889934, 1.002340699326, 8415], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 3, 41.833333333333, 0.004950104524, 7.127003605181, -0.000441019735, 0.999938123723, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117339793097, -0.010104831819, 0.998582264423, 7.950804162725, 0.000663052659, 1.00008340137, 8404], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 2, 38.333333333333, 0.004535952353, 7.126730070289, -0.000714554627, 0.999899746029, 7.936911487759, -0.013229622307, 0.998335926102, 8429, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 80.0, 0.009466335345, 7.127596063263, 0.000151438347, 1.000021247215, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117256636676, -0.01018798824, 0.998570597349, 7.931688804554, -0.018452305512, 0.997678996479, 8360], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 8, 68.166666666667, 0.008066106575, 7.128007058734, 0.000562433818, 1.000078911005, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118584036956, -0.00886058796, 0.998756835244, 7.996194100856, 0.04605299079, 1.005792726211, 8404], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003549875754, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 19, 13, 108.0, 0.012779552716, 7.12865317034, 0.001208545425, 1.000169562233, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.125474049226, -0.001970575689, 0.999723522834, 8.007662835249, 0.057521725183, 1.007235308705, 8360], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 33.0, 0.00390486333, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 4, 2, 40.0, 0.004733167672, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.006851885113, 0.999138142956, 8404], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 25.0, 0.002958229795, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.928301886792, -0.021839223273, 0.997252976649, 8404], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 34.0, 0.004023192522, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 53.0, 0.006271447166, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 35, 12, 290.0, 0.034315465625, 7.129499871151, 0.002055246235, 1.000288356675, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.154141406987, 0.026696782071, 1.003745631636, 7.971789883268, 0.021648773203, 1.002723067792, 8195], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 2, 38.333333333333, 0.004535952353, 7.126730070289, -0.000714554627, 0.999899746029, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117785598969, -0.009659025947, 0.998644812208, 7.953686200378, 0.003545090312, 1.000445915395, 8415], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 1, 61.5, 0.007277245296, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.9375, -0.012641110066, 0.998409951485, 8382], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.928301886792, -0.021839223273, 0.997252976649, 8404], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 10, 5, 77.0, 0.009111347769, 7.127883390799, 0.000438765883, 1.000061560055, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118010407565, -0.009434217351, 0.998676353469, 7.946768060837, -0.003373049229, 0.999575724609, 8360], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 4, 52.5, 0.00621228257, 7.127231076857, -0.000213548059, 0.999970038623, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117123199541, -0.010321425375, 0.998551875754, 7.947916666667, -0.002224443399, 0.999720200765, 8393], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 4, 60.5, 0.007158916105, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117103515081, -0.010341109835, 0.99854911397, 7.945023696682, -0.005117413383, 0.999356311629, 8382], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 3, 50.5, 0.005975624186, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.927083333333, -0.023057776733, 0.997099702205, 8371], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 54.0, 0.006389776358, 7.127231076857, -0.000213548059, 0.999970038623, 7.936911487759, -0.013229622307, 0.998335926102, 8429, 7.117123199541, -0.010321425375, 0.998551875754, 7.9375, -0.012641110066, 0.998409951485, 8382], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 2, 75.0, 0.008874689386, 7.127596063263, 0.000151438347, 1.000021247215, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117256636676, -0.01018798824, 0.998570597349, 7.931688804554, -0.018452305512, 0.997678996479, 8360], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 38.0, 0.004496509289, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 43.0, 0.005088155248, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.006851885113, 0.999138142956, 8404], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 1, 43.0, 0.005088155248, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.943289224953, -0.006851885113, 0.999138142956, 8404], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 48.0, 0.005679801207, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 33.0, 0.00390486333, 7.126386823606, -0.00105780131, 0.999851587579, 7.936911487759, -0.013229622307, 0.998335926102, 8429, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004733167672, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 4, 120.0, 0.014199503017, 7.128224996935, 0.000780372019, 1.000109488331, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.120073884529, -0.007370740387, 0.998965864938, 7.927550047664, -0.022591062401, 0.997158407368, 8316], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 41.0, 0.004851496864, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 2, 117.0, 0.013844515442, 7.128224996935, 0.000780372019, 1.000109488331, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.120073884529, -0.007370740387, 0.998965864938, 7.917063870353, -0.033077239713, 0.995839414766, 8305], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 30.0, 0.003549875754, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004733167672, 7.126386823606, -0.00105780131, 0.999851587579, 7.936911487759, -0.013229622307, 0.998335926102, 8429, 7.118506160317, -0.008938464599, 0.998745908938, 7.915014164306, -0.03512694576, 0.995581594682, 8382], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 47.0, 0.005561472015, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 55.0, 0.00650810555, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.940397350993, -0.009743759072, 0.998774391682, 8393], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 47.0, 0.005561472015, 7.126730070289, -0.000714554627, 0.999899746029, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117785598969, -0.009659025947, 0.998644812208, 7.932892249527, -0.017248860538, 0.997830370518, 8393], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 32.5, 0.003845698734, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 34.5, 0.004082357118, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 26, 5, 227.833333333333, 0.026959334201, 7.129089192184, 0.001644567268, 1.000230737291, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.136196183528, 0.008751558613, 1.00122786764, 7.881388621022, -0.068752489044, 0.991352041669, 8173], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 6, 37.333333333333, 0.004417623161, 7.127231076857, -0.000213548059, 0.999970038623, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117123199541, -0.010321425375, 0.998551875754, 7.989583333333, 0.039442223267, 1.004961197886, 8437], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 6, 3, 55.0, 0.00650810555, 7.127231076857, -0.000213548059, 0.999970038623, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117123199541, -0.010321425375, 0.998551875754, 7.927083333333, -0.023057776733, 0.997099702205, 8371], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 24, 11, 185.333333333333, 0.021930343549, 7.128978219586, 0.00153359467, 1.000215167532, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.132808162422, 0.005363537506, 1.000752519001, 7.961501443696, 0.01136033363, 1.00142894742, 8272], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 9, 4, 78.0, 0.009229676961, 7.127747316486, 0.00030269157, 1.000042468456, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117563894973, -0.009880729943, 0.99861370653, 7.949667616334, -0.000473493732, 0.999940442097, 8371], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 1, 53.0, 0.006271447166, 7.127003605181, -0.000441019735, 0.999938123723, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117339793097, -0.010104831819, 0.998582264423, 7.940397350993, -0.009743759072, 0.998774391682, 8393], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 31, 21, 195.833333333333, 0.023172800063, 7.129332450024, 0.001887825108, 1.000264867033, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.145656044028, 0.018211419112, 1.002555111975, 8.058139534884, 0.107998424818, 1.013584466404, 8316], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 1, 25.5, 0.003017394391, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 2, 30.0, 0.003549875754, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.935788479698, -0.014352630368, 0.998194669734, 8404], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 5, 23.166666666667, 0.002741292944, 7.127003605181, -0.000441019735, 0.999938123723, 7.967984934087, 0.017843824021, 1.002244466328, 8462, 7.117339793097, -0.010104831819, 0.998582264423, 7.971617786187, 0.021476676121, 1.002701420745, 8426], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 27.0, 0.003194888179, 7.125925218149, -0.001519406767, 0.99978682307, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.119570541639, -0.007874083276, 0.998895244552, 7.938679245283, -0.011461864783, 0.998558281592, 8415], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 1, 35.0, 0.004141521713, 7.126386823606, -0.00105780131, 0.999851587579, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.118506160317, -0.008938464599, 0.998745908938, 7.946175637394, -0.003965472672, 0.999501207259, 8415], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 2, 54.0, 0.006389776358, 7.127231076857, -0.000213548059, 0.999970038623, 7.957627118644, 0.007486008578, 1.000941619586, 8451, 7.117123199541, -0.010321425375, 0.998551875754, 7.947916666667, -0.002224443399, 0.999720200765, 8393], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 3, 73.0, 0.008638031002, 7.127596063263, 0.000151438347, 1.000021247215, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.117256636676, -0.01018798824, 0.998570597349, 7.931688804554, -0.018452305512, 0.997678996479, 8360], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 40.0, 0.004733167672, 7.126386823606, -0.00105780131, 0.999851587579, 7.947269303202, -0.002871806864, 0.999638772844, 8440, 7.118506160317, -0.008938464599, 0.998745908938, 7.925401322002, -0.024739788064, 0.996888132208, 8393]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.006025194368, -0.011461864783, -0.068752489044, 0.107998424818], [0.000339918854, -0.002871806864, -0.013229622307, 0.017843824021]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Path', 'Sequence', 'TORQUE_COLUMNS', '_parse_finite', '_runs', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'checks', 'closure', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'default', 'detail', 'dict', 'encoding', 'entry', 'events', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'int', 'isolated', 'list', 'missed', 'missing', 'missing_events', 'ok', 'outcome', 'part', 'payload', 'positive', 'print', 'raw', 'reader', 'row', 'row_number', 'rows', 'saturated', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_rows', 'str', 'taus', 'triage_seed', 'tuple', 'unsorted', 'verified', 'warn_only'], ['SeedTriage', 'clean', 'closure_breach_episodes', 'column', 'current', 'd', 'deltas', 'exc', 'float', 'frozen_rows', 'get', 'isinstance', 'join', 'json', 'key', 'lengths', 'lines', 'main', 'max_saturation_pct', 'pose', 'previous', 'result', 'results', 'results_dir', 'saturated_rows', 'saturation_bursts', 'stale_gap_factor', 'stale_nonincreasing_t', 'times', 'torque_cap', 'v', 'value'], ['cubes', 'len', 'name', 'range'], ['DataError', 'Optional', 'Thresholds', '_write_fixture', 'add_argument', 'append', 'check', 'directory', 'help', 'i', 'max', 'missed_pick', 'parser', 'path', 'r', 'sum', 'thresholds', 'type'], ['anomalies', 'triage']])
        self.assertEqual(self.band_counts, [0, 73, 32, 4, 18, 2])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 35, 12, 0.021648773203, -0.002871806864], ['triage', 31, 5.099729571144, 31, 21, 0.107998424818, 0.007486008578], ['int', 29, 5.195944886404, 29, 7, -0.024609195172, 0.007486008578], ['str', 26, 5.35348616339, 26, 5, -0.068752489044, -0.002871806864], ['thresholds', 24, 5.46896338081, 24, 11, 0.01136033363, 0.017843824021], ['anomalies', 22, 5.594494262894, 22, 16, 0.101732088781, 0.007486008578], ['float', 20, 5.731997786644, 20, 6, -0.008626249088, -0.002871806864], ['path', 19, 5.805998368088, 19, 13, 0.057521725183, 0.017843824021], ['DataError', 16, 6.053925881531, 16, 10, 0.045083340746, -0.002871806864], ['append', 15, 6.147035285923, 15, 8, 0.016461943369, 0.007486008578]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['TORQUE_COLUMNS', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['_runs', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864], ['bad', 3, 8.46896338081, 3, 1, -0.011461864783, -0.002871806864], ['beside_script', 3, 8.46896338081, 3, 0, -0.011461864783, -0.002871806864]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-lzw" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

