"""Identifier-tans parity for kinematics.py (Issue #6680, static, no sim).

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
Primary tANS/FSE: alphabet ascending identifier; table L=4096 if
V<=4096 else smallest power of two >=2V, R=log2 L, states [L,2L).
Quantized q_i>=1 sum q_i=L: q_i=1 plus distribute Rr=L-V by largest
remainder of Rr*f_i/N (floor, remaining by fractional part desc,
f_i desc, identifier asc). Cumulative C_i alphabet order. Spread:
slot s rank r=(s*2654435761) mod L; slot symbol is identifier whose
[C_i,C_i+q_i) contains r. Decode table slot s symbol a, occurrence
j earlier slots of a, t=q_a+j, nbBits=R-floor(log2 t), next-state
interval [t<<nbBits,(t+1)<<nbBits); state x=L+s outputs a, reads
nbBits v, next x=(t<<nbBits)+v. Encode x_N..x_1 reverse: cur=L;
token a, unique j whose interval contains cur, emit nbBits value
cur-(t<<nbBits) on stack, cur=L+slot_j(a). Initial state offset
cur-L charged R bits. B_tans=R+E, E=sum nbBits. Decode check True:
initial state, popping emitted in reverse stack order, sequence
equals original, final state L, consumed E.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,L,R,quant,
spread,decode,encprof,comparisons].
quant [L1,L2,KL(p||q/L),KL(q/L||p),JS (bits),max abs error,id,
max relative error,id,count q_i==1,H_q,cross-entropy
-sum p_i log2(q_i/L) (primary ideal bits/token),cross-H_bits,
ratio,efficiency,top-10 rows,bottom-10 rows] rows [id,f_i,q_i,
C_i,p_i,q_i/L,abs diff,relative diff,ideal bits -log2(q_i/L)]
top f desc id asc, bottom f asc id asc.
spread [q_i alphabet order,slot counts alphabet order,counts==q,
first-10 slots,last-10 slots [s,r,symbol],run count,max run,mean
run,adjacent-equal pairs,share of L-1,top-10 gap rows
[id,q,mean gap,min gap,max gap] successive slots].
decode [nbBits rows over L slots [nbBits,count,share,weighted
sum p_a/q_a over slots,frequency-weighted share sum f_a over slots
/ sum f_slot over all slots],nbBits stats [mean,median type-7,
pop std,min,max],weighted mean sum_slots (p_a/q_a)nbBits,weighted
mean sum_a p_a mean-slot-nbBits(a) (equal by construction),
top-10 rows,bottom-10 rows [id,q,nbBits min,max,mean over slots]].
encprof [initial state,end state L,E,B_tans,B_tans/N (primary),
redundancy vs H_bits,ratio,efficiency H_bits/(B_tans/N),E/N,
per-token nbBits rows [nbBits,count,share],stats,deciles type-7,
state visits [distinct,max visits,states at max,visited once,
visit entropy nats] over initial+each decode next state (N+1),
first-10 encoded rows,last-10,prefix ideal,prefix actual,
decode_ok,final decode state,bits consumed] encoded rows
[position 1-based original,token,q,j,slot,nbBits,emitted value,
state before,state after]; prefix rows k sorted unique
[1,2,4,8,16,32,64,128,256] cap k<=N plus k=N: ideal
[k,sum -log2(q/L),per token,successive diff/ratio] (first 0.0),
actual [k,sum nbBits first-k decode tokens,per token,diff/ratio].
comparisons [[label,total,B_tans-total,B_tans/total,total-B_tans]]
vs fixed N*ceil(log2 V) (0 if V<=1),8N,Huffman total,arithmetic
L_ideal=N*H_bits,terminated +2,LZ78 bits,BWT-MTF total (sentinel
BWT MTF order-0 entropy as previously pinned),PPM total (K=2
PPM-C),CTW total (D=2 KT alpha=0.5),Re-Pair B_fixed,DMC total
(alpha0=0.5,T=4,beta=0.5),rANS total (M=4096,Lstate=1<<23)
as previously pinned.
variants rows [label,N',V',L used,L replaced (L<V -> smallest
pow2>=2V),cross-entropy bits/token,B_tans/N',E,initial state,
decode_ok,B_tans/N' delta vs primary,ratio] (transformed sequence
own N'/V'): L 256/1024/16384/65536; allocation pure largest
remainder of L*f_i/N q_i=max(1,floor) then remove excess from
largest q_i (tie id desc, q_i>1) / add deficit by largest
remainder (frac desc,f desc,id asc, cycling); spread multiplier
1,1531,40503,bit-reversal rank; alphabet freq-desc id-asc;
encode forward (decode check = reversed original); end state
L+L//2,2L-1; no initial-state charge B=E; 2R charge; reversed;
hapax-merged; hapax-removed; dis-merged (f_i<2 merged);
cap k=2,5,10 overflow symbol.
N/V rows: B_tans denominator N/2,2N [label,value,delta,ratio];
fixed-length charge V replaced V_1 / V-V_1 [label,total,delta vs
fixed total,ratio].
sens variant rows: append one new hapax occurrence; remove sole
occurrence of alphabetically first hapax type (identity if V_1==0).
comparators [rANS bits/token,E,DMC bits/token,states,Re-Pair
B_rep/N,G/N,CTW D=2 bits/token,PPM K=2 PPM-C bits/token,
escapes/token,BWT-MTF bits/token,R/M,LZ78 bits/token,normalized
complexity,Huffman L_huff (heap (weight,height,min-identifier,
creation-seq), V==1 length 1),redundancy L_huff-H_bits,Shannon
expected sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits,
arithmetic L_ideal/N,(L_ideal+2)/N,adaptive arithmetic bits/token
alpha=0.5 (known alphabet V, counts start alpha, update after
token),simple-good-turing H_sgt,H_full,stupid-backoff H_sb K0=5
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
vs B_tans/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_tans/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,tANS ideal-bits share (sum
f_i*-log2(q_i/L) over f_i==k / total ideal bits),cum,mean ideal
bits/token in class,mean q_i in class,mean emitted nbBits/token
in class] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,q_i,ideal bits,ideal total,share total ideal,loo H_bits,
delta,ratio,B_tans/N',delta,ratio,cross-entropy,delta,ratio,E,
delta,ratio,lot H_bits,delta,ratio,B_tans/N',delta,ratio,
cross-entropy,delta,ratio,E,delta,ratio,emitted nbBits total,
mean] loo=remove first occurrence rebuilt, lot=exclude all
occurrences rebuilt.
Agg count+mean/median/min/max lot B_tans/N delta,loo B_tans/N
delta; lot B_tans/N bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),
[0,0.01),[0.01,0.1),[0.1,inf); top/bottom-10 eligible incl
f_i,self-information,q_i,ideal bits,lot/loo B_tans/N delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-tans anchors in repo Markdown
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
    prim=tans_full(seq); B_tans=prim["B"]; bpt0=prim["bpt"]
    qmap=prim["q"]; Cmap=prim["C"]; L0=prim["L"]; R0=prim["R"]
    ideal={a:-math.log(qmap[a]/L0,2) for a in qmap} if L0 else {}
    ideal_list=[ideal[t] for t in seq]
    emit_tot=prim["emit_tot"]
    def dist(vals):
        return [[k,v] for k,v in sorted(collections.Counter(vals).items())]
    def stats5(vals):
        if not vals: return [0.0,0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),r(min(vals)),r(max(vals))]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cumideal=0.0; cum_at={}
    for i,t in enumerate(seq,1):
        cumideal+=ideal[t]
        if i in ks: cum_at[i]=cumideal
    for k in ks:
        cur=[cum_at[k],div(cum_at[k],k)]
        row=[k,r(cur[0]),r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,b in zip(cur,prev): row+=[r(a-b),r(div(a,b))]
        prefix.append(row); prev=cur
    prefix_actual=[]; prev=None; cumact=0; cumact_at={}
    for i,nb in enumerate(prim["nb_by_pos"],1):
        cumact+=nb
        if i in ks: cumact_at[i]=cumact
    for k in ks:
        cur=[float(cumact_at[k]),div(cumact_at[k],k)]
        row=[k,cumact_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,b in zip(cur,prev): row+=[r(a-b),r(div(a,b))]
        prefix_actual.append(row); prev=cur
    def qrow(a):
        p=div(freq[a],total); qq=div(qmap[a],L0)
        return [a,freq[a],qmap[a],Cmap[a],r(p),r(qq),r(abs(qq-p)),
                r(div(abs(qq-p),p)),r(ideal[a])]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    L1=sum(abs(div(qmap[a],L0)-div(freq[a],total)) for a in freq)
    L2=math.sqrt(sum((div(qmap[a],L0)-div(freq[a],total))**2 for a in freq))
    KLpq=sum(div(freq[a],total)*math.log(div(freq[a],total)/div(qmap[a],L0),2)
             for a in freq) if total else 0.0
    KLqp=sum(div(qmap[a],L0)*math.log(div(qmap[a],L0)/div(freq[a],total),2)
             for a in freq) if total else 0.0
    JS=0.0
    for a in freq:
        p=div(freq[a],total); qq=div(qmap[a],L0); m=0.5*(p+qq)
        JS+=0.5*p*math.log(p/m,2)+0.5*qq*math.log(qq/m,2)
    absdiff={a:abs(div(qmap[a],L0)-div(freq[a],total)) for a in freq}
    reldiff={a:div(absdiff[a],div(freq[a],total)) for a in freq}
    amax=max(absdiff,key=lambda a:(absdiff[a],a)) if freq else None
    rmax=max(reldiff,key=lambda a:(reldiff[a],a)) if freq else None
    cross=prim["cross"]
    quant=[r(L1),r(L2),r(KLpq),r(KLqp),r(JS),
           r(absdiff[amax]) if amax else 0.0,amax,
           r(reldiff[rmax]) if rmax else 0.0,rmax,
           sum(1 for a in freq if qmap[a]==1),
           r(prim["Hq"]),r(cross),r(cross-Hbits),r(div(cross,Hbits)),
           r(div(Hbits,cross)),
           [qrow(a) for a in ranked_ids[:10]],
           [qrow(a) for a in bottom_ids[:10]]]
    slot_symbol=prim["slot_symbol"]; ranks=prim["ranks"]
    slot_counts=collections.Counter(slot_symbol)
    runs=[]; run=1
    for i in range(1,len(slot_symbol)):
        if slot_symbol[i]==slot_symbol[i-1]: run+=1
        else: runs.append(run); run=1
    if slot_symbol: runs.append(run)
    adj=sum(1 for i in range(1,len(slot_symbol))
            if slot_symbol[i]==slot_symbol[i-1])
    def gap_row(a):
        sl=prim["slots_of"][a]
        gaps=[sl[i+1]-sl[i] for i in range(len(sl)-1)]
        return [a,qmap[a],r(mean(gaps)),min(gaps) if gaps else 0,
                max(gaps) if gaps else 0]
    spread_prof=[
        [qmap[a] for a in prim["alpha"]],
        [slot_counts[a] for a in prim["alpha"]],
        all(slot_counts[a]==qmap[a] for a in prim["alpha"]),
        [[s,ranks[s],slot_symbol[s]] for s in range(min(10,L0))],
        [[s,ranks[s],slot_symbol[s]]
         for s in range(max(0,L0-10),L0)],
        len(runs),max(runs) if runs else 0,r(mean(runs)),
        adj,r(div(adj,L0-1)),
        [gap_row(a) for a in ranked_ids[:10]]]
    nb_slot=prim["nb_slot"]
    nb_dist_rows=[]
    freq_weight_den=sum(freq[slot_symbol[s]] for s in range(L0))
    for nbv,cnt in dist(nb_slot):
        slots_nb=[s for s in range(L0) if nb_slot[s]==nbv]
        wpq=sum(div(freq[slot_symbol[s]],total)/qmap[slot_symbol[s]]
                for s in slots_nb)
        wfreq=div(sum(freq[slot_symbol[s]] for s in slots_nb),
                  freq_weight_den)
        nb_dist_rows.append([nbv,cnt,r(div(cnt,L0)),r(wpq),r(wfreq)])
    weighted_pq=sum((div(freq[slot_symbol[s]],total)
                     /qmap[slot_symbol[s]])*nb_slot[s] for s in range(L0))
    weighted_freq=sum(div(freq[a],total)*mean(
        [nb_slot[s] for s in prim["slots_of"][a]]) for a in freq)
    def nb_sym_row(a):
        vals=[nb_slot[s] for s in prim["slots_of"][a]]
        return [a,qmap[a],min(vals),max(vals),r(mean(vals))]
    decode_prof=[nb_dist_rows,stats5(nb_slot),r(weighted_pq),
                 r(weighted_freq),
                 [nb_sym_row(a) for a in ranked_ids[:10]],
                 [nb_sym_row(a) for a in bottom_ids[:10]]]
    nb_tok=prim["nb_by_pos"]; nb_tok_dist=dist(nb_tok)
    visit_counts=collections.Counter(prim["visits"])
    maxvis=max(visit_counts.values()) if visit_counts else 0
    visit_ent=entropy_p([c/len(prim["visits"])
                         for c in visit_counts.values()]) \
        if prim["visits"] else 0.0
    encprof=[prim["initial"],L0,prim["E"],r(B_tans),r(bpt0),
             r(bpt0-Hbits),r(div(bpt0,Hbits)),r(div(Hbits,bpt0)),
             r(div(prim["E"],total)),
             [[nbv,cnt,r(div(cnt,total))] for nbv,cnt in nb_tok_dist],
             stats5(nb_tok),
             [r(q(nb_tok,p/10)) for p in range(1,10)],
             [len(visit_counts),maxvis,
              sorted(s for s,c in visit_counts.items() if c==maxvis),
              sum(1 for c in visit_counts.values() if c==1),
              r(visit_ent)],
             prim["rows"][:10],prim["rows"][-10:],prefix,prefix_actual,
             prim["decode_ok"],prim["decode_final"],prim["consumed"]]
    comp_totals=[("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("huffman",float(huff_total)),("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits)),
                 ("bwt-mtf",float(bwt_total)),("ppm",float(ppm_total)),
                 ("ctw",float(ctw_total)),("repair",rep_total),
                 ("dmc",float(dmc_total)),("rans",float(rans_total))]
    comparisons=[[lab,r(tot),r(B_tans-tot),r(div(B_tans,tot)),r(tot-B_tans)]
                 for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          L0,R0,quant,spread_prof,decode_prof,encprof,comparisons]
    def variant_row(label,tokens,**kw):
        vm=tans_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["L"],vm["replaced"],
                r(vm["cross"]),r(vm["bpt"]),vm["E"],vm["initial"],
                vm["decode_ok"],r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0))]
    variants=[]
    for Lx in (256,1024,16384,65536):
        variants.append(variant_row(f"L-{Lx}",seq,L=Lx))
    variants.append(variant_row("alloc-pure-largest-remainder",seq,alloc="pure"))
    variants.append(variant_row("spread-mult-1",seq,spread="mult1"))
    variants.append(variant_row("spread-mult-1531",seq,spread="mult1531"))
    variants.append(variant_row("spread-mult-40503",seq,spread="mult40503"))
    variants.append(variant_row("spread-bit-reversal",seq,spread="bitrev"))
    variants.append(variant_row("alphabet-freq-desc",seq,alpha_order="freq"))
    variants.append(variant_row("encode-forward",seq,forward=True))
    variants.append(variant_row("end-L+L//2",seq,end_state=L0+L0//2))
    variants.append(variant_row("end-2L-1",seq,end_state=2*L0-1))
    variants.append(variant_row("no-initial-state-charge",seq,state_charge=0))
    variants.append(variant_row("state-charge-2R",seq,state_charge=2*R0))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",[t for t in seq if freq[t]>=2]))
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
        val=div(B_tans,Nx)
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
    comparators=([r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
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
    total_ideal=sum(ideal_list)
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        db=sum(freq[x]*ideal[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(qmap[x] for x in vs),v)),
                         r(div(sum(emit_tot[x] for x in vs),k*v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(freq[x]*ideal[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(qmap[x] for x in gt_ids),v_gt)),
                     r(div(sum(emit_tot[x] for x in gt_ids),tok_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        vm=tans_full(tokens)
        return Hb,vm["bpt"],vm["cross"],vm["E"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        itot=f*ideal[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,cr1,E1=seq_quantities(loo_tokens)
        Hb2,bpt2,cr2,E2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),qmap[v],
                       r(ideal[v]),r(itot),r(div(itot,total_ideal)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(cr1),r(cr1-cross),r(div(cr1,cross)),
                       E1,r(E1-prim["E"]),r(div(E1,prim["E"])),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),
                       r(cr2),r(cr2-cross),r(div(cr2,cross)),
                       E2,r(E2-prim["E"]),r(div(E2,prim["E"])),
                       emit_tot[v],r(div(emit_tot[v],f))])
    agg=[len(per_id),agg4([p[26] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[26]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[26]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[26]<0),
           sorted(p[0] for p in per_id if 0<=p[26]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[26]<0.1),
           sorted(p[0] for p in per_id if p[26]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[7],p[26],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[7],p[26],p[14]]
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


class TestKinematicsIdentTans(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 4096, 12, [0.006767918221, 0.001752360435, 6.5515332e-05, 6.5860779e-05, 1.642162e-05, 0.001423546331, 'np', 0.030517578125, 'shape', 0, 5.363344606374, 5.3532222265, 6.5515332e-05, 1.000012238635, 0.999987761515, [['np', 26, 524, 2331, 0.129353233831, 0.1279296875, 0.001423546331, 0.011005108173, 2.966576998463], ['p', 15, 303, 2855, 0.074626865672, 0.073974609375, 0.000652256297, 0.008740234375, 3.756826016527], ['array', 9, 182, 839, 0.044776119403, 0.04443359375, 0.000342525653, 0.007649739583, 4.492205359801], ['phi', 8, 162, 3219, 0.039800995025, 0.03955078125, 0.000250213775, 0.006286621094, 4.660149997115], ['u', 7, 142, 3913, 0.034825870647, 0.03466796875, 0.000157901897, 0.004534040179, 4.850252880495], ['qs', 6, 122, 3463, 0.029850746269, 0.02978515625, 6.5590019e-05, 0.002197265625, 5.069262662437], ['ValueError', 5, 102, 490, 0.024875621891, 0.02490234375, 2.6721859e-05, 0.00107421875, 5.327574658029], ['du', 5, 102, 1491, 0.024875621891, 0.02490234375, 2.6721859e-05, 0.00107421875, 5.327574658029], ['dz', 5, 102, 1593, 0.024875621891, 0.02490234375, 2.6721859e-05, 0.00107421875, 5.327574658029], ['h2', 5, 102, 1921, 0.024875621891, 0.02490234375, 2.6721859e-05, 0.00107421875, 5.327574658029]], [['__name__', 1, 21, 633, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['abs', 1, 21, 715, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['arctan2', 1, 21, 818, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['asarray', 1, 21, 1021, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['deg2rad', 1, 21, 1409, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['enumerate', 1, 21, 1838, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['float', 1, 21, 1859, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['key', 1, 21, 2166, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['linalg', 1, 21, 2187, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221], ['norm', 1, 21, 2310, 0.004975124378, 0.005126953125, 0.000151828747, 0.030517578125, 7.607682577221]]], [[82, 82, 61, 41, 61, 41, 61, 61, 102, 41, 21, 61, 21, 41, 41, 21, 182, 21, 61, 61, 61, 41, 61, 82, 21, 61, 102, 102, 82, 61, 21, 21, 41, 102, 61, 41, 41, 21, 21, 61, 41, 21, 524, 303, 61, 162, 41, 41, 122, 102, 21, 41, 21, 61, 41, 41, 142, 41], [82, 82, 61, 41, 61, 41, 61, 61, 102, 41, 21, 61, 21, 41, 41, 21, 182, 21, 61, 61, 61, 41, 61, 82, 21, 61, 102, 102, 82, 61, 21, 21, 41, 102, 61, 41, 41, 21, 21, 61, 41, 21, 524, 303, 61, 162, 41, 41, 122, 102, 21, 41, 21, 61, 41, 41, 142, 41], True, [[0, 0, 'A'], [1, 2481, 'np'], [2, 866, 'array'], [3, 3347, 'phi'], [4, 1732, 'e'], [5, 117, 'L1'], [6, 2598, 'np'], [7, 983, 'array'], [8, 3464, 'qs'], [9, 1849, 'enumerate']], [[4086, 3862, 'sqrt'], [4087, 2247, 'max'], [4088, 632, 'ZB'], [4089, 3113, 'p'], [4090, 1498, 'du'], [4091, 3979, 'u'], [4092, 2364, 'np'], [4093, 749, 'all'], [4094, 3230, 'phi'], [4095, 1615, 'dz']], 4096, 1, 1.0, 0, 0.0, [['np', 524, 7.822179732314, 5, 18], ['p', 303, 13.470198675497, 5, 28], ['array', 182, 22.447513812155, 5, 33], ['phi', 162, 25.409937888199, 5, 38], ['u', 142, 28.815602836879, 5, 38], ['qs', 122, 33.578512396694, 5, 38], ['ValueError', 102, 40.178217821782, 33, 71], ['du', 102, 40.178217821782, 33, 71], ['dz', 102, 40.178217821782, 33, 71], ['h2', 102, 40.227722772277, 33, 71]]], [[[2, 24, 0.005859375, 0.005924575595, 0.020129032258], [3, 594, 0.14501953125, 0.146580227124, 0.464838709677], [4, 413, 0.100830078125, 0.101619404854, 0.15635483871], [5, 922, 0.22509765625, 0.225262654403, 0.173806451613], [6, 1478, 0.36083984375, 0.360591574511, 0.14864516129], [7, 533, 0.130126953125, 0.128749353137, 0.031967741935], [8, 132, 0.0322265625, 0.031272210377, 0.004258064516]], [5.309326171875, 6.0, 1.345119554637, 2.0, 8.0], 5.299353326028, 5.299353326028, [['np', 524, 2, 3, 2.954198473282], ['p', 303, 3, 4, 3.689768976898], ['array', 182, 4, 5, 4.406593406593], ['phi', 162, 4, 5, 4.58024691358], ['u', 142, 4, 5, 4.802816901408], ['qs', 122, 5, 6, 5.049180327869], ['ValueError', 102, 5, 6, 5.254901960784], ['du', 102, 5, 6, 5.254901960784], ['dz', 102, 5, 6, 5.254901960784], ['h2', 102, 5, 6, 5.254901960784]], [['__name__', 21, 7, 8, 7.52380952381], ['abs', 21, 7, 8, 7.52380952381], ['arctan2', 21, 7, 8, 7.52380952381], ['asarray', 21, 7, 8, 7.52380952381], ['deg2rad', 21, 7, 8, 7.52380952381], ['enumerate', 21, 7, 8, 7.52380952381], ['float', 21, 7, 8, 7.52380952381], ['key', 21, 7, 8, 7.52380952381], ['linalg', 21, 7, 8, 7.52380952381], ['norm', 21, 7, 8, 7.52380952381]]], [5336, 4096, 1076, 1088.0, 5.412935323383, 0.059778612215, 1.011166983416, 0.988956340942, 5.353233830846, [[3, 32, 0.1592039801], [4, 17, 0.084577114428], [5, 45, 0.223880597015], [6, 72, 0.358208955224], [7, 25, 0.124378109453], [8, 10, 0.049751243781]], [5.353233830846, 6.0, 1.378441686339, 3.0, 8.0], [3.0, 4.0, 5.0, 5.0, 6.0, 6.0, 6.0, 6.0, 7.0], [200, 2, [7371, 7425], 198, 5.294542010657], [[201, 'A', 82, 46, 2521, 5, 0, 4096, 6617], [200, 'i', 61, 42, 2469, 6, 25, 6617, 6565], [199, 'e', 82, 20, 983, 6, 37, 6565, 5079], [198, 'np', 524, 110, 843, 3, 7, 5079, 4939], [197, 'linalg', 21, 17, 3420, 7, 75, 4939, 7516], [196, 'norm', 21, 8, 1850, 8, 92, 7516, 5946], [195, 'round', 41, 5, 510, 7, 58, 5946, 4606], [194, 'i', 61, 10, 577, 6, 62, 4606, 4673], [193, 'print', 41, 32, 3366, 6, 1, 4673, 7462], [192, 'u', 142, 91, 2658, 5, 6, 7462, 6754]], [[10, 'p', 303, 277, 3767, 3, 2, 4642, 7863], [9, 'ik', 41, 20, 2261, 7, 55, 7863, 6357], [8, 'np', 524, 270, 2073, 3, 5, 6357, 6169], [7, 'deg2rad', 21, 3, 656, 8, 25, 6169, 4752], [6, 'PHIS', 61, 13, 852, 6, 16, 4752, 4948], [5, 'ZB', 41, 36, 3492, 6, 20, 4948, 7588], [4, 'L2', 61, 57, 3893, 6, 36, 7588, 7989], [3, 'L1', 82, 42, 1859, 6, 53, 7989, 5955], [2, 'Rp', 61, 32, 2257, 6, 3, 5955, 6353], [1, 'Rb', 41, 8, 1240, 7, 81, 6353, 5336]], [[1, 6.642447995382, 6.642447995382, 0.0, 0.0, 0.0, 0.0], [2, 12.711710657819, 6.35585532891, 6.069262662437, 1.91370872104, -0.286592666472, 0.95685436052], [4, 24.423421315638, 6.10585532891, 11.711710657819, 1.921332381855, -0.25, 0.960666190927], [8, 47.709391549141, 5.963673943643, 23.285970233503, 1.953427856506, -0.142181385267, 0.976713928253], [16, 91.41194232423, 5.713246395264, 43.702550775089, 1.916015680688, -0.250427548378, 0.958007840344], [32, 167.474280905152, 5.233571278286, 76.062338580922, 1.832083168205, -0.479675116978, 0.916041584103], [64, 326.416647515739, 5.100260117433, 158.942366610587, 1.949055375856, -0.133311160853, 0.974527687928], [128, 684.446462443974, 5.347237987844, 358.029814928235, 2.096849127191, 0.24697787041, 1.048424563595], [201, 1075.997667526526, 5.3532222265, 391.551205082552, 1.57206987919, 0.005984238657, 1.001119127047]], [[1, 7, 7.0, 0.0, 0.0, 0.0, 0.0], [2, 13, 6.5, 6.0, 1.857142857143, -0.5, 0.928571428571], [4, 25, 6.25, 12.0, 1.923076923077, -0.25, 0.961538461538], [8, 48, 6.0, 23.0, 1.92, -0.25, 0.96], [16, 92, 5.75, 44.0, 1.916666666667, -0.25, 0.958333333333], [32, 168, 5.25, 76.0, 1.826086956522, -0.5, 0.913043478261], [64, 327, 5.109375, 159.0, 1.946428571429, -0.140625, 0.973214285714], [128, 685, 5.3515625, 358.0, 2.094801223242, 0.2421875, 1.047400611621], [201, 1076, 5.353233830846, 391.0, 1.570802919708, 0.001671330846, 1.000312307078]], True, 4096, 1076], [['fixed', 1206.0, -118.0, 0.902155887231, 118.0], ['bytes8', 1608.0, -520.0, 0.676616915423, 520.0], ['huffman', 1082.0, 6.0, 1.005545286506, -6.0], ['arithmetic-ideal', 1075.984498944821, 12.015501055179, 1.011166983416, -12.015501055179], ['arithmetic-terminated', 1077.984498944821, 10.015501055179, 1.009290950904, -10.015501055179], ['lz78', 1374.0, -286.0, 0.791848617176, 286.0], ['bwt-mtf', 1038.47432397921, 49.52567602079, 1.047690804555, -49.52567602079], ['ppm', 1200.053111120161, -112.053111120161, 0.906626540041, 112.053111120161], ['ctw', 1099.429400507843, -11.429400507843, 0.989604243344, 11.429400507843], ['repair', 1274.0, -186.0, 0.854003139717, 186.0], ['dmc', 1248.536203670744, -160.536203670744, 0.871420465663, 160.536203670744], ['rans', 1104.0, -16.0, 0.985507246377, 16.0]]], [[['L-256', 201, 58, 256, False, 5.377903690438, 5.422885572139, 1082, 421, True, 0.009950248756, 1.001838235294], ['L-1024', 201, 58, 1024, False, 5.355598212798, 5.402985074627, 1076, 1509, True, -0.009950248756, 0.998161764706], ['L-16384', 201, 58, 16384, False, 5.353161967501, 5.417910447761, 1075, 31286, True, 0.004975124378, 1.000919117647], ['L-65536', 201, 58, 65536, False, 5.353157316123, 5.427860696517, 1075, 129080, True, 0.014925373134, 1.002757352941], ['alloc-pure-largest-remainder', 201, 58, 4096, False, 5.353179232899, 5.412935323383, 1076, 5336, True, 0.0, 1.0], ['spread-mult-1', 201, 58, 4096, False, 5.3532222265, 5.482587064677, 1090, 4451, True, 0.069651741294, 1.012867647059], ['spread-mult-1531', 201, 58, 4096, False, 5.3532222265, 5.407960199005, 1075, 8120, True, -0.004975124378, 0.999080882353], ['spread-mult-40503', 201, 58, 4096, False, 5.3532222265, 5.412935323383, 1076, 4866, True, 0.0, 1.0], ['spread-bit-reversal', 201, 58, 4096, False, 5.3532222265, 5.407960199005, 1075, 7464, True, -0.004975124378, 0.999080882353], ['alphabet-freq-desc', 201, 58, 4096, False, 5.3532222265, 5.412935323383, 1076, 4690, True, 0.0, 1.0], ['encode-forward', 201, 58, 4096, False, 5.3532222265, 5.412935323383, 1076, 5567, True, 0.0, 1.0], ['end-L+L//2', 201, 58, 4096, False, 5.3532222265, 5.412935323383, 1076, 6036, True, 0.0, 1.0], ['end-2L-1', 201, 58, 4096, False, 5.3532222265, 5.417910447761, 1077, 5336, True, 0.004975124378, 1.000919117647], ['no-initial-state-charge', 201, 58, 4096, False, 5.3532222265, 5.353233830846, 1076, 5336, True, -0.059701492537, 0.988970588235], ['state-charge-2R', 201, 58, 4096, False, 5.3532222265, 5.47263681592, 1076, 5336, True, 0.059701492537, 1.011029411765], ['reversed', 201, 58, 4096, False, 5.3532222265, 5.412935323383, 1076, 5567, True, 0.0, 1.0], ['hapax-merged', 201, 47, 4096, False, 5.139170125982, 5.194029850746, 1032, 6642, True, -0.218905472637, 0.959558823529], ['hapax-removed', 189, 46, 4096, False, 5.118492392844, 5.179894179894, 967, 6528, True, -0.233041143489, 0.956947362278], ['dis-merged', 201, 47, 4096, False, 5.139170125982, 5.194029850746, 1032, 6642, True, -0.218905472637, 0.959558823529], ['cap-2-overflow', 201, 59, 4096, False, 4.00847310534, 4.064676616915, 805, 5624, True, -1.348258706468, 0.750919117647], ['cap-5-overflow', 201, 59, 4096, False, 5.249683950476, 5.308457711443, 1055, 4392, True, -0.10447761194, 0.980698529412], ['cap-10-overflow', 201, 59, 4096, False, 5.463359476358, 5.517412935323, 1097, 8014, True, 0.10447761194, 1.019301470588]], [['N-half', 10.825870646766, 5.412935323383, 2.0], ['N-double', 2.706467661692, -2.706467661692, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['append-hapax', 202, 59, 4096, False, 5.371803201843, 5.425742574257, 1084, 8103, True, 0.012807250874, 1.002366045428], ['remove-first-hapax', 200, 57, 4096, False, 5.334542148556, 5.39, 1066, 7682, True, -0.022935323383, 0.995762867647]], [5.492537313433, 134, 6.211622903835, 9, 6.338308457711, 0.905472636816, 5.469798012477, 5.97041348816, 1.960199004975, 5.16653892527, 0.826732673267, 6.835820895522, 4.415532319287, 5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.437029647661, 0.019749557782, -0.366157188006, 0.091044478889, 0.028315319774, -0.059778612215, 0.079769334294, -0.282420099518, 0.153338188945, -0.243127680145, -0.025131723251, -0.118108987421, -0.22703919451, 0.159032699713, 0.144782624926, 0.128246786928, 0.219434989196, 0.132266129923, 0.257655267618, 0.211673620155, -0.691090508525, 0.919261986048, 1.003648585583, 0.932355151848, 1.01681979803, 1.005231047127, 0.988956340942, 1.014736797972, 0.947824963232, 1.028328102921, 0.955083948797, 0.995357098921, 0.978180233022, 0.95805617822, 1.029380121914, 1.026747525377, 1.023692650894, 1.040539000761, 1.024435194958, 1.047599916168, 1.0391051449, 0.872326110098, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -4.376290548257, 0.1977664525, -3.666593901865, 0.911693507672, 0.283541555962, -0.598606014543, 0.798787417699, -2.828074522571, 1.535484996406, -2.434611414425, -0.251661926176, -1.182709795736, -2.273505896762, 1.592508207039, 1.449812012542, 1.284226835598, 2.197359548297, 1.324475392771, 2.580086541998, 2.119639406978, -6.920383723699, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 19.895458398516, 19.277811339692, 27.335756905979, 23.454761881103, 22.77834184023, 19.077998081056, 19.726429380406, 69.863543504899, 32.359832296223, 27.395458398516, 27.395458398516, -31.85652673374, -38.513537029504, -42.315984387554, 1.46697975499, 1.452482543293, 1.641616031494, 1.550522573403, 1.53464586131, 1.44779259121, 1.463012360629, 2.639814462937, 1.759539501655, 1.643017325589, 1.643017325589, 0.252273923477, 0.096022734155, 0.006772921456], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.084844227531, 0.084844227531, 7.607682577221, 21.0, 7.833333333333], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.19754535002, 0.282389577551, 6.642447995382, 41.0, 6.65625], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.253826590942, 0.536216168493, 6.069262662437, 61.0, 6.044444444444], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.0839027543, 0.620118922793, 5.642447995382, 82.0, 5.5625], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.123782207407, 0.7439011302, 5.327574658029, 102.0, 5.36], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.028267325193, 0.772168455393, 5.069262662437, 122.0, 5.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.031553758143, 0.803722213536, 4.850252880495, 142.0, 4.857142857143], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.034648030476, 0.838370244012, 4.660149997115, 162.0, 4.625], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.037574289851, 0.875944533862, 4.492205359801, 182.0, 4.555555555556], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.875944533862, 0.0, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.124055466138, 1.0, 3.255692492876, 413.5, 3.219512195122]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 82, 5.642447995382, 22.569791981528, 0.020975688575, 5.350697297353, -0.002459413815, 0.999540567566, 5.405, -0.007935323383, 0.998534007353, 5.35076631106, -0.00245591544, 0.999541226697, 1069, -7.0, 0.993494423792, 5.31810821041, -0.035048500758, 0.993452741504, 5.375634517766, -0.037300805617, 0.993108950433, 5.318160592682, -0.035061633818, 0.993450368333, 1047, -29.0, 0.973048327138, 20, 5.0], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 82, 5.642447995382, 22.569791981528, 0.020975688575, 5.350697297353, -0.002459413815, 0.999540567566, 5.41, -0.002935323383, 0.999457720588, 5.35076631106, -0.00245591544, 0.999541226697, 1070, -6.0, 0.994423791822, 5.31810821041, -0.035048500758, 0.993452741504, 5.375634517766, -0.037300805617, 0.993108950433, 5.318160592682, -0.035061633818, 0.993450368333, 1047, -29.0, 0.973048327138, 24, 6.0], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 102, 5.327574658029, 26.637873290143, 0.024756441481, 5.352519937236, -0.000636773932, 0.999881047022, 5.41, -0.002935323383, 0.999457720588, 5.352587809081, -0.00063441742, 0.999881488682, 1070, -6.0, 0.994423791822, 5.31742795377, -0.035728757398, 0.99332566571, 5.377551020408, -0.035384302975, 0.993463010204, 5.317566092968, -0.035656133532, 0.993339313777, 1042, -34.0, 0.968401486989, 27, 5.4], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.383838383838, -0.029096939545, 0.994624554367, 5.320766153877, -0.032456072623, 0.993937095968, 1054, -22.0, 0.979553903346, 18, 6.0], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 182, 4.492205359801, 40.429848238212, 0.037574289851, 5.357118359929, 0.003961648761, 1.000740058432, 5.415, 0.002064676617, 1.000381433824, 5.357185582177, 0.003963355677, 1.000740368232, 1071, -5.0, 0.995353159851, 5.327943927965, -0.025212783203, 0.995290109264, 5.390625, -0.022310323383, 0.995878331801, 5.328017656374, -0.025204570126, 0.995291701136, 1023, -53.0, 0.950743494424, 41, 4.555555555556], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.383838383838, -0.029096939545, 0.994624554367, 5.320766153877, -0.032456072623, 0.993937095968, 1054, -22.0, 0.979553903346, 18, 6.0], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 19, 6.333333333333], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 82, 5.642447995382, 22.569791981528, 0.020975688575, 5.350697297353, -0.002459413815, 0.999540567566, 5.41, -0.002935323383, 0.999457720588, 5.35076631106, -0.00245591544, 0.999541226697, 1070, -6.0, 0.994423791822, 5.31810821041, -0.035048500758, 0.993452741504, 5.375634517766, -0.037300805617, 0.993108950433, 5.318160592682, -0.035061633818, 0.993450368333, 1047, -29.0, 0.973048327138, 23, 5.75], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 102, 5.327574658029, 26.637873290143, 0.024756441481, 5.352519937236, -0.000636773932, 0.999881047022, 5.41, -0.002935323383, 0.999457720588, 5.352587809081, -0.00063441742, 0.999881488682, 1070, -6.0, 0.994423791822, 5.31742795377, -0.035728757398, 0.99332566571, 5.377551020408, -0.035384302975, 0.993463010204, 5.317566092968, -0.035656133532, 0.993339313777, 1042, -34.0, 0.968401486989, 27, 5.4], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 102, 5.327574658029, 26.637873290143, 0.024756441481, 5.352519937236, -0.000636773932, 0.999881047022, 5.41, -0.002935323383, 0.999457720588, 5.352587809081, -0.00063441742, 0.999881488682, 1070, -6.0, 0.994423791822, 5.31742795377, -0.035728757398, 0.99332566571, 5.377551020408, -0.035384302975, 0.993463010204, 5.317566092968, -0.035656133532, 0.993339313777, 1042, -34.0, 0.968401486989, 26, 5.2], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 82, 5.642447995382, 22.569791981528, 0.020975688575, 5.350697297353, -0.002459413815, 0.999540567566, 5.405, -0.007935323383, 0.998534007353, 5.35076631106, -0.00245591544, 0.999541226697, 1069, -7.0, 0.993494423792, 5.31810821041, -0.035048500758, 0.993452741504, 5.380710659898, -0.032224663485, 0.994046730367, 5.318160592682, -0.035061633818, 0.993450368333, 1048, -28.0, 0.973977695167, 22, 5.5], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 19, 6.333333333333], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 102, 5.327574658029, 26.637873290143, 0.024756441481, 5.352519937236, -0.000636773932, 0.999881047022, 5.41, -0.002935323383, 0.999457720588, 5.352587809081, -0.00063441742, 0.999881488682, 1070, -6.0, 0.994423791822, 5.31742795377, -0.035728757398, 0.99332566571, 5.372448979592, -0.040486343791, 0.992520445678, 5.317566092968, -0.035656133532, 0.993339313777, 1041, -35.0, 0.967472118959, 27, 5.4], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.383838383838, -0.029096939545, 0.994624554367, 5.320766153877, -0.032456072623, 0.993937095968, 1054, -22.0, 0.979553903346, 18, 6.0], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 524, 2.966576998463, 77.131001960026, 0.071683242713, 5.365046874501, 0.011890163332, 1.00222114987, 5.42, 0.007064676617, 1.001305147059, 5.365113487395, 0.011891260895, 1.002221327715, 1072, -4.0, 0.996282527881, 5.510265635772, 0.157108924604, 1.029348837159, 5.577142857143, 0.16420753376, 1.030336134454, 5.510315175492, 0.157092948992, 1.029345493676, 964, -112.0, 0.895910780669, 78, 3.0], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 303, 3.756826016527, 56.352390247906, 0.052372223424, 5.360973684991, 0.007816973822, 1.001460254994, 5.42, 0.007064676617, 1.001305147059, 5.361040480767, 0.007818254266, 1.001460476314, 1072, -4.0, 0.996282527881, 5.371021542033, 0.017864830864, 1.003337251612, 5.435483870968, 0.022548547585, 1.004165678368, 5.371137646351, 0.017915419851, 1.003346660963, 999, -77.0, 0.92843866171, 54, 3.6], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.41, -0.002935323383, 0.999457720588, 5.348317986052, -0.004904240449, 0.999083871313, 1070, -6.0, 0.994423791822, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 162, 4.660149997115, 37.281199976923, 0.034648030476, 5.356214312592, 0.003057601424, 1.000571177268, 5.415, 0.002064676617, 1.000381433824, 5.356288538429, 0.003066311928, 1.000572797429, 1071, -5.0, 0.995353159851, 5.323664856013, -0.029491855155, 0.994490754382, 5.383419689119, -0.029515634264, 0.994547203596, 5.323793920759, -0.029428305742, 0.994502693052, 1027, -49.0, 0.954460966543, 37, 4.625], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 122, 5.069262662437, 30.415575974623, 0.028267325193, 5.353972407513, 0.000815696345, 1.000152376698, 5.41, -0.002935323383, 0.999457720588, 5.354039702201, 0.000817475701, 1.000152707223, 1070, -6.0, 0.994423791822, 5.31826818053, -0.034888530638, 0.993482624829, 5.374358974359, -0.038576349024, 0.992873303167, 5.318396744918, -0.034825481583, 0.993494482368, 1036, -40.0, 0.96282527881, 30, 5.0], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 102, 5.327574658029, 26.637873290143, 0.024756441481, 5.352519937236, -0.000636773932, 0.999881047022, 5.41, -0.002935323383, 0.999457720588, 5.352587809081, -0.00063441742, 0.999881488682, 1070, -6.0, 0.994423791822, 5.31742795377, -0.035728757398, 0.99332566571, 5.377551020408, -0.035384302975, 0.993463010204, 5.317566092968, -0.035656133532, 0.993339313777, 1042, -34.0, 0.968401486989, 27, 5.4], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 61, 6.069262662437, 18.207787987311, 0.016921772729, 5.348246172375, -0.004910538793, 0.999082683535, 5.405, -0.007935323383, 0.998534007353, 5.348317986052, -0.004904240449, 0.999083871313, 1069, -7.0, 0.993494423792, 5.320659632807, -0.032497078361, 0.993929361662, 5.378787878788, -0.034147444595, 0.993691510695, 5.320766153877, -0.032456072623, 0.993937095968, 1053, -23.0, 0.978624535316, 18, 6.0], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 142, 4.850252880495, 33.951770163467, 0.031553758143, 5.355180282114, 0.002023570946, 1.000378014517, 5.41, -0.002935323383, 0.999457720588, 5.355247244679, 0.002025018179, 1.000378280238, 1070, -6.0, 0.994423791822, 5.320400437405, -0.032756273763, 0.993880942492, 5.381443298969, -0.031492024414, 0.994182080049, 5.320555147244, -0.032667079257, 0.993897679216, 1032, -44.0, 0.959107806691, 34, 4.857142857143]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.025278301318, -0.034147444595, -0.040486343791, 0.16420753376], [-0.003768656716, -0.002935323383, -0.007935323383, 0.007064676617]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, 524, 2.966576998463, 0.16420753376, 0.007064676617], ['p', 15, 3.74416109557, 303, 3.756826016527, 0.022548547585, 0.007064676617], ['array', 9, 4.481126689737, 182, 4.492205359801, -0.022310323383, 0.002064676617], ['phi', 8, 4.651051691179, 162, 4.660149997115, -0.029515634264, 0.002064676617], ['u', 7, 4.843696769121, 142, 4.850252880495, -0.031492024414, -0.002935323383], ['qs', 6, 5.066089190458, 122, 5.069262662437, -0.038576349024, -0.002935323383], ['ValueError', 5, 5.329123596292, 102, 5.327574658029, -0.035384302975, -0.002935323383], ['du', 5, 5.329123596292, 102, 5.327574658029, -0.035384302975, -0.002935323383], ['dz', 5, 5.329123596292, 102, 5.327574658029, -0.035384302975, -0.002935323383], ['h2', 5, 5.329123596292, 102, 5.327574658029, -0.040486343791, -0.002935323383]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.002935323383], ['PHIS', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.007935323383], ['Rp', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.007935323383], ['S', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.002935323383], ['a', 3, 6.066089190458, 61, 6.069262662437, -0.029096939545, -0.007935323383], ['b', 3, 6.066089190458, 61, 6.069262662437, -0.029096939545, -0.007935323383], ['base', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.002935323383], ['c', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.007935323383], ['cos', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.007935323383], ['dt', 3, 6.066089190458, 61, 6.069262662437, -0.034147444595, -0.002935323383]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-tans" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

