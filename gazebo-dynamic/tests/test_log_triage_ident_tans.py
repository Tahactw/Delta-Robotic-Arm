"""Identifier-tans parity for log_triage.py (Issue #6681, static, no sim).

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


class TestLogTriageIdentTans(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 4096, 12, [0.03958017918, 0.004092015274, 0.002681772268, 0.002851415296, 0.000690227486, 0.001431541407, 'r', 0.297607421875, 'values', 0, 7.187705348067, 7.130126397184, 0.002681772268, 1.000376259993, 0.999623881525, [['r', 35, 129, 2669, 0.032925682032, 0.031494140625, 0.001431541407, 0.043477957589, 4.988772744577], ['triage', 31, 114, 3774, 0.029162746943, 0.02783203125, 0.001330715693, 0.045630670363, 5.167109985835], ['int', 29, 107, 1823, 0.027281279398, 0.026123046875, 0.001158232523, 0.042455212823, 5.258533013599], ['str', 26, 96, 3432, 0.024459078081, 0.0234375, 0.001021578081, 0.041766826923, 5.415037499279], ['thresholds', 24, 89, 3617, 0.022577610536, 0.021728515625, 0.000849094911, 0.037607828776, 5.524266569034], ['anomalies', 22, 81, 495, 0.020696142992, 0.019775390625, 0.000920752367, 0.044489080256, 5.660149997115], ['float', 20, 74, 1577, 0.018814675447, 0.01806640625, 0.000748269197, 0.039770507812, 5.790546634371], ['path', 19, 70, 2516, 0.017873941675, 0.01708984375, 0.000784097925, 0.043868215461, 5.870716983055], ['DataError', 16, 59, 77, 0.015051740357, 0.014404296875, 0.000647443482, 0.043014526367, 6.117356950638], ['append', 15, 56, 584, 0.014111006585, 0.013671875, 0.000439131585, 0.031119791667, 6.192645077942]], [['ArgumentParser', 1, 5, 0, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['DictReader', 1, 5, 136, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['Error', 1, 5, 141, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['Exception', 1, 5, 146, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['JSONDecodeError', 1, 5, 159, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['TemporaryDirectory', 1, 5, 317, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['TypeError', 1, 5, 349, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['__doc__', 1, 5, 370, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['__file__', 1, 5, 375, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113], ['__name__', 1, 5, 380, 0.000940733772, 0.001220703125, 0.000279969353, 0.297607421875, 9.678071905113]]], [[5, 12, 12, 12, 12, 12, 12, 59, 5, 5, 5, 8, 5, 8, 34, 34, 8, 34, 23, 12, 5, 27, 5, 8, 8, 5, 5, 5, 16, 12, 19, 8, 5, 8, 37, 5, 81, 8, 56, 5, 45, 8, 5, 8, 12, 12, 19, 30, 19, 27, 48, 52, 23, 8, 8, 12, 52, 16, 19, 27, 12, 27, 16, 12, 8, 27, 27, 27, 8, 30, 5, 16, 5, 16, 16, 52, 8, 16, 27, 8, 12, 12, 8, 5, 12, 5, 16, 5, 12, 16, 8, 8, 74, 30, 12, 8, 37, 8, 16, 48, 5, 8, 107, 5, 8, 19, 19, 23, 19, 16, 8, 34, 16, 30, 45, 5, 27, 5, 8, 19, 23, 5, 27, 27, 12, 12, 23, 5, 5, 5, 19, 5, 34, 8, 5, 8, 45, 12, 70, 12, 19, 12, 16, 19, 5, 129, 19, 27, 5, 12, 8, 5, 41, 27, 30, 26, 26, 34, 16, 19, 19, 19, 16, 16, 52, 16, 52, 12, 8, 5, 5, 16, 19, 23, 19, 16, 16, 5, 5, 96, 8, 26, 8, 8, 8, 26, 5, 89, 37, 8, 23, 114, 8, 8, 12, 16, 23, 12, 16, 8, 26, 5, 8, 34, 16, 8, 8], [5, 12, 12, 12, 12, 12, 12, 59, 5, 5, 5, 8, 5, 8, 34, 34, 8, 34, 23, 12, 5, 27, 5, 8, 8, 5, 5, 5, 16, 12, 19, 8, 5, 8, 37, 5, 81, 8, 56, 5, 45, 8, 5, 8, 12, 12, 19, 30, 19, 27, 48, 52, 23, 8, 8, 12, 52, 16, 19, 27, 12, 27, 16, 12, 8, 27, 27, 27, 8, 30, 5, 16, 5, 16, 16, 52, 8, 16, 27, 8, 12, 12, 8, 5, 12, 5, 16, 5, 12, 16, 8, 8, 74, 30, 12, 8, 37, 8, 16, 48, 5, 8, 107, 5, 8, 19, 19, 23, 19, 16, 8, 34, 16, 30, 45, 5, 27, 5, 8, 19, 23, 5, 27, 27, 12, 12, 23, 5, 5, 5, 19, 5, 34, 8, 5, 8, 45, 12, 70, 12, 19, 12, 16, 19, 5, 129, 19, 27, 5, 12, 8, 5, 41, 27, 30, 26, 26, 34, 16, 19, 19, 19, 16, 16, 52, 16, 52, 12, 8, 5, 5, 16, 19, 23, 19, 16, 16, 5, 5, 96, 8, 26, 8, 8, 8, 26, 5, 89, 37, 8, 23, 114, 8, 8, 12, 16, 23, 12, 16, 8, 26, 5, 8, 34, 16, 8, 8], True, [[0, 0, 'ArgumentParser'], [1, 2481, 'parser'], [2, 866, 'c'], [3, 3347, 'stale_frozen_rows'], [4, 1732, 'get'], [5, 117, 'DataError'], [6, 2598, 'pose'], [7, 983, 'closure'], [8, 3464, 'str'], [9, 1849, 'int']], [[4086, 3862, 'triage'], [4087, 2247, 'max_saturation_pct'], [4088, 632, 'append'], [4089, 3113, 'saturation_max_run'], [4090, 1498, 'failed'], [4091, 3979, 'v'], [4092, 2364, 'name'], [4093, 749, 'bool'], [4094, 3230, 'seeds'], [4095, 1615, 'float']], 4096, 1, 1.0, 0, 0.0, [['r', 129, 31.7421875, 5, 38], ['triage', 114, 35.955752212389, 33, 71], ['int', 107, 38.330188679245, 33, 71], ['str', 96, 42.768421052632, 33, 71], ['thresholds', 89, 46.113636363636, 33, 71], ['anomalies', 81, 50.3125, 33, 71], ['float', 74, 55.13698630137, 33, 71], ['path', 70, 58.333333333333, 33, 71], ['DataError', 59, 69.396551724138, 33, 104], ['append', 56, 73.872727272727, 33, 104]]], [[[4, 2, 0.00048828125, 0.00051047569, 0.001630523398], [5, 493, 0.120361328125, 0.125750097438, 0.332603480003], [6, 785, 0.191650390625, 0.199073235846, 0.301157671613], [7, 1216, 0.296875, 0.302572169362, 0.235191353567], [8, 982, 0.23974609375, 0.235687624674, 0.102536628543], [9, 504, 0.123046875, 0.11495766698, 0.024224919056], [10, 114, 0.02783203125, 0.021448730009, 0.00265542382]], [7.135498046875, 7.0, 1.281230810068, 4.0, 10.0], 7.077844290869, 7.077844290869, [['r', 129, 4, 5, 4.984496124031], ['triage', 114, 5, 6, 5.122807017544], ['int', 107, 5, 6, 5.196261682243], ['str', 96, 5, 6, 5.333333333333], ['thresholds', 89, 5, 6, 5.438202247191], ['anomalies', 81, 5, 6, 5.58024691358], ['float', 74, 5, 6, 5.72972972973], ['path', 70, 5, 6, 5.828571428571], ['DataError', 59, 6, 7, 6.084745762712], ['append', 56, 6, 7, 6.142857142857]], [['ArgumentParser', 5, 9, 10, 9.6], ['DictReader', 5, 9, 10, 9.6], ['Error', 5, 9, 10, 9.6], ['Exception', 5, 9, 10, 9.6], ['JSONDecodeError', 5, 9, 10, 9.6], ['TemporaryDirectory', 5, 9, 10, 9.6], ['TypeError', 5, 9, 10, 9.6], ['__doc__', 5, 9, 10, 9.6], ['__file__', 5, 9, 10, 9.6], ['__name__', 5, 9, 10, 9.6]]], [7880, 4096, 7582, 7594.0, 7.143932267168, 0.016487642252, 1.002313261361, 0.997692077467, 7.1326434619, [[5, 129, 0.121354656632], [6, 192, 0.18062088429], [7, 324, 0.304797742239], [8, 269, 0.25305738476], [9, 125, 0.117591721543], [10, 24, 0.022577610536]], [7.1326434619, 7.0, 1.255017126812, 5.0, 10.0], [5.0, 6.0, 6.0, 7.0, 7.0, 7.0, 8.0, 8.0, 9.0], [947, 3, [4386, 4854, 5109, 5466, 6290, 6856, 7282, 7788], 838, 6.813416209938], [[1063, 'main', 27, 5, 899, 7, 0, 4096, 4995], [1062, 'sys', 8, 1, 2288, 9, 387, 4995, 6384], [1061, 'exit', 5, 1, 869, 10, 240, 6384, 4965], [1060, '__name__', 5, 4, 3132, 9, 357, 4965, 7228], [1059, 'results', 27, 1, 300, 8, 60, 7228, 4396], [1058, 'r', 129, 8, 290, 5, 12, 4396, 4386], [1057, 'r', 129, 8, 290, 5, 2, 4386, 4386], [1056, 'anomalies', 81, 56, 2929, 5, 2, 4386, 7025], [1055, 'any', 8, 5, 1250, 9, 369, 7025, 5346], [1054, 'thresholds', 89, 78, 3622, 5, 2, 5346, 7718]], [[10, 'TORQUE_COLUMNS', 12, 1, 2219, 9, 174, 6830, 6315], [9, 'REQUIRED_COLUMNS', 8, 4, 2531, 9, 171, 6315, 6627], [8, 'FROZEN_COLUMNS', 8, 4, 1722, 9, 483, 6627, 5818], [7, 'TORQUE_COLUMNS', 12, 10, 3794, 8, 186, 5818, 7890], [6, 'DEFAULT_STALE_GAP_FACTOR', 12, 3, 1613, 9, 210, 7890, 5709], [5, 'DEFAULT_MAX_SATURATION_PCT', 12, 10, 3888, 8, 77, 5709, 7984], [4, 'DEFAULT_BURST_ROWS', 12, 3, 1821, 9, 304, 7984, 5917], [3, 'DEFAULT_CLOSURE_FAIL_MM', 12, 11, 3992, 8, 29, 5917, 8088], [2, 'DEFAULT_CLOSURE_WARN_MM', 12, 3, 1717, 9, 408, 8088, 5813], [1, 'DEFAULT_TORQUE_CAP', 12, 10, 3784, 8, 181, 5813, 7880]], [[1, 8.415037499279, 8.415037499279, 0.0, 0.0, 0.0, 0.0], [2, 16.830074998558, 8.415037499279, 8.415037499279, 2.0, 0.0, 1.0], [4, 33.660149997115, 8.415037499279, 16.830074998558, 2.0, 0.0, 1.0], [8, 67.905262494952, 8.488157811869, 34.245112497837, 2.017378487641, 0.07312031259, 1.008689243821], [16, 128.586359304189, 8.036647456512, 60.681096809237, 1.893614052574, -0.451510355357, 0.946807026287], [32, 236.844472320354, 7.401389760011, 108.258113016165, 1.841909776449, -0.635257696501, 0.920954888224], [64, 454.948587945355, 7.108571686646, 218.104115625001, 1.920874840304, -0.292818073365, 0.960437420152], [128, 911.491072020723, 7.121024000162, 456.542484075368, 2.003503464286, 0.012452313516, 1.001751732143], [256, 1851.4180043699, 7.23210157957, 939.926932349176, 2.031197080478, 0.111077579408, 1.015598540239], [1063, 7579.324360206167, 7.130126397184, 5727.906355836267, 4.093794238965, -0.101975182386, 0.98589964739]], [[1, 8, 8.0, 0.0, 0.0, 0.0, 0.0], [2, 17, 8.5, 9.0, 2.125, 0.5, 1.0625], [4, 34, 8.5, 17.0, 2.0, 0.0, 1.0], [8, 68, 8.5, 34.0, 2.0, 0.0, 1.0], [16, 129, 8.0625, 61.0, 1.897058823529, -0.4375, 0.948529411765], [32, 238, 7.4375, 109.0, 1.84496124031, -0.625, 0.922480620155], [64, 457, 7.140625, 219.0, 1.920168067227, -0.296875, 0.960084033613], [128, 913, 7.1328125, 456.0, 1.997811816193, -0.0078125, 0.998905908096], [256, 1852, 7.234375, 939.0, 2.02847754655, 0.1015625, 1.014238773275], [1063, 7582, 7.1326434619, 5730.0, 4.093952483801, -0.1017315381, 0.985937757153]], True, 4096, 7582], [['fixed', 8504.0, -910.0, 0.892991533396, 910.0], ['bytes8', 8504.0, -910.0, 0.892991533396, 910.0], ['huffman', 7606.0, -12.0, 0.998422298186, 12.0], ['arithmetic-ideal', 7576.473636285627, 17.526363714373, 1.002313261361, -17.526363714373], ['arithmetic-terminated', 7578.473636285627, 15.526363714373, 1.002048745494, -15.526363714373], ['lz78', 9533.0, -1939.0, 0.796601279765, 1939.0], ['bwt-mtf', 7236.36542113873, 357.63457886127, 1.049421851724, -357.63457886127], ['ppm', 7843.040885569138, -249.040885569138, 0.968246896937, 249.040885569138], ['ctw', 7756.550548993906, -162.550548993906, 0.979043448764, 162.550548993906], ['repair', 8748.0, -1154.0, 0.868084133516, 1154.0], ['dmc', 11801.153584620093, -4207.153584620093, 0.643496412918, 4207.153584620093], ['rans', 7608.0, -14.0, 0.998159831756, 14.0]]], [[['L-256', 1063, 207, 256, False, 7.399274282626, 7.413922859831, 7873, 486, True, 0.269990592662, 1.037792994469], ['L-1024', 1063, 207, 1024, False, 7.16122177469, 7.172154280339, 7614, 1970, True, 0.02822201317, 1.003950487227], ['L-16384', 1063, 207, 16384, False, 7.127537256983, 7.140169332079, 7576, 23678, True, -0.003762935089, 0.99947326837], ['L-65536', 1063, 207, 65536, False, 7.127456514079, 7.142050799624, 7576, 99399, True, -0.001881467545, 0.999736634185], ['alloc-pure-largest-remainder', 1063, 207, 4096, False, 7.127735604321, 7.143932267168, 7582, 8055, True, 0.0, 1.0], ['spread-mult-1', 1063, 207, 4096, False, 7.130126397184, 7.191909689558, 7633, 4165, True, 0.047977422389, 1.006715828285], ['spread-mult-1531', 1063, 207, 4096, False, 7.130126397184, 7.142050799624, 7580, 5209, True, -0.001881467545, 0.999736634185], ['spread-mult-40503', 1063, 207, 4096, False, 7.130126397184, 7.143932267168, 7582, 4302, True, 0.0, 1.0], ['spread-bit-reversal', 1063, 207, 4096, False, 7.130126397184, 7.141110065851, 7579, 4896, True, -0.002822201317, 0.999604951277], ['alphabet-freq-desc', 1063, 207, 4096, False, 7.130126397184, 7.144873000941, 7583, 7424, True, 0.000940733772, 1.000131682908], ['encode-forward', 1063, 207, 4096, False, 7.130126397184, 7.144873000941, 7583, 7970, True, 0.000940733772, 1.000131682908], ['end-L+L//2', 1063, 207, 4096, False, 7.130126397184, 7.144873000941, 7583, 7880, True, 0.000940733772, 1.000131682908], ['end-2L-1', 1063, 207, 4096, False, 7.130126397184, 7.144873000941, 7583, 7880, True, 0.000940733772, 1.000131682908], ['no-initial-state-charge', 1063, 207, 4096, False, 7.130126397184, 7.1326434619, 7582, 7880, True, -0.011288805268, 0.998419805109], ['state-charge-2R', 1063, 207, 4096, False, 7.130126397184, 7.155221072437, 7582, 7880, True, 0.011288805268, 1.001580194891], ['reversed', 1063, 207, 4096, False, 7.130126397184, 7.144873000941, 7583, 7970, True, 0.000940733772, 1.000131682908], ['hapax-merged', 1063, 170, 4096, False, 6.940417618174, 6.9557855127, 7382, 4385, True, -0.188146754468, 0.973663418488], ['hapax-removed', 1025, 169, 4096, False, 6.967601062553, 6.979512195122, 7142, 4309, True, -0.164420072046, 0.976984654124], ['dis-merged', 1063, 170, 4096, False, 6.940417618174, 6.9557855127, 7382, 4385, True, -0.188146754468, 0.973663418488], ['cap-2-overflow', 1063, 208, 4096, False, 3.6500277275, 3.677328316087, 3897, 5081, True, -3.466603951082, 0.514748485647], ['cap-5-overflow', 1063, 208, 4096, False, 5.789985644412, 5.806208842897, 6160, 4123, True, -1.337723424271, 0.812746905452], ['cap-10-overflow', 1063, 208, 4096, False, 6.816665134982, 6.836312323612, 7255, 5001, True, -0.307619943556, 0.956939689228]], [['N-half', 14.287864534337, 7.143932267168, 2.0], ['N-double', 3.571966133584, -3.571966133584, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['append-hapax', 1064, 208, 4096, False, 7.134312128338, 7.152255639098, 7598, 7180, True, 0.008323371929, 1.001165096703], ['remove-first-hapax', 1062, 206, 4096, False, 7.125932783296, 7.142184557439, 7573, 4309, True, -0.00174770973, 0.999755357461]], [7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -0.226390492751, 0.133016076861, -0.074152086892, 0.129509897, 0.089123245748, -0.016487642252, 0.071869318048, -0.213560878197, 0.135190032461, -0.146111828816, 0.036955981826, -0.043062834077, -0.139981905705, 0.129864977771, 0.123303128408, 0.113908963518, 0.15477247292, 0.160192660765, 0.164100104846, 0.16174549147, -0.521280886062, 0.968310100896, 1.01861944821, 0.989620270165, 1.018128656902, 1.012475376643, 0.997692077467, 1.010060190293, 0.970105976623, 1.01892375619, 0.979547422435, 1.00517305882, 0.993972110532, 0.980405482517, 1.018178360728, 1.017259840071, 1.015944854914, 1.021664885266, 1.022423597365, 1.02297055721, 1.022640960947, 0.927031658957, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -5.510548411883, 3.237731064558, -1.804928553731, 3.152387490147, 2.169340038763, -0.401324056173, 1.749363904896, -5.198264043196, 3.290647101071, -3.556493457184, 0.899541868946, -1.048188150697, -3.407285609929, 3.16103047579, 3.001309154674, 2.772646723734, 3.767301331807, 3.899233583727, 3.994344290525, 3.9370308811, -12.688446073507, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 83.621186017591, 82.717527481005, 103.535438134242, 101.576794987691, 86.855270500102, 73.245332359054, 94.2842456385, 225.986935673712, 111.804355926543, 93.571186017591, 93.571186017591, -111.868701651656, -135.079837575846, -141.234082091534, 1.591259897209, 1.584870403363, 1.732067498969, 1.718218530775, 1.614127122009, 1.517895401203, 1.666655138961, 2.59788468354, 1.790534494198, 1.661613311904, 1.661613311904, 0.209010536809, 0.044891675379, 0.001376889796], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.048522363593, 0.048522363593, 9.678071905113, 5.0, 9.631578947368], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.094995274748, 0.143517638341, 9.0, 8.0, 9.0], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.089931239916, 0.233448878257, 8.415037499279, 12.0, 8.382716049383], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.097106280853, 0.33055515911, 8.0, 16.0, 8.0], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.086937321856, 0.417492480967, 7.752072486556, 19.0, 7.752941176471], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.047348419075, 0.464840900041, 7.476438043943, 23.0, 7.520833333333], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.120695434539, 0.58553633458, 7.260236882287, 26.722222222222, 7.253968253968], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037433993149, 0.62297032773, 7.093109404391, 30.0, 7.15], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.057457607077, 0.680427934807, 6.91253715875, 34.0, 6.936507936508], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.026877910134, 0.707305844941, 6.790546634371, 37.0, 6.766666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.292694155059, 1.0, 5.837957735599, 67.0, 5.844736842105]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.141509433962, -0.002422833206, 0.999660854398, 7.122012219083, -0.008114178101, 0.99886198678, 7558, -24.0, 0.996834608283, 26, 8.666666666667], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.142452830189, -0.00147943698, 0.999792909993, 7.122012219083, -0.008114178101, 0.99886198678, 7559, -23.0, 0.996966499604, 24, 8.0], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.141509433962, -0.002422833206, 0.999660854398, 7.122012219083, -0.008114178101, 0.99886198678, 7558, -24.0, 0.996834608283, 25, 8.333333333333], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145009416196, 0.001077149027, 1.000150778169, 7.128582589224, -0.00154380796, 0.999783480983, 7576, -6.0, 0.999208652071, 7.119570541639, -0.007874083276, 0.998895244552, 7.141509433962, -0.002422833206, 0.999660854398, 7.122012219083, -0.008114178101, 0.99886198678, 7558, -24.0, 0.996834608283, 25, 8.333333333333], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.14406779661, 0.000135529442, 1.000018971266, 7.128582589224, -0.00154380796, 0.999783480983, 7575, -7.0, 0.999076760749, 7.119570541639, -0.007874083276, 0.998895244552, 7.142452830189, -0.00147943698, 0.999792909993, 7.122012219083, -0.008114178101, 0.99886198678, 7559, -23.0, 0.996966499604, 26, 8.666666666667], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.141509433962, -0.002422833206, 0.999660854398, 7.122012219083, -0.008114178101, 0.99886198678, 7558, -24.0, 0.996834608283, 25, 8.333333333333], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 59, 6.117356950638, 97.877711210211, 0.012913777872, 7.128412745045, 0.000968120129, 1.000135829905, 7.145009416196, 0.001077149027, 1.000150778169, 7.131066781262, 0.000940384079, 1.000131888837, 7576, -6.0, 0.999208652071, 7.121969723319, -0.005474901597, 0.999231856312, 7.140401146132, -0.003531121037, 0.999505717453, 7.124209964748, -0.005916432436, 0.999170220539, 7464, -118.0, 0.984436824057, 98, 6.125], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.146892655367, 0.002960388199, 1.000414391975, 7.130255991582, 0.000129594398, 1.00001817561, 7578, -4.0, 0.999472434714, 7.117256636676, -0.01018798824, 0.998570597349, 7.135673624288, -0.00825864288, 0.998843964, 7.119640475256, -0.010485921927, 0.998529349784, 7509, -73.0, 0.990371933527, 63, 7.0], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.146892655367, 0.002960388199, 1.000414391975, 7.130255991582, 0.000129594398, 1.00001817561, 7578, -4.0, 0.999472434714, 7.117256636676, -0.01018798824, 0.998570597349, 7.136622390892, -0.007309876277, 0.998976771335, 7.119640475256, -0.010485921927, 0.998529349784, 7510, -72.0, 0.990503824848, 63, 7.0], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.146892655367, 0.002960388199, 1.000414391975, 7.130255991582, 0.000129594398, 1.00001817561, 7578, -4.0, 0.999472434714, 7.117256636676, -0.01018798824, 0.998570597349, 7.135673624288, -0.00825864288, 0.998843964, 7.119640475256, -0.010485921927, 0.998529349784, 7509, -73.0, 0.990371933527, 61, 6.777777777778], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.146892655367, 0.002960388199, 1.000414391975, 7.129662482507, -0.000463914676, 0.999934935981, 7578, -4.0, 0.999472434714, 7.117339793097, -0.010104831819, 0.998582264423, 7.135288552507, -0.008643714661, 0.998790062064, 7.119769913788, -0.010356483396, 0.998547503534, 7530, -52.0, 0.993141651279, 44, 7.333333333333], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145009416196, 0.001077149027, 1.000150778169, 7.128582589224, -0.00154380796, 0.999783480983, 7576, -6.0, 0.999208652071, 7.119570541639, -0.007874083276, 0.998895244552, 7.139622641509, -0.004309625659, 0.999396743208, 7.122012219083, -0.008114178101, 0.99886198678, 7556, -26.0, 0.99657082564, 26, 8.666666666667], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.145951035782, 0.002018768613, 1.000282585072, 7.129889513213, -0.00023688397, 0.999966777031, 7577, -5.0, 0.999340543392, 7.117123199541, -0.010321425375, 0.998551875754, 7.132575757576, -0.011356509593, 0.99841032793, 7.119528298199, -0.010598098985, 0.998513616955, 7520, -62.0, 0.991822738064, 49, 7.0], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.145951035782, 0.002018768613, 1.000282585072, 7.129044194681, -0.001082202502, 0.999848221134, 7577, -5.0, 0.999340543392, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.137735849057, -0.006196418112, 0.999132632018, 7.122012219083, -0.008114178101, 0.99886198678, 7554, -28.0, 0.996307042997, 26, 8.666666666667], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.141242937853, -0.002689329315, 0.999623550558, 7.129397923078, -0.000728474106, 0.99989783153, 7572, -10.0, 0.998681086784, 7.117785598969, -0.009659025947, 0.998644812208, 7.135160680529, -0.008771586639, 0.998772162681, 7.120258965921, -0.009867431263, 0.99861609308, 7537, -45.0, 0.99406489053, 38, 7.6], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 37, 6.790546634371, 67.905466343711, 0.008959303378, 7.127747316486, 0.00030269157, 1.000042468456, 7.145009416196, 0.001077149027, 1.000150778169, 7.130403319046, 0.000276921862, 1.000038838282, 7576, -6.0, 0.999208652071, 7.117563894973, -0.009880729943, 0.99861370653, 7.136752136752, -0.007180130416, 0.998994933022, 7.119939166659, -0.010187230524, 0.998571241244, 7503, -79.0, 0.989580585597, 69, 6.9], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 81, 5.660149997115, 124.523299936538, 0.016429340403, 7.128857367141, 0.001412742225, 1.000198211603, 7.145951035782, 0.002018768613, 1.000282585072, 7.131510555752, 0.001384158569, 1.000194128195, 7577, -5.0, 0.999340543392, 7.129669742183, 0.002225117267, 1.000312190046, 7.147934678194, 0.004002411026, 1.000560253216, 7.132115959404, 0.00198956222, 1.000279036038, 7429, -153.0, 0.979820627803, 127, 5.772727272727], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 56, 6.192645077942, 92.889676169136, 0.012255667096, 7.12832211318, 0.000877488264, 1.000123114007, 7.149717514124, 0.005785246956, 1.000809812683, 7.13098304146, 0.000856644276, 1.000120144332, 7581, -1.0, 0.999868108678, 7.120974321339, -0.006470303577, 0.999092198689, 7.138358778626, -0.005573488542, 0.999219829033, 7.123244349731, -0.006882047453, 0.999034793064, 7469, -113.0, 0.985096280665, 95, 6.333333333333], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 45, 6.50814690367, 78.097762844044, 0.010304053387, 7.128007058734, 0.000562433818, 1.000078911005, 7.149717514124, 0.005785246956, 1.000809812683, 7.130667596383, 0.000541199199, 1.00007590317, 7581, -1.0, 0.999868108678, 7.118584036956, -0.00886058796, 0.998756835244, 7.136060894386, -0.007871372782, 0.998898173655, 7.120931429113, -0.00919496807, 0.998710406021, 7488, -94.0, 0.987602215774, 81, 6.75], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.146892655367, 0.002960388199, 1.000414391975, 7.128582589224, -0.00154380796, 0.999783480983, 7578, -4.0, 0.999472434714, 7.119570541639, -0.007874083276, 0.998895244552, 7.13679245283, -0.007139814338, 0.999000576423, 7.122012219083, -0.008114178101, 0.99886198678, 7553, -29.0, 0.996175151675, 25, 8.333333333333], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.148775894539, 0.00484362737, 1.00067800578, 7.128582589224, -0.00154380796, 0.999783480983, 7580, -2.0, 0.999736217357, 7.119570541639, -0.007874083276, 0.998895244552, 7.13679245283, -0.007139814338, 0.999000576423, 7.122012219083, -0.008114178101, 0.99886198678, 7553, -29.0, 0.996175151675, 26, 8.666666666667], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145009416196, 0.001077149027, 1.000150778169, 7.129397923078, -0.000728474106, 0.99989783153, 7576, -6.0, 0.999208652071, 7.117785598969, -0.009659025947, 0.998644812208, 7.133270321361, -0.010661945807, 0.998507552226, 7.120258965921, -0.009867431263, 0.99861609308, 7535, -47.0, 0.993801107887, 40, 8.0], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 30, 7.093109404391, 56.744875235132, 0.00748679863, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.145951035782, 0.002018768613, 1.000282585072, 7.130086505642, -3.9891542e-05, 0.999994405213, 7577, -5.0, 0.999340543392, 7.117103515081, -0.010341109835, 0.99854911397, 7.132701421801, -0.011230845367, 0.998427918274, 7.119485757871, -0.010640639313, 0.998507650675, 7513, -69.0, 0.990899498813, 58, 7.25], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145009416196, 0.001077149027, 1.000150778169, 7.129397923078, -0.000728474106, 0.99989783153, 7576, -6.0, 0.999208652071, 7.117785598969, -0.009659025947, 0.998644812208, 7.134215500945, -0.009716766223, 0.998639857454, 7.120258965921, -0.009867431263, 0.99861609308, 7536, -46.0, 0.993932999209, 39, 7.8], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.149717514124, 0.005785246956, 1.000809812683, 7.129889513213, -0.00023688397, 0.999966777031, 7581, -1.0, 0.999868108678, 7.117123199541, -0.010321425375, 0.998551875754, 7.131628787879, -0.01230347929, 0.998277772125, 7.119528298199, -0.010598098985, 0.998513616955, 7519, -63.0, 0.991690846742, 52, 7.428571428571], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 48, 6.415037499279, 83.395487490625, 0.011003023954, 7.12812039595, 0.000675771034, 1.000094812527, 7.146892655367, 0.002960388199, 1.000414391975, 7.130775171464, 0.000648774281, 1.000090990572, 7578, -4.0, 0.999472434714, 7.119274698795, -0.008169926121, 0.998853736991, 7.132380952381, -0.011551314787, 0.998383059307, 7.121626582083, -0.008499815101, 0.998807901203, 7477, -105.0, 0.986151411237, 86, 6.615384615385], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 52, 6.299560281859, 88.193843946025, 0.01163610894, 7.128224996935, 0.000780372019, 1.000109488331, 7.15065913371, 0.006726866542, 1.000941619586, 7.130886502635, 0.000760105451, 1.000106604765, 7582, 0.0, 1.0, 7.120073884529, -0.007370740387, 0.998965864938, 7.137273593899, -0.006658673269, 0.999067926036, 7.122389636901, -0.007736760282, 0.998914919617, 7475, -107.0, 0.985887628594, 89, 6.357142857143], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.149717514124, 0.005785246956, 1.000809812683, 7.129662482507, -0.000463914676, 0.999934935981, 7581, -1.0, 0.999868108678, 7.117339793097, -0.010104831819, 0.998582264423, 7.132450331126, -0.011481936043, 0.99839277087, 7.119769913788, -0.010356483396, 0.998547503534, 7527, -55.0, 0.992745977315, 46, 7.666666666667], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.148775894539, 0.00484362737, 1.00067800578, 7.128582589224, -0.00154380796, 0.999783480983, 7580, -2.0, 0.999736217357, 7.119570541639, -0.007874083276, 0.998895244552, 7.135849056604, -0.008083210565, 0.998868520828, 7.122012219083, -0.008114178101, 0.99886198678, 7552, -30.0, 0.996043260353, 25, 8.333333333333], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 52, 6.299560281859, 88.193843946025, 0.01163610894, 7.128224996935, 0.000780372019, 1.000109488331, 7.149717514124, 0.005785246956, 1.000809812683, 7.130886502635, 0.000760105451, 1.000106604765, 7581, -1.0, 0.999868108678, 7.120073884529, -0.007370740387, 0.998965864938, 7.134413727359, -0.009518539809, 0.998667604975, 7.122389636901, -0.007736760282, 0.998914919617, 7472, -110.0, 0.985491954629, 88, 6.285714285714], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.148775894539, 0.00484362737, 1.00067800578, 7.129044194681, -0.001082202502, 0.999848221134, 7580, -2.0, 0.999736217357, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145009416196, 0.001077149027, 1.000150778169, 7.129397923078, -0.000728474106, 0.99989783153, 7576, -6.0, 0.999208652071, 7.117785598969, -0.009659025947, 0.998644812208, 7.135160680529, -0.008771586639, 0.998772162681, 7.120258965921, -0.009867431263, 0.99861609308, 7537, -45.0, 0.99406489053, 38, 7.6], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.148775894539, 0.00484362737, 1.00067800578, 7.129889513213, -0.00023688397, 0.999966777031, 7580, -2.0, 0.999736217357, 7.117123199541, -0.010321425375, 0.998551875754, 7.130681818182, -0.013250448987, 0.998145216319, 7.119528298199, -0.010598098985, 0.998513616955, 7518, -64.0, 0.991558955421, 50, 7.142857142857], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.146892655367, 0.002960388199, 1.000414391975, 7.128582589224, -0.00154380796, 0.999783480983, 7578, -4.0, 0.999472434714, 7.119570541639, -0.007874083276, 0.998895244552, 7.13679245283, -0.007139814338, 0.999000576423, 7.122012219083, -0.008114178101, 0.99886198678, 7553, -29.0, 0.996175151675, 25, 8.333333333333], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.148775894539, 0.00484362737, 1.00067800578, 7.129889513213, -0.00023688397, 0.999966777031, 7580, -2.0, 0.999736217357, 7.117123199541, -0.010321425375, 0.998551875754, 7.130681818182, -0.013250448987, 0.998145216319, 7.119528298199, -0.010598098985, 0.998513616955, 7518, -64.0, 0.991558955421, 51, 7.285714285714], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.146892655367, 0.002960388199, 1.000414391975, 7.129044194681, -0.001082202502, 0.999848221134, 7578, -4.0, 0.999472434714, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.147834274953, 0.003902007785, 1.000546198877, 7.128582589224, -0.00154380796, 0.999783480983, 7579, -3.0, 0.999604326035, 7.119570541639, -0.007874083276, 0.998895244552, 7.13679245283, -0.007139814338, 0.999000576423, 7.122012219083, -0.008114178101, 0.99886198678, 7553, -29.0, 0.996175151675, 24, 8.0], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.147834274953, 0.003902007785, 1.000546198877, 7.129889513213, -0.00023688397, 0.999966777031, 7579, -3.0, 0.999604326035, 7.117123199541, -0.010321425375, 0.998551875754, 7.132575757576, -0.011356509593, 0.99841032793, 7.119528298199, -0.010598098985, 0.998513616955, 7520, -62.0, 0.991822738064, 50, 7.142857142857], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.147834274953, 0.003902007785, 1.000546198877, 7.129889513213, -0.00023688397, 0.999966777031, 7579, -3.0, 0.999604326035, 7.117123199541, -0.010321425375, 0.998551875754, 7.131628787879, -0.01230347929, 0.998277772125, 7.119528298199, -0.010598098985, 0.998513616955, 7519, -63.0, 0.991690846742, 49, 7.0], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.147834274953, 0.003902007785, 1.000546198877, 7.129889513213, -0.00023688397, 0.999966777031, 7579, -3.0, 0.999604326035, 7.117123199541, -0.010321425375, 0.998551875754, 7.131628787879, -0.01230347929, 0.998277772125, 7.119528298199, -0.010598098985, 0.998513616955, 7519, -63.0, 0.991690846742, 50, 7.142857142857], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 30, 7.093109404391, 56.744875235132, 0.00748679863, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.145009416196, 0.001077149027, 1.000150778169, 7.130086505642, -3.9891542e-05, 0.999994405213, 7576, -6.0, 0.999208652071, 7.117103515081, -0.010341109835, 0.99854911397, 7.130805687204, -0.013126579965, 0.998162555372, 7.119485757871, -0.010640639313, 0.998507650675, 7511, -71.0, 0.99063571617, 58, 7.25], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.147834274953, 0.003902007785, 1.000546198877, 7.129044194681, -0.001082202502, 0.999848221134, 7579, -3.0, 0.999604326035, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.147834274953, 0.003902007785, 1.000546198877, 7.129044194681, -0.001082202502, 0.999848221134, 7579, -3.0, 0.999604326035, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.147834274953, 0.003902007785, 1.000546198877, 7.129044194681, -0.001082202502, 0.999848221134, 7579, -3.0, 0.999604326035, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 52, 6.299560281859, 88.193843946025, 0.01163610894, 7.128224996935, 0.000780372019, 1.000109488331, 7.149717514124, 0.005785246956, 1.000809812683, 7.130886502635, 0.000760105451, 1.000106604765, 7581, -1.0, 0.999868108678, 7.120073884529, -0.007370740387, 0.998965864938, 7.137273593899, -0.006658673269, 0.999067926036, 7.122389636901, -0.007736760282, 0.998914919617, 7475, -107.0, 0.985887628594, 89, 6.357142857143], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.148775894539, 0.00484362737, 1.00067800578, 7.129044194681, -0.001082202502, 0.999848221134, 7580, -2.0, 0.999736217357, 7.118506160317, -0.008938464599, 0.998745908938, 7.137865911237, -0.006066355931, 0.999150837983, 7.121015197415, -0.009111199769, 0.998722154523, 7547, -35.0, 0.995383803746, 32, 8.0], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.148775894539, 0.00484362737, 1.00067800578, 7.129889513213, -0.00023688397, 0.999966777031, 7580, -2.0, 0.999736217357, 7.117123199541, -0.010321425375, 0.998551875754, 7.132575757576, -0.011356509593, 0.99841032793, 7.119528298199, -0.010598098985, 0.998513616955, 7520, -62.0, 0.991822738064, 50, 7.142857142857], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145009416196, 0.001077149027, 1.000150778169, 7.128582589224, -0.00154380796, 0.999783480983, 7576, -6.0, 0.999208652071, 7.119570541639, -0.007874083276, 0.998895244552, 7.137735849057, -0.006196418112, 0.999132632018, 7.122012219083, -0.008114178101, 0.99886198678, 7554, -28.0, 0.996307042997, 26, 8.666666666667], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.137735849057, -0.006196418112, 0.999132632018, 7.122012219083, -0.008114178101, 0.99886198678, 7554, -28.0, 0.996307042997, 26, 8.666666666667], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145009416196, 0.001077149027, 1.000150778169, 7.128582589224, -0.00154380796, 0.999783480983, 7576, -6.0, 0.999208652071, 7.119570541639, -0.007874083276, 0.998895244552, 7.135849056604, -0.008083210565, 0.998868520828, 7.122012219083, -0.008114178101, 0.99886198678, 7552, -30.0, 0.996043260353, 24, 8.0], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.145951035782, 0.002018768613, 1.000282585072, 7.129044194681, -0.001082202502, 0.999848221134, 7577, -5.0, 0.999340543392, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145951035782, 0.002018768613, 1.000282585072, 7.128582589224, -0.00154380796, 0.999783480983, 7577, -5.0, 0.999340543392, 7.119570541639, -0.007874083276, 0.998895244552, 7.13679245283, -0.007139814338, 0.999000576423, 7.122012219083, -0.008114178101, 0.99886198678, 7553, -29.0, 0.996175151675, 25, 8.333333333333], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.145951035782, 0.002018768613, 1.000282585072, 7.129044194681, -0.001082202502, 0.999848221134, 7577, -5.0, 0.999340543392, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 74, 5.790546634371, 115.810932687421, 0.015279849124, 7.128724701803, 0.001280076887, 1.000179598293, 7.149717514124, 0.005785246956, 1.000809812683, 7.131386546369, 0.001260149186, 1.000176735883, 7581, -1.0, 0.999868108678, 7.126800514539, -0.000644110377, 0.99990962955, 7.144774688399, 0.00084242123, 1.000117921223, 7.129069363891, -0.001057033292, 0.999851751114, 7440, -142.0, 0.98127143234, 114, 5.7], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 30, 7.093109404391, 56.744875235132, 0.00748679863, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.145009416196, 0.001077149027, 1.000150778169, 7.130086505642, -3.9891542e-05, 0.999994405213, 7576, -6.0, 0.999208652071, 7.117103515081, -0.010341109835, 0.99854911397, 7.130805687204, -0.013126579965, 0.998162555372, 7.119485757871, -0.010640639313, 0.998507650675, 7511, -71.0, 0.99063571617, 56, 7.0], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.146892655367, 0.002960388199, 1.000414391975, 7.128582589224, -0.00154380796, 0.999783480983, 7578, -4.0, 0.999472434714, 7.119570541639, -0.007874083276, 0.998895244552, 7.137735849057, -0.006196418112, 0.999132632018, 7.122012219083, -0.008114178101, 0.99886198678, 7554, -28.0, 0.996307042997, 25, 8.333333333333], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 37, 6.790546634371, 67.905466343711, 0.008959303378, 7.127747316486, 0.00030269157, 1.000042468456, 7.145951035782, 0.002018768613, 1.000282585072, 7.130403319046, 0.000276921862, 1.000038838282, 7577, -5.0, 0.999340543392, 7.117563894973, -0.009880729943, 0.99861370653, 7.13200379867, -0.011928468498, 0.998330265734, 7.119939166659, -0.010187230524, 0.998571241244, 7498, -84.0, 0.98892112899, 67, 6.7], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.146892655367, 0.002960388199, 1.000414391975, 7.129044194681, -0.001082202502, 0.999848221134, 7578, -4.0, 0.999472434714, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 48, 6.415037499279, 83.395487490625, 0.011003023954, 7.12812039595, 0.000675771034, 1.000094812527, 7.146892655367, 0.002960388199, 1.000414391975, 7.130775171464, 0.000648774281, 1.000090990572, 7578, -4.0, 0.999472434714, 7.119274698795, -0.008169926121, 0.998853736991, 7.133333333333, -0.010598933835, 0.998516372575, 7.121626582083, -0.008499815101, 0.998807901203, 7478, -104.0, 0.986283302559, 83, 6.384615384615], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 107, 5.258533013599, 152.497457394367, 0.020120191477, 7.129240306227, 0.001795681311, 1.000251939006, 7.151600753296, 0.007668486127, 1.001073426488, 7.131902401222, 0.001776004039, 1.00024908451, 7583, 1.0, 1.000131891322, 7.141710869809, 0.014266244893, 1.002001593228, 7.163442940039, 0.01951067287, 1.002731083126, 7.144137601294, 0.01401120411, 1.00196507093, 7395, -187.0, 0.97533632287, 152, 5.241379310345], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.146892655367, 0.002960388199, 1.000414391975, 7.129397923078, -0.000728474106, 0.99989783153, 7578, -4.0, 0.999472434714, 7.117785598969, -0.009659025947, 0.998644812208, 7.133270321361, -0.010661945807, 0.998507552226, 7.120258965921, -0.009867431263, 0.99861609308, 7535, -47.0, 0.993801107887, 39, 7.8], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145951035782, 0.002018768613, 1.000282585072, 7.129397923078, -0.000728474106, 0.99989783153, 7577, -5.0, 0.999340543392, 7.117785598969, -0.009659025947, 0.998644812208, 7.132325141777, -0.011607125391, 0.998375246999, 7.120258965921, -0.009867431263, 0.99861609308, 7534, -48.0, 0.993669216566, 39, 7.8], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.146892655367, 0.002960388199, 1.000414391975, 7.129662482507, -0.000463914676, 0.999934935981, 7578, -4.0, 0.999472434714, 7.117339793097, -0.010104831819, 0.998582264423, 7.129612109745, -0.014320157424, 0.997995479676, 7.119769913788, -0.010356483396, 0.998547503534, 7524, -58.0, 0.99235030335, 44, 7.333333333333], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.146892655367, 0.002960388199, 1.000414391975, 7.129397923078, -0.000728474106, 0.99989783153, 7578, -4.0, 0.999472434714, 7.117785598969, -0.009659025947, 0.998644812208, 7.132325141777, -0.011607125391, 0.998375246999, 7.120258965921, -0.009867431263, 0.99861609308, 7534, -48.0, 0.993669216566, 39, 7.8], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.147834274953, 0.003902007785, 1.000546198877, 7.129044194681, -0.001082202502, 0.999848221134, 7579, -3.0, 0.999604326035, 7.118506160317, -0.008938464599, 0.998745908938, 7.1388101983, -0.005122068868, 0.999283018277, 7.121015197415, -0.009111199769, 0.998722154523, 7548, -34.0, 0.995515695067, 32, 8.0], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.147834274953, 0.003902007785, 1.000546198877, 7.130255991582, 0.000129594398, 1.00001817561, 7579, -3.0, 0.999604326035, 7.117256636676, -0.01018798824, 0.998570597349, 7.132827324478, -0.01110494269, 0.998445541996, 7.119640475256, -0.010485921927, 0.998529349784, 7506, -76.0, 0.989976259562, 62, 6.888888888889], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.145009416196, 0.001077149027, 1.000150778169, 7.129044194681, -0.001082202502, 0.999848221134, 7576, -6.0, 0.999208652071, 7.118506160317, -0.008938464599, 0.998745908938, 7.137865911237, -0.006066355931, 0.999150837983, 7.121015197415, -0.009111199769, 0.998722154523, 7547, -35.0, 0.995383803746, 32, 8.0], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 30, 7.093109404391, 56.744875235132, 0.00748679863, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.146892655367, 0.002960388199, 1.000414391975, 7.130086505642, -3.9891542e-05, 0.999994405213, 7578, -4.0, 0.999472434714, 7.117103515081, -0.010341109835, 0.99854911397, 7.1336492891, -0.010282978069, 0.998560599725, 7.119485757871, -0.010640639313, 0.998507650675, 7514, -68.0, 0.991031390135, 56, 7.0], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 45, 6.50814690367, 78.097762844044, 0.010304053387, 7.128007058734, 0.000562433818, 1.000078911005, 7.146892655367, 0.002960388199, 1.000414391975, 7.130667596383, 0.000541199199, 1.00007590317, 7578, -4.0, 0.999472434714, 7.118584036956, -0.00886058796, 0.998756835244, 7.136060894386, -0.007871372782, 0.998898173655, 7.120931429113, -0.00919496807, 0.998710406021, 7488, -94.0, 0.987602215774, 78, 6.5], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.145951035782, 0.002018768613, 1.000282585072, 7.129889513213, -0.00023688397, 0.999966777031, 7577, -5.0, 0.999340543392, 7.117123199541, -0.010321425375, 0.998551875754, 7.135416666667, -0.008515600502, 0.998807995347, 7.119528298199, -0.010598098985, 0.998513616955, 7523, -59.0, 0.992218412028, 50, 7.142857142857], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145009416196, 0.001077149027, 1.000150778169, 7.129397923078, -0.000728474106, 0.99989783153, 7576, -6.0, 0.999208652071, 7.117785598969, -0.009659025947, 0.998644812208, 7.135160680529, -0.008771586639, 0.998772162681, 7.120258965921, -0.009867431263, 0.99861609308, 7537, -45.0, 0.99406489053, 39, 7.8], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.146892655367, 0.002960388199, 1.000414391975, 7.129662482507, -0.000463914676, 0.999934935981, 7578, -4.0, 0.999472434714, 7.117339793097, -0.010104831819, 0.998582264423, 7.130558183538, -0.01337408363, 0.998127910074, 7.119769913788, -0.010356483396, 0.998547503534, 7525, -57.0, 0.992482194672, 46, 7.666666666667], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.145951035782, 0.002018768613, 1.000282585072, 7.129889513213, -0.00023688397, 0.999966777031, 7577, -5.0, 0.999340543392, 7.117123199541, -0.010321425375, 0.998551875754, 7.133522727273, -0.010409539896, 0.998542883736, 7.119528298199, -0.010598098985, 0.998513616955, 7521, -61.0, 0.991954629385, 51, 7.285714285714], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.145951035782, 0.002018768613, 1.000282585072, 7.129889513213, -0.00023688397, 0.999966777031, 7577, -5.0, 0.999340543392, 7.117123199541, -0.010321425375, 0.998551875754, 7.133522727273, -0.010409539896, 0.998542883736, 7.119528298199, -0.010598098985, 0.998513616955, 7521, -61.0, 0.991954629385, 51, 7.285714285714], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.14406779661, 0.000135529442, 1.000018971266, 7.128582589224, -0.00154380796, 0.999783480983, 7575, -7.0, 0.999076760749, 7.119570541639, -0.007874083276, 0.998895244552, 7.135849056604, -0.008083210565, 0.998868520828, 7.122012219083, -0.008114178101, 0.99886198678, 7552, -30.0, 0.996043260353, 25, 8.333333333333], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.145009416196, 0.001077149027, 1.000150778169, 7.128582589224, -0.00154380796, 0.999783480983, 7576, -6.0, 0.999208652071, 7.119570541639, -0.007874083276, 0.998895244552, 7.134905660377, -0.009026606791, 0.998736465233, 7.122012219083, -0.008114178101, 0.99886198678, 7551, -31.0, 0.995911369032, 24, 8.0], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.145951035782, 0.002018768613, 1.000282585072, 7.129662482507, -0.000463914676, 0.999934935981, 7577, -5.0, 0.999340543392, 7.117339793097, -0.010104831819, 0.998582264423, 7.130558183538, -0.01337408363, 0.998127910074, 7.119769913788, -0.010356483396, 0.998547503534, 7525, -57.0, 0.992482194672, 43, 7.166666666667], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.143126177024, -0.000806090144, 0.999887164364, 7.129397923078, -0.000728474106, 0.99989783153, 7574, -8.0, 0.998944869428, 7.117785598969, -0.009659025947, 0.998644812208, 7.137051039698, -0.006881227471, 0.999036773136, 7.120258965921, -0.009867431263, 0.99861609308, 7539, -43.0, 0.994328673173, 39, 7.8], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.145009416196, 0.001077149027, 1.000150778169, 7.130255991582, 0.000129594398, 1.00001817561, 7576, -6.0, 0.999208652071, 7.117256636676, -0.01018798824, 0.998570597349, 7.132827324478, -0.01110494269, 0.998445541996, 7.119640475256, -0.010485921927, 0.998529349784, 7506, -76.0, 0.989976259562, 62, 6.888888888889], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 45, 6.50814690367, 78.097762844044, 0.010304053387, 7.128007058734, 0.000562433818, 1.000078911005, 7.145009416196, 0.001077149027, 1.000150778169, 7.130667596383, 0.000541199199, 1.00007590317, 7576, -6.0, 0.999208652071, 7.118584036956, -0.00886058796, 0.998756835244, 7.136060894386, -0.007871372782, 0.998898173655, 7.120931429113, -0.00919496807, 0.998710406021, 7488, -94.0, 0.987602215774, 78, 6.5], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.141242937853, -0.002689329315, 0.999623550558, 7.128582589224, -0.00154380796, 0.999783480983, 7572, -10.0, 0.998681086784, 7.119570541639, -0.007874083276, 0.998895244552, 7.140566037736, -0.003366229433, 0.999528798803, 7.122012219083, -0.008114178101, 0.99886198678, 7557, -25.0, 0.996702716961, 26, 8.666666666667], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 70, 5.870716983055, 111.543622678046, 0.014716829281, 7.12865317034, 0.001208545425, 1.000169562233, 7.14406779661, 0.000135529442, 1.000018971266, 7.131306712463, 0.001180315279, 1.00016553918, 7575, -7.0, 0.999076760749, 7.125474049226, -0.001970575689, 0.999723522834, 7.142720306513, -0.001211960655, 0.999830351043, 7.127790960212, -0.002335436972, 0.999672455039, 7445, -137.0, 0.981930888948, 112, 5.894736842105], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.142184557439, -0.00174770973, 0.999755357461, 7.128582589224, -0.00154380796, 0.999783480983, 7573, -9.0, 0.998812978106, 7.119570541639, -0.007874083276, 0.998895244552, 7.139622641509, -0.004309625659, 0.999396743208, 7.122012219083, -0.008114178101, 0.99886198678, 7556, -26.0, 0.99657082564, 24, 8.0], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.142184557439, -0.00174770973, 0.999755357461, 7.129397923078, -0.000728474106, 0.99989783153, 7573, -9.0, 0.998812978106, 7.117785598969, -0.009659025947, 0.998644812208, 7.138941398866, -0.004990868303, 0.999301383592, 7.120258965921, -0.009867431263, 0.99861609308, 7541, -41.0, 0.994592455816, 38, 7.6], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.142184557439, -0.00174770973, 0.999755357461, 7.128582589224, -0.00154380796, 0.999783480983, 7573, -9.0, 0.998812978106, 7.119570541639, -0.007874083276, 0.998895244552, 7.141509433962, -0.002422833206, 0.999660854398, 7.122012219083, -0.008114178101, 0.99886198678, 7558, -24.0, 0.996834608283, 25, 8.333333333333], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.141242937853, -0.002689329315, 0.999623550558, 7.129044194681, -0.001082202502, 0.999848221134, 7572, -10.0, 0.998681086784, 7.118506160317, -0.008938464599, 0.998745908938, 7.140698772427, -0.003233494742, 0.999547378864, 7.121015197415, -0.009111199769, 0.998722154523, 7550, -32.0, 0.99577947771, 32, 8.0], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.142184557439, -0.00174770973, 0.999755357461, 7.129397923078, -0.000728474106, 0.99989783153, 7573, -9.0, 0.998812978106, 7.117785598969, -0.009659025947, 0.998644812208, 7.13988657845, -0.004045688718, 0.999433688819, 7.120258965921, -0.009867431263, 0.99861609308, 7542, -40.0, 0.994724347138, 38, 7.6], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 129, 4.988772744577, 174.607046060186, 0.023037283769, 7.129499871151, 0.002055246235, 1.000288356675, 7.145951035782, 0.002018768613, 1.000282585072, 7.132162062632, 0.002035665448, 1.000285502014, 7577, -5.0, 0.999340543392, 7.154141406987, 0.026696782071, 1.003745631636, 7.168287937743, 0.024355670575, 1.003409280724, 7.156881499732, 0.026755102548, 1.00375240228, 7357, -225.0, 0.970324452651, 175, 5.0], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.142184557439, -0.00174770973, 0.999755357461, 7.129397923078, -0.000728474106, 0.99989783153, 7573, -9.0, 0.998812978106, 7.117785598969, -0.009659025947, 0.998644812208, 7.138941398866, -0.004990868303, 0.999301383592, 7.120258965921, -0.009867431263, 0.99861609308, 7541, -41.0, 0.994592455816, 40, 8.0], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.143126177024, -0.000806090144, 0.999887164364, 7.129889513213, -0.00023688397, 0.999966777031, 7574, -8.0, 0.998944869428, 7.117123199541, -0.010321425375, 0.998551875754, 7.13446969697, -0.009462570199, 0.998675439542, 7.119528298199, -0.010598098985, 0.998513616955, 7522, -60.0, 0.992086520707, 53, 7.571428571429], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.141242937853, -0.002689329315, 0.999623550558, 7.128582589224, -0.00154380796, 0.999783480983, 7572, -10.0, 0.998681086784, 7.119570541639, -0.007874083276, 0.998895244552, 7.139622641509, -0.004309625659, 0.999396743208, 7.122012219083, -0.008114178101, 0.99886198678, 7556, -26.0, 0.99657082564, 26, 8.666666666667], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 41, 6.642447995382, 73.066927949201, 0.009640295688, 7.127883390799, 0.000438765883, 1.000061560055, 7.143126177024, -0.000806090144, 0.999887164364, 7.130544595714, 0.00041819853, 1.000058652331, 7574, -8.0, 0.998944869428, 7.118010407565, -0.009434217351, 0.998676353469, 7.136882129278, -0.007050137891, 0.999013129237, 7.120391775075, -0.009734622108, 0.99863471956, 7496, -86.0, 0.988657346347, 74, 6.727272727273], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 27, 7.245112497837, 50.715787484856, 0.006691333564, 7.127231076857, -0.000213548059, 0.999970038623, 7.142184557439, -0.00174770973, 0.999755357461, 7.129889513213, -0.00023688397, 0.999966777031, 7573, -9.0, 0.998812978106, 7.117123199541, -0.010321425375, 0.998551875754, 7.133522727273, -0.010409539896, 0.998542883736, 7.119528298199, -0.010598098985, 0.998513616955, 7521, -61.0, 0.991954629385, 52, 7.428571428571], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 30, 7.093109404391, 56.744875235132, 0.00748679863, 7.127425809527, -1.8815389e-05, 0.999997360149, 7.143126177024, -0.000806090144, 0.999887164364, 7.130086505642, -3.9891542e-05, 0.999994405213, 7574, -8.0, 0.998944869428, 7.117103515081, -0.010341109835, 0.99854911397, 7.135545023697, -0.008387243472, 0.998825962627, 7.119485757871, -0.010640639313, 0.998507650675, 7516, -66.0, 0.991295172778, 58, 7.25], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 26, 7.299560281859, 51.096921973012, 0.006741619641, 7.127231076857, -0.000213548059, 0.999970038623, 7.141242937853, -0.002689329315, 0.999623550558, 7.129889513213, -0.00023688397, 0.999966777031, 7572, -10.0, 0.998681086784, 7.117123199541, -0.010321425375, 0.998551875754, 7.133522727273, -0.010409539896, 0.998542883736, 7.119528298199, -0.010598098985, 0.998513616955, 7521, -61.0, 0.991954629385, 51, 7.285714285714], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 26, 7.299560281859, 51.096921973012, 0.006741619641, 7.127231076857, -0.000213548059, 0.999970038623, 7.142184557439, -0.00174770973, 0.999755357461, 7.129889513213, -0.00023688397, 0.999966777031, 7573, -9.0, 0.998812978106, 7.117123199541, -0.010321425375, 0.998551875754, 7.133522727273, -0.010409539896, 0.998542883736, 7.119528298199, -0.010598098985, 0.998513616955, 7521, -61.0, 0.991954629385, 50, 7.142857142857], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.142184557439, -0.00174770973, 0.999755357461, 7.130255991582, 0.000129594398, 1.00001817561, 7573, -9.0, 0.998812978106, 7.117256636676, -0.01018798824, 0.998570597349, 7.131878557875, -0.012053709294, 0.998312734662, 7.119640475256, -0.010485921927, 0.998529349784, 7505, -77.0, 0.989844368241, 63, 7.0], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.141242937853, -0.002689329315, 0.999623550558, 7.129044194681, -0.001082202502, 0.999848221134, 7572, -10.0, 0.998681086784, 7.118506160317, -0.008938464599, 0.998745908938, 7.13597733711, -0.007954930058, 0.998886477396, 7.121015197415, -0.009111199769, 0.998722154523, 7545, -37.0, 0.995120021103, 32, 8.0], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.14406779661, 0.000135529442, 1.000018971266, 7.129397923078, -0.000728474106, 0.99989783153, 7575, -7.0, 0.999076760749, 7.117785598969, -0.009659025947, 0.998644812208, 7.135160680529, -0.008771586639, 0.998772162681, 7.120258965921, -0.009867431263, 0.99861609308, 7537, -45.0, 0.99406489053, 39, 7.8], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.145009416196, 0.001077149027, 1.000150778169, 7.129397923078, -0.000728474106, 0.99989783153, 7576, -6.0, 0.999208652071, 7.117785598969, -0.009659025947, 0.998644812208, 7.136105860113, -0.007826407055, 0.998904467909, 7.120258965921, -0.009867431263, 0.99861609308, 7538, -44.0, 0.994196781852, 38, 7.6], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.14406779661, 0.000135529442, 1.000018971266, 7.129397923078, -0.000728474106, 0.99989783153, 7575, -7.0, 0.999076760749, 7.117785598969, -0.009659025947, 0.998644812208, 7.135160680529, -0.008771586639, 0.998772162681, 7.120258965921, -0.009867431263, 0.99861609308, 7537, -45.0, 0.99406489053, 37, 7.4], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.141242937853, -0.002689329315, 0.999623550558, 7.129044194681, -0.001082202502, 0.999848221134, 7572, -10.0, 0.998681086784, 7.118506160317, -0.008938464599, 0.998745908938, 7.135033050047, -0.008899217121, 0.998754297103, 7.121015197415, -0.009111199769, 0.998722154523, 7544, -38.0, 0.994988129781, 32, 8.0], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.142184557439, -0.00174770973, 0.999755357461, 7.129044194681, -0.001082202502, 0.999848221134, 7573, -9.0, 0.998812978106, 7.118506160317, -0.008938464599, 0.998745908938, 7.13597733711, -0.007954930058, 0.998886477396, 7.121015197415, -0.009111199769, 0.998722154523, 7545, -37.0, 0.995120021103, 32, 8.0], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 52, 6.299560281859, 88.193843946025, 0.01163610894, 7.128224996935, 0.000780372019, 1.000109488331, 7.143126177024, -0.000806090144, 0.999887164364, 7.130886502635, 0.000760105451, 1.000106604765, 7574, -8.0, 0.998944869428, 7.120073884529, -0.007370740387, 0.998965864938, 7.138226882745, -0.005705384423, 0.999201366389, 7.122389636901, -0.007736760282, 0.998914919617, 7476, -106.0, 0.986019519916, 89, 6.357142857143], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.142184557439, -0.00174770973, 0.999755357461, 7.129044194681, -0.001082202502, 0.999848221134, 7573, -9.0, 0.998812978106, 7.118506160317, -0.008938464599, 0.998745908938, 7.135033050047, -0.008899217121, 0.998754297103, 7.121015197415, -0.009111199769, 0.998722154523, 7544, -38.0, 0.994988129781, 32, 8.0], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 52, 6.299560281859, 88.193843946025, 0.01163610894, 7.128224996935, 0.000780372019, 1.000109488331, 7.145009416196, 0.001077149027, 1.000150778169, 7.130886502635, 0.000760105451, 1.000106604765, 7576, -6.0, 0.999208652071, 7.120073884529, -0.007370740387, 0.998965864938, 7.138226882745, -0.005705384423, 0.999201366389, 7.122389636901, -0.007736760282, 0.998914919617, 7476, -106.0, 0.986019519916, 86, 6.142857142857], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.141242937853, -0.002689329315, 0.999623550558, 7.128582589224, -0.00154380796, 0.999783480983, 7572, -10.0, 0.998681086784, 7.119570541639, -0.007874083276, 0.998895244552, 7.138679245283, -0.005253021885, 0.999264687613, 7.122012219083, -0.008114178101, 0.99886198678, 7555, -27.0, 0.996438934318, 25, 8.333333333333], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.142184557439, -0.00174770973, 0.999755357461, 7.129044194681, -0.001082202502, 0.999848221134, 7573, -9.0, 0.998812978106, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.143126177024, -0.000806090144, 0.999887164364, 7.129397923078, -0.000728474106, 0.99989783153, 7574, -8.0, 0.998944869428, 7.117785598969, -0.009659025947, 0.998644812208, 7.137051039698, -0.006881227471, 0.999036773136, 7.120258965921, -0.009867431263, 0.99861609308, 7539, -43.0, 0.994328673173, 39, 7.8], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.145009416196, 0.001077149027, 1.000150778169, 7.129662482507, -0.000463914676, 0.999934935981, 7576, -6.0, 0.999208652071, 7.117339793097, -0.010104831819, 0.998582264423, 7.132450331126, -0.011481936043, 0.99839277087, 7.119769913788, -0.010356483396, 0.998547503534, 7527, -55.0, 0.992745977315, 46, 7.666666666667], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 19, 7.752072486556, 38.760362432782, 0.005113960109, 7.126730070289, -0.000714554627, 0.999899746029, 7.142184557439, -0.00174770973, 0.999755357461, 7.129397923078, -0.000728474106, 0.99989783153, 7573, -9.0, 0.998812978106, 7.117785598969, -0.009659025947, 0.998644812208, 7.136105860113, -0.007826407055, 0.998904467909, 7.120258965921, -0.009867431263, 0.99861609308, 7538, -44.0, 0.994196781852, 40, 8.0], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.143126177024, -0.000806090144, 0.999887164364, 7.129044194681, -0.001082202502, 0.999848221134, 7574, -8.0, 0.998944869428, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.143126177024, -0.000806090144, 0.999887164364, 7.129044194681, -0.001082202502, 0.999848221134, 7574, -8.0, 0.998944869428, 7.118506160317, -0.008938464599, 0.998745908938, 7.13597733711, -0.007954930058, 0.998886477396, 7.121015197415, -0.009111199769, 0.998722154523, 7545, -37.0, 0.995120021103, 32, 8.0], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 96, 5.415037499279, 140.79097498125, 0.018575662987, 7.129089192184, 0.001644567268, 1.000230737291, 7.145009416196, 0.001077149027, 1.000150778169, 7.131751222571, 0.001624825388, 1.000227881709, 7576, -6.0, 0.999208652071, 7.136196183528, 0.008751558613, 1.00122786764, 7.155255544841, 0.011323277672, 1.001585020301, 7.138440202007, 0.008313804824, 1.001166010862, 7408, -174.0, 0.97705091005, 140, 5.384615384615], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 26, 7.299560281859, 51.096921973012, 0.006741619641, 7.127231076857, -0.000213548059, 0.999970038623, 7.14406779661, 0.000135529442, 1.000018971266, 7.129889513213, -0.00023688397, 0.999966777031, 7575, -7.0, 0.999076760749, 7.117123199541, -0.010321425375, 0.998551875754, 7.131628787879, -0.01230347929, 0.998277772125, 7.119528298199, -0.010598098985, 0.998513616955, 7519, -63.0, 0.991690846742, 53, 7.571428571429], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 26, 7.299560281859, 51.096921973012, 0.006741619641, 7.127231076857, -0.000213548059, 0.999970038623, 7.14406779661, 0.000135529442, 1.000018971266, 7.129889513213, -0.00023688397, 0.999966777031, 7575, -7.0, 0.999076760749, 7.117123199541, -0.010321425375, 0.998551875754, 7.132575757576, -0.011356509593, 0.99841032793, 7.119528298199, -0.010598098985, 0.998513616955, 7520, -62.0, 0.991822738064, 51, 7.285714285714], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 89, 5.524266569034, 132.582397656806, 0.017492640684, 7.128978219586, 0.00153359467, 1.000215167532, 7.145951035782, 0.002018768613, 1.000282585072, 7.131639767482, 0.001513370298, 1.000212250136, 7577, -5.0, 0.999340543392, 7.132808162422, 0.005363537506, 1.000752519001, 7.152069297401, 0.008137030233, 1.001139012791, 7.135426257286, 0.005299860103, 1.000743305211, 7419, -163.0, 0.978501714587, 128, 5.333333333333], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 37, 6.790546634371, 67.905466343711, 0.008959303378, 7.127747316486, 0.00030269157, 1.000042468456, 7.143126177024, -0.000806090144, 0.999887164364, 7.130403319046, 0.000276921862, 1.000038838282, 7574, -8.0, 0.998944869428, 7.117563894973, -0.009880729943, 0.99861370653, 7.13200379867, -0.011928468498, 0.998330265734, 7.119939166659, -0.010187230524, 0.998571241244, 7498, -84.0, 0.98892112899, 67, 6.7], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.145951035782, 0.002018768613, 1.000282585072, 7.129662482507, -0.000463914676, 0.999934935981, 7577, -5.0, 0.999340543392, 7.117339793097, -0.010104831819, 0.998582264423, 7.132450331126, -0.011481936043, 0.99839277087, 7.119769913788, -0.010356483396, 0.998547503534, 7527, -55.0, 0.992745977315, 46, 7.666666666667], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 114, 5.167109985835, 160.180409560893, 0.02113386391, 7.129332450024, 0.001887825108, 1.000264867033, 7.147834274953, 0.003902007785, 1.000546198877, 7.131985001121, 0.001858603937, 1.000260669143, 7579, -3.0, 0.999604326035, 7.145656044028, 0.018211419112, 1.002555111975, 7.165697674419, 0.02176540725, 1.003046698434, 7.148204676601, 0.018078279418, 1.002535478112, 7383, -199.0, 0.973753627011, 159, 5.129032258065], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.14406779661, 0.000135529442, 1.000018971266, 7.128582589224, -0.00154380796, 0.999783480983, 7575, -7.0, 0.999076760749, 7.119570541639, -0.007874083276, 0.998895244552, 7.139622641509, -0.004309625659, 0.999396743208, 7.122012219083, -0.008114178101, 0.99886198678, 7556, -26.0, 0.99657082564, 24, 8.0], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.14406779661, 0.000135529442, 1.000018971266, 7.129044194681, -0.001082202502, 0.999848221134, 7575, -7.0, 0.999076760749, 7.118506160317, -0.008938464599, 0.998745908938, 7.13597733711, -0.007954930058, 0.998886477396, 7.121015197415, -0.009111199769, 0.998722154523, 7545, -37.0, 0.995120021103, 32, 8.0], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 23, 7.476438043943, 44.858628263658, 0.005918552384, 7.127003605181, -0.000441019735, 0.999938123723, 7.145009416196, 0.001077149027, 1.000150778169, 7.129662482507, -0.000463914676, 0.999934935981, 7576, -6.0, 0.999208652071, 7.117339793097, -0.010104831819, 0.998582264423, 7.131504257332, -0.012428009836, 0.998260340472, 7.119769913788, -0.010356483396, 0.998547503534, 7526, -56.0, 0.992614085993, 46, 7.666666666667], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 12, 8.415037499279, 25.245112497837, 0.003330786664, 7.125925218149, -0.001519406767, 0.99978682307, 7.143126177024, -0.000806090144, 0.999887164364, 7.128582589224, -0.00154380796, 0.999783480983, 7574, -8.0, 0.998944869428, 7.119570541639, -0.007874083276, 0.998895244552, 7.137735849057, -0.006196418112, 0.999132632018, 7.122012219083, -0.008114178101, 0.99886198678, 7554, -28.0, 0.996307042997, 26, 8.666666666667], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.14406779661, 0.000135529442, 1.000018971266, 7.129044194681, -0.001082202502, 0.999848221134, 7575, -7.0, 0.999076760749, 7.118506160317, -0.008938464599, 0.998745908938, 7.136921624174, -0.007010642995, 0.99901865769, 7.121015197415, -0.009111199769, 0.998722154523, 7546, -36.0, 0.995251912424, 32, 8.0], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 26, 7.299560281859, 51.096921973012, 0.006741619641, 7.127231076857, -0.000213548059, 0.999970038623, 7.145009416196, 0.001077149027, 1.000150778169, 7.129889513213, -0.00023688397, 0.999966777031, 7576, -6.0, 0.999208652071, 7.117123199541, -0.010321425375, 0.998551875754, 7.131628787879, -0.01230347929, 0.998277772125, 7.119528298199, -0.010598098985, 0.998513616955, 7519, -63.0, 0.991690846742, 51, 7.285714285714], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 34, 6.91253715875, 62.212834428747, 0.008208229582, 7.127596063263, 0.000151438347, 1.000021247215, 7.146892655367, 0.002960388199, 1.000414391975, 7.130255991582, 0.000129594398, 1.00001817561, 7578, -4.0, 0.999472434714, 7.117256636676, -0.01018798824, 0.998570597349, 7.135673624288, -0.00825864288, 0.998843964, 7.119640475256, -0.010485921927, 0.998529349784, 7509, -73.0, 0.990371933527, 63, 7.0], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 16, 8.0, 32.0, 0.004222012211, 7.126386823606, -0.00105780131, 0.999851587579, 7.146892655367, 0.002960388199, 1.000414391975, 7.129044194681, -0.001082202502, 0.999848221134, 7578, -4.0, 0.999472434714, 7.118506160317, -0.008938464599, 0.998745908938, 7.137865911237, -0.006066355931, 0.999150837983, 7.121015197415, -0.009111199769, 0.998722154523, 7547, -35.0, 0.995383803746, 32, 8.0]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.007006060669, -0.007871372782, -0.014320157424, 0.024355670575], [0.001573506638, 0.002018768613, -0.002689329315, 0.007668486127]])
        self.assertEqual(self.bands, [[], ['Thresholds', 'bool', 'breach', 'burst_rows', 'c', 'checks', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'entry', 'frozen', 'get', 'i', 'isinstance', 'isolated', 'join', 'json', 'len', 'lines', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'results', 'row', 'row_number', 'rows', 'stale_gap_factor', 'sum', 'taus', 'times', 'torque_cap', 'type', 'value'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'burst', 'check', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'help', 'key', 'lengths', 'list', 'main', 'max', 'missing', 'missing_events', 'ok', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results_dir', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'triage_seed', 'tuple', 'unsorted', 'v', 'verified', 'warn_only'], ['anomalies', 'float', 'thresholds'], ['int', 'r', 'str', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 38, 84, 3, 4, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 129, 4.988772744577, 0.024355670575, 0.002018768613], ['triage', 31, 5.099729571144, 114, 5.167109985835, 0.02176540725, 0.003902007785], ['int', 29, 5.195944886404, 107, 5.258533013599, 0.01951067287, 0.007668486127], ['str', 26, 5.35348616339, 96, 5.415037499279, 0.011323277672, 0.001077149027], ['thresholds', 24, 5.46896338081, 89, 5.524266569034, 0.008137030233, 0.002018768613], ['anomalies', 22, 5.594494262894, 81, 5.660149997115, 0.004002411026, 0.002018768613], ['float', 20, 5.731997786644, 74, 5.790546634371, 0.00084242123, 0.005785246956], ['path', 19, 5.805998368088, 70, 5.870716983055, -0.001211960655, 0.000135529442], ['DataError', 16, 6.053925881531, 59, 6.117356950638, -0.003531121037, 0.001077149027], ['append', 15, 6.147035285923, 56, 6.192645077942, -0.005573488542, 0.005785246956]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 12, 8.415037499279, -0.002422833206, 0.002018768613], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 12, 8.415037499279, -0.00147943698, 0.002018768613], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 12, 8.415037499279, -0.002422833206, 0.002018768613], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 12, 8.415037499279, -0.002422833206, 0.001077149027], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 12, 8.415037499279, -0.00147943698, 0.000135529442], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 12, 8.415037499279, -0.002422833206, 0.002018768613], ['TORQUE_COLUMNS', 3, 8.46896338081, 12, 8.415037499279, -0.004309625659, 0.001077149027], ['_runs', 3, 8.46896338081, 12, 8.415037499279, -0.006196418112, 0.002018768613], ['bad', 3, 8.46896338081, 12, 8.415037499279, -0.007139814338, 0.002960388199], ['beside_script', 3, 8.46896338081, 12, 8.415037499279, -0.007139814338, 0.00484362737]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-tans" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

