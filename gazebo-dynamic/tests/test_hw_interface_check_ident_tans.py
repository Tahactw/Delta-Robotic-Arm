"""Identifier-tans parity for hw_interface_check.py (Issue #6679, static, no sim).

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


class TestHwInterfaceCheckIdentTans(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 4096, 12, [0.00763671875, 0.001571385866, 7.404706e-05, 7.433929e-05, 1.8547992e-05, 0.0008984375, 'get', 0.025390625, 'stderr', 0, 5.456911286389, 5.44708720752, 7.404706e-05, 1.000013594067, 0.999986406118, [['get', 16, 324, 1579, 0.08, 0.0791015625, 0.0008984375, 0.01123046875, 3.660149997115], ['errors', 15, 304, 1109, 0.075, 0.07421875, 0.00078125, 0.010416666667, 3.752072486556], ['append', 9, 183, 289, 0.045, 0.044677734375, 0.000322265625, 0.007161458333, 4.484300161716], ['key', 8, 163, 2315, 0.04, 0.039794921875, 0.000205078125, 0.005126953125, 4.651271845769], ['path', 8, 163, 2990, 0.04, 0.039794921875, 0.000205078125, 0.005126953125, 4.651271845769], ['limits', 7, 142, 2499, 0.035, 0.03466796875, 0.00033203125, 0.009486607143, 4.850252880495], ['v', 7, 142, 3668, 0.035, 0.03466796875, 0.00033203125, 0.009486607143, 4.850252880495], ['contract', 6, 122, 841, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437], ['parent', 6, 122, 2868, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437], ['want', 6, 122, 3892, 0.03, 0.02978515625, 0.00021484375, 0.007161458333, 5.069262662437]], [['__name__', 1, 21, 268, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['count', 1, 21, 963, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['dict', 1, 21, 984, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['dumps', 1, 21, 1005, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['ensure_ascii', 1, 21, 1067, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['enumerate', 1, 21, 1088, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['exit', 1, 21, 1454, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['file', 1, 21, 1475, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['float', 1, 21, 1496, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221], ['isfinite', 1, 21, 2067, 0.005, 0.005126953125, 0.000126953125, 0.025390625, 7.607682577221]]], [[42, 41, 82, 41, 62, 21, 183, 82, 82, 41, 102, 62, 122, 21, 21, 21, 41, 21, 21, 304, 41, 21, 21, 21, 62, 324, 82, 82, 21, 62, 62, 62, 41, 163, 21, 142, 21, 41, 41, 21, 62, 41, 122, 163, 82, 21, 41, 62, 41, 41, 21, 21, 82, 62, 41, 142, 82, 122, 82], [42, 41, 82, 41, 62, 21, 183, 82, 82, 41, 102, 62, 122, 21, 21, 21, 41, 21, 21, 304, 41, 21, 21, 21, 62, 324, 82, 82, 21, 62, 62, 62, 41, 163, 21, 142, 21, 41, 41, 21, 62, 41, 122, 163, 82, 21, 41, 62, 41, 41, 21, 21, 82, 62, 41, 142, 82, 122, 82], True, [[0, 0, 'EXPECTED'], [1, 2481, 'len'], [2, 866, 'contract'], [3, 3347, 'resolve'], [4, 1732, 'get'], [5, 117, 'Path'], [6, 2598, 'limits'], [7, 983, 'count'], [8, 3464, 'stderr'], [9, 1849, 'get']], [[4086, 3862, 'walk'], [4087, 2247, 'json'], [4088, 632, 'argv'], [4089, 3113, 'path'], [4090, 1498, 'float'], [4091, 3979, 'want'], [4092, 2364, 'key'], [4093, 749, 'check'], [4094, 3230, 'print'], [4095, 1615, 'get']], 4096, 1, 1.0, 0, 0.0, [['get', 324, 12.665634674923, 5, 28], ['errors', 304, 13.425742574257, 5, 28], ['append', 183, 22.324175824176, 5, 33], ['key', 163, 25.08024691358, 5, 38], ['path', 163, 25.08024691358, 5, 38], ['limits', 142, 28.780141843972, 5, 38], ['v', 142, 28.815602836879, 5, 38], ['contract', 122, 33.578512396694, 5, 38], ['parent', 122, 33.537190082645, 5, 38], ['want', 122, 33.578512396694, 5, 38]]], [[[3, 232, 0.056640625, 0.05726445744, 0.145777061076], [4, 702, 0.17138671875, 0.17294336801, 0.347913727071], [5, 1235, 0.301513671875, 0.303017786266, 0.302559967748], [6, 1252, 0.3056640625, 0.304254625068, 0.162144728885], [7, 499, 0.121826171875, 0.120615001311, 0.034509171538], [8, 176, 0.04296875, 0.041904761905, 0.007095343681]], [5.3935546875, 5.0, 1.192791443085, 3.0, 8.0], 5.383726630515, 5.383726630515, [['get', 324, 3, 4, 3.58024691358], ['errors', 304, 3, 4, 3.684210526316], ['append', 183, 4, 5, 4.398907103825], ['key', 163, 4, 5, 4.570552147239], ['path', 163, 4, 5, 4.570552147239], ['limits', 142, 4, 5, 4.802816901408], ['v', 142, 4, 5, 4.802816901408], ['contract', 122, 5, 6, 5.049180327869], ['parent', 122, 5, 6, 5.049180327869], ['want', 122, 5, 6, 5.049180327869]], [['__name__', 21, 7, 8, 7.52380952381], ['count', 21, 7, 8, 7.52380952381], ['dict', 21, 7, 8, 7.52380952381], ['dumps', 21, 7, 8, 7.52380952381], ['ensure_ascii', 21, 7, 8, 7.52380952381], ['enumerate', 21, 7, 8, 7.52380952381], ['exit', 21, 7, 8, 7.52380952381], ['file', 21, 7, 8, 7.52380952381], ['float', 21, 7, 8, 7.52380952381], ['isfinite', 21, 7, 8, 7.52380952381]]], [7388, 4096, 1089, 1101.0, 5.505, 0.057986839539, 1.01064562134, 0.989466514162, 5.445, [[3, 7, 0.035], [4, 34, 0.17], [5, 64, 0.32], [6, 61, 0.305], [7, 26, 0.13], [8, 8, 0.04]], [5.445, 5.0, 1.138848102251, 3.0, 8.0], [4.0, 4.0, 5.0, 5.0, 5.0, 6.0, 6.0, 6.0, 7.0], [194, 3, [5614], 188, 5.252422775365], [[200, 'main', 41, 23, 2007, 6, 0, 4096, 6103], [199, 'sys', 62, 33, 2009, 6, 23, 6103, 6105], [198, 'exit', 21, 2, 448, 8, 217, 6105, 4544], [197, '__name__', 21, 14, 3023, 7, 64, 4544, 7119], [196, 'errors', 304, 140, 1904, 4, 15, 7119, 6000], [195, 'errors', 304, 71, 963, 4, 0, 6000, 5059], [194, 'print', 82, 76, 3881, 5, 3, 5059, 7977], [193, 'e', 41, 21, 2391, 7, 41, 7977, 6487], [192, 'print', 82, 19, 873, 6, 23, 6487, 4969], [191, 'errors', 304, 6, 88, 4, 9, 4969, 4184]], [[10, 's', 41, 31, 3295, 6, 22, 4630, 7391], [9, 's', 41, 16, 1474, 7, 95, 7391, 5570], [8, 'get', 324, 24, 316, 4, 2, 5570, 4412], [7, 'names', 41, 27, 2887, 6, 60, 4412, 6983], [6, 'errors', 304, 132, 1800, 4, 7, 6983, 5896], [5, 'contract', 122, 62, 2102, 5, 8, 5896, 6198], [4, 'check', 102, 91, 3743, 5, 22, 6198, 7839], [3, 'REQUIRED_SIGNALS', 41, 20, 2214, 7, 31, 7839, 6310], [2, 'PID', 41, 8, 738, 7, 38, 6310, 4834], [1, 'EXPECTED', 42, 33, 3292, 6, 34, 4834, 7388]], [[1, 6.607682577221, 6.607682577221, 0.0, 0.0, 0.0, 0.0], [2, 13.250130572603, 6.625065286302, 6.642447995382, 2.005261363232, 0.01738270908, 1.002630681616], [4, 25.220153226014, 6.305038306503, 11.97002265341, 1.903389033627, -0.320026979798, 0.951694516813], [8, 44.344086367504, 5.543010795938, 19.123933141491, 1.758279815753, -0.762027510565, 0.879139907877], [16, 91.734898387811, 5.733431149238, 47.390812020306, 2.068706470296, 0.1904203533, 1.034353235148], [32, 172.293681165538, 5.384177536423, 80.558782777728, 1.878169422908, -0.349253612815, 0.939084711454], [64, 322.193352924007, 5.034271139438, 149.899671758468, 1.870024197895, -0.349906396985, 0.935012098948], [128, 675.061811123014, 5.273920399399, 352.868458199007, 2.095207132601, 0.239649259961, 1.047603566301], [200, 1089.417441504097, 5.44708720752, 414.355630381083, 1.613803985878, 0.173166808122, 1.032834550962]], [[1, 6, 6.0, 0.0, 0.0, 0.0, 0.0], [2, 13, 6.5, 7.0, 2.166666666667, 0.5, 1.083333333333], [4, 25, 6.25, 12.0, 1.923076923077, -0.25, 0.961538461538], [8, 44, 5.5, 19.0, 1.76, -0.75, 0.88], [16, 92, 5.75, 48.0, 2.090909090909, 0.25, 1.045454545455], [32, 172, 5.375, 80.0, 1.869565217391, -0.375, 0.934782608696], [64, 322, 5.03125, 150.0, 1.872093023256, -0.34375, 0.936046511628], [128, 675, 5.2734375, 353.0, 2.096273291925, 0.2421875, 1.048136645963], [200, 1089, 5.445, 414.0, 1.613333333333, 0.1715625, 1.032533333333]], True, 4096, 1089], [['fixed', 1200.0, -99.0, 0.9175, 99.0], ['bytes8', 1600.0, -499.0, 0.688125, 499.0], ['huffman', 1099.0, 2.0, 1.001819836215, -2.0], ['arithmetic-ideal', 1089.402632092141, 11.597367907859, 1.01064562134, -11.597367907859], ['arithmetic-terminated', 1091.402632092141, 9.597367907859, 1.008793608908, -9.597367907859], ['lz78', 1426.0, -325.0, 0.772089761571, 325.0], ['bwt-mtf', 1025.936659513045, 75.063340486955, 1.073165667481, -75.063340486955], ['ppm', 1153.608215267324, -52.608215267324, 0.954396809444, 52.608215267324], ['ctw', 1076.150363622628, 24.849636377372, 1.023091230759, -24.849636377372], ['repair', 1239.0, -138.0, 0.888619854722, 138.0], ['dmc', 1250.039640685896, -149.039640685896, 0.880772068473, 149.039640685896], ['rans', 1120.0, -19.0, 0.983035714286, 19.0]]], [[['L-256', 200, 59, 256, False, 5.473614767465, 5.52, 1096, 256, True, 0.015, 1.00272479564], ['L-1024', 200, 59, 1024, False, 5.449702261497, 5.5, 1090, 1672, True, -0.005, 0.999091734787], ['L-16384', 200, 59, 16384, False, 5.447025565099, 5.515, 1089, 21081, True, 0.01, 1.001816530427], ['L-65536', 200, 59, 65536, False, 5.447013420674, 5.525, 1089, 86333, True, 0.02, 1.003633060854], ['alloc-pure-largest-remainder', 200, 59, 4096, False, 5.447054502558, 5.505, 1089, 7213, True, 0.0, 1.0], ['spread-mult-1', 200, 59, 4096, False, 5.44708720752, 5.52, 1092, 4119, True, 0.015, 1.00272479564], ['spread-mult-1531', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 5423, True, 0.0, 1.0], ['spread-mult-40503', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 5539, True, 0.0, 1.0], ['spread-bit-reversal', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 4992, True, 0.0, 1.0], ['alphabet-freq-desc', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 5948, True, 0.0, 1.0], ['encode-forward', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 4107, True, 0.0, 1.0], ['end-L+L//2', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 7388, True, 0.0, 1.0], ['end-2L-1', 200, 59, 4096, False, 5.44708720752, 5.51, 1090, 7388, True, 0.005, 1.000908265213], ['no-initial-state-charge', 200, 59, 4096, False, 5.44708720752, 5.445, 1089, 7388, True, -0.06, 0.989100817439], ['state-charge-2R', 200, 59, 4096, False, 5.44708720752, 5.565, 1089, 7388, True, 0.06, 1.010899182561], ['reversed', 200, 59, 4096, False, 5.44708720752, 5.505, 1089, 4107, True, 0.0, 1.0], ['hapax-merged', 200, 44, 4096, False, 5.127058655346, 5.185, 1025, 6036, True, -0.32, 0.94187102634], ['hapax-removed', 184, 43, 4096, False, 5.13571019525, 5.201086956522, 945, 4096, True, -0.303913043478, 0.944793270939], ['dis-merged', 200, 44, 4096, False, 5.127058655346, 5.185, 1025, 6036, True, -0.32, 0.94187102634], ['cap-2-overflow', 200, 60, 4096, False, 3.97283707937, 4.03, 794, 4881, True, -1.475, 0.732061762035], ['cap-5-overflow', 200, 60, 4096, False, 5.294321618619, 5.355, 1059, 4339, True, -0.15, 0.972752043597], ['cap-10-overflow', 200, 60, 4096, False, 5.537634339227, 5.595, 1107, 6452, True, 0.09, 1.016348773842]], [['N-half', 11.01, 5.505, 2.0], ['N-double', 2.7525, -2.7525, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['append-hapax', 201, 60, 4096, False, 5.465225114547, 5.522388059701, 1098, 7213, True, 0.017388059701, 1.003158593951], ['remove-first-hapax', 199, 58, 4096, False, 5.428833078204, 5.48743718593, 1080, 4867, True, -0.01756281407, 0.996809661386]], [5.6, 136, 6.250198203429, 10, 6.195, 0.885, 5.380751818113, 5.768041076337, 1.885, 5.129683297565, 0.800995024876, 7.13, 4.586313713865, 5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.475514950468, 0.135993544714, -0.268214269709, 0.111144379892, 0.022853303105, -0.057986839539, 0.040497626485, -0.358662525139, 0.215773586132, -0.245113891886, -0.040271038618, -0.126719697373, -0.229622972313, 0.152868400722, 0.15120394139, 0.133337971448, 0.187212620285, 0.192611305801, 0.235182200038, 0.229774216899, -0.467586038357, 0.913621262404, 1.024703641183, 0.951278061815, 1.020189714785, 1.004151372044, 0.989466514162, 1.007356517073, 0.93484786101, 1.039195928453, 0.955474315734, 0.992684643303, 0.976980981404, 0.958288288408, 1.027769010122, 1.02746665602, 1.024221248219, 1.034007742105, 1.034988429755, 1.042721562223, 1.041739185631, 0.915061573414, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -5.384784045593, 1.540005985423, -3.037288141847, 1.258611286582, 0.258793339362, -0.656649403133, 0.458599614515, -4.061534219316, 2.443444024042, -2.775696900973, -0.456033708375, -1.434987909438, -2.600276009396, 1.731098726704, 1.712250204592, 1.509933979189, 2.120016478671, 2.181151792293, 2.663229320819, 2.601988719868, -5.294996165331, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 22.730909744445, 21.588052601588, 29.508052601588, 31.557700842794, 21.946784423837, 18.718487384196, 25.997081077878, 63.871503305813, 29.854507750679, 14.588052601588, 14.588052601588, -34.465075780982, -41.240017389412, -45.116947398412, 1.500549107595, 1.475382665539, 1.649786108988, 1.694920668474, 1.483282168705, 1.412193012116, 1.572472280253, 2.406491176109, 1.657415271993, 1.321238207946, 1.321238207946, 0.241057083974, 0.091868555479, 0.006496087856], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.111732120855, 0.111732120855, 7.607682577221, 21.0, 7.5], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.170659111881, 0.282391232736, 6.639964751228, 41.071428571429, 6.571428571429], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.149838522315, 0.432229755051, 6.045803689613, 62.0, 6.074074074074], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.186455733216, 0.618685488267, 5.642447995382, 82.0, 5.611111111111], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.024451484138, 0.643136972404, 5.327574658029, 102.0, 5.2], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.083757359161, 0.726894331565, 5.069262662437, 122.0, 5.055555555556], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.062330138788, 0.789224470353, 4.850252880495, 142.0, 4.785714285714], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.068312059911, 0.857536530264, 4.651271845769, 163.0, 4.75], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.037046131187, 0.894582661451, 4.484300161716, 183.0, 4.666666666667], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.894582661451, 0.0, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.105417338549, 1.0, 3.704628621038, 314.0, 3.774193548387]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.469387755102, -0.035612244898, 0.993530927357, 5.414014088518, -0.033073119002, 0.993928292729, 1060, -29.0, 0.973370064279, 23, 5.75], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.477157360406, -0.027842639594, 0.994942299801, 5.416105737929, -0.030981469591, 0.994312286841, 1067, -22.0, 0.979797979798, 18, 6.0], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 183, 4.484300161716, 40.358701455444, 0.037046131187, 5.451502606223, 0.004489445762, 1.000824203216, 5.507537688442, 0.002537688442, 1.000460978827, 5.451596469902, 0.004509262382, 1.000827830033, 1084, -5.0, 0.995408631772, 5.426437828822, -0.020575331639, 0.996222639632, 5.486910994764, -0.018089005236, 0.99671407716, 5.426513467174, -0.020573740347, 0.996222983117, 1036, -53.0, 0.951331496786, 42, 4.666666666667], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.507537688442, 0.002537688442, 1.000460978827, 5.445138769163, -0.001948438357, 0.999642297198, 1084, -5.0, 0.995408631772, 5.413849610121, -0.033163550339, 0.993911608186, 5.469387755102, -0.035612244898, 0.993530927357, 5.414014088518, -0.033073119002, 0.993928292729, 1060, -29.0, 0.973370064279, 22, 5.5], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.469387755102, -0.035612244898, 0.993530927357, 5.414014088518, -0.033073119002, 0.993928292729, 1060, -29.0, 0.973370064279, 23, 5.75], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 102, 5.327574658029, 26.637873290143, 0.024451484138, 5.446881075878, -0.000132084582, 0.999975751007, 5.502512562814, -0.002487437186, 0.999548149467, 5.44696942044, -0.000117787081, 0.999978376135, 1083, -6.0, 0.994490358127, 5.413694593809, -0.033318566651, 0.993883149229, 5.471794871795, -0.033205128205, 0.993968187429, 5.413854782022, -0.033232425498, 0.993899046549, 1055, -34.0, 0.968778696051, 26, 5.2], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.477157360406, -0.027842639594, 0.994942299801, 5.416105737929, -0.030981469591, 0.994312286841, 1067, -22.0, 0.979797979798, 19, 6.333333333333], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.507537688442, 0.002537688442, 1.000460978827, 5.448434298804, 0.001347091284, 1.000247304886, 1084, -5.0, 0.995408631772, 5.415073507865, -0.031939652596, 0.99413629972, 5.474226804124, -0.030773195876, 0.994409955336, 5.415244697181, -0.031842510339, 0.994154213229, 1050, -39.0, 0.964187327824, 31, 5.166666666667], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 304, 3.752072486556, 56.281087298346, 0.051661635985, 5.455377304777, 0.008364144317, 1.001535546926, 5.51256281407, 0.00756281407, 1.001373808187, 5.455464944403, 0.008377736882, 1.001538021435, 1085, -4.0, 0.996326905418, 5.473190936578, 0.026177776117, 1.004805895515, 5.535135135135, 0.030135135135, 1.005474138989, 5.473346228207, 0.026259020686, 1.004820745416, 1012, -77.0, 0.929292929293, 58, 3.866666666667], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 324, 3.660149997115, 58.562399953846, 0.053755702564, 5.455860978348, 0.008847817887, 1.001624343035, 5.51256281407, 0.00756281407, 1.001373808187, 5.455955447843, 0.008868240323, 1.001628070193, 1085, -4.0, 0.996326905418, 5.483515185064, 0.036502024603, 1.006701291796, 5.54347826087, 0.03847826087, 1.006989693164, 5.483638355273, 0.036551147753, 1.006710218941, 1008, -81.0, 0.925619834711, 59, 3.6875], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.469387755102, -0.035612244898, 0.993530927357, 5.414014088518, -0.033073119002, 0.993928292729, 1060, -29.0, 0.973370064279, 24, 6.0], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.469387755102, -0.035612244898, 0.993530927357, 5.414014088518, -0.033073119002, 0.993928292729, 1060, -29.0, 0.973370064279, 22, 5.5], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 163, 4.651271845769, 37.210174766151, 0.034156029956, 5.450594015935, 0.003580855474, 1.000657397985, 5.507537688442, 0.002537688442, 1.000460978827, 5.45068201936, 0.003594811839, 1.000659951218, 1084, -5.0, 0.995408631772, 5.421584345186, -0.025428815275, 0.995331603849, 5.484375, -0.020625, 0.996253405995, 5.421667593614, -0.025419613906, 0.995333356538, 1041, -48.0, 0.955922865014, 38, 4.75], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 142, 4.850252880495, 33.951770163467, 0.031165069394, 5.449554789324, 0.002541628863, 1.000466609642, 5.507537688442, 0.002537688442, 1.000460978827, 5.449643257797, 0.002556050276, 1.000469250845, 1084, -5.0, 0.995408631772, 5.417756926344, -0.029256234117, 0.994628940071, 5.476683937824, -0.028316062176, 0.994856301149, 5.417899716521, -0.029187491, 0.994641633246, 1045, -44.0, 0.959595959596, 33, 4.714285714286], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 19, 6.333333333333], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.507537688442, 0.002537688442, 1.000460978827, 5.448434298804, 0.001347091284, 1.000247304886, 1084, -5.0, 0.995408631772, 5.415073507865, -0.031939652596, 0.99413629972, 5.474226804124, -0.030773195876, 0.994409955336, 5.415244697181, -0.031842510339, 0.994154213229, 1050, -39.0, 0.964187327824, 30, 5.0], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 163, 4.651271845769, 37.210174766151, 0.034156029956, 5.450594015935, 0.003580855474, 1.000657397985, 5.507537688442, 0.002537688442, 1.000460978827, 5.45068201936, 0.003594811839, 1.000659951218, 1084, -5.0, 0.995408631772, 5.421584345186, -0.025428815275, 0.995331603849, 5.484375, -0.020625, 0.996253405995, 5.421667593614, -0.025419613906, 0.995333356538, 1041, -48.0, 0.955922865014, 38, 4.75], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.474489795918, -0.030510204082, 0.994457728596, 5.414014088518, -0.033073119002, 0.993928292729, 1061, -28.0, 0.974288337925, 22, 5.5], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.474489795918, -0.030510204082, 0.994457728596, 5.414014088518, -0.033073119002, 0.993928292729, 1061, -28.0, 0.974288337925, 22, 5.5], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 62, 6.045803689613, 18.137411068839, 0.016648724702, 5.442585834812, -0.004427325649, 0.99918720122, 5.502512562814, -0.002487437186, 0.999548149467, 5.442678141014, -0.004409066507, 0.999190564362, 1083, -6.0, 0.994490358127, 5.41589081255, -0.031122347911, 0.994286346114, 5.472081218274, -0.032918781726, 0.994020203138, 5.416105737929, -0.030981469591, 0.994312286841, 1066, -23.0, 0.978879706152, 18, 6.0], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 142, 4.850252880495, 33.951770163467, 0.031165069394, 5.449554789324, 0.002541628863, 1.000466609642, 5.507537688442, 0.002537688442, 1.000460978827, 5.449643257797, 0.002556050276, 1.000469250845, 1084, -5.0, 0.995408631772, 5.417756926344, -0.029256234117, 0.994628940071, 5.476683937824, -0.028316062176, 0.994856301149, 5.417899716521, -0.029187491, 0.994641633246, 1045, -44.0, 0.959595959596, 34, 4.857142857143], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.474489795918, -0.030510204082, 0.994457728596, 5.414014088518, -0.033073119002, 0.993928292729, 1061, -28.0, 0.974288337925, 22, 5.5], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 122, 5.069262662437, 30.415575974623, 0.02791911972, 5.448340845001, 0.001327684541, 1.000243745426, 5.507537688442, 0.002537688442, 1.000460978827, 5.448434298804, 0.001347091284, 1.000247304886, 1084, -5.0, 0.995408631772, 5.415073507865, -0.031939652596, 0.99413629972, 5.474226804124, -0.030773195876, 0.994409955336, 5.415244697181, -0.031842510339, 0.994154213229, 1050, -39.0, 0.964187327824, 30, 5.0], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 82, 5.642447995382, 22.569791981528, 0.020717303691, 5.445049277001, -0.00196388346, 0.999639456818, 5.502512562814, -0.002487437186, 0.999548149467, 5.445138769163, -0.001948438357, 0.999642297198, 1083, -6.0, 0.994490358127, 5.413849610121, -0.033163550339, 0.993911608186, 5.474489795918, -0.030510204082, 0.994457728596, 5.414014088518, -0.033073119002, 0.993928292729, 1061, -28.0, 0.974288337925, 22, 5.5]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.026175904879, -0.030773195876, -0.035612244898, 0.03847826087], [-0.000234794663, -0.002487437186, -0.002487437186, 0.00756281407]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, 324, 3.660149997115, 0.03847826087, 0.00756281407], ['errors', 15, 3.736965594166, 304, 3.752072486556, 0.030135135135, 0.00756281407], ['append', 9, 4.473931188332, 183, 4.484300161716, -0.018089005236, 0.002537688442], ['key', 8, 4.643856189775, 163, 4.651271845769, -0.020625, 0.002537688442], ['path', 8, 4.643856189775, 163, 4.651271845769, -0.020625, 0.002537688442], ['limits', 7, 4.836501267717, 142, 4.850252880495, -0.028316062176, 0.002537688442], ['v', 7, 4.836501267717, 142, 4.850252880495, -0.028316062176, 0.002537688442], ['contract', 6, 5.058893689054, 122, 5.069262662437, -0.030773195876, 0.002537688442], ['parent', 6, 5.058893689054, 122, 5.069262662437, -0.030773195876, 0.002537688442], ['want', 6, 5.058893689054, 122, 5.069262662437, -0.030773195876, 0.002537688442]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, 62, 6.045803689613, -0.027842639594, -0.002487437186], ['cols', 3, 6.058893689054, 62, 6.045803689613, -0.027842639594, -0.002487437186], ['freeze', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['isinstance', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['items', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['json', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['missing', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['resolve', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['sys', 3, 6.058893689054, 62, 6.045803689613, -0.032918781726, -0.002487437186], ['Path', 4, 5.643856189775, 82, 5.642447995382, -0.035612244898, -0.002487437186]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-tans" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

