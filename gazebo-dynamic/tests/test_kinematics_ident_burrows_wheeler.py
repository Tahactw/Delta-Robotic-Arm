"""Identifier-burrows-wheeler parity for kinematics.py (Issue #6500, static, no sim).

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
Plugin H=-sum p_i ln p_i (nats), H_bits=H/ln2.
Sentinel symbol is the string "\x00sentinel" (distinct from all
identifiers). Primary BWT appends sentinel (sorts first,
identifiers ascending), length M=N+1, cyclic rotations sorted
lexicographically (doubling cyclic-shift sort, equivalent),
L=last column, primary index=row equal to original
sentinel-terminated sequence. Inverse via LF-mapping
LF(i)=C[L[i]]+occurrence-rank of L[i] in L prefix; reconstruction
pinned boolean. MTF over alphabet [sentinel]+identifiers ascending
unless variant states initial list; index then move to front.
Indices [core,prefix,[variants,N/V rows],sens,comparators,
pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness H/lnV,redundancy,gap,M,
primary index,primary/M,L first-10,L last-10,L symbol
frequency-of-frequencies [[symbol,count]...] symbol ascending
(sentinel first),run count R,R/M,run-length mean,median type-7,
population std,min,max,run-length distribution [[length,count]...],
longest-run count,longest runs [[symbol,length]...] sorted capped
10,first-10 runs,last-10 runs,adjacent-equal pairs in L,share over
M-1,original runs,original runs/N,original adjacent-equal pairs,
share over N-1,R-original runs,ratio,adjacent-share diff,ratio,
inverse-BWT reconstruction equals original (bool),LF displacement
|LF(i)-i| mean,median,min,max,fixed points count,share,
MTF(L) stats,MTF(original) stats,MTF mean diff,ratio,zero-share
diff,ratio,H_L bits (plugin entropy of L incl sentinel),B_bwt0=
M*H_L,B_bwt0/N,redundancy vs H_bits,ratio,H_mtf bits (plugin
entropy of MTF indices),B_mtf=M*H_mtf,B_mtf/N,redundancy,ratio,
MTF run-length bits (zero-run length r charged ceil(log2(r+1))+1,
nonzero index j charged ceil(log2(j+1))+2; ceil(log2 1)=0),per N,
redundancy,ratio,comparisons [[label,total,B_mtf-total,
B_mtf/total,total-B_mtf]...] vs fixed N*ceil(log2 V) (0 if V<=1),
8N,Huffman total,arithmetic L_ideal=N*H_bits,terminated +2,LZ78
bits,lnV,Huffman L_huff (heap (weight,height,min-identifier,
creation-seq), V==1 length 1),Huffman total,Shannon expected
sum p_i ceil(-log2 p_i) (0 if p_i==1),fixed bits,LZ78 c,B_lz78,
bits/token,normalized c*log2(N)/N].
MTF stats [mean,median type-7,population std,min,max,index
distribution [[index,count]...],zero count,zero share,share
indices<=1,<=3,<=7,first-10 indices,last-10 indices]; MTF(original)
alphabet identifiers ascending.
LZ78 (comparator): dictionary empty, longest known prefix plus one
symbol = new phrase; trailing known remainder incomplete; bits
complete phrase ceil(log2(max(dict size before adding,1)))+
ceil(log2(max(V,1))), incomplete ceil(log2(max(dict size,1))).
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N (BWT of first k): [k,R,R/M,MTF zero share,B_mtf/k,
successive R diff,ratio,R/M diff,ratio,zero-share diff,ratio,
B_mtf/k diff,ratio].
variants rows [label,N',R,R/M,MTF zero share,B_mtf/N',R delta vs
primary,ratio,R/M delta,ratio,zero-share delta,ratio,B_mtf/N'
delta,ratio]: reversed,alphabet-ascending relabelling (R
invariant identity),frequency-rank (f desc id asc) relabelling,
hapax-merged (hapax types one symbol),hapax-removed,dis-merged
(f_i<=2 one symbol),cap k=2,5,10 (occurrences beyond cap per type
-> one overflow symbol),sentinel sorts last (MTF alphabet still
[sentinel]+identifiers ascending),no-sentinel BWT (rotations of
original, ties by rotation offset via stable cyclic sort, primary
offset 0, MTF alphabet identifiers ascending),MTF initial list
[sentinel]+frequency-desc/id-asc,MTF initial list
[sentinel]+first-occurrence order. Relabelled/merged symbols are
distinct symbols for BWT/MTF alphabets (ascending).
N/V rows: B_mtf denominator N/2,2N [label,value,delta vs B_mtf/N,
ratio]; fixed-length total with V replaced by V_1 / V-V_1
[label,total,delta vs fixed total,ratio].
sens rows same format as variants: adding appends one new hapax
occurrence; removing deletes sole occurrence of alphabetically
first hapax type (identity if V_1==0); BWT rebuilt.
comparators [Huffman L_huff,redundancy L_huff-H_bits,Shannon
expected,fixed bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive
arithmetic bits/token alpha=0.5 (known alphabet V, counts start
alpha, update after token),LZ78 bits/token,normalized complexity,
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
Margalef,Menhinick,TTR] (formulas as previously defined; entropies
nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and vs
B_mtf/N, in Basharin sd units (sd_b/ln2) vs both; richness
diffs/ratios vs exp(H) and vs 2^(B_mtf/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,BWT L run-start share (runs in L whose symbol has
f_i==k, over R; sentinel runs in denominator only),cum,mean
self-information] cumulative at >10 (0.0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,loo H_bits,delta,ratio,R,delta,ratio,R/M,delta,ratio,MTF
zero share,delta,ratio,B_mtf/N',delta,ratio,lot same 15 fields]
loo=remove first occurrence rebuilt, lot=exclude all occurrences
rebuilt (N' = rebuilt length).
Agg count+mean/median/min/max lot R delta,lot B_mtf/N delta,loo R
delta; lot R bands (-inf,-5),[-5,-1),[-1,0),[0,1),[1,5),[5,inf);
top/bottom-10 eligible incl f_i,self-information,lot/loo R delta.
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-burrows-wheeler anchors in repo Markdown (code
search total_count=0) -- code-only divergence pinned.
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
    def runs_of(s):
        out=[]
        for sym in s:
            if out and out[-1][0]==sym: out[-1][1]+=1
            else: out.append([sym,1])
        return out
    def mtf_encode(s,alpha):
        lst=list(alpha); out=[]
        for sym in s:
            j=lst.index(sym); out.append(j)
            if j: lst.insert(0,lst.pop(j))
        return out
    def bwt_summary(tokens,sentinel="first",mtf_init=None):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens),key=sortkey)
        if sentinel is None:
            s=tokens; rank={v:i for i,v in enumerate(alpha)}
            ranks=[rank[t] for t in s]; default_alpha=alpha
        else:
            s=tokens+[SENT]
            if sentinel=="last":
                rank={v:i for i,v in enumerate(alpha)}; rank[SENT]=len(alpha)
            else:
                rank={SENT:0}; rank.update({v:i+1 for i,v in enumerate(alpha)})
            ranks=[rank[t] for t in s]; default_alpha=[SENT]+alpha
        M=len(s); order=cyc_order(ranks)
        L=[s[i-1] for i in order] if M else []
        primary=order.index(0) if M else 0
        runs=runs_of(L); R=len(runs)
        mtf=mtf_encode(L,mtf_init if mtf_init is not None else default_alpha)
        H_L=entropy(collections.Counter(L))/LN2 if L else 0.0
        H_mtf=entropy(collections.Counter(mtf))/LN2 if mtf else 0.0
        B_bwt0=M*H_L; B_mtf=M*H_mtf
        # MTF run-length variant bits
        rle=0; i=0
        while i<len(mtf):
            if mtf[i]==0:
                j=i
                while j<len(mtf) and mtf[j]==0: j+=1
                rle+=clog2(j-i+1)+1; i=j
            else:
                rle+=clog2(mtf[i]+1)+2; i+=1
        zero=sum(1 for x in mtf if x==0)
        return dict(N=N,M=M,order=order,L=L,primary=primary,runs=runs,R=R,
                    RM=div(R,M),mtf=mtf,zero=zero,zero_share=div(zero,M),
                    H_L=H_L,H_mtf=H_mtf,B_bwt0=B_bwt0,B_mtf=B_mtf,
                    bmtf_pt=div(B_mtf,N),rle=rle,alpha=alpha,s=s)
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
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
    z=bwt_summary(seq); L=z["L"]; M=z["M"]; R0=z["R"]; RM0=z["RM"]
    zero0=z["zero_share"]; bpt0=z["bmtf_pt"]; B_mtf=z["B_mtf"]
    runs=z["runs"]; rlens=[x[1] for x in runs]
    run_dist=[[k,v] for k,v in sorted(collections.Counter(rlens).items())]
    maxrun=max(rlens) if rlens else 0
    longest=sorted([list(x) for x in runs if x[1]==maxrun],key=lambda x:sortkey(x[0])) if runs else []
    adj_L=sum(1 for a,b in zip(L,L[1:]) if a==b)
    orig_runs=runs_of(seq); Rorig=len(orig_runs)
    adj_o=sum(1 for a,b in zip(seq,seq[1:]) if a==b)
    # LF mapping + inverse
    F=sorted(L,key=sortkey); C={}; occ=collections.Counter()
    for sym in F:
        if sym not in C: C[sym]=sum(1 for x in F if sortkey(x)<sortkey(sym))
    lf=[]; seen=collections.Counter()
    for sym in L:
        lf.append(C[sym]+seen[sym]); seen[sym]+=1
    disp=[abs(lf[i]-i) for i in range(M)]
    fixed_pts=sum(1 for i in range(M) if lf[i]==i)
    # inverse: reconstruct sentinel-terminated sequence
    if M:
        row=z["primary"]; recon=[]
        for _ in range(M):
            recon.append(L[row]); row=lf[row]
        recon=list(reversed(recon))
        inverse_ok=(recon==seq+[SENT])
    else:
        inverse_ok=True
    mtf=z["mtf"]
    def mtf_stats(idx):
        dist=[[k,v] for k,v in sorted(collections.Counter(idx).items())]
        zero=sum(1 for x in idx if x==0)
        return [r(mean(idx)),r(q(idx,0.5)),r(pstd(idx)),
                min(idx) if idx else 0,max(idx) if idx else 0,dist,
                zero,r(div(zero,len(idx))),
                r(div(sum(1 for x in idx if x<=1),len(idx))),
                r(div(sum(1 for x in idx if x<=3),len(idx))),
                r(div(sum(1 for x in idx if x<=7),len(idx))),
                idx[:10],idx[-10:]]
    mtf_L_stats=mtf_stats(mtf)
    mtf_orig=mtf_encode(seq,sorted(freq))
    mtf_o_stats=mtf_stats(mtf_orig)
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
                 ("arithmetic-terminated",Lterm),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_mtf-tot),r(div(B_mtf,tot)),r(tot-B_mtf)]
                 for lab,tot in comp_totals]
    L_fof=[[sym,cnt] for sym,cnt in sorted(collections.Counter(L).items(),key=lambda kv:sortkey(kv[0]))]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          M,z["primary"],r(div(z["primary"],M)),L[:10],L[-10:],L_fof,
          R0,r(RM0),r(mean(rlens)),r(q(rlens,0.5)),r(pstd(rlens)),
          min(rlens) if rlens else 0,maxrun,run_dist,
          len(longest),longest[:10],runs[:10],runs[-10:],
          adj_L,r(div(adj_L,M-1)) if M>1 else 0.0,
          Rorig,r(div(Rorig,total)),adj_o,
          r(div(adj_o,total-1)) if total>1 else 0.0,
          R0-Rorig,r(div(R0,Rorig)),
          r(div(adj_L,M-1)-div(adj_o,total-1)) if M>1 and total>1 else 0.0,
          r(div(div(adj_L,M-1),div(adj_o,total-1))) if M>1 and total>1 else 0.0,
          inverse_ok,r(mean(disp)),r(q(disp,0.5)),
          min(disp) if disp else 0,max(disp) if disp else 0,
          fixed_pts,r(div(fixed_pts,M)),
          mtf_L_stats,mtf_o_stats,
          r(mtf_L_stats[0]-mtf_o_stats[0]),r(div(mtf_L_stats[0],mtf_o_stats[0])),
          r(zero0-mtf_o_stats[7]),r(div(zero0,mtf_o_stats[7])),
          r(z["H_L"]),r(z["B_bwt0"]),r(div(z["B_bwt0"],total)),
          r(div(z["B_bwt0"],total)-Hbits),r(div(div(z["B_bwt0"],total),Hbits)),
          r(z["H_mtf"]),r(B_mtf),r(bpt0),r(bpt0-Hbits),r(div(bpt0,Hbits)),
          z["rle"],r(div(z["rle"],total)),r(div(z["rle"],total)-Hbits),
          r(div(div(z["rle"],total),Hbits)),
          comparisons,r(lnV),r(Lhuff),huff_total,r(exp_sh),fixed,
          lz_c,lz_bits,r(lz_bpt),r(lz_norm)]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        zk=bwt_summary(seq[:k])
        cur=(zk["R"],zk["RM"],zk["zero_share"],zk["bmtf_pt"])
        prefix.append([k,cur[0],r(cur[1]),r(cur[2]),r(cur[3]),
                       cur[0]-prev[0] if prev else 0,
                       r(div(cur[0],prev[0])) if prev else 0.0,
                       r(cur[1]-prev[1]) if prev else 0.0,
                       r(div(cur[1],prev[1])) if prev else 0.0,
                       r(cur[2]-prev[2]) if prev else 0.0,
                       r(div(cur[2],prev[2])) if prev else 0.0,
                       r(cur[3]-prev[3]) if prev else 0.0,
                       r(div(cur[3],prev[3])) if prev else 0.0])
        prev=cur
    first_occ={}
    for i,tok in enumerate(seq):
        if tok not in first_occ: first_occ[tok]=i
    ranked_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))]
    alpha_ids=sorted(freq)
    def relabel(order):
        mp={v:i for i,v in enumerate(order)}
        return [mp[t] for t in seq]
    def variant_row(label,tokens,sentinel="first",mtf_init=None):
        zk=bwt_summary(tokens,sentinel=sentinel,mtf_init=mtf_init)
        return [label,len(tokens),zk["R"],r(zk["RM"]),r(zk["zero_share"]),
                r(zk["bmtf_pt"]),zk["R"]-R0,r(div(zk["R"],R0)),
                r(zk["RM"]-RM0),r(div(zk["RM"],RM0)),
                r(zk["zero_share"]-zero0),r(div(zk["zero_share"],zero0)),
                r(zk["bmtf_pt"]-bpt0),r(div(zk["bmtf_pt"],bpt0))]
    variants=[]
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("alphabet-relabel",relabel(alpha_ids)))
    variants.append(variant_row("frequency-rank-relabel",relabel(ranked_ids)))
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
    variants.append(variant_row("sentinel-last",seq,sentinel="last"))
    variants.append(variant_row("no-sentinel",seq,sentinel=None))
    variants.append(variant_row("mtf-init-frequency",seq,
        mtf_init=[SENT]+ranked_ids))
    variants.append(variant_row("mtf-init-first-occurrence",seq,
        mtf_init=[SENT]+sorted(freq,key=lambda v:(first_occ[v],v))))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_mtf,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row("V1+1-add-hapax",seq+["\x00a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row("max(V1-1,0)-remove-hapax",rm))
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
    comparators=([r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
                  r(div(Lideal,total)),r(div(Lterm,total)),r(adapt_pt),r(lz_bpt),r(lz_norm)]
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
    run_start_counts=collections.Counter(sym for sym,_ in runs)
    spectrum=[]; cum=[0,0,0.0,0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        rs_k=sum(run_start_counts.get(x,0) for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=rs_k
        sis=[-math.log(ps[x],2) for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(rs_k,R0)),r(div(cum[3],R0)),r(mean(sis))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    rs_gt=sum(run_start_counts.get(x,0) for x in gt_ids)
    sis_gt=[-math.log(ps[x],2) for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(rs_gt,R0)),r(div(cum[3]+rs_gt,R0)),
                     r(mean(sis_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        zk=bwt_summary(tokens)
        return Hb,zk["R"],zk["RM"],zk["zero_share"],zk["bmtf_pt"]
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,R1,RM1,zs1,bpt1=seq_quantities(loo_tokens)
        Hb2,R2,RM2,zs2,bpt2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       R1,R1-R0,r(div(R1,R0)),r(RM1),r(RM1-RM0),r(div(RM1,RM0)),
                       r(zs1),r(zs1-zero0),r(div(zs1,zero0)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       R2,R2-R0,r(div(R2,R0)),r(RM2),r(RM2-RM0),r(div(RM2,RM0)),
                       r(zs2),r(zs2-zero0),r(div(zs2,zero0)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0))])
    agg=[len(per_id),agg4([p[25] for p in per_id]),
         agg4([p[34] for p in per_id]),agg4([p[10] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[25]<-5),
           sorted(p[0] for p in per_id if -5<=p[25]<-1),
           sorted(p[0] for p in per_id if -1<=p[25]<0),
           sorted(p[0] for p in per_id if 0<=p[25]<1),
           sorted(p[0] for p in per_id if 1<=p[25]<5),
           sorted(p[0] for p in per_id if p[25]>=5)]
    top_elig=[[p[0],p[1],p[3],p[25],p[10]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[25],p[10]]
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


class TestKinematicsIdentBurrowsWheeler(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 202, 17, 0.084158415842, ['A', 'i', 'd', 'phi', 'ZB', 'Rp', 'S', 'c', 'L2e', 'dt'], ['d', 'Rb', 'PHIS', 'PHIS', 'a', 'Rp', 'd', 'Rp', 'v', 'key'], [['\x00sentinel', 1], ['A', 4], ['L1', 4], ['L2', 3], ['L2e', 2], ['PHIS', 3], ['Rb', 2], ['Rp', 3], ['S', 3], ['ValueError', 5], ['ZB', 2], ['__name__', 1], ['a', 3], ['abs', 1], ['all', 2], ['append', 2], ['arctan2', 1], ['array', 9], ['asarray', 1], ['b', 3], ['base', 3], ['c', 3], ['cands', 2], ['cos', 3], ['d', 4], ['deg2rad', 1], ['dt', 3], ['du', 5], ['dz', 5], ['e', 4], ['elbows', 3], ['enumerate', 1], ['float', 1], ['h', 2], ['h2', 5], ['i', 3], ['ik', 2], ['isfinite', 2], ['key', 1], ['linalg', 1], ['max', 3], ['negb', 2], ['norm', 1], ['np', 26], ['p', 15], ['perp', 3], ['phi', 8], ['print', 2], ['q', 2], ['qs', 6], ['r2', 5], ['rad2deg', 1], ['round', 2], ['shape', 1], ['sin', 3], ['sqrt', 2], ['t', 2], ['u', 7], ['v', 2]], 167, 0.826732673267, 1.209580838323, 1.0, 0.522915998674, 1, 4, [[1, 140], [2, 20], [3, 6], [4, 1]], 1, [['array', 4]], [['A', 1], ['i', 1], ['d', 1], ['phi', 1], ['ZB', 1], ['Rp', 1], ['S', 1], ['c', 1], ['L2e', 1], ['dt', 1]], [['L2e', 1], ['d', 2], ['Rb', 1], ['PHIS', 2], ['a', 1], ['Rp', 1], ['d', 1], ['Rp', 1], ['v', 1], ['key', 1]], 35, 0.174129353234, 199, 0.990049751244, 2, 0.01, -32, 0.839195979899, 0.164129353234, 17.412935323383, True, 66.069306930693, 59.5, 1, 179, 0, 0.0, [21.5, 14.5, 20.169884913547, 0, 58, [[0, 35], [1, 9], [2, 9], [3, 3], [4, 6], [5, 5], [6, 4], [7, 3], [8, 5], [9, 6], [10, 5], [11, 8], [12, 1], [13, 1], [14, 1], [15, 1], [16, 2], [17, 2], [18, 4], [20, 1], [21, 2], [22, 1], [23, 2], [24, 5], [25, 4], [26, 1], [27, 2], [28, 3], [29, 5], [30, 1], [31, 1], [33, 1], [34, 1], [35, 3], [37, 4], [38, 1], [40, 3], [41, 3], [42, 3], [44, 2], [45, 4], [46, 3], [47, 1], [48, 2], [49, 2], [50, 3], [51, 3], [53, 6], [54, 3], [55, 2], [56, 2], [57, 6], [58, 6]], 35, 0.173267326733, 0.217821782178, 0.277227722772, 0.366336633663, [1, 35, 25, 46, 13, 11, 12, 24, 11, 28], [0, 53, 50, 0, 37, 57, 4, 1, 54, 58]], [19.771144278607, 12.0, 18.492363979662, 0, 57, [[0, 2], [1, 11], [2, 17], [3, 11], [4, 11], [5, 9], [6, 10], [7, 9], [8, 7], [9, 4], [10, 3], [11, 5], [12, 7], [13, 4], [14, 4], [15, 3], [16, 1], [17, 1], [18, 2], [19, 4], [20, 3], [21, 2], [22, 2], [23, 1], [24, 3], [25, 1], [26, 1], [28, 1], [29, 3], [31, 1], [33, 2], [34, 2], [35, 1], [36, 4], [37, 1], [38, 1], [39, 2], [40, 2], [41, 1], [42, 1], [43, 5], [45, 2], [46, 4], [47, 2], [48, 3], [49, 7], [51, 1], [52, 3], [54, 2], [55, 4], [56, 3], [57, 5]], 2, 0.009950248756, 0.064676616915, 0.203980099502, 0.398009950249, [5, 6, 3, 4, 9, 7, 24, 42, 36, 43], [8, 15, 12, 15, 57, 57, 8, 19, 5, 11]], 1.728855721393, 1.087443381983, 0.163317077977, 17.413366337017, 5.371692220464, 1085.081828533719, 5.398417057382, 0.045260346213, 1.008454889079, 5.140961999897, 1038.47432397921, 5.16653892527, -0.186617785899, 0.965138740379, 1158, 5.761194029851, 0.408037318682, 1.076223682716, [['fixed', 1206.0, -167.52567602079, 0.861089820878, 167.52567602079], ['bytes8', 1608.0, -569.52567602079, 0.645817365659, 569.52567602079], ['huffman', 1082.0, -43.52567602079, 0.959772942679, 43.52567602079], ['arithmetic-ideal', 1075.984498944821, -37.510174965611, 0.965138740379, 37.510174965611], ['arithmetic-terminated', 1077.984498944821, -39.510174965611, 0.963348104723, 39.510174965611], ['lz78', 1374.0, -335.52567602079, 0.755803729243, 335.52567602079]], 4.060443010546, 5.383084577114, 1082, 5.845771144279, 6, 116, 1374, 6.835820895522, 4.415532319287], [[1, 2, 1.0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5, 0.0, 1.0, 0.0, 0.0, 1.377443751082, 0.0], [4, 5, 1.0, 0.0, 1.902410118609, 2, 1.666666666667, 0.0, 1.0, 0.0, 0.0, 0.524966367527, 1.381116373801], [8, 9, 1.0, 0.0, 2.471804688852, 4, 1.8, 0.0, 1.0, 0.0, 0.0, 0.569394570243, 1.299301693506], [16, 17, 1.0, 0.0, 2.945146270291, 8, 1.888888888889, 0.0, 1.0, 0.0, 0.0, 0.473341581439, 1.19149635227], [32, 32, 0.969696969697, 0.030303030303, 4.193760732261, 15, 1.882352941176, -0.030303030303, 0.969696969697, 0.030303030303, 0.0, 1.24861446197, 1.423956689202], [64, 58, 0.892307692308, 0.107692307692, 4.3129372794, 26, 1.8125, -0.077389277389, 0.920192307692, 0.077389277389, 3.553846153846, 0.11917654714, 1.028417583822], [128, 112, 0.868217054264, 0.131782945736, 5.119832333637, 54, 1.931034482759, -0.024090638044, 0.973001871157, 0.024090638044, 1.223698781838, 0.806895054237, 1.18708712925], [201, 167, 0.826732673267, 0.173267326733, 5.16653892527, 55, 1.491071428571, -0.041484380996, 0.952218882603, 0.041484380996, 1.31479324403, 0.046706591632, 1.009122679922]], [[['reversed', 201, 161, 0.79702970297, 0.20297029703, 5.161105646656, -6, 0.964071856287, -0.029702970297, 0.964071856287, 0.029702970297, 1.171428571429, -0.005433278613, 0.998948371687], ['alphabet-relabel', 201, 167, 0.826732673267, 0.173267326733, 5.16653892527, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 201, 172, 0.851485148515, 0.148514851485, 5.35952907935, 5, 1.02994011976, 0.024752475248, 1.02994011976, -0.024752475248, 0.857142857143, 0.19299015408, 1.03735385659], ['hapax-merged', 201, 167, 0.826732673267, 0.173267326733, 4.994678650179, 0, 1.0, 0.0, 1.0, 0.0, 1.0, -0.17186027509, 0.966735898524], ['hapax-removed', 189, 150, 0.789473684211, 0.210526315789, 4.919324625927, -17, 0.898203592814, -0.037258989057, 0.954932240782, 0.037258989057, 1.215037593985, -0.247214299343, 0.952150888067], ['dis-merged', 201, 159, 0.787128712871, 0.212871287129, 4.429310474479, -8, 0.952095808383, -0.039603960396, 0.952095808383, 0.039603960396, 1.228571428571, -0.737228450791, 0.857307094468], ['cap-2-overflow', 201, 147, 0.727722772277, 0.272277227723, 4.509049218707, -20, 0.880239520958, -0.09900990099, 0.880239520958, 0.09900990099, 1.571428571429, -0.657489706563, 0.872740781387], ['cap-5-overflow', 201, 180, 0.891089108911, 0.108910891089, 5.346263316511, 13, 1.077844311377, 0.064356435644, 1.077844311377, -0.064356435644, 0.628571428571, 0.179724391241, 1.034786226106], ['cap-10-overflow', 201, 181, 0.89603960396, 0.10396039604, 5.3881299303, 14, 1.083832335329, 0.069306930693, 1.083832335329, -0.069306930693, 0.6, 0.221591005031, 1.042889642028], ['sentinel-last', 201, 167, 0.826732673267, 0.173267326733, 5.164388659073, 0, 1.0, 0.0, 1.0, 0.0, 1.0, -0.002150266197, 0.999583809156], ['no-sentinel', 201, 166, 0.825870646766, 0.174129353234, 5.070773461802, -1, 0.994011976048, -0.000862026501, 0.998957309262, 0.000862026501, 1.004975124378, -0.095765463467, 0.981464290727], ['mtf-init-frequency', 201, 167, 0.826732673267, 0.173267326733, 5.244844913364, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.078305988094, 1.015156372424], ['mtf-init-first-occurrence', 201, 167, 0.826732673267, 0.173267326733, 5.180474560468, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.013935635198, 1.002697286404]], [['N-half', 10.333077850539, 5.16653892527, 2.0], ['N-double', 2.583269462635, -2.583269462635, 0.5], ['V=V1-fixed', 804.0, -402.0, 0.666666666667], ['V=V-V1-fixed', 1206.0, 0.0, 1.0]]], [['V1+1-add-hapax', 202, 168, 0.827586206897, 0.172413793103, 5.257594488831, 1, 1.005988023952, 0.000853533629, 1.001032417923, -0.000853533629, 0.995073891626, 0.091055563561, 1.017624093204], ['max(V1-1,0)-remove-hapax', 200, 166, 0.825870646766, 0.174129353234, 5.119950862212, -1, 0.994011976048, -0.000862026501, 0.998957309262, 0.000862026501, 1.004975124378, -0.046588063058, 0.990982732593]], [5.383084577114, 0.029927865946, 5.845771144279, 6, 5.353156711168, 5.363106959924, 5.83495840944, 6.835820895522, 4.415532319287, 3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -0.190633249548, 0.266145955896, -0.119760789893, 0.337440877002, 0.274711717888, 0.186617785899, 0.326165732408, -0.036023701405, 0.399734587059, 0.003268717968, 0.221264674862, 0.128287410692, 0.019357203604, 0.405429097827, 0.39117902304, 0.374643185042, 0.46583138731, 0.378662528037, 0.504051665731, 0.458070018268, -0.444694110412, 0.96310232976, 1.05151339412, 0.976819919171, 1.065312752286, 1.053171324529, 1.036120464512, 1.063130412279, 0.993027498307, 1.077369897496, 1.000632670733, 1.042826479789, 1.024830435335, 1.003746648169, 1.078472088121, 1.075713940938, 1.072513377033, 1.090163142879, 1.073291333621, 1.097560799023, 1.088660905278, 0.913928044123, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, -1.90894712211, 2.665109878647, -1.199250475718, 3.379036933819, 2.750884982109, 1.868737411604, 3.266130843846, -0.360731096424, 4.002828422553, 0.032732011722, 2.215681499971, 1.284633630411, 0.193837529385, 4.059851633186, 3.917155438689, 3.751570261745, 4.664702974444, 3.791818818918, 5.047429968145, 4.586982833125, -4.453040297552, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 26.584394691493, 25.96674763267, 34.024693198956, 30.14369817408, 29.467278133207, 25.766934374033, 26.415365673383, 76.552479797876, 39.0487685892, 34.084394691493, 34.084394691493, -25.167590440763, -31.824600736527, -35.627048094576, 1.740190634771, 1.722993456733, 1.947351239293, 1.839292500158, 1.820458903034, 1.717430046151, 1.735484351342, 3.131454534604, 2.087236822372, 1.949013510944, 1.949013510944, 0.299257517044, 0.113906045487, 0.00803431298], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.071856287425, 0.071856287425, 7.651051691179], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.179640718563, 0.251497005988, 6.651051691179], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.233532934132, 0.48502994012, 6.066089190458], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.089820359281, 0.574850299401, 5.651051691179], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.119760479042, 0.694610778443, 5.329123596292], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.02994011976, 0.724550898204, 5.066089190458], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.02994011976, 0.754491017964, 4.843696769121], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.041916167665, 0.796407185629, 4.651051691179], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.023952095808, 0.820359281437, 4.481126689737], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.820359281437, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.173652694611, 0.994011976048, 3.347386534304]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.125677097351, -0.040861827919, 0.992091063571, 5.31810821041, -0.035048500758, 0.993452741504, 162, -5, 0.97005988024, 0.818181818182, -0.008550855086, 0.989657049537, 0.181818181818, 0.008550855086, 1.049350649351, 5.121751245741, -0.044787679529, 0.991331202537], ['L1', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.15257665671, -0.01396226856, 0.997297558624, 5.31810821041, -0.035048500758, 0.993452741504, 163, -4, 0.976047904192, 0.823232323232, -0.003500350035, 0.99576604367, 0.176767676768, 0.003500350035, 1.020202020202, 5.116175839182, -0.050363086087, 0.990252064909], ['L2', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.146675752052, -0.019863173218, 0.996155419807, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.144383747155, -0.022155178114, 0.995711794988], ['PHIS', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.158802219199, -0.007736706071, 0.998502535995, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.113188578701, -0.053350346568, 0.989673871166], ['Rp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.157095017247, -0.009443908022, 0.998172101641, 5.320659632807, -0.032497078361, 0.993929361662, 166, -1, 0.994011976048, 0.834170854271, 0.007438181004, 1.008997081214, 0.165829145729, -0.007438181004, 0.957071069634, 5.074585928449, -0.091952996821, 0.982202205741], ['S', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.172192767291, 0.005653842021, 1.00109431906, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.106995694737, -0.059543230533, 0.988475218827], ['ValueError', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 169, 2, 1.011976047904, 0.8407960199, 0.014063346633, 1.01701075461, 0.1592039801, -0.014063346633, 0.918834399431, 5.207770890264, 0.041231964994, 1.007980577634, 5.31742795377, -0.035728757398, 0.99332566571, 168, 1, 1.005988023952, 0.852791878173, 0.026059204905, 1.031520714915, 0.147208121827, -0.026059204905, 0.849601160261, 5.196585058066, 0.030046132796, 1.005815524325], ['a', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.187999064584, 0.021460139314, 1.004153678047, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.157384141271, -0.009154783999, 0.998228062513], ['array', 9, 0.044776119403, 4.481126689737, 0.139078223764, 0.037482082918, 5.357118359929, 0.003961648761, 1.000740058432, 170, 3, 1.017964071856, 0.845771144279, 0.019038471011, 1.023028569726, 0.154228855721, -0.019038471011, 0.890120824449, 5.257433056989, 0.090894131719, 1.017592847559, 5.327943927965, -0.025212783203, 0.995290109264, 165, -2, 0.988023952096, 0.854922279793, 0.028189606525, 1.034097607893, 0.145077720207, -0.028189606525, 0.837305699482, 5.301360698705, 0.134821773435, 1.026095181975], ['b', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.185034604904, 0.018495679635, 1.003579897471, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.105351828743, -0.061187096527, 0.988157043349], ['base', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.156755814207, -0.009783111063, 0.998106447817, 5.320659632807, -0.032497078361, 0.993929361662, 166, -1, 0.994011976048, 0.834170854271, 0.007438181004, 1.008997081214, 0.165829145729, -0.007438181004, 0.957071069634, 5.186328252974, 0.019789327704, 1.003830287159], ['c', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.144224627073, -0.022314298196, 0.995680996791, 5.320659632807, -0.032497078361, 0.993929361662, 165, -2, 0.988023952096, 0.829145728643, 0.002413055376, 1.002918785544, 0.170854271357, -0.002413055376, 0.986073223259, 5.172321216761, 0.005782291491, 1.001119180863], ['cos', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 169, 2, 1.011976047904, 0.8407960199, 0.014063346633, 1.01701075461, 0.1592039801, -0.014063346633, 0.918834399431, 5.207784610077, 0.041245684807, 1.007983233148, 5.320659632807, -0.032497078361, 0.993929361662, 168, 1, 1.005988023952, 0.844221105528, 0.01748843226, 1.021153672554, 0.155778894472, -0.01748843226, 0.899066762383, 5.203738111732, 0.037199186462, 1.007200020555], ['d', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.166291862633, -0.000247062637, 0.999952180243, 5.31810821041, -0.035048500758, 0.993452741504, 164, -3, 0.982035928144, 0.828282828283, 0.001550155016, 1.001875037803, 0.171717171717, -0.001550155016, 0.991053391053, 5.2397732711, 0.07323434583, 1.014174739974], ['dt', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.179451534861, 0.012912609592, 1.002499276552, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.10771139903, -0.05882752624, 0.988613745664], ['du', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.186966752213, 0.020427826943, 1.003953870713, 5.31742795377, -0.035728757398, 0.99332566571, 163, -4, 0.976047904192, 0.827411167513, 0.000678494245, 1.000820693638, 0.172588832487, -0.000678494245, 0.996084118927, 5.158277658895, -0.008261266374, 0.998401005684], ['dz', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.18257754942, 0.01603862415, 1.003104326587, 5.31742795377, -0.035728757398, 0.99332566571, 163, -4, 0.976047904192, 0.827411167513, 0.000678494245, 1.000820693638, 0.172588832487, -0.000678494245, 0.996084118927, 5.158277658895, -0.008261266374, 0.998401005684], ['e', 4, 0.019900497512, 5.651051691179, 0.077950458646, 0.021007929749, 5.350697297353, -0.002459413815, 0.999540567566, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.186805802507, 0.020266877237, 1.003922718387, 5.31810821041, -0.035048500758, 0.993452741504, 166, -1, 0.994011976048, 0.838383838384, 0.011651165117, 1.014093026069, 0.161616161616, -0.011651165117, 0.932756132756, 5.197538270944, 0.030999345675, 1.006000021702], ['elbows', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.206481144676, 0.039942219406, 1.007730943284, 5.320659632807, -0.032497078361, 0.993929361662, 167, 0, 1.0, 0.839195979899, 0.012463306632, 1.015075376884, 0.160804020101, -0.012463306632, 0.928068916009, 5.12205091086, -0.04448801441, 0.991389203671], ['h2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.174030019697, 0.007491094428, 1.001449925092, 5.31742795377, -0.035728757398, 0.99332566571, 164, -3, 0.982035928144, 0.832487309645, 0.005754636377, 1.006960697894, 0.167512690355, -0.005754636377, 0.966787527194, 5.119953396383, -0.046585528887, 0.99098322309], ['i', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.192468329532, 0.025929404262, 1.005018718457, 5.320659632807, -0.032497078361, 0.993929361662, 165, -2, 0.988023952096, 0.829145728643, 0.002413055376, 1.002918785544, 0.170854271357, -0.002413055376, 0.986073223259, 5.122656200392, -0.043882724878, 0.99150635938], ['max', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.191773502095, 0.025234576825, 1.004884232402, 5.320659632807, -0.032497078361, 0.993929361662, 164, -3, 0.982035928144, 0.824120603015, -0.002612070252, 0.996840489875, 0.175879396985, 0.002612070252, 1.015075376884, 5.170532418716, 0.003993493446, 1.000772953326], ['np', 26, 0.129353233831, 2.950611973038, 0.264554316522, 0.071298342471, 5.365046874501, 0.011890163332, 1.00222114987, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.169531597016, 0.002992671747, 1.000579241111, 5.510265635772, 0.157108924604, 1.029348837159, 155, -12, 0.928143712575, 0.880681818182, 0.053949144914, 1.065255851932, 0.119318181818, -0.053949144914, 0.688636363636, 5.4191610694, 0.25262214413, 1.048895817448], ['p', 15, 0.074626865672, 3.74416109557, 0.1936757244, 0.052196306256, 5.360973684991, 0.007816973822, 1.001460254994, 167, 0, 1.0, 0.830845771144, 0.004113097877, 1.004975124378, 0.169154228856, -0.004113097877, 0.976261549396, 5.180464802086, 0.013925876817, 1.002695397638, 5.371021542033, 0.017864830864, 1.003337251612, 157, -10, 0.940119760479, 0.839572192513, 0.012839519246, 1.015530436453, 0.160427807487, -0.012839519246, 0.92589763178, 5.230794502562, 0.064255577292, 1.012436870838], ['perp', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.177883626653, 0.011344701383, 1.002195802944, 5.320659632807, -0.032497078361, 0.993929361662, 165, -2, 0.988023952096, 0.829145728643, 0.002413055376, 1.002918785544, 0.170854271357, -0.002413055376, 0.986073223259, 5.084148934406, -0.082389990864, 0.984053155883], ['phi', 8, 0.039800995025, 4.651051691179, 0.128312969806, 0.034580808149, 5.356214312592, 0.003057601424, 1.000571177268, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.173097640023, 0.006558714754, 1.001269460048, 5.323664856013, -0.029491855155, 0.994490754382, 165, -2, 0.988023952096, 0.850515463918, 0.02378279065, 1.028767207852, 0.149484536082, -0.02378279065, 0.862739322533, 5.17564304625, 0.00910412098, 1.001762131499], ['qs', 6, 0.029850746269, 5.066089190458, 0.104822251905, 0.028249974951, 5.353972407513, 0.000815696345, 1.000152376698, 169, 2, 1.011976047904, 0.8407960199, 0.014063346633, 1.01701075461, 0.1592039801, -0.014063346633, 0.918834399431, 5.198616243871, 0.032077318602, 1.006208666782, 5.31826818053, -0.034888530638, 0.993482624829, 165, -2, 0.988023952096, 0.841836734694, 0.015104061427, 1.018269583282, 0.158163265306, -0.015104061427, 0.912827988338, 5.196337373776, 0.029798448506, 1.005767584245], ['r2', 5, 0.024875621891, 5.329123596292, 0.091887238697, 0.024763942239, 5.352519937236, -0.000636773932, 0.999881047022, 166, -1, 0.994011976048, 0.825870646766, -0.000862026501, 0.998957309262, 0.174129353234, 0.000862026501, 1.004975124378, 5.182307379826, 0.015768454556, 1.003052034405, 5.31742795377, -0.035728757398, 0.99332566571, 163, -4, 0.976047904192, 0.827411167513, 0.000678494245, 1.000820693638, 0.172588832487, -0.000678494245, 0.996084118927, 5.10557564832, -0.06096327695, 0.988200364338], ['sin', 3, 0.014925373134, 6.066089190458, 0.06275660626, 0.016913131731, 5.348246172375, -0.004910538793, 0.999082683535, 169, 2, 1.011976047904, 0.8407960199, 0.014063346633, 1.01701075461, 0.1592039801, -0.014063346633, 0.918834399431, 5.240026515156, 0.073487589886, 1.014223756164, 5.320659632807, -0.032497078361, 0.993929361662, 166, -1, 0.994011976048, 0.834170854271, 0.007438181004, 1.008997081214, 0.165829145729, -0.007438181004, 0.957071069634, 5.26332377064, 0.09678484537, 1.018733013875], ['u', 7, 0.034825870647, 4.843696769121, 0.116924195587, 0.031511492421, 5.355180282114, 0.002023570946, 1.000378014517, 168, 1, 1.005988023952, 0.835820895522, 0.009088222255, 1.010992939494, 0.164179104478, -0.009088222255, 0.947547974414, 5.18758604753, 0.02104712226, 1.004073737286, 5.320400437405, -0.032756273763, 0.993880942492, 162, -5, 0.97005988024, 0.830769230769, 0.004036557502, 1.004882542607, 0.169230769231, -0.004036557502, 0.976703296703, 5.106696919728, -0.059842005541, 0.988417389977]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-2.966666666667, -3.0, -12.0, 1.0], [-0.000585498853, -0.008708025187, -0.091952996821, 0.25262214413], [-0.2, -1.0, -1.0, 3.0]])
        self.assertEqual(self.bands, [['np', 'p'], ['A', 'L1', 'L2', 'PHIS', 'S', 'a', 'array', 'b', 'c', 'd', 'dt', 'du', 'dz', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'u'], ['Rp', 'base', 'e', 'sin'], ['elbows'], ['ValueError', 'cos'], []])
        self.assertEqual(self.band_counts, [2, 21, 4, 1, 2, 0])
        self.assertEqual(self.top_elig, [['np', 26, 2.950611973038, -12, -1], ['p', 15, 3.74416109557, -10, 0], ['array', 9, 4.481126689737, -2, 3], ['phi', 8, 4.651051691179, -2, -1], ['u', 7, 4.843696769121, -5, 1], ['qs', 6, 5.066089190458, -2, 2], ['ValueError', 5, 5.329123596292, 1, 2], ['du', 5, 5.329123596292, -4, 0], ['dz', 5, 5.329123596292, -4, 0], ['h2', 5, 5.329123596292, -3, 0]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6.066089190458, -3, -1], ['PHIS', 3, 6.066089190458, -3, -1], ['Rp', 3, 6.066089190458, -1, -1], ['S', 3, 6.066089190458, -3, -1], ['a', 3, 6.066089190458, -3, -1], ['b', 3, 6.066089190458, -3, -1], ['base', 3, 6.066089190458, -1, -1], ['c', 3, 6.066089190458, -2, -1], ['cos', 3, 6.066089190458, 1, 2], ['dt', 3, 6.066089190458, -3, -1]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-burrows-wheeler" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

