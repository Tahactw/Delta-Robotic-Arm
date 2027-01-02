"""Identifier-burrows-wheeler parity for hw_interface_check.py (Issue #6499, static, no sim).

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


class TestHwInterfaceCheckIdentBurrowsWheeler(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 201, 1, 0.004975124378, ['main', '\x00sentinel', 'items', 'EXPECTED', 'items', 'resolve', 'resolve', 'resolve', 'path', 'PID'], ['key', 'key', 'key', 'key', 'key', 'key', 'i', 'k', 'walk', 'walk'], [['\x00sentinel', 1], ['EXPECTED', 2], ['PID', 2], ['Path', 4], ['REQUIRED_SIGNALS', 2], ['__file__', 3], ['__name__', 1], ['append', 9], ['args', 4], ['argv', 4], ['bad', 2], ['check', 5], ['cols', 3], ['contract', 6], ['count', 1], ['dict', 1], ['dumps', 1], ['e', 2], ['ensure_ascii', 1], ['enumerate', 1], ['errors', 15], ['exists', 2], ['exit', 1], ['file', 1], ['float', 1], ['freeze', 3], ['get', 16], ['good', 4], ['i', 4], ['isfinite', 1], ['isinstance', 3], ['items', 3], ['json', 3], ['k', 2], ['key', 8], ['len', 1], ['limits', 7], ['list', 1], ['loads', 2], ['main', 2], ['math', 1], ['missing', 3], ['names', 2], ['parent', 6], ['path', 8], ['print', 4], ['range', 1], ['read_text', 2], ['resolve', 3], ['s', 2], ['self_test', 2], ['sorted', 1], ['stderr', 1], ['suction', 4], ['sys', 3], ['text', 2], ['v', 7], ['walk', 4], ['want', 6], ['x', 4]], 161, 0.800995024876, 1.248447204969, 1.0, 0.722582118531, 1, 6, [[1, 138], [2, 12], [3, 8], [4, 1], [5, 1], [6, 1]], 1, [['key', 6]], [['main', 1], ['\x00sentinel', 1], ['items', 1], ['EXPECTED', 1], ['items', 1], ['resolve', 3], ['path', 1], ['PID', 1], ['missing', 1], ['Path', 3]], [['walk', 1], ['enumerate', 1], ['items', 1], ['i', 1], ['errors', 1], ['v', 2], ['key', 6], ['i', 1], ['k', 1], ['walk', 2]], 40, 0.2, 185, 0.925, 15, 0.075376884422, -24, 0.87027027027, 0.124623115578, 2.653333333333, True, 58.676616915423, 50.0, 1, 173, 0, 0.0, [21.398009950249, 17.0, 20.398536578568, 0, 59, [[0, 40], [1, 13], [2, 7], [3, 7], [4, 1], [5, 5], [6, 2], [7, 2], [8, 7], [9, 1], [10, 1], [11, 2], [12, 3], [13, 2], [15, 2], [16, 3], [17, 4], [18, 2], [19, 1], [20, 5], [21, 4], [22, 2], [23, 3], [24, 4], [25, 3], [26, 2], [27, 2], [28, 1], [29, 3], [30, 2], [32, 1], [33, 4], [34, 3], [35, 1], [36, 1], [37, 1], [38, 4], [39, 1], [40, 3], [41, 1], [43, 2], [44, 2], [45, 4], [47, 2], [48, 2], [49, 2], [50, 2], [51, 2], [52, 1], [53, 5], [54, 2], [55, 1], [56, 3], [57, 4], [58, 6], [59, 5]], 40, 0.199004975124, 0.26368159204, 0.333333333333, 0.383084577114, [39, 1, 32, 3, 1, 48, 0, 0, 45, 6], [45, 0, 0, 0, 0, 0, 3, 40, 7, 0]], [17.3, 7.0, 19.605101376938, 0, 58, [[0, 16], [1, 14], [2, 10], [3, 16], [4, 13], [5, 20], [6, 6], [7, 11], [8, 7], [9, 1], [10, 6], [11, 3], [12, 3], [13, 4], [14, 1], [15, 3], [16, 2], [18, 2], [19, 2], [20, 4], [21, 1], [24, 2], [26, 2], [33, 1], [36, 1], [37, 2], [38, 1], [39, 1], [41, 3], [42, 2], [43, 3], [44, 1], [45, 2], [46, 2], [48, 3], [49, 3], [50, 3], [51, 2], [52, 1], [53, 3], [54, 1], [55, 1], [56, 4], [57, 6], [58, 5]], 16, 0.08, 0.15, 0.28, 0.53, [0, 1, 3, 10, 12, 19, 41, 26, 48, 0], [6, 10, 2, 1, 2, 0, 57, 58, 10, 21]], 4.098009950249, 1.236879187876, 0.119004975124, 2.487562189055, 5.465138229175, 1098.492784064161, 5.492463920321, 0.04545075986, 1.008344161933, 5.10416248514, 1025.936659513045, 5.129683297565, -0.317329862895, 0.941742409363, 1119, 5.595, 0.147986839539, 1.027168438037, [['fixed', 1200.0, -174.063340486955, 0.854947216261, 174.063340486955], ['bytes8', 1600.0, -574.063340486955, 0.641210412196, 574.063340486955], ['huffman', 1099.0, -73.063340486955, 0.933518343506, 73.063340486955], ['arithmetic-ideal', 1089.402632092141, -63.465972579096, 0.941742409363, 63.465972579096], ['arithmetic-terminated', 1091.402632092141, -65.465972579096, 0.940016662363, 65.465972579096], ['lz78', 1426.0, -400.063340486955, 0.71945067287, 400.063340486955]], 4.077537443906, 5.495, 1099, 5.93, 6, 120, 1426, 7.13, 4.586313713865], [[1, 2, 1.0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5, 0.0, 1.0, 0.0, 0.0, 1.377443751082, 0.0], [4, 5, 1.0, 0.0, 2.402410118609, 2, 1.666666666667, 0.0, 1.0, 0.0, 0.0, 1.024966367527, 1.744107602741], [8, 9, 1.0, 0.0, 3.316165626623, 4, 1.8, 0.0, 1.0, 0.0, 0.0, 0.913755508013, 1.380349508577], [16, 16, 0.941176470588, 0.058823529412, 3.420748799943, 7, 1.777777777778, -0.058823529412, 0.941176470588, 0.058823529412, 0.0, 0.104583173321, 1.03153737934], [32, 31, 0.939393939394, 0.060606060606, 3.896580263375, 15, 1.9375, -0.001782531194, 0.998106060606, 0.001782531194, 1.030303030303, 0.475831463432, 1.139101550935], [64, 47, 0.723076923077, 0.276923076923, 3.776940989966, 16, 1.516129032258, -0.216317016317, 0.769727047146, 0.216317016317, 4.569230769231, -0.119639273409, 0.969296340554], [128, 100, 0.77519379845, 0.22480620155, 4.512541107191, 53, 2.127659574468, 0.052116875373, 1.072076529771, -0.052116875373, 0.811800172265, 0.735600117225, 1.194760818128], [200, 161, 0.800995024876, 0.199004975124, 5.129683297565, 61, 1.61, 0.025801226426, 1.03328358209, -0.025801226426, 0.885229027277, 0.617142190374, 1.136761566424]], [[['reversed', 200, 163, 0.810945273632, 0.189054726368, 5.126167958135, 2, 1.012422360248, 0.009950248756, 1.012422360248, -0.009950248756, 0.95, -0.00351533943, 0.999314706342], ['alphabet-relabel', 200, 161, 0.800995024876, 0.199004975124, 5.129683297565, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 200, 156, 0.776119402985, 0.223880597015, 5.022090223776, -5, 0.968944099379, -0.024875621891, 0.968944099379, 0.024875621891, 1.125, -0.107593073789, 0.979025396394], ['hapax-merged', 200, 160, 0.796019900498, 0.203980099502, 4.75176128861, -1, 0.993788819876, -0.004975124378, 0.993788819876, 0.004975124378, 1.025, -0.377922008955, 0.926326444142], ['hapax-removed', 184, 146, 0.789189189189, 0.210810810811, 4.776454737966, -15, 0.906832298137, -0.011805835686, 0.985261037435, 0.011805835686, 1.059324324324, -0.353228559599, 0.931140279212], ['dis-merged', 200, 152, 0.756218905473, 0.243781094527, 4.231290717714, -9, 0.944099378882, -0.044776119403, 0.944099378882, 0.044776119403, 1.225, -0.898392579851, 0.82486392868], ['cap-2-overflow', 200, 144, 0.716417910448, 0.283582089552, 4.478036750538, -17, 0.894409937888, -0.084577114428, 0.894409937888, 0.084577114428, 1.425, -0.651646547027, 0.872965540127], ['cap-5-overflow', 200, 167, 0.830845771144, 0.169154228856, 5.167225067703, 6, 1.037267080745, 0.029850746269, 1.037267080745, -0.029850746269, 0.85, 0.037541770137, 1.00731853566], ['cap-10-overflow', 200, 159, 0.791044776119, 0.208955223881, 5.156916763913, -2, 0.987577639752, -0.009950248756, 0.987577639752, 0.009950248756, 1.05, 0.027233466347, 1.005308995657], ['sentinel-last', 200, 161, 0.800995024876, 0.203980099502, 5.096892446594, 0, 1.0, 0.0, 1.0, 0.004975124378, 1.025, -0.032790850971, 0.993607626618], ['no-sentinel', 200, 160, 0.8, 0.2, 5.084868621166, -1, 0.993788819876, -0.000995024876, 0.998757763975, 0.000995024876, 1.005, -0.044814676399, 0.991263656292], ['mtf-init-frequency', 200, 161, 0.800995024876, 0.199004975124, 5.169148594438, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.039465296873, 1.007693515288], ['mtf-init-first-occurrence', 200, 161, 0.800995024876, 0.199004975124, 5.151844315093, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.022161017528, 1.004320153164]], [['N-half', 10.25936659513, 5.129683297565, 2.0], ['N-double', 2.564841648783, -2.564841648783, 0.5], ['V=V1-fixed', 800.0, -400.0, 0.666666666667], ['V=V-V1-fixed', 1200.0, 0.0, 1.0]]], [['V1+1-add-hapax', 201, 162, 0.80198019802, 0.19801980198, 5.160991303393, 1, 1.006211180124, 0.000985173144, 1.001229936658, -0.000985173144, 0.99504950495, 0.031308005828, 1.006103301902], ['max(V1-1,0)-remove-hapax', 199, 161, 0.805, 0.195, 5.106476814736, 0, 1.0, 0.004004975124, 1.005, -0.004004975124, 0.979875, -0.02320648283, 0.995476039848]], [5.495, 0.047986839539, 5.93, 6, 5.447013160461, 5.457013160461, 5.935819748544, 7.13, 4.586313713865, 3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -0.100198248033, 0.511310247149, 0.107102432726, 0.486461082326, 0.39817000554, 0.317329862895, 0.41581432892, 0.016654177295, 0.591090288567, 0.130202810549, 0.335045663817, 0.248597005061, 0.145693730122, 0.528185103157, 0.526520643824, 0.508654673883, 0.56252932272, 0.567928008235, 0.610498902473, 0.605090919334, -0.092269335922, 0.980466971893, 1.099676767061, 1.020878956168, 1.094832576225, 1.077620777433, 1.061861492121, 1.081060429036, 1.003246628755, 1.115229392202, 1.025382231806, 1.065315077829, 1.048462447025, 1.028402090669, 1.102966415764, 1.102641939723, 1.099159079494, 1.109661608737, 1.110714049053, 1.119012981321, 1.117958728489, 0.982012664219, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, -1.13465607522, 5.790133955796, 1.212839828527, 5.508739256956, 4.508921309735, 3.593478567241, 4.708727584889, 0.188593751057, 6.693571994416, 1.474431069401, 3.794094261998, 2.815140060935, 1.649851960977, 5.981226697078, 5.962378174966, 5.760061949562, 6.370144449045, 6.431279762667, 6.913357291193, 6.852116690242, -1.044868194957, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 33.133144927158, 31.990287784301, 39.910287784301, 41.959936025507, 32.34901960655, 29.12072256691, 36.399316260591, 74.273738488526, 40.256742933392, 24.990287784301, 24.990287784301, -24.062840598269, -30.837782206698, -34.714712215699, 1.946398665691, 1.913754662912, 2.13997760217, 2.198522734691, 1.924001300189, 1.831789829848, 2.039691958515, 3.121518109915, 2.149873574663, 1.713810145891, 1.713810145891, 0.312680994062, 0.119164932956, 0.008426233217], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.099378881988, 0.099378881988, 7.643856189775], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.167701863354, 0.267080745342, 6.643856189775], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.130434782609, 0.39751552795, 6.058893689054], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.192546583851, 0.590062111801, 5.643856189775], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.031055900621, 0.621118012422, 5.321928094887], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.074534161491, 0.695652173913, 5.058893689054], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.068322981366, 0.76397515528, 4.836501267717], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.062111801242, 0.826086956522, 4.643856189775], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.024844720497, 0.850931677019, 4.473931188332], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.850931677019, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.142857142857, 0.993788819876, 3.69041089197]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 163, 2, 1.012422360248, 0.815, 0.014004975124, 1.01748447205, 0.185, -0.014004975124, 0.929625, 5.172387616248, 0.042704318682, 1.008324942536, 5.413849610121, -0.033163550339, 0.993911608186, 159, -2, 0.987577639752, 0.807106598985, 0.006111574109, 1.007629977615, 0.192893401015, -0.006111574109, 0.969289340102, 5.135142907145, 0.00545960958, 1.001064317086], ['__file__', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 163, 2, 1.012422360248, 0.815, 0.014004975124, 1.01748447205, 0.185, -0.014004975124, 0.929625, 5.151413247447, 0.021729949882, 1.004236119195, 5.41589081255, -0.031122347911, 0.994286346114, 160, -1, 0.993788819876, 0.808080808081, 0.007085783205, 1.008846226238, 0.191919191919, -0.007085783205, 0.964393939394, 5.170943287422, 0.041259989857, 1.008043379574], ['append', 9, 0.045, 4.473931188332, 0.139549175515, 0.036960972471, 5.451502606223, 0.004489445762, 1.000824203216, 161, 0, 1.0, 0.805, 0.004004975124, 1.005, 0.195, -0.004004975124, 0.979875, 5.132803933092, 0.003120635527, 1.000608348576, 5.426437828822, -0.020575331639, 0.996222639632, 158, -3, 0.981366459627, 0.822916666667, 0.021921641791, 1.027368012422, 0.177083333333, -0.021921641791, 0.88984375, 5.171947731369, 0.042264433803, 1.008239189703], ['args', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.111488234114, -0.018195063452, 0.996452985029, 5.413849610121, -0.033163550339, 0.993911608186, 156, -5, 0.968944099379, 0.791878172589, -0.009116852287, 0.988618091244, 0.208121827411, 0.009116852287, 1.045812182741, 5.110008644825, -0.01967465274, 0.996164548258], ['argv', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.107442486854, -0.022240810711, 0.995664291649, 5.413849610121, -0.033163550339, 0.993911608186, 158, -3, 0.981366459627, 0.802030456853, 0.001035431977, 1.001292682158, 0.197969543147, -0.001035431977, 0.994796954315, 5.124529383974, -0.005153913592, 0.998995276454], ['check', 5, 0.025, 5.321928094887, 0.092221986353, 0.024425900664, 5.446881075878, -0.000132084582, 0.999975751007, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.105988040396, -0.023695257169, 0.995380756317, 5.413694593809, -0.033318566651, 0.993883149229, 157, -4, 0.975155279503, 0.801020408163, 2.5383288e-05, 1.000031689695, 0.198979591837, -2.5383288e-05, 0.99987244898, 5.078222573208, -0.051460724357, 0.98996805039], ['cols', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 158, -3, 0.981366459627, 0.79, -0.010995024876, 0.986273291925, 0.21, 0.010995024876, 1.05525, 5.101653582207, -0.028029715358, 0.994535780528, 5.41589081255, -0.031122347911, 0.994286346114, 156, -5, 0.968944099379, 0.787878787879, -0.013116236997, 0.983625070582, 0.212121212121, 0.013116236997, 1.065909090909, 5.063054290296, -0.066629007269, 0.987011087546], ['contract', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.116540128186, -0.013143169379, 0.997437820501, 5.415073507865, -0.031939652596, 0.99413629972, 156, -5, 0.968944099379, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.017180170936, -0.112503126629, 0.978068211992], ['errors', 15, 0.075, 3.736965594166, 0.194270037408, 0.051454331265, 5.455377304777, 0.008364144317, 1.001535546926, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.106766298326, -0.02291699924, 0.995532472882, 5.473190936578, 0.026177776117, 1.004805895515, 149, -12, 0.925465838509, 0.801075268817, 8.0243942e-05, 1.000100180325, 0.198924731183, -8.0243942e-05, 0.999596774194, 5.139655096963, 0.009971799397, 1.001943940555], ['freeze', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.117564210916, -0.01211908665, 0.997637459089, 5.41589081255, -0.031122347911, 0.994286346114, 158, -3, 0.981366459627, 0.79797979798, -0.003015226896, 0.99623564841, 0.20202020202, 0.003015226896, 1.015151515152, 5.092105869066, -0.0375774285, 0.992674512963], ['get', 16, 0.08, 3.643856189775, 0.202058291545, 0.053517127019, 5.455860978348, 0.008847817887, 1.001624343035, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.114672775764, -0.015010521801, 0.997073791708, 5.483515185064, 0.036502024603, 1.006701291796, 151, -10, 0.937888198758, 0.816216216216, 0.015221191341, 1.019002853785, 0.183783783784, -0.015221191341, 0.923513513514, 5.209406843182, 0.079723545617, 1.015541611634], ['good', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.141959954495, 0.01227665693, 1.002393258261, 5.413849610121, -0.033163550339, 0.993911608186, 157, -4, 0.975155279503, 0.796954314721, -0.004040710155, 0.994955386701, 0.203045685279, 0.004040710155, 1.020304568528, 5.105530211241, -0.024153086325, 0.995291505357], ['i', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.114708329308, -0.014974968257, 0.997080722651, 5.413849610121, -0.033163550339, 0.993911608186, 157, -4, 0.975155279503, 0.796954314721, -0.004040710155, 0.994955386701, 0.203045685279, 0.004040710155, 1.020304568528, 5.090862486704, -0.038820810862, 0.99243212327], ['isinstance', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 163, 2, 1.012422360248, 0.815, 0.014004975124, 1.01748447205, 0.185, -0.014004975124, 0.929625, 5.17027804085, 0.040594743285, 1.007913693873, 5.41589081255, -0.031122347911, 0.994286346114, 159, -2, 0.987577639752, 0.80303030303, 0.002035278155, 1.002540937324, 0.19696969697, -0.002035278155, 0.989772727273, 5.156889877649, 0.027206580084, 1.005303754346], ['items', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 161, 0, 1.0, 0.805, 0.004004975124, 1.005, 0.195, -0.004004975124, 0.979875, 5.133727141681, 0.004043844116, 1.000788322374, 5.41589081255, -0.031122347911, 0.994286346114, 158, -3, 0.981366459627, 0.79797979798, -0.003015226896, 0.99623564841, 0.20202020202, 0.003015226896, 1.015151515152, 5.109040986123, -0.020642311442, 0.995975909185], ['json', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.126169007386, -0.003514290179, 0.999314910887, 5.41589081255, -0.031122347911, 0.994286346114, 159, -2, 0.987577639752, 0.80303030303, 0.002035278155, 1.002540937324, 0.19696969697, -0.002035278155, 0.989772727273, 5.117168855322, -0.012514442243, 0.997560386964], ['key', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 163, 2, 1.012422360248, 0.815, 0.014004975124, 1.01748447205, 0.185, -0.014004975124, 0.929625, 5.153339299559, 0.023656001994, 1.00461159113, 5.421584345186, -0.025428815275, 0.995331603849, 160, -1, 0.993788819876, 0.829015544041, 0.028020519166, 1.034982138834, 0.170984455959, -0.028020519166, 0.859196891192, 5.192467474359, 0.062784176794, 1.012239386557], ['limits', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.091147043464, -0.038536254101, 0.992487595848, 5.417756926344, -0.029256234117, 0.994628940071, 158, -3, 0.981366459627, 0.814432989691, 0.013437964815, 1.016776589614, 0.185567010309, -0.013437964815, 0.932474226804, 5.165472981797, 0.035789684232, 1.00697697736], ['missing', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 161, 0, 1.0, 0.805, 0.004004975124, 1.005, 0.195, -0.004004975124, 0.979875, 5.127092942539, -0.002590355027, 0.999495026325, 5.41589081255, -0.031122347911, 0.994286346114, 159, -2, 0.987577639752, 0.80303030303, 0.002035278155, 1.002540937324, 0.19696969697, -0.002035278155, 0.989772727273, 5.101591131509, -0.028092166056, 0.994523606151], ['parent', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 162, 1, 1.006211180124, 0.81, 0.009004975124, 1.011242236025, 0.19, -0.009004975124, 0.95475, 5.154166061348, 0.024482763783, 1.004772763222, 5.415073507865, -0.031939652596, 0.99413629972, 159, -2, 0.987577639752, 0.815384615385, 0.014389590509, 1.017964644052, 0.184615384615, -0.014389590509, 0.927692307692, 5.194079002365, 0.064395704799, 1.012553543964], ['path', 8, 0.04, 4.643856189775, 0.128755032995, 0.034102037597, 5.450594015935, 0.003580855474, 1.000657397985, 162, 1, 1.006211180124, 0.81, 0.009004975124, 1.011242236025, 0.19, -0.009004975124, 0.95475, 5.144129598849, 0.014446301284, 1.002816216995, 5.421584345186, -0.025428815275, 0.995331603849, 154, -7, 0.95652173913, 0.79792746114, -0.003067563736, 0.996170308628, 0.20207253886, 0.003067563736, 1.015414507772, 5.132144596042, 0.002461298477, 1.0004798149], ['print', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.138391135555, 0.00870783799, 1.001697539104, 5.413849610121, -0.033163550339, 0.993911608186, 156, -5, 0.968944099379, 0.791878172589, -0.009116852287, 0.988618091244, 0.208121827411, 0.009116852287, 1.045812182741, 5.018533887229, -0.111149410336, 0.978332110602], ['resolve', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 164, 3, 1.018633540373, 0.82, 0.019004975124, 1.023726708075, 0.18, -0.019004975124, 0.9045, 5.207467968117, 0.077784670551, 1.015163639944, 5.41589081255, -0.031122347911, 0.994286346114, 160, -1, 0.993788819876, 0.808080808081, 0.007085783205, 1.008846226238, 0.191919191919, -0.007085783205, 0.964393939394, 5.182534246306, 0.052850948741, 1.010302965247], ['suction', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 159, -2, 0.987577639752, 0.795, -0.005995024876, 0.99251552795, 0.205, 0.005995024876, 1.030125, 5.136131337332, 0.006448039767, 1.001257005431, 5.413849610121, -0.033163550339, 0.993911608186, 158, -3, 0.981366459627, 0.802030456853, 0.001035431977, 1.001292682158, 0.197969543147, -0.001035431977, 0.994796954315, 5.066958429472, -0.062724868093, 0.987772175307], ['sys', 3, 0.015, 6.058893689054, 0.062995576168, 0.016684998302, 5.442585834812, -0.004427325649, 0.99918720122, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.10583474799, -0.023848549576, 0.995350872911, 5.41589081255, -0.031122347911, 0.994286346114, 158, -3, 0.981366459627, 0.79797979798, -0.003015226896, 0.99623564841, 0.20202020202, 0.003015226896, 1.015151515152, 5.084654442546, -0.045028855019, 0.991221903496], ['v', 7, 0.035, 4.836501267717, 0.117334252612, 0.031077131518, 5.449554789324, 0.002541628863, 1.000466609642, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.121793301842, -0.007889995723, 0.998461894182, 5.417756926344, -0.029256234117, 0.994628940071, 157, -4, 0.975155279503, 0.809278350515, 0.00828332564, 1.010341294743, 0.190721649485, -0.00828332564, 0.95837628866, 5.149982904853, 0.020299607287, 1.003957282762], ['walk', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.107492720452, -0.022190577113, 0.995674084378, 5.413849610121, -0.033163550339, 0.993911608186, 158, -3, 0.981366459627, 0.802030456853, 0.001035431977, 1.001292682158, 0.197969543147, -0.001035431977, 0.994796954315, 5.113056679507, -0.016626618058, 0.996758743748], ['want', 6, 0.03, 5.058893689054, 0.10519673692, 0.027862391039, 5.448340845001, 0.001327684541, 1.000243745426, 162, 1, 1.006211180124, 0.81, 0.009004975124, 1.011242236025, 0.19, -0.009004975124, 0.95475, 5.148702616436, 0.019019318871, 1.003707698462, 5.415073507865, -0.031939652596, 0.99413629972, 160, -1, 0.993788819876, 0.820512820513, 0.019517795637, 1.02436693741, 0.179487179487, -0.019517795637, 0.901923076923, 5.162745806467, 0.033062508901, 1.006445331414], ['x', 4, 0.02, 5.643856189775, 0.078240460109, 0.020722755843, 5.445049277001, -0.00196388346, 0.999639456818, 160, -1, 0.993788819876, 0.8, -0.000995024876, 0.998757763975, 0.2, 0.000995024876, 1.005, 5.131954248455, 0.002270950889, 1.000442707816, 5.413849610121, -0.033163550339, 0.993911608186, 158, -3, 0.981366459627, 0.802030456853, 0.001035431977, 1.001292682158, 0.197969543147, -0.001035431977, 0.994796954315, 5.099341010203, -0.030342287363, 0.994084958934]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-3.655172413793, -3.0, -12.0, -1.0], [-0.007088407632, -0.012514442243, -0.112503126629, 0.079723545617], [-0.413793103448, -1.0, -3.0, 3.0]])
        self.assertEqual(self.bands, [['errors', 'get', 'path'], ['Path', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'limits', 'missing', 'parent', 'print', 'suction', 'sys', 'v', 'walk', 'x'], ['__file__', 'key', 'resolve', 'want'], [], [], []])
        self.assertEqual(self.band_counts, [3, 22, 4, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, 3.643856189775, -10, -1], ['errors', 15, 3.736965594166, -12, -2], ['append', 9, 4.473931188332, -3, 0], ['key', 8, 4.643856189775, -1, 2], ['path', 8, 4.643856189775, -7, 1], ['limits', 7, 4.836501267717, -3, -2], ['v', 7, 4.836501267717, -4, -1], ['contract', 6, 5.058893689054, -5, -1], ['parent', 6, 5.058893689054, -2, 1], ['want', 6, 5.058893689054, -1, 1]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6.058893689054, -1, 2], ['cols', 3, 6.058893689054, -5, -3], ['freeze', 3, 6.058893689054, -3, -2], ['isinstance', 3, 6.058893689054, -2, 2], ['items', 3, 6.058893689054, -3, 0], ['json', 3, 6.058893689054, -2, -1], ['missing', 3, 6.058893689054, -2, 0], ['resolve', 3, 6.058893689054, -1, 3], ['sys', 3, 6.058893689054, -3, -1], ['Path', 4, 5.643856189775, -2, 2]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-burrows-wheeler" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

