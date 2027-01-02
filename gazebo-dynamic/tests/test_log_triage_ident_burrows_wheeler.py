"""Identifier-burrows-wheeler parity for log_triage.py (Issue #6501, static, no sim).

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


class TestLogTriageIdentBurrowsWheeler(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 1064, 17, 0.015977443609, ['main', 'parser', 'DEFAULT_CLOSURE_FAIL_MM', 'default', 'int', 'DEFAULT_CLOSURE_WARN_MM', 'default', 'float', 'DEFAULT_TORQUE_CAP', 'default'], ['cubes', 'cubes', 'anomalies', 'str', 'clean', 'closure_warn_rows', 'cubes', 'cl', 'enumerate', 'b'], [['\x00sentinel', 1], ['ArgumentParser', 1], ['DEFAULT_BURST_ROWS', 3], ['DEFAULT_CLOSURE_FAIL_MM', 3], ['DEFAULT_CLOSURE_WARN_MM', 3], ['DEFAULT_MAX_SATURATION_PCT', 3], ['DEFAULT_STALE_GAP_FACTOR', 3], ['DEFAULT_TORQUE_CAP', 3], ['DataError', 16], ['DictReader', 1], ['Error', 1], ['Exception', 1], ['FROZEN_COLUMNS', 2], ['JSONDecodeError', 1], ['OSError', 2], ['Optional', 9], ['Path', 9], ['REQUIRED_COLUMNS', 2], ['SeedTriage', 9], ['Sequence', 6], ['TORQUE_COLUMNS', 3], ['TemporaryDirectory', 1], ['Thresholds', 7], ['TypeError', 1], ['UnicodeDecodeError', 2], ['ValueError', 2], ['__doc__', 1], ['__file__', 1], ['__name__', 1], ['_parse_finite', 4], ['_runs', 3], ['_write_fixture', 5], ['a', 2], ['abs', 1], ['action', 2], ['add_argument', 10], ['all', 1], ['anomalies', 22], ['any', 2], ['append', 15], ['argparse', 1], ['args', 12], ['argv', 2], ['asdict', 1], ['b', 2], ['bad', 3], ['beside_script', 3], ['bool', 5], ['breach', 8], ['burst', 5], ['burst_rows', 7], ['c', 13], ['check', 14], ['checks', 6], ['cl', 2], ['classify', 2], ['clean', 3], ['closure', 14], ['closure_breach_episodes', 4], ['closure_breach_rows', 5], ['closure_fail_mm', 7], ['closure_max_mm', 3], ['closure_warn_mm', 7], ['closure_warn_rows', 4], ['column', 3], ['csv', 2], ['cubes', 7], ['current', 7], ['d', 7], ['dataclass', 2], ['default', 8], ['default_factory', 1], ['deltas', 4], ['description', 1], ['detail', 4], ['dict', 4], ['directory', 14], ['dumps', 2], ['encoding', 4], ['entry', 7], ['enumerate', 2], ['events', 3], ['exc', 3], ['exists', 2], ['exit', 1], ['failed', 3], ['field', 1], ['fieldnames', 4], ['file', 1], ['final', 3], ['final_outside_box', 4], ['flag', 2], ['flags', 2], ['float', 20], ['frozen', 8], ['frozen_rows', 3], ['gap_limit', 2], ['get', 10], ['handle', 2], ['help', 4], ['i', 13], ['indent', 1], ['index', 2], ['int', 29], ['is_dir', 1], ['isfinite', 2], ['isinstance', 5], ['isolated', 5], ['join', 6], ['json', 5], ['key', 4], ['kwargs', 2], ['len', 9], ['lengths', 4], ['lines', 8], ['list', 12], ['loads', 1], ['main', 7], ['map', 1], ['math', 2], ['max', 5], ['max_saturation_pct', 6], ['median', 1], ['missed', 7], ['missed_pick', 7], ['missing', 3], ['missing_events', 3], ['name', 6], ['nargs', 1], ['newline', 1], ['object', 1], ['ok', 5], ['open', 1], ['outcome', 9], ['parent', 2], ['parse_args', 1], ['parse_seeds', 2], ['parser', 12], ['part', 3], ['path', 19], ['payload', 3], ['pose', 5], ['positive', 3], ['previous', 4], ['print', 5], ['property', 1], ['r', 35], ['range', 5], ['raw', 7], ['read_text', 1], ['reader', 3], ['render_text', 2], ['resolve', 1], ['result', 11], ['results', 7], ['results_dir', 8], ['row', 7], ['row_number', 7], ['rows', 9], ['saturated', 4], ['saturated_rows', 5], ['saturation_bursts', 5], ['saturation_max_run', 5], ['saturation_pct', 4], ['saturation_runs', 4], ['seed', 14], ['seeds', 4], ['self', 14], ['self_test', 3], ['sorted_count', 2], ['split', 1], ['splitlines', 1], ['stale', 4], ['stale_frozen_rows', 5], ['stale_gap_factor', 6], ['stale_gaps', 5], ['stale_nonincreasing_t', 4], ['stale_rows', 4], ['statistics', 1], ['stderr', 1], ['str', 26], ['strip', 2], ['sum', 7], ['sys', 2], ['t', 2], ['tau', 2], ['taus', 7], ['tempfile', 1], ['thresholds', 24], ['times', 10], ['tmp', 2], ['torque_cap', 6], ['triage', 31], ['triage_control_log', 2], ['triage_result_json', 2], ['triage_seed', 3], ['tuple', 4], ['type', 6], ['unsorted', 3], ['v', 4], ['validate', 2], ['value', 7], ['values', 1], ['verdict', 2], ['verified', 9], ['warn_only', 4], ['write_text', 2], ['zip', 2]], 914, 0.859022556391, 1.164113785558, 1.0, 0.628797376128, 1, 8, [[1, 824], [2, 61], [3, 15], [4, 3], [5, 8], [6, 1], [7, 1], [8, 1]], 1, [['add_argument', 8]], [['main', 1], ['parser', 1], ['DEFAULT_CLOSURE_FAIL_MM', 1], ['default', 1], ['int', 1], ['DEFAULT_CLOSURE_WARN_MM', 1], ['default', 1], ['float', 1], ['DEFAULT_TORQUE_CAP', 1], ['default', 1]], [['verified', 1], ['cubes', 2], ['anomalies', 1], ['str', 1], ['clean', 1], ['closure_warn_rows', 1], ['cubes', 1], ['cl', 1], ['enumerate', 1], ['b', 1]], 150, 0.141110065851, 1025, 0.964252116651, 38, 0.035781544256, -111, 0.891707317073, 0.105328521595, 3.943654998267, True, 323.208646616541, 294.5, 1, 1019, 0, 0.0, [66.925751879699, 53.0, 64.352567515704, 0, 207, [[0, 150], [1, 37], [2, 29], [3, 26], [4, 18], [5, 10], [6, 7], [7, 18], [8, 12], [9, 10], [10, 5], [11, 11], [12, 2], [13, 9], [14, 4], [15, 7], [16, 9], [17, 7], [18, 6], [19, 14], [20, 9], [21, 5], [22, 3], [23, 4], [24, 11], [25, 3], [26, 4], [27, 5], [28, 5], [29, 2], [30, 5], [31, 2], [32, 3], [33, 2], [34, 7], [35, 3], [36, 7], [37, 5], [38, 1], [39, 5], [40, 4], [41, 7], [42, 4], [43, 3], [44, 1], [45, 3], [46, 5], [47, 5], [48, 4], [49, 1], [50, 3], [51, 6], [52, 2], [53, 4], [54, 3], [55, 4], [56, 4], [57, 3], [58, 4], [59, 4], [60, 5], [61, 7], [62, 4], [63, 3], [64, 6], [65, 9], [66, 5], [67, 6], [68, 11], [69, 7], [70, 10], [71, 4], [72, 9], [73, 7], [74, 3], [75, 3], [76, 7], [77, 3], [78, 2], [79, 5], [80, 2], [81, 2], [82, 2], [83, 4], [84, 6], [85, 5], [86, 5], [87, 7], [88, 3], [89, 4], [90, 3], [91, 3], [94, 3], [95, 4], [96, 5], [97, 2], [98, 2], [99, 1], [100, 3], [101, 3], [102, 5], [103, 5], [104, 3], [105, 1], [106, 1], [107, 3], [108, 8], [109, 5], [110, 3], [111, 1], [112, 7], [113, 1], [114, 3], [115, 5], [116, 1], [117, 6], [118, 7], [119, 5], [120, 4], [121, 10], [122, 7], [123, 3], [124, 2], [125, 3], [126, 2], [127, 5], [128, 4], [129, 2], [132, 2], [133, 1], [134, 3], [135, 4], [136, 4], [137, 5], [138, 5], [139, 1], [141, 2], [142, 2], [143, 2], [144, 1], [145, 4], [146, 1], [147, 4], [148, 3], [149, 6], [150, 6], [151, 3], [152, 2], [153, 1], [154, 4], [155, 2], [156, 1], [157, 1], [158, 4], [159, 4], [160, 3], [161, 2], [162, 2], [163, 3], [164, 2], [165, 3], [166, 3], [167, 5], [168, 3], [170, 3], [171, 3], [172, 2], [173, 2], [174, 1], [175, 3], [176, 4], [177, 5], [178, 2], [179, 1], [180, 1], [181, 3], [182, 2], [183, 3], [184, 1], [185, 2], [186, 2], [187, 1], [188, 2], [189, 2], [190, 3], [191, 2], [192, 3], [193, 4], [194, 3], [195, 2], [196, 2], [197, 4], [198, 1], [199, 4], [200, 2], [201, 1], [202, 6], [203, 8], [204, 4], [205, 6], [206, 4], [207, 3]], 150, 0.140977443609, 0.175751879699, 0.227443609023, 0.277255639098, [117, 137, 5, 72, 105, 8, 2, 96, 12, 2], [96, 0, 30, 94, 87, 34, 4, 71, 108, 199]], [49.118532455315, 11.0, 64.637196221538, 0, 206, [[0, 38], [1, 100], [2, 73], [3, 68], [4, 46], [5, 62], [6, 41], [7, 25], [8, 23], [9, 27], [10, 22], [11, 22], [12, 19], [13, 5], [14, 6], [15, 11], [16, 4], [17, 6], [18, 9], [19, 10], [20, 6], [21, 6], [22, 8], [23, 5], [24, 5], [25, 4], [26, 1], [27, 3], [28, 4], [29, 2], [30, 1], [31, 6], [32, 1], [33, 1], [34, 2], [35, 4], [36, 2], [37, 3], [38, 3], [39, 1], [40, 4], [41, 1], [43, 2], [44, 6], [45, 2], [46, 4], [47, 7], [48, 7], [49, 2], [50, 3], [51, 2], [53, 3], [54, 3], [55, 2], [56, 2], [57, 3], [58, 2], [59, 3], [61, 3], [62, 2], [63, 3], [64, 1], [65, 2], [66, 2], [67, 1], [68, 5], [69, 4], [70, 1], [71, 5], [72, 1], [73, 3], [74, 1], [75, 3], [76, 3], [77, 1], [78, 1], [79, 2], [80, 4], [81, 4], [82, 1], [84, 2], [85, 5], [86, 2], [87, 3], [88, 2], [89, 4], [90, 1], [91, 3], [92, 2], [94, 2], [95, 1], [96, 1], [98, 2], [102, 4], [103, 4], [105, 3], [107, 2], [108, 2], [109, 2], [110, 1], [111, 4], [112, 1], [113, 2], [115, 2], [116, 1], [117, 1], [119, 4], [120, 1], [121, 4], [122, 12], [124, 6], [125, 2], [126, 2], [127, 4], [128, 1], [130, 4], [131, 1], [132, 2], [133, 1], [134, 3], [135, 1], [136, 2], [137, 2], [138, 1], [139, 1], [140, 2], [141, 2], [142, 2], [143, 1], [144, 1], [145, 1], [146, 1], [147, 2], [148, 1], [150, 3], [151, 3], [152, 1], [153, 1], [155, 3], [156, 1], [157, 2], [158, 1], [159, 1], [160, 1], [161, 1], [162, 2], [163, 3], [164, 7], [166, 1], [169, 1], [170, 2], [171, 1], [172, 3], [173, 4], [175, 1], [176, 4], [177, 3], [178, 1], [179, 3], [180, 2], [181, 4], [184, 3], [185, 7], [186, 1], [187, 5], [188, 2], [189, 4], [190, 2], [191, 2], [192, 1], [193, 4], [194, 2], [195, 1], [196, 3], [197, 6], [198, 1], [199, 4], [200, 3], [201, 3], [202, 7], [203, 5], [204, 5], [205, 2], [206, 8]], 38, 0.035747883349, 0.129821260583, 0.262464722484, 0.426152398871, [6, 4, 4, 4, 5, 6, 19, 12, 17, 2], [22, 164, 12, 12, 0, 4, 205, 206, 18, 68]], 17.807219424384, 1.362535656793, 0.10522956026, 3.943658488327, 7.131551631195, 7587.970935591327, 7.138260522664, 0.010815897748, 1.001517500074, 6.801095320619, 7236.36542113873, 6.807493340676, -0.31995128424, 0.955109958607, 7460, 7.017873941675, -0.109570683241, 0.984626933072, [['fixed', 8504.0, -1267.63457886127, 0.850936667585, 1267.63457886127], ['bytes8', 8504.0, -1267.63457886127, 0.850936667585, 1267.63457886127], ['huffman', 7606.0, -369.63457886127, 0.951402237857, 369.63457886127], ['arithmetic-ideal', 7576.473636285627, -340.108215146896, 0.955109958607, 340.108215146896], ['arithmetic-terminated', 7578.473636285627, -342.108215146896, 0.954857899946, 342.108215146896], ['lz78', 9533.0, -2296.63457886127, 0.759085851373, 2296.63457886127]], 5.332718793265, 7.155221072437, 7606, 7.748824082785, 8, 587, 9533, 8.96801505174, 5.551885693752], [[1, 2, 1.0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 3, 1.0, 0.0, 1.377443751082, 1, 1.5, 0.0, 1.0, 0.0, 0.0, 1.377443751082, 0.0], [4, 5, 1.0, 0.0, 2.402410118609, 2, 1.666666666667, 0.0, 1.0, 0.0, 0.0, 1.024966367527, 1.744107602741], [8, 9, 1.0, 0.0, 2.816165626623, 4, 1.8, 0.0, 1.0, 0.0, 0.0, 0.413755508013, 1.172225177046], [16, 17, 1.0, 0.0, 3.670748799943, 8, 1.888888888889, 0.0, 1.0, 0.0, 0.0, 0.854583173321, 1.303456290085], [32, 30, 0.909090909091, 0.090909090909, 4.042049701877, 13, 1.764705882353, -0.090909090909, 0.909090909091, 0.090909090909, 0.0, 0.371300901934, 1.101151269719], [64, 55, 0.846153846154, 0.153846153846, 4.661880061204, 25, 1.833333333333, -0.062937062937, 0.930769230769, 0.062937062937, 1.692307692308, 0.619830359327, 1.153345556102], [128, 117, 0.906976744186, 0.093023255814, 5.305794786025, 62, 2.127272727273, 0.060822898032, 1.071881606765, -0.060822898032, 0.604651162791, 0.643914724821, 1.138123400081], [256, 229, 0.891050583658, 0.108949416342, 6.000892956747, 112, 1.957264957265, -0.015926160528, 0.98244038711, 0.015926160528, 1.171206225681, 0.695098170722, 1.131007360585], [1063, 914, 0.859022556391, 0.140977443609, 6.807493340676, 685, 3.991266375546, -0.032028027267, 0.964055882063, 0.032028027267, 1.293971535983, 0.806600383929, 1.134413393097]], [[['reversed', 1063, 909, 0.854323308271, 0.145676691729, 6.773603471105, -5, 0.994529540481, -0.00469924812, 0.994529540481, 0.00469924812, 1.033333333333, -0.033889869571, 0.995021681568], ['alphabet-relabel', 1063, 914, 0.859022556391, 0.140977443609, 6.807493340676, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0], ['frequency-rank-relabel', 1063, 921, 0.865601503759, 0.134398496241, 6.751383925143, 7, 1.007658643326, 0.006578947368, 1.007658643326, -0.006578947368, 0.953333333333, -0.056109415533, 0.991757698065], ['hapax-merged', 1063, 909, 0.854323308271, 0.145676691729, 6.594141203198, -5, 0.994529540481, -0.00469924812, 0.994529540481, 0.00469924812, 1.033333333333, -0.213352137478, 0.968659222007], ['hapax-removed', 1025, 877, 0.85477582846, 0.14522417154, 6.592469331727, -37, 0.959518599562, -0.004246727931, 0.995056325472, 0.004246727931, 1.03012345679, -0.215024008949, 0.968413629189], ['dis-merged', 1063, 895, 0.841165413534, 0.158834586466, 6.185409775415, -19, 0.979212253829, -0.017857142857, 0.979212253829, 0.017857142857, 1.126666666667, -0.622083565261, 0.908617822431], ['cap-2-overflow', 1063, 591, 0.55545112782, 0.44454887218, 4.339794632124, -323, 0.646608315098, -0.303571428571, 0.646608315098, 0.303571428571, 3.153333333333, -2.467698708552, 0.637502589418], ['cap-5-overflow', 1063, 853, 0.801691729323, 0.198308270677, 6.195454955239, -61, 0.933260393873, -0.057330827068, 0.933260393873, 0.057330827068, 1.406666666667, -0.612038385437, 0.910093428696], ['cap-10-overflow', 1063, 927, 0.871240601504, 0.128759398496, 6.7945311152, 13, 1.014223194748, 0.012218045113, 1.014223194748, -0.012218045113, 0.913333333333, -0.012962225476, 0.998095888629], ['sentinel-last', 1063, 914, 0.859022556391, 0.140977443609, 6.794919977381, 0, 1.0, 0.0, 1.0, 0.0, 1.0, -0.012573363295, 0.998153011297], ['no-sentinel', 1063, 913, 0.858889934149, 0.141110065851, 6.773602779642, -1, 0.998905908096, -0.000132622242, 0.999845612619, 0.000132622242, 1.000940733772, -0.033890561034, 0.995021579995], ['mtf-init-frequency', 1063, 914, 0.859022556391, 0.140977443609, 6.806850785024, 0, 1.0, 0.0, 1.0, 0.0, 1.0, -0.000642555652, 0.999905610535], ['mtf-init-first-occurrence', 1063, 914, 0.859022556391, 0.140977443609, 6.81685419918, 0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.009360858504, 1.001375081551]], [['N-half', 13.614986681352, 6.807493340676, 2.0], ['N-double', 3.403746670338, -3.403746670338, 0.5], ['V=V1-fixed', 6378.0, -2126.0, 0.75], ['V=V-V1-fixed', 8504.0, 0.0, 1.0]]], [['V1+1-add-hapax', 1064, 915, 0.859154929577, 0.140845070423, 6.801947575301, 1, 1.001094091904, 0.000132373186, 1.000154097451, -0.000132373186, 0.999061032864, -0.005545765375, 0.999185343988], ['max(V1-1,0)-remove-hapax', 1062, 913, 0.858889934149, 0.141110065851, 6.796456346673, -1, 0.998905908096, -0.000132622242, 0.999845612619, 0.000132622242, 1.000940733772, -0.011036994003, 0.998378699258]], [7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 8.96801505174, 5.551885693752, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, 0.110048433741, 0.469455003353, 0.2622868396, 0.465948823493, 0.425562172241, 0.31995128424, 0.40830824454, 0.122878048295, 0.471628958954, 0.190327097676, 0.373394908318, 0.293376092416, 0.196457020787, 0.466303904263, 0.4597420549, 0.45034789001, 0.491211399412, 0.496631587257, 0.500539031339, 0.498184417962, -0.184841959569, 1.016165779125, 1.068961507542, 1.03852913642, 1.068446460419, 1.062513784582, 1.046999867386, 1.05997923525, 1.018050410356, 1.069280854986, 1.027958469902, 1.05485057269, 1.043096052796, 1.028858936903, 1.0684986207, 1.067534705051, 1.066154730893, 1.072157455737, 1.072953664793, 1.073527656406, 1.073181770886, 0.972847280149, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 2.678677953346, 11.426957429786, 6.384297811497, 11.341613855375, 10.358566403992, 7.787902309056, 9.938590270125, 2.990962322033, 11.4798734663, 4.632732908045, 9.088768234174, 7.141038214532, 4.7819407553, 11.350256841019, 11.190535519903, 10.961873088963, 11.956527697036, 12.088459948955, 12.183570655753, 12.126257246328, -4.499219708278, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 113.039253703265, 112.13559516668, 132.953505819916, 130.994862673365, 116.273338185777, 102.663400044729, 123.702313324175, 255.405003359386, 141.222423612218, 122.989253703265, 122.989253703265, -82.450633965982, -105.661769890171, -111.81601440586, 2.009182220818, 2.001114615107, 2.186970984621, 2.169484777169, 2.03805520479, 1.916549558314, 2.10437897625, 3.280183034249, 2.260793524561, 2.098012983303, 2.098012983303, 0.263904253012, 0.056681850773, 0.001738510789], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.041575492341, 0.041575492341, 10.053925881531], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.084245076586, 0.125820568928, 9.053925881531], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.088621444201, 0.214442013129, 8.46896338081], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.091903719912, 0.306345733042, 8.053925881531], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.090809628009, 0.39715536105, 7.731997786644], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.042669584245, 0.439824945295, 7.46896338081], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.113785557987, 0.553610503282, 7.246570959473], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.03829321663, 0.591903719912, 7.053925881531], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.063457330416, 0.655361050328, 6.884000880089], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.016411378556, 0.671772428884, 6.731997786644], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.327133479212, 0.998905908096, 5.967496665756]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807493481892, 1.41216e-07, 1.000000020744, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.808585430871, 0.001092090195, 1.000160424717], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807100183507, -0.000393157169, 0.999942246411, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.794398915737, -0.013094424939, 0.998076468932], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.804892025832, -0.002601314845, 0.999617874787, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.794609912333, -0.012883428343, 0.998107463688], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80957913132, 0.002085790644, 1.000306396281, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.805821868732, -0.001671471944, 0.999754465872], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808236299828, 0.000742959152, 1.000109138432, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.798945289805, -0.008548050871, 0.99874431741], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807312784586, -0.00018055609, 0.999973476861, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.787243275163, -0.020250065513, 0.997025327165], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 7.128412745045, 0.000968120129, 1.000135829905, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.802255554307, -0.005237786369, 0.999230585165, 7.121969723319, -0.005474901597, 0.999231856312, 903, -11, 0.987964989059, 0.861641221374, 0.002618664983, 1.003048424007, 0.138358778626, -0.002618664983, 0.981424936387, 6.837283485578, 0.029790144902, 1.004376081387], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.812672715217, 0.005179374541, 1.000760834316, 7.117256636676, -0.01018798824, 0.998570597349, 905, -9, 0.990153172867, 0.857819905213, -0.001202651178, 0.998599977185, 0.142180094787, 0.001202651178, 1.008530805687, 6.796516914399, -0.010976426277, 0.998387596472], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808209643134, 0.000716302458, 1.000105222645, 7.117256636676, -0.01018798824, 0.998570597349, 907, -7, 0.992341356674, 0.85971563981, 0.000693083419, 1.000806827963, 0.14028436019, -0.000693083419, 0.995083728278, 6.781302694551, -0.026190646125, 0.996152674], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.804129698741, -0.003363641935, 0.999505891263, 7.117256636676, -0.01018798824, 0.998570597349, 907, -7, 0.992341356674, 0.85971563981, 0.000693083419, 1.000806827963, 0.14028436019, -0.000693083419, 0.995083728278, 6.823462940851, 0.015969600175, 1.002345885538], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.815025336602, 0.007531995926, 1.001106427219, 7.117339793097, -0.010104831819, 0.998582264423, 910, -4, 0.995623632385, 0.86011342155, 0.001090865159, 1.00126989117, 0.13988657845, -0.001090865159, 0.992262129805, 6.800966150461, -0.006527190215, 0.999041175674], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80339582366, -0.004097517016, 0.999398087253, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.792138399839, -0.015354940837, 0.997744406044], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.80481815777, -0.002675182906, 0.999607023794, 7.117123199541, -0.010321425375, 0.998551875754, 914, 0, 1.0, 0.864711447493, 0.005688891102, 1.006622516556, 0.135288552507, -0.005688891102, 0.959646799117, 6.811285643009, 0.003792302332, 1.000557077641], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.797097699071, -0.010395641605, 0.998472911968, 7.118506160317, -0.008938464599, 0.998745908938, 913, -1, 0.998905908096, 0.861320754717, 0.002298198326, 1.002675364353, 0.138679245283, -0.002298198326, 0.983698113208, 6.811268473396, 0.00377513272, 1.000554555477], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.796228896031, -0.011264444645, 0.998345287453, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.784404133437, -0.023089207239, 0.996608265909], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.807124824494, -0.000368516182, 0.999945866097, 7.117785598969, -0.009659025947, 0.998644812208, 907, -7, 0.992341356674, 0.856468366383, -0.002554190008, 0.997026632201, 0.143531633617, 0.002554190008, 1.018117721121, 6.802885832126, -0.00460750855, 0.999323171053], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.803710240353, -0.003783100323, 0.999444274106, 7.117563894973, -0.009880729943, 0.99861370653, 912, -2, 0.997811816193, 0.865275142315, 0.006252585924, 1.00727872147, 0.134724857685, -0.006252585924, 0.955648323846, 6.830554501818, 0.023061161142, 1.003387614205], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 7.128857367141, 0.001412742225, 1.000198211603, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.811990073099, 0.004496732423, 1.000660556272, 7.129669742183, 0.002225117267, 1.000312190046, 902, -12, 0.986870897155, 0.865642994242, 0.006620437851, 1.007706942969, 0.134357005758, -0.006620437851, 0.953039027511, 6.841235870605, 0.033742529929, 1.004956674688], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 7.12832211318, 0.000877488264, 1.000123114007, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.814979251818, 0.007485911142, 1.001099657505, 7.120974321339, -0.006470303577, 0.999092198689, 906, -8, 0.99124726477, 0.863679694948, 0.004657138557, 1.005421439195, 0.136320305052, -0.004657138557, 0.966965363839, 6.828250699984, 0.020757359308, 1.003049192745], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.803601773077, -0.003891567599, 0.999428340594, 7.118584036956, -0.00886058796, 0.998756835244, 900, -14, 0.984682713348, 0.855513307985, -0.003509248406, 0.995914835553, 0.144486692015, 0.003509248406, 1.024892268695, 6.769772170668, -0.037721170008, 0.994458875225], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.793986067437, -0.013507273239, 0.998015822776, 7.119570541639, -0.007874083276, 0.998895244552, 910, -4, 0.995623632385, 0.857681432611, -0.00134112378, 0.998438779319, 0.142318567389, 0.00134112378, 1.009513038014, 6.798701574581, -0.008791766095, 0.998708516387], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.788536495422, -0.018956845254, 0.997215297275, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.781182060209, -0.026311280467, 0.996134953183], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.808075777166, 0.00058243649, 1.000085558143, 7.117785598969, -0.009659025947, 0.998644812208, 910, -4, 0.995623632385, 0.859301227573, 0.000278671182, 1.000324404965, 0.140698772427, -0.000278671182, 0.998023292414, 6.789811326342, -0.017682014334, 0.997402566048], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.804353287585, -0.003140053091, 0.999538735782, 7.117103515081, -0.010341109835, 0.99854911397, 909, -5, 0.994529540481, 0.860795454545, 0.001772898154, 1.002063855182, 0.139204545455, -0.001772898154, 0.987424242424, 6.78287280132, -0.024620539357, 0.996383317893], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.803711086126, -0.00378225455, 0.999444398347, 7.117785598969, -0.009659025947, 0.998644812208, 911, -3, 0.996717724289, 0.860245514636, 0.001222958245, 1.001423662553, 0.139754485364, -0.001222958245, 0.991325149512, 6.777364263226, -0.03012907745, 0.995574130456], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.799949825096, -0.00754351558, 0.998891880579, 7.117123199541, -0.010321425375, 0.998551875754, 911, -3, 0.996717724289, 0.861873226112, 0.002850669721, 1.00331850392, 0.138126773888, -0.002850669721, 0.979779249448, 6.800725145975, -0.006768194701, 0.99900577285], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.813524900809, 0.006031560133, 1.000886017779, 7.119274698795, -0.008169926121, 0.998853736991, 904, -10, 0.989059080963, 0.86013320647, 0.001110650079, 1.001292923068, 0.13986679353, -0.001110650079, 0.992121788773, 6.785715072681, -0.021778267996, 0.996800838884], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.797988726926, -0.00950461375, 0.998603801242, 7.120073884529, -0.007370740387, 0.998965864938, 909, -5, 0.994529540481, 0.865714285714, 0.006691729323, 1.007789934354, 0.134285714286, -0.006691729323, 0.952533333333, 6.836516334635, 0.029022993959, 1.004263389255], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.806464017668, -0.001029323008, 0.999848795591, 7.117339793097, -0.010104831819, 0.998582264423, 907, -7, 0.992341356674, 0.857277882798, -0.001744673593, 0.997969001419, 0.142722117202, 0.001744673593, 1.012375551355, 6.77981558489, -0.027677755786, 0.995934222128], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.801190036649, -0.006303304027, 0.999074063872, 7.119570541639, -0.007874083276, 0.998895244552, 915, 1, 1.001094091904, 0.862393967955, 0.003371411564, 1.003924706678, 0.137606032045, -0.003371411564, 0.976085453974, 6.810655296497, 0.003161955821, 1.000464481662], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.806014423308, -0.001478917369, 0.999782751551, 7.120073884529, -0.007370740387, 0.998965864938, 898, -16, 0.98249452954, 0.855238095238, -0.003784461153, 0.995594456601, 0.144761904762, 0.003784461153, 1.026844444444, 6.79000548728, -0.017487853396, 0.997431087697], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.804990894151, -0.002502446526, 0.999632398241, 7.118506160317, -0.008938464599, 0.998745908938, 912, -2, 0.997811816193, 0.860377358491, 0.0013548021, 1.001577143801, 0.139622641509, -0.0013548021, 0.990389937107, 6.800772420951, -0.006720919725, 0.9990127174], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811945792206, 0.00445245153, 1.000654051544, 7.117785598969, -0.009659025947, 0.998644812208, 911, -3, 0.996717724289, 0.860245514636, 0.001222958245, 1.001423662553, 0.139754485364, -0.001222958245, 0.991325149512, 6.802808329947, -0.00468501073, 0.999311786219], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.796841667258, -0.010651673418, 0.998435301676, 7.117123199541, -0.010321425375, 0.998551875754, 909, -5, 0.994529540481, 0.859981078524, 0.000958522133, 1.001115828829, 0.140018921476, -0.000958522133, 0.993200883002, 6.792230523126, -0.01526281755, 0.997757938673], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80580336094, -0.001689979736, 0.999751747133, 7.119570541639, -0.007874083276, 0.998895244552, 910, -4, 0.995623632385, 0.857681432611, -0.00134112378, 0.998438779319, 0.142318567389, 0.00134112378, 1.009513038014, 6.782524657348, -0.024968683328, 0.996332176606], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.794257639328, -0.013235701348, 0.998055715858, 7.117123199541, -0.010321425375, 0.998551875754, 907, -7, 0.992341356674, 0.858088930937, -0.000933625454, 0.998913153738, 0.141911069063, 0.000933625454, 1.006622516556, 6.785771153264, -0.021722187413, 0.99680907695], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.812016371075, 0.004523030399, 1.000664419364, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.785978736975, -0.021514603701, 0.996839570364], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.806486795712, -0.001006544964, 0.999852141616, 7.119570541639, -0.007874083276, 0.998895244552, 913, -1, 0.998905908096, 0.860508953817, 0.001486397426, 1.001730335735, 0.139491046183, -0.001486397426, 0.98945648759, 6.792565161696, -0.01492817898, 0.997807096058], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.801830267022, -0.005663073654, 0.99916811176, 7.117123199541, -0.010321425375, 0.998551875754, 908, -6, 0.993435448578, 0.85903500473, 1.2448339e-05, 1.000014491283, 0.14096499527, -1.2448339e-05, 0.999911699779, 6.792782655502, -0.014710685174, 0.997839045235], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.805029980978, -0.002463359698, 0.999638139977, 7.117123199541, -0.010321425375, 0.998551875754, 909, -5, 0.994529540481, 0.859981078524, 0.000958522133, 1.001115828829, 0.140018921476, -0.000958522133, 0.993200883002, 6.796743952302, -0.010749388374, 0.998420947648], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 916, 2, 1.002188183807, 0.861712135466, 0.002689579075, 1.003130976078, 0.138287864534, -0.002689579075, 0.980921919097, 6.816772817544, 0.009279476868, 1.001363126837, 7.117123199541, -0.010321425375, 0.998551875754, 911, -3, 0.996717724289, 0.861873226112, 0.002850669721, 1.00331850392, 0.138126773888, -0.002850669721, 0.979779249448, 6.809676046275, 0.002182705599, 1.000320632792], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.798672934775, -0.008820405901, 0.998704309287, 7.117103515081, -0.010341109835, 0.99854911397, 909, -5, 0.994529540481, 0.860795454545, 0.001772898154, 1.002063855182, 0.139204545455, -0.001772898154, 0.987424242424, 6.794819160284, -0.012674180392, 0.998138201573], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.801068591276, -0.006424749401, 0.999056223917, 7.118506160317, -0.008938464599, 0.998745908938, 912, -2, 0.997811816193, 0.860377358491, 0.0013548021, 1.001577143801, 0.139622641509, -0.0013548021, 0.990389937107, 6.779771020934, -0.027722319742, 0.995927675819], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.79635127732, -0.011142063357, 0.998363264891, 7.118506160317, -0.008938464599, 0.998745908938, 912, -2, 0.997811816193, 0.860377358491, 0.0013548021, 1.001577143801, 0.139622641509, -0.0013548021, 0.990389937107, 6.786641130541, -0.020852210135, 0.996936873958], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.797955846297, -0.009537494379, 0.998598971178, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.788470394922, -0.019022945754, 0.997205587314], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.809335941794, 0.001842601118, 1.000270672482, 7.120073884529, -0.007370740387, 0.998965864938, 907, -7, 0.992341356674, 0.86380952381, 0.004786967419, 1.005572574763, 0.13619047619, -0.004786967419, 0.966044444444, 6.79439362913, -0.013099711547, 0.998075692345], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80613464113, -0.001358699547, 0.999800411182, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.787553401177, -0.019939939499, 0.99707088373], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.806843797512, -0.000649543164, 0.999904584091, 7.117123199541, -0.010321425375, 0.998551875754, 906, -8, 0.99124726477, 0.857142857143, -0.001879699248, 0.997811816193, 0.142857142857, 0.001879699248, 1.013333333333, 6.773154873335, -0.034338467341, 0.994955783925], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811991570282, 0.004498229606, 1.000660776204, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.804014385542, -0.003478955134, 0.999488952106], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.810779644732, 0.003286304056, 1.000482748038, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.804455911996, -0.00303742868, 0.999553810995], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.793081769788, -0.014411570888, 0.997882984211, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.788510243628, -0.018983097048, 0.997211440967], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.796308703908, -0.011184636768, 0.998357010986, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.780768818151, -0.026724522525, 0.996074249186], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.797284252827, -0.010209087849, 0.998500316146, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.803485294416, -0.004008046261, 0.999411230234], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.801537786746, -0.005955553931, 0.9991251473, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.793275855437, -0.01421748524, 0.9979114948], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 7.128724701803, 0.001280076887, 1.000179598293, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.804104146115, -0.003389194561, 0.99950213766, 7.126800514539, -0.000644110377, 0.99990962955, 899, -15, 0.983588621444, 0.861111111111, 0.00208855472, 1.002431315342, 0.138888888889, -0.00208855472, 0.985185185185, 6.817215682771, 0.009722342095, 1.001428182388], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.790879982275, -0.016613358401, 0.997559548343, 7.117103515081, -0.010341109835, 0.99854911397, 906, -8, 0.99124726477, 0.857954545455, -0.001068010936, 0.998756713746, 0.142045454545, 0.001068010936, 1.007575757576, 6.773750924996, -0.03374241568, 0.995043342095], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811857100937, 0.004363760261, 1.000641023067, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.792373769611, -0.015119571065, 0.997778981145], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.807571151675, 7.7810999e-05, 1.000011430198, 7.117563894973, -0.009880729943, 0.99861370653, 907, -7, 0.992341356674, 0.860531309298, 0.001508752907, 1.001756360058, 0.139468690702, -0.001508752907, 0.989297912713, 6.794457857452, -0.013035483224, 0.99808512729], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.815468623482, 0.007975282806, 1.001171544709, 7.118506160317, -0.008938464599, 0.998745908938, 912, -2, 0.997811816193, 0.860377358491, 0.0013548021, 1.001577143801, 0.139622641509, -0.0013548021, 0.990389937107, 6.80027331496, -0.007220025716, 0.998939400253], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 7.12812039595, 0.000675771034, 1.000094812527, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.812772044922, 0.005278704246, 1.000775425547, 7.119274698795, -0.008169926121, 0.998853736991, 909, -5, 0.994529540481, 0.8648905804, 0.005868024009, 1.006831047642, 0.1351094196, -0.005868024009, 0.958376149699, 6.817779179815, 0.010285839139, 1.001510958384], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 7.129240306227, 0.001795681311, 1.000251939006, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.807916435413, 0.000423094737, 1.000062151326, 7.141710869809, 0.014266244893, 1.002001593228, 882, -32, 0.964989059081, 0.852173913043, -0.006848643347, 0.992027399867, 0.147826086957, 0.006848643347, 1.048579710145, 6.780934078027, -0.026559262649, 0.996098525357], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.806005252203, -0.001488088473, 0.999781404344, 7.117785598969, -0.009659025947, 0.998644812208, 908, -6, 0.993435448578, 0.857412653447, -0.001609902944, 0.998125889789, 0.142587346553, 0.001609902944, 1.011419578218, 6.795313707565, -0.012179633111, 0.99821084906], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.796056115565, -0.011437225112, 0.99831990653, 7.117785598969, -0.009659025947, 0.998644812208, 908, -6, 0.993435448578, 0.857412653447, -0.001609902944, 0.998125889789, 0.142587346553, 0.001609902944, 1.011419578218, 6.78891742611, -0.018575914566, 0.997271254831], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.802391679201, -0.005101661475, 0.999250581496, 7.117339793097, -0.010104831819, 0.998582264423, 907, -7, 0.992341356674, 0.857277882798, -0.001744673593, 0.997969001419, 0.142722117202, 0.001744673593, 1.012375551355, 6.805298451715, -0.002194888961, 0.999677577509], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.792106010029, -0.015387330647, 0.997739648079, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.800263864254, -0.007229476422, 0.998938011973], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808146148895, 0.000652808219, 1.000095895535, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.796842444032, -0.010650896644, 0.998435415782], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.800972916858, -0.006520423818, 0.999042169637, 7.117256636676, -0.01018798824, 0.998570597349, 907, -7, 0.992341356674, 0.85971563981, 0.000693083419, 1.000806827963, 0.14028436019, -0.000693083419, 0.995083728278, 6.801857856963, -0.005635483714, 0.999172164638], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.810467419697, 0.002974079021, 1.000436883133, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.813196339792, 0.005702999116, 1.000837753169], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808539228895, 0.001045888219, 1.000153637788, 7.117103515081, -0.010341109835, 0.99854911397, 908, -6, 0.993435448578, 0.859848484848, 0.000825928458, 1.000961474703, 0.140151515152, -0.000825928458, 0.994141414141, 6.814598065529, 0.007104724853, 1.001043662402], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.8134558933, 0.005962552624, 1.000875880787, 7.118584036956, -0.00886058796, 0.998756835244, 902, -12, 0.986870897155, 0.857414448669, -0.001608107722, 0.998127979632, 0.142585551331, 0.001608107722, 1.011406844106, 6.80745410246, -3.9238216e-05, 0.999994236026], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.805862751477, -0.001630589199, 0.999760471422, 7.117123199541, -0.010321425375, 0.998551875754, 911, -3, 0.996717724289, 0.861873226112, 0.002850669721, 1.00331850392, 0.138126773888, -0.002850669721, 0.979779249448, 6.797181198654, -0.010312142022, 0.998485177802], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.810286443621, 0.002793102945, 1.0004102983, 7.117785598969, -0.009659025947, 0.998644812208, 913, -1, 0.998905908096, 0.862134088763, 0.003111532372, 1.003622177728, 0.137865911237, -0.003111532372, 0.977928863708, 6.808829047357, 0.001335706681, 1.000196211236], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807406894556, -8.644612e-05, 0.999987301329, 7.117339793097, -0.010104831819, 0.998582264423, 911, -3, 0.996717724289, 0.861058601134, 0.002036044743, 1.002370187754, 0.138941398866, -0.002036044743, 0.985557655955, 6.812596954044, 0.005103613368, 1.000749705231], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.811392153788, 0.003898813112, 1.00057272375, 7.117123199541, -0.010321425375, 0.998551875754, 908, -6, 0.993435448578, 0.85903500473, 1.2448339e-05, 1.000014491283, 0.14096499527, -1.2448339e-05, 0.999911699779, 6.787012966453, -0.020480374223, 0.996991495519], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.810108474628, 0.002615133952, 1.000384155198, 7.117123199541, -0.010321425375, 0.998551875754, 911, -3, 0.996717724289, 0.861873226112, 0.002850669721, 1.00331850392, 0.138126773888, -0.002850669721, 0.979779249448, 6.821308655357, 0.013815314681, 1.002029427572], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.801711663799, -0.005781676877, 0.999150689308, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.798579087477, -0.008914253199, 0.998690523405], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.804176292004, -0.003317048672, 0.999512735671, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.79517312306, -0.012320217616, 0.998190197625], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807326766575, -0.000166574102, 0.999975530773, 7.117339793097, -0.010104831819, 0.998582264423, 910, -4, 0.995623632385, 0.86011342155, 0.001090865159, 1.00126989117, 0.13988657845, -0.001090865159, 0.992262129805, 6.801503582503, -0.005989758173, 0.999120122801], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.796670327527, -0.01082301315, 0.998410132393, 7.117785598969, -0.009659025947, 0.998644812208, 911, -3, 0.996717724289, 0.860245514636, 0.001222958245, 1.001423662553, 0.139754485364, -0.001222958245, 0.991325149512, 6.800110126701, -0.007383213975, 0.998915428396], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.797079765518, -0.010413575158, 0.998470277584, 7.117256636676, -0.01018798824, 0.998570597349, 906, -8, 0.99124726477, 0.858767772512, -0.000254783879, 0.999703402574, 0.141232227488, 0.000254783879, 1.001807266983, 6.804968557342, -0.002524783334, 0.999629117032], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 7.128007058734, 0.000562433818, 1.000078911005, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.798633626789, -0.008859713887, 0.998698535064, 7.118584036956, -0.00886058796, 0.998756835244, 910, -4, 0.995623632385, 0.865019011407, 0.005996455016, 1.006980555948, 0.134980988593, -0.005996455016, 0.957465145754, 6.815216018511, 0.007722677835, 1.00113443781], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.792479463481, -0.015013877195, 0.997794507252, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.788306838884, -0.019186501792, 0.997181561431], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 7.12865317034, 0.001208545425, 1.000169562233, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.795351604588, -0.012141736088, 0.998216416017, 7.125474049226, -0.001970575689, 0.999723522834, 904, -10, 0.989059080963, 0.865071770335, 0.006049213944, 1.007041973344, 0.134928229665, -0.006049213944, 0.957090909091, 6.837195028654, 0.029701687978, 1.004363087335], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.802903815103, -0.004589525573, 0.999325812697, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.795708367095, -0.011784973581, 0.99826882334], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.802114801282, -0.005378539394, 0.999209908975, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.791103373716, -0.01638996696, 0.997592363864], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 915, 1, 1.001094091904, 0.860771401693, 0.001748845302, 1.002035854925, 0.139228598307, -0.001748845302, 0.987594857322, 6.807072333092, -0.000421007584, 0.99993815527, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.792276402521, -0.015216938155, 0.997764678217], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.800232391498, -0.007260949178, 0.998933388721, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.804205645941, -0.003287694735, 0.999517047675], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80351349153, -0.003979849146, 0.999415372304, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.797020570639, -0.010472770037, 0.998461582037], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 7.129499871151, 0.002055246235, 1.000288356675, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.810271223681, 0.002777883005, 1.000408062537, 7.154141406987, 0.026696782071, 1.003745631636, 890, -24, 0.973741794311, 0.86491739553, 0.005894839139, 1.006862263505, 0.13508260447, -0.005894839139, 0.958185941043, 6.854760707664, 0.047267366988, 1.006943431983], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808141416077, 0.000648075401, 1.000095200299, 7.117785598969, -0.009659025947, 0.998644812208, 912, -2, 0.997811816193, 0.8611898017, 0.002167245309, 1.002522920141, 0.1388101983, -0.002167245309, 0.98462700661, 6.811353770032, 0.003860429356, 1.000567085293], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.810597809457, 0.003104468781, 1.000456036991, 7.117123199541, -0.010321425375, 0.998551875754, 908, -6, 0.993435448578, 0.85903500473, 1.2448339e-05, 1.000014491283, 0.14096499527, -1.2448339e-05, 0.999911699779, 6.788124287151, -0.019369053525, 0.997154745138], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807878801719, 0.000385461042, 1.000056623051, 7.119570541639, -0.007874083276, 0.998895244552, 910, -4, 0.995623632385, 0.857681432611, -0.00134112378, 0.998438779319, 0.142318567389, 0.00134112378, 1.009513038014, 6.811403876703, 0.003910536026, 1.00057444581], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 7.127883390799, 0.000438765883, 1.000061560055, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811532602744, 0.004039262068, 1.000593355273, 7.118010407565, -0.009434217351, 0.998676353469, 905, -9, 0.990153172867, 0.859449192783, 0.000426636392, 1.000496653305, 0.140550807217, -0.000426636392, 0.996973725863, 6.815240748967, 0.007747408291, 1.001138070638], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.787300221292, -0.020193119385, 0.997033692378, 7.117123199541, -0.010321425375, 0.998551875754, 909, -5, 0.994529540481, 0.859981078524, 0.000958522133, 1.001115828829, 0.140018921476, -0.000958522133, 0.993200883002, 6.781796243301, -0.025697097376, 0.996225174805], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 7.127425809527, -1.8815389e-05, 0.999997360149, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.804901635953, -0.002591704723, 0.999619286484, 7.117103515081, -0.010341109835, 0.99854911397, 909, -5, 0.994529540481, 0.860795454545, 0.001772898154, 1.002063855182, 0.139204545455, -0.001772898154, 0.987424242424, 6.81328612539, 0.005792784713, 1.000850942399], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.813938920912, 0.006445580236, 1.000946836069, 7.117123199541, -0.010321425375, 0.998551875754, 910, -4, 0.995623632385, 0.860927152318, 0.001904595927, 1.002217166374, 0.139072847682, -0.001904595927, 0.986490066225, 6.821721980495, 0.014228639819, 1.002090143774], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807381261839, -0.000112078837, 0.999983535961, 7.117123199541, -0.010321425375, 0.998551875754, 911, -3, 0.996717724289, 0.861873226112, 0.002850669721, 1.00331850392, 0.138126773888, -0.002850669721, 0.979779249448, 6.808407393704, 0.000914053028, 1.000134271601], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.813130793225, 0.005637452548, 1.000828124578, 7.117256636676, -0.01018798824, 0.998570597349, 908, -6, 0.993435448578, 0.860663507109, 0.001640950718, 1.001910253352, 0.139336492891, -0.001640950718, 0.988360189573, 6.817391505284, 0.009898164608, 1.001454010179], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.801774872236, -0.00571846844, 0.999159974435, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.806505806984, -0.000987533692, 0.999854934314], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.805193524382, -0.002299816294, 0.999662164004, 7.117785598969, -0.009659025947, 0.998644812208, 910, -4, 0.995623632385, 0.859301227573, 0.000278671182, 1.000324404965, 0.140698772427, -0.000278671182, 0.998023292414, 6.794964347836, -0.01252899284, 0.998159529182], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808582766915, 0.001089426239, 1.00016003339, 7.117785598969, -0.009659025947, 0.998644812208, 910, -4, 0.995623632385, 0.859301227573, 0.000278671182, 1.000324404965, 0.140698772427, -0.000278671182, 0.998023292414, 6.809365738862, 0.001872398186, 1.00027504958], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80573295797, -0.001760382706, 0.999741405152, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.790377521411, -0.017115819265, 0.997485738376], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.799784355825, -0.007708984851, 0.998867573648, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.811088614893, 0.003595274217, 1.000528134812], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.802598062332, -0.004895278344, 0.999280898548, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.808055816332, 0.000562475656, 1.000082625958], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.81970093369, 0.012207593014, 1.001793258165, 7.120073884529, -0.007370740387, 0.998965864938, 906, -8, 0.99124726477, 0.862857142857, 0.003834586466, 1.004463894967, 0.137142857143, -0.003834586466, 0.9728, 6.831261440546, 0.023768099869, 1.003491461347], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.803313633926, -0.00417970675, 0.999386013832, 7.118506160317, -0.008938464599, 0.998745908938, 909, -5, 0.994529540481, 0.857547169811, -0.00147538658, 0.998282482144, 0.142452830189, 0.00147538658, 1.010465408805, 6.779745281846, -0.02774805883, 0.995923894826], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 7.128224996935, 0.000780372019, 1.000109488331, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.80486996695, -0.002623373727, 0.999614634404, 7.120073884529, -0.007370740387, 0.998965864938, 903, -11, 0.987964989059, 0.86, 0.000977443609, 1.00113785558, 0.14, -0.000977443609, 0.993066666667, 6.80559620943, -0.001897131246, 0.999721317209], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811403487541, 0.003910146865, 1.000574388643, 7.119570541639, -0.007874083276, 0.998895244552, 911, -3, 0.996717724289, 0.85862393968, -0.000398616711, 0.999535964791, 0.14137606032, 0.000398616711, 1.002827521206, 6.794018813714, -0.013474526962, 0.998020633104], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.795330113645, -0.012163227032, 0.998213259063, 7.118506160317, -0.008938464599, 0.998745908938, 909, -5, 0.994529540481, 0.857547169811, -0.00147538658, 0.998282482144, 0.142452830189, 0.00147538658, 1.010465408805, 6.790209220118, -0.017284120558, 0.997461015429], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.805235431252, -0.002257909424, 0.999668319995, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.811774794661, 0.004281453985, 1.000628932526], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.802744337414, -0.004749003262, 0.999302385912, 7.117339793097, -0.010104831819, 0.998582264423, 909, -5, 0.994529540481, 0.859168241966, 0.000145685575, 1.000169594586, 0.140831758034, -0.000145685575, 0.998966603655, 6.790847631444, -0.016645709232, 0.997554796105], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 7.126730070289, -0.000714554627, 0.999899746029, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807584261903, 9.0921227e-05, 1.000013356051, 7.117785598969, -0.009659025947, 0.998644812208, 909, -5, 0.994529540481, 0.85835694051, -0.000665615881, 0.999225147377, 0.14164305949, 0.000665615881, 1.004721435316, 6.809773363497, 0.00228002282, 1.000334928395], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.811171688662, 0.003678347986, 1.000540338095, 7.118506160317, -0.008938464599, 0.998745908938, 909, -5, 0.994529540481, 0.857547169811, -0.00147538658, 0.998282482144, 0.142452830189, 0.00147538658, 1.010465408805, 6.810198071707, 0.002704731031, 1.000397316735], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.812064837765, 0.004571497089, 1.000671538973, 7.118506160317, -0.008938464599, 0.998745908938, 909, -5, 0.994529540481, 0.857547169811, -0.00147538658, 0.998282482144, 0.142452830189, 0.00147538658, 1.010465408805, 6.803217474386, -0.00427586629, 0.999371888289], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 7.129089192184, 0.001644567268, 1.000230737291, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.806732916237, -0.00076042444, 0.99988829597, 7.136196183528, 0.008751558613, 1.00122786764, 895, -19, 0.979212253829, 0.862235067437, 0.003212511046, 1.003739728395, 0.137764932563, -0.003212511046, 0.977212588311, 6.816427935384, 0.008934594708, 1.0013124647], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.808606771333, 0.001113430657, 1.000163559566, 7.117123199541, -0.010321425375, 0.998551875754, 913, -1, 0.998905908096, 0.863765373699, 0.004742817308, 1.005521179011, 0.136234626301, -0.004742817308, 0.966357615894, 6.820652988716, 0.01315964804, 1.001933112143], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.789824043738, -0.017669296938, 0.997404434194, 7.117123199541, -0.010321425375, 0.998551875754, 906, -8, 0.99124726477, 0.857142857143, -0.001879699248, 0.997811816193, 0.142857142857, 0.001879699248, 1.013333333333, 6.796209804094, -0.011283536582, 0.998342482906], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 7.128978219586, 0.00153359467, 1.000215167532, 916, 2, 1.002188183807, 0.861712135466, 0.002689579075, 1.003130976078, 0.138287864534, -0.002689579075, 0.980921919097, 6.817020433085, 0.009527092409, 1.001399500805, 7.132808162422, 0.005363537506, 1.000752519001, 901, -13, 0.985776805252, 0.866346153846, 0.007323597455, 1.008525500757, 0.133653846154, -0.007323597455, 0.948051282051, 6.85117608317, 0.043682742494, 1.006416861583], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 7.127747316486, 0.00030269157, 1.000042468456, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.810276055368, 0.002782714692, 1.000408772297, 7.117563894973, -0.009880729943, 0.99861370653, 907, -7, 0.992341356674, 0.860531309298, 0.001508752907, 1.001756360058, 0.139468690702, -0.001508752907, 0.989297912713, 6.801625601012, -0.005867739665, 0.999138046948], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.807175888364, -0.000317452312, 0.999953367224, 7.117339793097, -0.010104831819, 0.998582264423, 908, -6, 0.993435448578, 0.858223062382, -0.000799494009, 0.999069298003, 0.141776937618, 0.000799494009, 1.005671077505, 6.793760895905, -0.013732444771, 0.997982745765], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 7.129332450024, 0.001887825108, 1.000264867033, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.815237917916, 0.00774457724, 1.001137654765, 7.145656044028, 0.018211419112, 1.002555111975, 900, -14, 0.984682713348, 0.871248789932, 0.012226233541, 1.014232727011, 0.128751210068, -0.012226233541, 0.913275250081, 6.880421341233, 0.072928000557, 1.010712900756], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.824568084029, 0.017074743353, 1.002508227698, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.814037873437, 0.006544532761, 1.000961371893], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 916, 2, 1.002188183807, 0.861712135466, 0.002689579075, 1.003130976078, 0.138287864534, -0.002689579075, 0.980921919097, 6.822014260542, 0.014520919866, 1.00213307882, 7.118506160317, -0.008938464599, 0.998745908938, 912, -2, 0.997811816193, 0.860377358491, 0.0013548021, 1.001577143801, 0.139622641509, -0.0013548021, 0.990389937107, 6.80582046976, -0.001672870916, 0.999754260367], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 7.127003605181, -0.000441019735, 0.999938123723, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.81190461155, 0.004411270874, 1.000648002231, 7.117339793097, -0.010104831819, 0.998582264423, 913, -1, 0.998905908096, 0.862948960302, 0.003926403911, 1.004570780921, 0.137051039698, -0.003926403911, 0.972148708255, 6.817295136342, 0.009801795666, 1.001439853875], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 7.125925218149, -0.001519406767, 0.99978682307, 912, -2, 0.997811816193, 0.857949200376, -0.001073356015, 0.998750491466, 0.142050799624, 0.001073356015, 1.007613671997, 6.80163089971, -0.005862440966, 0.99913882531, 7.119570541639, -0.007874083276, 0.998895244552, 912, -2, 0.997811816193, 0.859566446748, 0.000543890357, 1.000633150263, 0.140433553252, -0.000543890357, 0.996142004398, 6.801328145775, -0.006165194901, 0.999094351681], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.806278438049, -0.001214902627, 0.999821534511, 7.118506160317, -0.008938464599, 0.998745908938, 911, -3, 0.996717724289, 0.859433962264, 0.000411405873, 1.000478923248, 0.140566037736, -0.000411405873, 0.997081761006, 6.798903489049, -0.008589851627, 0.998738177006], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7.127231076857, -0.000213548059, 0.999970038623, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.809392361335, 0.001899020659, 1.00027896034, 7.117123199541, -0.010321425375, 0.998551875754, 906, -8, 0.99124726477, 0.857142857143, -0.001879699248, 0.997811816193, 0.142857142857, 0.001879699248, 1.013333333333, 6.770107684947, -0.037385655729, 0.994508161249], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 7.127596063263, 0.000151438347, 1.000021247215, 913, -1, 0.998905908096, 0.858889934149, -0.000132622242, 0.999845612619, 0.141110065851, 0.000132622242, 1.000940733772, 6.808934330273, 0.001440989597, 1.000211676975, 7.117256636676, -0.01018798824, 0.998570597349, 904, -10, 0.989059080963, 0.856872037915, -0.002150518476, 0.997496551796, 0.143127962085, 0.002150518476, 1.015254344392, 6.791397466001, -0.016095874675, 0.997635565124], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 7.126386823606, -0.00105780131, 0.999851587579, 914, 0, 1.0, 0.859830667921, 0.00080811153, 1.000940733772, 0.140169332079, -0.00080811153, 0.994267795547, 6.800292285246, -0.00720105543, 0.99894218693, 7.118506160317, -0.008938464599, 0.998745908938, 910, -4, 0.995623632385, 0.858490566038, -0.000531990353, 0.999380702696, 0.141509433962, 0.000531990353, 1.003773584906, 6.763913076568, -0.043580264108, 0.993598192179]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-5.434108527132, -4.0, -32.0, 1.0], [-0.005959598842, -0.007383213975, -0.043580264108, 0.072928000557], [-0.790697674419, -1.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['DataError', 'Optional', 'Path', 'SeedTriage', '_write_fixture', 'anomalies', 'append', 'args', 'c', 'checks', 'closure', 'closure_warn_mm', 'cubes', 'directory', 'entry', 'float', 'frozen', 'get', 'int', 'isinstance', 'isolated', 'join', 'len', 'lines', 'list', 'missed', 'outcome', 'path', 'r', 'raw', 'result', 'rows', 'seed', 'self', 'str', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'value', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Sequence', 'TORQUE_COLUMNS', '_runs', 'add_argument', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'check', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_rows', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'help', 'i', 'json', 'key', 'lengths', 'main', 'max_saturation_pct', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'parser', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'reader', 'results', 'results_dir', 'row', 'row_number', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'triage_seed', 'tuple', 'unsorted', 'v', 'warn_only'], ['_parse_finite', 'column', 'max', 'sum', 'type'], ['Thresholds'], ['clean'], []])
        self.assertEqual(self.band_counts, [42, 80, 5, 1, 1, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, -24, -1], ['triage', 31, 5.099729571144, -14, 0], ['int', 29, 5.195944886404, -32, -2], ['str', 26, 5.35348616339, -19, 0], ['thresholds', 24, 5.46896338081, -13, 2], ['anomalies', 22, 5.594494262894, -12, 0], ['float', 20, 5.731997786644, -15, -1], ['path', 19, 5.805998368088, -10, -1], ['DataError', 16, 6.053925881531, -11, -2], ['append', 15, 6.147035285923, -8, 1]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, -3, -1], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, -3, -1], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, -3, -1], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, -3, -1], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, -3, -1], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, -3, -1], ['TORQUE_COLUMNS', 3, 8.46896338081, -3, -1], ['_runs', 3, 8.46896338081, -3, -1], ['bad', 3, 8.46896338081, -4, -1], ['beside_script', 3, 8.46896338081, -3, -1]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-burrows-wheeler" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

