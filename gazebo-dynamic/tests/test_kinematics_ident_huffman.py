"""Identifier-huffman parity for kinematics.py (Issue #6410, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k
(V_1 hapax, V_2 dis), mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std, floats 12dp (0.0 on zero/non-positive denominator
unless fallback stated). Digamma psi via recurrence to x>=10 plus
asymptotic psi(x)=lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6)
(comparators only). Plugin H=-sum p_i ln p_i (nats), H_bits=H/ln2.
Primary Huffman: heap keyed exactly (weight, height,
min_identifier_in_subtree, creation_seq); leaves height 0,
creation_seq=rank identifier ascending; internal height
1+max(child heights), min_identifier=min of children, creation_seq
in merge order starting at V; merge two smallest, first popped
left/0-branch, second right/1-branch. l_i=leaf depth
(V==1 -> l=1 codeword "0"; V==0 all zero/empty).
L=sum p_i l_i bits/token, redundancy L-H_bits.
Indices [core,variants,sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness H/lnV,redundancy_entropy,gap,
L,total coded bits sum f_i l_i,redundancy,redundancy/L,H_bits/L,
L/H_bits,Kraft sum 2^-l_i,slack,max l_i,ids at max,min l_i,ids at min,
type mean/median/pop-std l_i,token-weighted mean (=L)/variance/std,
external path length (=total coded bits),internal-node count V-1,
merge weight sequence,code-length distribution rows
[l,type count,type share,token share,entropy-bits share,
cum type,token,entropy],canonical top-10,bottom-10,tree top-10,
bottom-10 rows [id,f_i,l_i,codeword] (canonical by (l_i,id) asc;
top f_i desc id asc, bottom f_i asc id asc),Shannon lengths
s_i=ceil(-log2 p_i) (0 if p_i==1): expected length,redundancy vs
H_bits,Kraft of s_i,[count,type share,token share] for l_i<s_i,
l_i==s_i,l_i>s_i,mean(s_i-l_i) type,token-weighted,
fixed ceil(log2 V) (0 if V<=1),fixed expected,fixed-L,L/fixed,
total bits saved vs fixed,vs 8-bit bytes,lnV,2^L].
variants rows [label,L',redundancy' vs that distribution H_bits',
max l',Kraft',L'-L,L'/L,extra] recomputing Huffman on stated
weights: Laplace f+1,Jeffreys f+0.5,Perks f+1/V,Wolpert-Wolf
f+1/sqrt(N),Jelinek-Mercer q=0.9p+0.1/V,Kneser-Ney D=0.75 q,
Witten-Bell seen f/(N+V_1) plus unseen symbol weight V_1/(N+V_1)
(extra=unseen code length),simple-good-turing q (Gale-Sampson as
previously defined),hapax-merged (hapax collapsed weight V_1),
hapax-removed (f>=2),cap min(f,k) k=2,5,10,floor max(f,2),
Shannon-Fano (sort f desc id asc, recursive split minimizing
|left-right| ties smallest split, left=0/right=1; extra=min length),
N half/double weights (lengths unchanged identity),
V=V_1/V-V_1 evenness-denominator rows [label,evenness',
evenness'-evenness,0,0,diff,ratio vs evenness,0].
sens rows [label,L',delta,ratio,H_bits',delta,ratio,redundancy',
delta,max l']: adding/removing one hapax type (rebuilt; no-op
removal if V_1==0).
comparators [simple-good-turing H_sgt,H_full, stupid-backoff H_sb
K0=5 alpha0=0.4, Katz H_katz K0=5 d0=0.75, Jelinek-Mercer
lambda0=0.1, Kneser-Ney D=0.75, modified H_mkn, Witten-Bell H_wb,
H_full_wb, Perks a0=1/V, Laplace a0=1, Jeffreys a0=1/2,
Wolpert-Wolf beta0=1/sqrt(N) posterior expected entropies
psi(A+1)-sum((f_i+a)/A)psi(f_i+a+1) A=N+Va, NSB alpha grid
10^(-3+0.25j) j=0..16, Miller-Madow, Panzeri-Treves, Grassberger,
Hausser-Strimmer, Chao-Shen, jackknife entropy, Renyi-2,
Basharin sd_b, Var_b, Simpson S2, Gini-Simpson, Berger-Parker,
richness Chao1, Chao1_bc, jack1, jack2, bootstrap, Good-Turing
V/C, Zelterman, Chao-Bunge S_cb(10), Chao-Lee,
Efron-Thisted/Good-Toulmin S_10(1.0), Margalef, Menhinick, TTR]
(formulas as previously defined batches; entropies in nats).
pairs_vs entropy comparators in bits diffs/ratios vs L, vs H_bits,
in Basharin sd units (sd_b/ln2) vs both; richness diffs/ratios
vs exp(H) and vs 2^L.
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type,token,cum type,token,plugin term
share,cum,mean/min/max l_i among f_i==k,coded-bit share,cum]
cumulative full at >10 (0.0/0 if empty).
Eligible f_i>=3 per-id [id,f_i,p_i,l_i,canonical codeword,
-p_i ln p_i,share H,loo L,delta,ratio,H_bits,delta,ratio,
redundancy,delta,max l,lot L,delta,ratio,H_bits,delta,ratio,
redundancy,delta,max l] loo=remove one occurrence rebuilt,
lot=exclude type rebuilt.
Agg count+mean/median/min/max lot/loo L delta; lot bands
(-inf,-0.01),[-0.01,-0.001),[-0.001,0),[0,0.001),[0.001,0.01),
[0.01,inf); top/bottom-10 eligible incl f_i,l_i,lot/loo delta.
Zero identifier-huffman anchors in repo Markdown (code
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
    def huffman(weights):
        # weights: dict id->weight>0. Returns lengths, tree codewords, merge weights
        ids=sorted(weights)
        if not ids: return {},{},[]
        if len(ids)==1:
            v=ids[0]; return {v:1},{v:"0"},[]
        heap=[]
        for rank,v in enumerate(ids):
            node=[float(weights[v]),0,v,rank,v,None,None]
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        seq=len(ids); merges=[]
        while len(heap)>1:
            left=heapq.heappop(heap)[4]; right=heapq.heappop(heap)[4]
            w=left[0]+right[0]; merges.append(w)
            node=[w,1+max(left[1],right[1]),min(left[2],right[2]),seq,None,left,right]
            seq+=1
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        root=heap[0][4]; lengths={}; codes={}
        stack=[(root,"")]
        while stack:
            node,prefix=stack.pop()
            if node[4] is not None:
                lengths[node[4]]=len(prefix); codes[node[4]]=prefix
            else:
                stack.append((node[6],prefix+"1")); stack.append((node[5],prefix+"0"))
        return lengths,codes,merges
    def canonical(lengths):
        out={}; code=0; prev=0
        for v in sorted(lengths,key=lambda x:(lengths[x],x)):
            l=lengths[v]; code<<=(l-prev)
            out[v]=format(code,"0%db"%l) if l>0 else ""
            code+=1; prev=l
        return out
    def prof_of(weights):
        # returns L, Hbits, maxl, kraft, lengths
        tot=sum(weights.values())
        if tot<=0 or not weights: return 0.0,0.0,0,0.0,{}
        lengths,_,_=huffman(weights)
        L=sum((w/tot)*lengths[v] for v,w in weights.items())
        Hb=entropy_p([w/tot for w in weights.values()])/LN2
        kraft=sum(2.0**(-lengths[v]) for v in weights)
        return L,Hb,(max(lengths.values()) if lengths else 0),kraft,lengths
    def sgt_q(fr):
        N=sum(fr.values()); vk=collections.Counter(fr.values())
        obs=sorted(k for k in vk if k>=1 and vk[k]>0)
        pts=[k for k in obs if k<=10]; Zmap={}
        for i,k in enumerate(obs):
            qq=obs[i-1] if i>0 else 0
            tt=obs[i+1] if i+1<len(obs) else 2*k-qq
            Zmap[k]=2*vk[k]/(tt-qq) if tt>qq else 0.0
        xs=[math.log(k) for k in pts]; ys=[math.log(Zmap[k]) if Zmap[k]>0 else 0.0 for k in pts]
        if len(pts)>=2:
            mx=mean(xs); my=mean(ys); den=sum((x-mx)**2 for x in xs)
            b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den if den>0 else 0.0; a=my-b*mx
        elif len(pts)==1: b=0.0; a=ys[0]
        else: b=0.0; a=0.0
        p0=div(vk.get(1,0),N)
        fs={v:(f+1)*(1+1/f)**b for v,f in fr.items()}; sfs=sum(fs.values())
        qmap={v:((1-p0)*fs[v]/sfs if sfs>0 else 0.0) for v in fr}
        Hx=entropy_p(list(qmap.values()))
        Hfull=Hx+(-p0*math.log(p0/vk.get(1,0)) if p0>0 and vk.get(1,0)>0 else 0.0)
        return qmap,Hx,Hfull
    lengths,codes,merges=huffman({v:float(f) for v,f in freq.items()})
    canon=canonical(lengths)
    L=sum(ps[v]*lengths[v] for v in freq) if freq else 0.0
    total_bits=sum(freq[v]*lengths[v] for v in freq)
    kraft=sum(2.0**(-lengths[v]) for v in freq)
    lv=list(lengths.values())
    maxl=max(lv) if lv else 0; minl=min(lv) if lv else 0
    ids_maxl=sorted(v for v in freq if lengths[v]==maxl)
    ids_minl=sorted(v for v in freq if lengths[v]==minl)
    tok_var=sum(ps[v]*(lengths[v]-L)**2 for v in freq) if freq else 0.0
    dist=[]; cum=[0.0,0.0,0.0]
    for l in sorted(set(lv)):
        vs=[v for v in freq if lengths[v]==l]
        tsh=div(len(vs),n); tok=sum(ps[v] for v in vs)
        esh=div(sum(-ps[v]*math.log(ps[v])/LN2 for v in vs),Hbits)
        cum[0]+=tsh; cum[1]+=tok; cum[2]+=esh
        dist.append([l,len(vs),r(tsh),r(tok),r(esh),r(cum[0]),r(cum[1]),r(cum[2])])
    ranked_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))]
    bottom_ids=[v for v,_ in sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))]
    def code_rows(ids,mp): return [[v,freq[v],lengths[v],mp[v]] for v in ids[:10]]
    sh={v:(0 if ps[v]>=1 else math.ceil(-math.log(ps[v],2))) for v in freq}
    exp_sh=sum(ps[v]*sh[v] for v in freq) if freq else 0.0
    kraft_sh=sum(2.0**(-sh[v]) for v in freq)
    cls={}
    for lab,cond in [("lt",lambda v:lengths[v]<sh[v]),("eq",lambda v:lengths[v]==sh[v]),("gt",lambda v:lengths[v]>sh[v])]:
        vs=[v for v in freq if cond(v)]
        cls[lab]=[len(vs),r(div(len(vs),n)),r(sum(ps[v] for v in vs))]
    fixed=math.ceil(math.log(n,2)) if n>1 else 0
    core=([r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),r(div(H,lnV)),
          r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          r(L),total_bits,r(L-Hbits),r(div(L-Hbits,L)),r(div(Hbits,L)),
          r(div(L,Hbits)),r(kraft),r(1-kraft),maxl,ids_maxl,minl,ids_minl,
          r(mean(lv)),r(q(lv,0.5)),r(pstd(lv)),r(L),r(tok_var),
          r(math.sqrt(tok_var)),total_bits,(n-1 if n>=1 else 0),
          [r(x) for x in merges],dist,
          code_rows(ranked_ids,canon),code_rows(bottom_ids,canon),
          code_rows(ranked_ids,codes),code_rows(bottom_ids,codes),
          r(exp_sh),r(exp_sh-Hbits),r(kraft_sh),cls["lt"],cls["eq"],cls["gt"],
          r(mean([sh[v]-lengths[v] for v in freq])),
          r(sum(ps[v]*(sh[v]-lengths[v]) for v in freq)),
          fixed,r(float(fixed)),r(fixed-L),r(div(L,fixed)),
          r(total*fixed-total_bits),r(8*total-total_bits),r(lnV),r(2.0**L)])
    # variants
    qsgt,Hsgt,Hfull_sgt=sgt_q(freq)
    _,_,Hkn=kn(freq,0.75)
    qkn=kn(freq,0.75)[1]
    variants=[]
    def vrow(label,weights,extra=0):
        Lv,Hbv,mxl,kr,_=prof_of(weights)
        variants.append([label,r(Lv),r(Lv-Hbv),mxl,r(kr),r(Lv-L),r(div(Lv,L)),extra])
    vrow("laplace-f+1",{v:f+1.0 for v,f in freq.items()})
    vrow("jeffreys-f+0.5",{v:f+0.5 for v,f in freq.items()})
    vrow("perks-f+1/V",{v:f+div(1,n) for v,f in freq.items()})
    vrow("wolpert-wolf-f+1/sqrtN",{v:f+div(1,math.sqrt(total)) for v,f in freq.items()})
    vrow("jelinek-mercer-lambda0.1",{v:0.9*ps[v]+div(0.1,n) for v in freq})
    vrow("kneser-ney-D0.75",dict(qkn))
    wbw={v:div(f,total+V1) for v,f in freq.items()}
    wbw["\x00unseen"]=div(V1,total+V1)
    wb_len=huffman(wbw)[0].get("\x00unseen",0)
    vrow("witten-bell+unseen",wbw,extra=wb_len)
    vrow("simple-good-turing-q",dict(qsgt))
    hm={v:float(f) for v,f in freq.items() if f>=2}
    if V1>0: hm["\x00hapax"]=float(V1)
    vrow("hapax-merged",hm)
    vrow("hapax-removed",{v:float(f) for v,f in freq.items() if f>=2})
    for k in (2,5,10):
        vrow(f"cap-{k}",{v:float(min(f,k)) for v,f in freq.items()})
    vrow("floor-2",{v:float(max(f,2)) for v,f in freq.items()})
    # Shannon-Fano
    def sf_lengths(fr):
        items=sorted(fr.items(),key=lambda kv:(-kv[1],kv[0]))
        if not items: return {}
        if len(items)==1: return {items[0][0]:1}
        out={}
        def rec(group,depth):
            if len(group)==1:
                out[group[0][0]]=depth; return
            tot=sum(f for _,f in group); best=None; run=0
            for i in range(len(group)-1):
                run+=group[i][1]
                d=abs(tot-2*run)
                if best is None or d<best[0]: best=(d,i)
            i=best[1]
            rec(group[:i+1],depth+1); rec(group[i+1:],depth+1)
        rec(items,0); return out
    sfl=sf_lengths(freq)
    Lsf=sum(ps[v]*sfl[v] for v in freq) if freq else 0.0
    variants.append(["shannon-fano",r(Lsf),r(Lsf-Hbits),
                     max(sfl.values()) if sfl else 0,
                     r(sum(2.0**(-sfl[v]) for v in freq)),
                     r(Lsf-L),r(div(Lsf,L)),
                     min(sfl.values()) if sfl else 0])
    for label,scale in [("N-half-weights",0.5),("N-double-weights",2.0)]:
        vrow(label,{v:f*scale for v,f in freq.items()})
    for label,Vx in [("V=V1-evenness-only",V1),("V=V-V1-evenness-only",n-V1)]:
        lnx=math.log(Vx) if Vx>1 else 0.0; ev=div(H,lnx); ev0=div(H,lnV)
        variants.append([label,r(ev),r(ev-ev0),0,0.0,r(ev-ev0),r(div(ev,ev0)),0])
    def sens_row(label,fr):
        Lv,Hbv,mxl,kr,_=prof_of({v:float(f) for v,f in fr.items()})
        return [label,r(Lv),r(Lv-L),r(div(Lv,L)),r(Hbv),r(Hbv-Hbits),
                r(div(Hbv,Hbits)),r(Lv-Hbv),r((Lv-Hbv)-(L-Hbits)),mxl]
    sens=[]
    fr_add=dict(freq); fr_add["\x00a3_hapax"]=1
    sens.append(sens_row("V1+1-add-hapax",fr_add))
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        fr_rm={x:fx for x,fx in freq.items() if x!=hap}
    else:
        fr_rm=dict(freq)
    sens.append(sens_row("max(V1-1,0)-remove-hapax",fr_rm))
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
        A10=sum(k*Vkx[k] for k in range(1,11)); B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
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
    Hwb,Hfull_wb=wb(freq)
    Hnsb=nsb_H(freq)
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
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(S2) if S2>0 else 0.0
    Hpk=dirichlet_H(freq,div(1,n))
    Hl=dirichlet_H(freq,1.0)
    Hj=dirichlet_H(freq,0.5)
    Hww=dirichlet_H(freq,div(1,math.sqrt(total)) if total>0 else 0.0)
    Hsb=sb(freq,5,0.4)[1]; Hkatz=katz(freq,5,0.75)[1]; Hjm=jm(freq,0.1)[1]
    Hmkn=mkn(freq)[9]
    ent_comp=[Hsgt,Hfull_sgt,Hsb,Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull_wb,Hpk,Hl,Hj,
              Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(x) for x in ent_comp]+[r(sd_b),r(Var),r(S2),r(1-S2),r(BP)]
                 +[r(x) for x in rich_all])
    ent_bits=[x/LN2 for x in ent_comp]; sd_bits=sd_b/LN2
    pairs_vs=([r(x-L) for x in ent_bits]+[r(div(x,L)) for x in ent_bits]
              +[r(x-Hbits) for x in ent_bits]+[r(div(x,Hbits)) for x in ent_bits]
              +[r(div(x-L,sd_bits)) for x in ent_bits]
              +[r(div(x-Hbits,sd_bits)) for x in ent_bits]
              +[r(x-math.exp(H)) for x in rich_all]+[r(div(x,math.exp(H))) for x in rich_all]
              +[r(x-2.0**L) for x in rich_all]+[r(div(x,2.0**L)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        coded=sum(freq[x]*lengths[x] for x in vs)
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=coded
        ls=[lengths[x] for x in vs]
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(mean(ls)),min(ls) if ls else 0,max(ls) if ls else 0,
                         r(div(coded,total_bits)),r(div(cum[3],total_bits))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    coded_gt=sum(freq[x]*lengths[x] for x in gt_ids)
    ls_gt=[lengths[x] for x in gt_ids]
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(mean(ls_gt)),min(ls_gt) if ls_gt else 0,
                     max(ls_gt) if ls_gt else 0,
                     r(div(coded_gt,total_bits)),
                     r(div(cum[3]+coded_gt,total_bits))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        Ll,Hbl,mxl,_,_=prof_of({x:float(fx) for x,fx in loo_fr.items()})
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        Lt,Hbt,mxt,_,_=prof_of({x:float(fx) for x,fx in lot_fr.items()})
        per_id.append([v,f,r(p),lengths[v],canon[v],r(term),r(div(term,H)),
                       r(Ll),r(Ll-L),r(div(Ll,L)),r(Hbl),r(Hbl-Hbits),
                       r(div(Hbl,Hbits)),r(Ll-Hbl),r((Ll-Hbl)-(L-Hbits)),mxl,
                       r(Lt),r(Lt-L),r(div(Lt,L)),r(Hbt),r(Hbt-Hbits),
                       r(div(Hbt,Hbits)),r(Lt-Hbt),r((Lt-Hbt)-(L-Hbits)),mxt])
    agg=[len(per_id),agg4([p[17] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[17]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[17]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[17]<0),
           sorted(p[0] for p in per_id if 0<=p[17]<0.001),
           sorted(p[0] for p in per_id if 0.001<=p[17]<0.01),
           sorted(p[0] for p in per_id if p[17]>=0.01)]
    top_elig=[[p[0],p[1],p[3],p[17],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[17],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentHuffman(unittest.TestCase):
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

    def test_indices(self):
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 40.875280085633, 0.913822819777, 0.086177180223, 0.349917529105, 5.383084577114, 1082, 0.029927865946, 0.005559612805, 0.994440387195, 1.005590694904, 1.0, 0.0, 8, ['__name__', 'abs', 'arctan2', 'asarray'], 3, ['np'], 6.293103448276, 6.0, 1.01724137931, 5.383084577114, 1.768669092349, 1.329913189779, 1082, 57, [2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 7.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 10.0, 10.0, 11.0, 12.0, 12.0, 12.0, 13.0, 15.0, 16.0, 16.0, 16.0, 17.0, 20.0, 23.0, 24.0, 28.0, 31.0, 32.0, 37.0, 47.0, 54.0, 63.0, 84.0, 117.0, 201.0], [[3, 1, 0.01724137931, 0.129353233831, 0.071298342471, 0.01724137931, 0.129353233831, 0.071298342471], [4, 2, 0.034482758621, 0.119402985075, 0.089678389174, 0.051724137931, 0.248756218905, 0.160976731644], [5, 8, 0.137931034483, 0.228855721393, 0.218161986714, 0.189655172414, 0.477611940299, 0.379138718358], [6, 19, 0.327586206897, 0.303482587065, 0.337728694963, 0.51724137931, 0.781094527363, 0.716867413322], [7, 24, 0.413793103448, 0.199004975124, 0.254689605581, 0.931034482759, 0.980099502488, 0.971557018902], [8, 4, 0.068965517241, 0.019900497512, 0.028442981098, 1.0, 1.0, 1.0]], [['np', 26, 3, '000'], ['p', 15, 4, '0011'], ['array', 9, 4, '0010'], ['phi', 8, 5, '01100'], ['u', 7, 5, '01111'], ['qs', 6, 5, '01101'], ['ValueError', 5, 5, '01000'], ['du', 5, 5, '01001'], ['dz', 5, 5, '01010'], ['h2', 5, 5, '01011']], [['__name__', 1, 8, '11111100'], ['abs', 1, 8, '11111101'], ['arctan2', 1, 8, '11111110'], ['asarray', 1, 8, '11111111'], ['deg2rad', 1, 7, '1101100'], ['enumerate', 1, 7, '1101101'], ['float', 1, 7, '1101110'], ['key', 1, 7, '1110010'], ['linalg', 1, 7, '1110011'], ['norm', 1, 7, '1110101']], [['np', 26, 3, '100'], ['p', 15, 4, '1011'], ['array', 9, 4, '0001'], ['phi', 8, 5, '11001'], ['u', 7, 5, '10101'], ['qs', 6, 5, '01001'], ['ValueError', 5, 5, '00100'], ['du', 5, 5, '00101'], ['dz', 5, 5, '00110'], ['h2', 5, 5, '00111']], [['__name__', 1, 8, '11111100'], ['abs', 1, 8, '11111101'], ['arctan2', 1, 8, '11111110'], ['asarray', 1, 8, '11111111'], ['deg2rad', 1, 7, '0000000'], ['enumerate', 1, 7, '0000001'], ['float', 1, 7, '0000010'], ['key', 1, 7, '0000011'], ['linalg', 1, 7, '0000100'], ['norm', 1, 7, '0000101']], 5.845771144279, 0.49261443311, 0.7265625, [30, 0.51724137931, 0.462686567164], [28, 0.48275862069, 0.537313432836], [0, 0.0, 0.0], 0.51724137931, 0.462686567164, 6, 6.0, 0.616915422886, 0.897180762852, 124.0, 526.0, 4.060443010546, 41.732069973642], [['laplace-f+1', 5.571428571429, 0.032796692733, 7, 1.0, 0.188343994314, 1.034988117243, 0], ['jeffreys-f+0.5', 5.491304347826, 0.028504817644, 7, 1.0, 0.108219770712, 1.020103672748, 0], ['perks-f+1/V', 5.387589621031, 0.029858869031, 8, 1.0, 0.004505043917, 1.000836888935, 0], ['wolpert-wolf-f+1/sqrtN', 5.401236964491, 0.029789166262, 8, 1.0, 0.018152387377, 1.003372116324, 0], ['jelinek-mercer-lambda0.1', 5.469943386516, 0.028692743358, 7, 1.0, 0.086858809401, 1.016135508955, 0], ['kneser-ney-D0.75', 5.383084577114, 0.029927865946, 8, 1.0, 0.0, 1.0, 0], ['witten-bell+unseen', 5.384976525822, 0.020672731844, 8, 1.0, 0.001891948707, 1.000351461821, 4], ['simple-good-turing-q', 5.228635058979, 0.025608131122, 8, 1.0, -0.154449518135, 0.971308361234, 0], ['hapax-merged', 5.164179104478, 0.025050005293, 7, 1.0, -0.218905472637, 0.959334565619, 0], ['hapax-removed', 5.153439153439, 0.034989803198, 7, 1.0, -0.229645423675, 0.957339436083, 0], ['cap-2', 5.884615384615, 0.06879105109, 6, 1.0, 0.501530807501, 1.09316792265, 0], ['cap-5', 5.70625, 0.028255391058, 7, 1.0, 0.323165422886, 1.060033502773, 0], ['cap-10', 5.6, 0.038706132971, 7, 1.0, 0.216915422886, 1.040295748614, 0], ['floor-2', 5.478873239437, 0.025275783446, 7, 1.0, 0.095788662322, 1.017794381818, 0], ['shannon-fano', 5.398009950249, 0.04485323908, 8, 1.0, 0.014925373134, 1.002772643253, 3], ['N-half-weights', 5.383084577114, 0.029927865946, 8, 1.0, 0.0, 1.0, 0], ['N-double-weights', 5.383084577114, 0.029927865946, 8, 1.0, 0.0, 1.0, 0], ['V=V1-evenness-only', 1.493225301545, 0.579402481768, 0, 0.0, 0.579402481768, 1.634042474349, 0], ['V=V-V1-evenness-only', 0.96914939196, 0.055326572183, 0, 0.0, 0.055326572183, 1.060544091246, 0]], [['V1+1-add-hapax', 5.40099009901, 0.017905521895, 1.00332625684, 5.371692220464, 0.018535509296, 1.003462538143, 0.029297878546, -0.0006299874, 8], ['max(V1-1,0)-remove-hapax', 5.365, -0.018084577114, 0.996640480591, 5.334471734864, -0.018684976304, 0.996509540573, 0.030528265136, 0.00060039919, 8]], [3.449034989859, 3.76565020825, 3.498160035448, 3.815068081804, 3.771587542025, 3.710525481442, 3.807252747118, 3.556202162242, 3.858246791296, 3.583437591948, 3.734540874842, 3.670093946326, 3.594589280405, 3.86219392538, 3.852316526218, 3.840854756731, 3.904061602034, 3.843640752996, 3.930553880262, 3.898681830966, 3.27293342046, 0.069219779801, 0.004791377916, 0.037895101606, 0.962104898394, 0.129353233831, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 10.748014867744, 4.09100457198, 0.28855721393], [-0.407178901392, 0.049600304051, -0.336306441738, 0.120895225158, 0.058166066043, -0.029927865946, 0.109620080563, -0.252569353249, 0.183188935214, -0.213276933876, 0.004719023017, -0.088258241153, -0.197188448241, 0.188883445982, 0.174633371195, 0.158097533197, 0.249285735465, 0.162116876192, 0.287506013887, 0.241524366424, -0.661239762256, 0.924359557135, 1.009214104542, 0.937525328291, 1.022458355136, 1.010805341289, 0.994440387195, 1.020363804245, 0.953080924212, 1.034030476874, 0.960380162931, 1.000876639211, 0.983604522669, 0.963368874218, 1.035088329614, 1.032441134575, 1.029369319938, 1.046309087642, 1.030115981622, 1.053409157848, 1.044867280639, 0.877163408305, -0.377251035446, 0.079528169997, -0.306378575792, 0.150823091104, 0.088093931989, 0.0, 0.139547946509, -0.222641487303, 0.21311680116, -0.18334906793, 0.034646888963, -0.058330375206, -0.167260582295, 0.218811311928, 0.204561237141, 0.188025399143, 0.279213601411, 0.192044742138, 0.317433879833, 0.27145223237, -0.63131189631, 0.929527369401, 1.014856312693, 0.942766746366, 1.028174607851, 1.01645644556, 1.0, 1.026068346966, 0.958409308878, 1.039811425792, 0.965749355413, 1.006472235138, 0.989103555462, 0.968754775674, 1.040875192664, 1.038213197965, 1.035124209749, 1.052158682526, 1.035875045791, 1.059298447058, 1.05070881482, 0.882067361302, -4.077373668239, 0.496683332517, -3.367677021848, 1.210610387689, 0.582458435979, -0.299689134526, 1.097704297716, -2.529157642554, 1.834401876424, -2.135694534408, 0.047254953841, -0.883792915719, -1.974589016745, 1.891425087056, 1.748728892559, 1.583143715615, 2.496276428315, 1.623392272788, 2.879003422015, 2.418556286995, -6.621466843681, -3.777684533713, 0.796372467043, -3.067987887322, 1.510299522215, 0.882147570505, 0.0, 1.397393432242, -2.229468508028, 2.134091010949, -1.836005399882, 0.346944088367, -0.584103781193, -1.674899882219, 2.191114221582, 2.048418027085, 1.882832850141, 2.79596556284, 1.923081407314, 3.178692556541, 2.718245421521, -6.321777709156, 21.624719914367, 21.007072855544, 29.06501842183, 25.184023396954, 24.507603356081, 20.807259596907, 21.455690896257, 71.59280502075, 34.089093812075, 29.124719914367, 29.124719914367, -30.127265217888, -36.784275513653, -40.586722871702, 1.529041510396, 1.513930982529, 1.711065914678, 1.616118674764, 1.599570285628, 1.50904261826, 1.524906272234, 2.751493931559, 1.833978231847, 1.712526491644, 1.712526491644, 0.262946574194, 0.100085052956, 0.007059455332, 20.767930026358, 20.150282967535, 28.208228533821, 24.327233508945, 23.650813468072, 19.950469708898, 20.598901008248, 70.736015132741, 33.232303924066, 28.267930026358, 28.267930026358, -30.984055105897, -37.641065401662, -41.443512759711, 1.497649170997, 1.482848873307, 1.675936481263, 1.582938577557, 1.566729938942, 1.478060870728, 1.493598832295, 2.695003750771, 1.796325318755, 1.677367071516, 1.677367071516, 0.257548088905, 0.098030233692, 0.006914519556], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 7.333333333333, 7, 8, 0.081330868762, 0.081330868762], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 7.0, 7, 7, 0.207024029575, 0.288354898336], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 6.0, 6, 6, 0.249537892791, 0.537892791128], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 6.0, 6, 6, 0.088724584104, 0.626617375231], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 5.0, 5, 5, 0.115526802218, 0.742144177449], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 5.0, 5, 5, 0.027726432532, 0.769870609982], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 5.0, 5, 5, 0.032347504621, 0.802218114603], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 5.0, 5, 5, 0.03696857671, 0.839186691312], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 4.0, 4, 4, 0.033271719039, 0.872458410351], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0, 0, 0.0, 0.872458410351], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 3.5, 3, 4, 0.127541589649, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 6, '100000', 0.077950458646, 0.021007929749, 5.38, -0.003084577114, 0.999426987061, 5.350697297353, -0.002459413815, 0.999540567566, 0.029302702647, -0.000625163299, 8, 5.350253807107, -0.032830770008, 0.993901123132, 5.31810821041, -0.035048500758, 0.993452741504, 0.032145596697, 0.00221773075, 7], ['L1', 4, 0.019900497512, 6, '100001', 0.077950458646, 0.021007929749, 5.38, -0.003084577114, 0.999426987061, 5.350697297353, -0.002459413815, 0.999540567566, 0.029302702647, -0.000625163299, 8, 5.350253807107, -0.032830770008, 0.993901123132, 5.31810821041, -0.035048500758, 0.993452741504, 0.032145596697, 0.00221773075, 7], ['L2', 3, 0.014925373134, 6, '100010', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['PHIS', 3, 0.014925373134, 6, '100011', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['Rp', 3, 0.014925373134, 6, '100100', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['S', 3, 0.014925373134, 6, '100101', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['ValueError', 5, 0.024875621891, 5, '01000', 0.091887238697, 0.024763942239, 5.385, 0.001915422886, 1.000355822551, 5.352519937236, -0.000636773932, 0.999881047022, 0.032480062764, 0.002552196818, 7, 5.352040816327, -0.031043760788, 0.994233090648, 5.31742795377, -0.035728757398, 0.99332566571, 0.034612862557, 0.004684996611, 7], ['a', 3, 0.014925373134, 6, '100110', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['array', 9, 0.044776119403, 4, '0010', 0.139078223764, 0.037482082918, 5.39, 0.006915422886, 1.001284658041, 5.357118359929, 0.003961648761, 1.000740058432, 0.032881640071, 0.002953774125, 7, 5.364583333333, -0.018501243781, 0.996563077634, 5.327943927965, -0.025212783203, 0.995290109264, 0.036639405368, 0.006711539422, 7], ['b', 3, 0.014925373134, 6, '100111', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['base', 3, 0.014925373134, 6, '101000', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['c', 3, 0.014925373134, 6, '101001', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['cos', 3, 0.014925373134, 6, '101010', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['d', 4, 0.019900497512, 6, '101011', 0.077950458646, 0.021007929749, 5.38, -0.003084577114, 0.999426987061, 5.350697297353, -0.002459413815, 0.999540567566, 0.029302702647, -0.000625163299, 8, 5.350253807107, -0.032830770008, 0.993901123132, 5.31810821041, -0.035048500758, 0.993452741504, 0.032145596697, 0.00221773075, 7], ['dt', 3, 0.014925373134, 6, '101100', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['du', 5, 0.024875621891, 5, '01001', 0.091887238697, 0.024763942239, 5.385, 0.001915422886, 1.000355822551, 5.352519937236, -0.000636773932, 0.999881047022, 0.032480062764, 0.002552196818, 7, 5.352040816327, -0.031043760788, 0.994233090648, 5.31742795377, -0.035728757398, 0.99332566571, 0.034612862557, 0.004684996611, 7], ['dz', 5, 0.024875621891, 5, '01010', 0.091887238697, 0.024763942239, 5.385, 0.001915422886, 1.000355822551, 5.352519937236, -0.000636773932, 0.999881047022, 0.032480062764, 0.002552196818, 7, 5.352040816327, -0.031043760788, 0.994233090648, 5.31742795377, -0.035728757398, 0.99332566571, 0.034612862557, 0.004684996611, 7], ['e', 4, 0.019900497512, 6, '101101', 0.077950458646, 0.021007929749, 5.38, -0.003084577114, 0.999426987061, 5.350697297353, -0.002459413815, 0.999540567566, 0.029302702647, -0.000625163299, 8, 5.350253807107, -0.032830770008, 0.993901123132, 5.31810821041, -0.035048500758, 0.993452741504, 0.032145596697, 0.00221773075, 7], ['elbows', 3, 0.014925373134, 6, '101110', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['h2', 5, 0.024875621891, 5, '01011', 0.091887238697, 0.024763942239, 5.385, 0.001915422886, 1.000355822551, 5.352519937236, -0.000636773932, 0.999881047022, 0.032480062764, 0.002552196818, 7, 5.352040816327, -0.031043760788, 0.994233090648, 5.31742795377, -0.035728757398, 0.99332566571, 0.034612862557, 0.004684996611, 7], ['i', 3, 0.014925373134, 6, '101111', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['max', 3, 0.014925373134, 6, '110000', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['np', 26, 0.129353233831, 3, '000', 0.264554316522, 0.071298342471, 5.395, 0.011915422886, 1.00221349353, 5.365046874501, 0.011890163332, 1.00222114987, 0.029953125499, 2.5259553e-05, 8, 5.554285714286, 0.171201137171, 1.031803538421, 5.510265635772, 0.157108924604, 1.029348837159, 0.044020078513, 0.014092212567, 7], ['p', 15, 0.074626865672, 4, '0011', 0.1936757244, 0.052196306256, 5.39, 0.006915422886, 1.001284658041, 5.360973684991, 0.007816973822, 1.001460254994, 0.029026315009, -0.000901550937, 8, 5.408602150538, 0.025517573423, 1.004740325562, 5.371021542033, 0.017864830864, 1.003337251612, 0.037580608505, 0.007652742559, 7], ['perp', 3, 0.014925373134, 6, '110001', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['phi', 8, 0.039800995025, 5, '01100', 0.128312969806, 0.034580808149, 5.385, 0.001915422886, 1.000355822551, 5.356214312592, 0.003057601424, 1.000571177268, 0.028785687408, -0.001142178538, 8, 5.357512953368, -0.025571623747, 0.995249633666, 5.323664856013, -0.029491855155, 0.994490754382, 0.033848097354, 0.003920231408, 7], ['qs', 6, 0.029850746269, 5, '01101', 0.104822251905, 0.028249974951, 5.385, 0.001915422886, 1.000355822551, 5.353972407513, 0.000815696345, 1.000152376698, 0.031027592487, 0.00109972654, 8, 5.353846153846, -0.029238423268, 0.99456846296, 5.31826818053, -0.034888530638, 0.993482624829, 0.035577973316, 0.00565010737, 7], ['r2', 5, 0.024875621891, 5, '01110', 0.091887238697, 0.024763942239, 5.385, 0.001915422886, 1.000355822551, 5.352519937236, -0.000636773932, 0.999881047022, 0.032480062764, 0.002552196818, 7, 5.352040816327, -0.031043760788, 0.994233090648, 5.31742795377, -0.035728757398, 0.99332566571, 0.034612862557, 0.004684996611, 7], ['sin', 3, 0.014925373134, 6, '110010', 0.06275660626, 0.016913131731, 5.38, -0.003084577114, 0.999426987061, 5.348246172375, -0.004910538793, 0.999082683535, 0.031753827625, 0.001825961679, 8, 5.353535353535, -0.029549223579, 0.994510726489, 5.320659632807, -0.032497078361, 0.993929361662, 0.032875720728, 0.002947854782, 7], ['u', 7, 0.034825870647, 5, '01111', 0.116924195587, 0.031511492421, 5.385, 0.001915422886, 1.000355822551, 5.355180282114, 0.002023570946, 1.000378014517, 0.029819717886, -0.000108148061, 8, 5.355670103093, -0.027414474022, 0.994907292719, 5.320400437405, -0.032756273763, 0.993880942492, 0.035269665688, 0.005341799742, 7]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.021126243063, -0.029549223579, -0.032830770008, 0.171201137171], [-0.000584577114, -0.003084577114, -0.003084577114, 0.011915422886]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [28, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 3, 0.171201137171, 0.011915422886], ['p', 15, 4, 0.025517573423, 0.006915422886], ['array', 9, 4, -0.018501243781, 0.006915422886], ['phi', 8, 5, -0.025571623747, 0.001915422886], ['u', 7, 5, -0.027414474022, 0.001915422886], ['qs', 6, 5, -0.029238423268, 0.001915422886], ['ValueError', 5, 5, -0.031043760788, 0.001915422886], ['du', 5, 5, -0.031043760788, 0.001915422886], ['dz', 5, 5, -0.031043760788, 0.001915422886], ['h2', 5, 5, -0.031043760788, 0.001915422886]])
        self.assertEqual(self.bot_elig, [['L2', 3, 6, -0.029549223579, -0.003084577114], ['PHIS', 3, 6, -0.029549223579, -0.003084577114], ['Rp', 3, 6, -0.029549223579, -0.003084577114], ['S', 3, 6, -0.029549223579, -0.003084577114], ['a', 3, 6, -0.029549223579, -0.003084577114], ['b', 3, 6, -0.029549223579, -0.003084577114], ['base', 3, 6, -0.029549223579, -0.003084577114], ['c', 3, 6, -0.029549223579, -0.003084577114], ['cos', 3, 6, -0.029549223579, -0.003084577114], ['dt', 3, 6, -0.029549223579, -0.003084577114]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-huffman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

