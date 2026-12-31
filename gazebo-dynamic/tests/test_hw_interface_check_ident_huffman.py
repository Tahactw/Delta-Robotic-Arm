"""Identifier-huffman parity for hw_interface_check.py (Issue #6409, static, no sim).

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


class TestHwInterfaceCheckIdentHuffman(unittest.TestCase):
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

    def test_indices(self):
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 5.495, 1099, 0.047986839539, 0.008732818842, 0.991267181158, 1.008809752818, 1.0, 0.0, 7, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__name__', 'bad', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'isfinite', 'k', 'len', 'list', 'loads', 'math', 'range', 'sorted', 'stderr'], 4, ['append', 'errors', 'get'], 6.169491525424, 6.0, 0.846779389613, 5.495, 0.969975, 0.984873088271, 1099, 58, [2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 6.0, 6.0, 6.0, 6.0, 7.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 9.0, 12.0, 12.0, 12.0, 13.0, 14.0, 16.0, 16.0, 16.0, 16.0, 16.0, 17.0, 21.0, 24.0, 27.0, 31.0, 32.0, 32.0, 33.0, 45.0, 58.0, 64.0, 78.0, 122.0, 200.0], [[4, 3, 0.050847457627, 0.2, 0.141932430755, 0.050847457627, 0.2, 0.141932430755], [5, 8, 0.135593220339, 0.265, 0.238371412012, 0.186440677966, 0.465, 0.380303842768], [6, 24, 0.406779661017, 0.375, 0.409853265965, 0.593220338983, 0.84, 0.790157108732], [7, 24, 0.406779661017, 0.16, 0.209842891268, 1.0, 1.0, 1.0]], [['get', 16, 4, '0010'], ['errors', 15, 4, '0001'], ['append', 9, 4, '0000'], ['key', 8, 5, '01000'], ['path', 8, 5, '01011'], ['limits', 7, 5, '01001'], ['v', 7, 5, '01100'], ['contract', 6, 5, '00111'], ['parent', 6, 5, '01010'], ['want', 6, 5, '01101']], [['__name__', 1, 7, '1101011'], ['count', 1, 7, '1101101'], ['dict', 1, 7, '1101110'], ['dumps', 1, 7, '1101111'], ['ensure_ascii', 1, 7, '1110001'], ['enumerate', 1, 7, '1110010'], ['exit', 1, 7, '1110100'], ['file', 1, 7, '1110101'], ['float', 1, 7, '1110110'], ['isfinite', 1, 7, '1110111']], [['get', 16, 4, '1011'], ['errors', 15, 4, '1010'], ['append', 9, 4, '0011'], ['key', 8, 5, '11000'], ['path', 8, 5, '11001'], ['limits', 7, 5, '10001'], ['v', 7, 5, '10010'], ['contract', 6, 5, '01010'], ['parent', 6, 5, '01011'], ['want', 6, 5, '01100']], [['__name__', 1, 7, '0001100'], ['count', 1, 7, '0001101'], ['dict', 1, 7, '0001110'], ['dumps', 1, 7, '0001111'], ['ensure_ascii', 1, 7, '0010000'], ['enumerate', 1, 7, '0010001'], ['exit', 1, 7, '0010010'], ['file', 1, 7, '0010011'], ['float', 1, 7, '0010100'], ['isfinite', 1, 7, '0010101']], 5.93, 0.482986839539, 0.7265625, [36, 0.610169491525, 0.435], [23, 0.389830508475, 0.565], [0, 0.0, 0.0], 0.610169491525, 0.435, 6, 6.0, 0.505, 0.915833333333, 101.0, 501.0, 4.077537443906, 45.098264164545], [['laplace-f+1', 5.640926640927, 0.022899113641, 7, 1.0, 0.145926640927, 1.026556258585, 0], ['jeffreys-f+0.5', 5.579520697168, 0.030302200122, 7, 1.0, 0.084520697168, 1.01538138256, 0], ['perks-f+1/V', 5.498355679231, 0.047089950985, 7, 1.0, 0.003355679231, 1.000610678659, 0], ['wolpert-wolf-f+1/sqrtN', 5.508782166019, 0.044462593089, 7, 1.0, 0.013782166019, 1.002508128484, 0], ['jelinek-mercer-lambda0.1', 5.56186440678, 0.034011103675, 7, 1.0, 0.06686440678, 1.012168226893, 0], ['kneser-ney-D0.75', 5.495, 0.047986839539, 7, 1.0, 0.0, 1.0, 0], ['witten-bell+unseen', 5.458333333333, 0.033856043498, 8, 1.0, -0.036666666667, 0.993327267213, 4], ['simple-good-turing-q', 5.384671781024, 0.038134439164, 8, 1.0, -0.110328218976, 0.97992207116, 0], ['hapax-merged', 5.175, 0.047986839539, 6, 1.0, -0.32, 0.941765241128, 0], ['hapax-removed', 5.190217391304, 0.054528293197, 6, 1.0, -0.304782608696, 0.944534557107, 0], ['cap-2', 5.901960784314, 0.072672697244, 6, 1.0, 0.406960784314, 1.074060197327, 0], ['cap-5', 5.70987654321, 0.039779828833, 7, 1.0, 0.21487654321, 1.039104011503, 0], ['cap-10', 5.582010582011, 0.047301537823, 7, 1.0, 0.087010582011, 1.015834500821, 0], ['floor-2', 5.606481481481, 0.033856043498, 7, 1.0, 0.111481481481, 1.020287803727, 0], ['shannon-fano', 5.495, 0.047986839539, 8, 1.0, 0.0, 1.0, 4], ['N-half-weights', 5.495, 0.047986839539, 7, 1.0, 0.0, 1.0, 0], ['N-double-weights', 5.495, 0.047986839539, 7, 1.0, 0.0, 1.0, 0], ['V=V1-evenness-only', 1.361753290115, 0.435806719032, 0, 0.0, 0.435806719032, 1.47066076234, 0], ['V=V-V1-evenness-only', 1.003823699487, 0.077877128404, 0, 0.0, 0.077877128404, 1.084105423397, 0]], [['V1+1-add-hapax', 5.512437810945, 0.017437810945, 1.003173395986, 5.465138229175, 0.018125068714, 1.003327524311, 0.04729958177, -0.000687257769, 7], ['max(V1-1,0)-remove-hapax', 5.477386934673, -0.017613065327, 0.996794710587, 5.428742179022, -0.018270981439, 0.996645688031, 0.048644755651, 0.000657916112, 7]], [3.486173381751, 3.910038771075, 3.629863264148, 3.892814642539, 3.831615931596, 3.775581814646, 3.8438460446, 3.56716931091, 3.965338081849, 3.645875225906, 3.787861472106, 3.727939828027, 3.656612713132, 3.92173552994, 3.920581814646, 3.908198067953, 3.945541128899, 3.949283212542, 3.978791107857, 3.975042579591, 3.491669284826, 0.061209854367, 0.003746646272, 0.03045, 0.96955, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [-0.465514950468, 0.145993544714, -0.258214269709, 0.121144379892, 0.032853303105, -0.047986839539, 0.050497626485, -0.348662525139, 0.225773586132, -0.235113891886, -0.030271038618, -0.116719697373, -0.219622972313, 0.162868400722, 0.16120394139, 0.143337971448, 0.197212620285, 0.202611305801, 0.245182200038, 0.239774216899, -0.457586038357, 0.915283903463, 1.026568433979, 0.953009232082, 1.022046292974, 1.005978763076, 0.991267181158, 1.009189740944, 0.936549131003, 1.041087094837, 0.957213122496, 0.994491166767, 0.978758926775, 0.96003221614, 1.029639381387, 1.02933647705, 1.026085163139, 1.03588946684, 1.036871939181, 1.044619144684, 1.043634980327, 0.916726835604, -0.417528110929, 0.193980384253, -0.210227430169, 0.169131219431, 0.080840142644, 0.0, 0.098484466024, -0.3006756856, 0.273760425671, -0.187127052347, 0.017715800921, -0.068732857834, -0.171636132773, 0.210855240261, 0.209190780929, 0.191324810987, 0.245199459825, 0.25059814534, 0.293169039578, 0.287761056438, -0.409599198818, 0.923347328411, 1.035612248133, 0.96140500785, 1.031050268183, 1.014841187319, 1.0, 1.018080453108, 0.944799897349, 1.050258814805, 0.965645933499, 1.003252388125, 0.987381550988, 0.968489862661, 1.038710249829, 1.038404676979, 1.035124719796, 1.045015396989, 1.046006524669, 1.053821981137, 1.052829146536, 0.924802972427, -5.271542936344, 1.653247094672, -2.924047032597, 1.371852395832, 0.372034448612, -0.543408293883, 0.571840723765, -3.948293110067, 2.556685133292, -2.662455791723, -0.342792599125, -1.321746800189, -2.487034900147, 1.844339835954, 1.825491313842, 1.623175088438, 2.233257587921, 2.294392901543, 2.776470430069, 2.715229829118, -5.181755056081, -4.728134642461, 2.196655388555, -2.380638738714, 1.915260689715, 0.915442742494, 0.0, 1.115249017648, -3.404884816184, 3.100093427175, -2.11904749784, 0.200615694757, -0.778338506306, -1.943626606264, 2.387748129837, 2.368899607725, 2.166583382321, 2.776665881804, 2.837801195426, 3.319878723952, 3.258638123001, -4.638346762198, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069, 23.044592978313, 21.901735835455, 29.821735835455, 31.871384076661, 22.260467657704, 19.032170618064, 26.310764311745, 64.185186539681, 30.168190984547, 14.901735835455, 14.901735835455, -34.151392547115, -40.926334155544, -44.803264164545, 1.510986252026, 1.485644763522, 1.661261278852, 1.706709774025, 1.493599212078, 1.422015591301, 1.583409689911, 2.423229645946, 1.668943506883, 1.330428146438, 1.330428146438, 0.242733768588, 0.092507551816, 0.00654127172], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 7.0, 7, 7, 0.101910828025, 0.101910828025], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 6.571428571429, 6, 7, 0.167424931756, 0.269335759782], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 6.0, 6, 6, 0.147406733394, 0.416742493176], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 6.0, 6, 6, 0.196542311192, 0.613284804368], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 5.0, 5, 5, 0.022747952684, 0.636032757052], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 5.0, 5, 5, 0.081892629663, 0.717925386715], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 5.0, 5, 5, 0.063694267516, 0.781619654231], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 5.0, 5, 5, 0.07279344859, 0.854413102821], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 4.0, 4, 4, 0.032757051865, 0.887170154686], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0, 0, 0.0, 0.887170154686], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 4.0, 4, 4, 0.112829845314, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 6, '011100', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['__file__', 3, 0.015, 6, '011101', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['append', 9, 0.045, 4, '0000', 0.139549175515, 0.036960972471, 5.502512562814, 0.007512562814, 1.001367163387, 5.451502606223, 0.004489445762, 1.000824203216, 0.051009956591, 0.003023117052, 7, 5.48167539267, -0.01332460733, 0.997575139703, 5.426437828822, -0.020575331639, 0.996222639632, 0.055237563848, 0.007250724309, 7], ['args', 4, 0.02, 6, '011110', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['argv', 4, 0.02, 6, '011111', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['check', 5, 0.025, 5, '00110', 0.092221986353, 0.024425900664, 5.497487437186, 0.002487437186, 1.000452672827, 5.446881075878, -0.000132084582, 0.999975751007, 0.050606361307, 0.002619521768, 7, 5.466666666667, -0.028333333333, 0.994843797392, 5.413694593809, -0.033318566651, 0.993883149229, 0.052972072857, 0.004985233318, 7], ['cols', 3, 0.015, 6, '100000', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['contract', 6, 0.03, 5, '00111', 0.10519673692, 0.027862391039, 5.497487437186, 0.002487437186, 1.000452672827, 5.448340845001, 0.001327684541, 1.000243745426, 0.049146592185, 0.001159752645, 7, 5.469072164948, -0.025927835052, 0.99528155868, 5.415073507865, -0.031939652596, 0.99413629972, 0.053998657083, 0.006011817544, 7], ['errors', 15, 0.075, 4, '0001', 0.194270037408, 0.051454331265, 5.502512562814, 0.007512562814, 1.001367163387, 5.455377304777, 0.008364144317, 1.001535546926, 0.047135258037, -0.000851581503, 7, 5.52972972973, 0.03472972973, 1.006320241989, 5.473190936578, 0.026177776117, 1.004805895515, 0.056538793152, 0.008551953613, 7], ['freeze', 3, 0.015, 6, '100001', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['get', 16, 0.08, 4, '0010', 0.202058291545, 0.053517127019, 5.502512562814, 0.007512562814, 1.001367163387, 5.455860978348, 0.008847817887, 1.001624343035, 0.046651584466, -0.001335255073, 7, 5.538043478261, 0.043043478261, 1.007833208055, 5.483515185064, 0.036502024603, 1.006701291796, 0.054528293197, 0.006541453658, 7], ['good', 4, 0.02, 6, '100010', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['i', 4, 0.02, 6, '100011', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['isinstance', 3, 0.015, 6, '100100', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['items', 3, 0.015, 6, '100101', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['json', 3, 0.015, 6, '100110', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['key', 8, 0.04, 5, '01000', 0.128755032995, 0.034102037597, 5.497487437186, 0.002487437186, 1.000452672827, 5.450594015935, 0.003580855474, 1.000657397985, 0.046893421251, -0.001093418288, 7, 5.473958333333, -0.021041666667, 0.996170761298, 5.421584345186, -0.025428815275, 0.995331603849, 0.052373988148, 0.004387148608, 7], ['limits', 7, 0.035, 5, '01001', 0.117334252612, 0.031077131518, 5.497487437186, 0.002487437186, 1.000452672827, 5.449554789324, 0.002541628863, 1.000466609642, 0.047932647862, -5.4191677e-05, 7, 5.471502590674, -0.023497409326, 0.995723856356, 5.417756926344, -0.029256234117, 0.994628940071, 0.05374566433, 0.005758824791, 7], ['missing', 3, 0.015, 6, '101000', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['parent', 6, 0.03, 5, '01010', 0.10519673692, 0.027862391039, 5.497487437186, 0.002487437186, 1.000452672827, 5.448340845001, 0.001327684541, 1.000243745426, 0.049146592185, 0.001159752645, 7, 5.469072164948, -0.025927835052, 0.99528155868, 5.415073507865, -0.031939652596, 0.99413629972, 0.053998657083, 0.006011817544, 7], ['path', 8, 0.04, 5, '01011', 0.128755032995, 0.034102037597, 5.497487437186, 0.002487437186, 1.000452672827, 5.450594015935, 0.003580855474, 1.000657397985, 0.046893421251, -0.001093418288, 7, 5.473958333333, -0.021041666667, 0.996170761298, 5.421584345186, -0.025428815275, 0.995331603849, 0.052373988148, 0.004387148608, 7], ['print', 4, 0.02, 6, '101010', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['resolve', 3, 0.015, 6, '101100', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['suction', 4, 0.02, 6, '101111', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['sys', 3, 0.015, 6, '110000', 0.062995576168, 0.016684998302, 5.492462311558, -0.002537688442, 0.999538182267, 5.442585834812, -0.004427325649, 0.99918720122, 0.049876476746, 0.001889637207, 7, 5.467005076142, -0.027994923858, 0.994905382373, 5.41589081255, -0.031122347911, 0.994286346114, 0.051114263593, 0.003127424053, 7], ['v', 7, 0.035, 5, '01100', 0.117334252612, 0.031077131518, 5.497487437186, 0.002487437186, 1.000452672827, 5.449554789324, 0.002541628863, 1.000466609642, 0.047932647862, -5.4191677e-05, 7, 5.471502590674, -0.023497409326, 0.995723856356, 5.417756926344, -0.029256234117, 0.994628940071, 0.05374566433, 0.005758824791, 7], ['walk', 4, 0.02, 6, '110010', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7], ['want', 6, 0.03, 5, '01101', 0.10519673692, 0.027862391039, 5.497487437186, 0.002487437186, 1.000452672827, 5.448340845001, 0.001327684541, 1.000243745426, 0.049146592185, 0.001159752645, 7, 5.469072164948, -0.025927835052, 0.99528155868, 5.415073507865, -0.031939652596, 0.99413629972, 0.053998657083, 0.006011817544, 7], ['x', 4, 0.02, 6, '110011', 0.078240460109, 0.020722755843, 5.492462311558, -0.002537688442, 0.999538182267, 5.445049277001, -0.00196388346, 0.999639456818, 0.047413034557, -0.000573804983, 7, 5.464285714286, -0.030714285714, 0.994410503055, 5.413849610121, -0.033163550339, 0.993911608186, 0.050436104164, 0.002449264625, 7]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.022728595723, -0.027994923858, -0.030714285714, 0.043043478261], [-0.000111765725, -0.002537688442, -0.002537688442, 0.007512562814]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], [], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [27, 0, 0, 0, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 4, 0.043043478261, 0.007512562814], ['errors', 15, 4, 0.03472972973, 0.007512562814], ['append', 9, 4, -0.01332460733, 0.007512562814], ['key', 8, 5, -0.021041666667, 0.002487437186], ['path', 8, 5, -0.021041666667, 0.002487437186], ['limits', 7, 5, -0.023497409326, 0.002487437186], ['v', 7, 5, -0.023497409326, 0.002487437186], ['contract', 6, 5, -0.025927835052, 0.002487437186], ['parent', 6, 5, -0.025927835052, 0.002487437186], ['want', 6, 5, -0.025927835052, 0.002487437186]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 6, -0.027994923858, -0.002537688442], ['cols', 3, 6, -0.027994923858, -0.002537688442], ['freeze', 3, 6, -0.027994923858, -0.002537688442], ['isinstance', 3, 6, -0.027994923858, -0.002537688442], ['items', 3, 6, -0.027994923858, -0.002537688442], ['json', 3, 6, -0.027994923858, -0.002537688442], ['missing', 3, 6, -0.027994923858, -0.002537688442], ['resolve', 3, 6, -0.027994923858, -0.002537688442], ['sys', 3, 6, -0.027994923858, -0.002537688442], ['Path', 4, 6, -0.030714285714, -0.002537688442]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-huffman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

