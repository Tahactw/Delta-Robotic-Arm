"""Identifier-huffman parity for log_triage.py (Issue #6411, static, no sim).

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


class TestLogTriageIdentHuffman(unittest.TestCase):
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

    def test_indices(self):
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 7.155221072437, 7606, 0.027776447521, 0.003881983134, 0.996118016866, 1.003897111655, 1.0, 0.0, 10, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'], 5, ['int', 'r', 'str', 'triage'], 8.260869565217, 8.0, 1.235374424413, 7.155221072437, 1.651353267214, 1.285049908452, 7606, 206, [2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 8.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 12.0, 12.0, 12.0, 12.0, 12.0, 12.0, 12.0, 12.0, 12.0, 12.0, 13.0, 14.0, 14.0, 14.0, 14.0, 14.0, 14.0, 14.0, 14.0, 15.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 16.0, 18.0, 18.0, 18.0, 19.0, 20.0, 20.0, 20.0, 20.0, 20.0, 21.0, 24.0, 24.0, 24.0, 24.0, 24.0, 24.0, 25.0, 26.0, 28.0, 28.0, 28.0, 28.0, 28.0, 28.0, 29.0, 31.0, 32.0, 32.0, 32.0, 32.0, 32.0, 32.0, 32.0, 34.0, 36.0, 38.0, 40.0, 40.0, 40.0, 43.0, 48.0, 48.0, 48.0, 49.0, 52.0, 56.0, 56.0, 56.0, 58.0, 62.0, 64.0, 64.0, 64.0, 66.0, 71.0, 78.0, 80.0, 91.0, 96.0, 101.0, 112.0, 114.0, 126.0, 128.0, 137.0, 158.0, 187.0, 213.0, 240.0, 265.0, 345.0, 453.0, 610.0, 1063.0], [[5, 4, 0.019323671498, 0.113828786453, 0.081875446111, 0.019323671498, 0.113828786453, 0.081875446111], [6, 13, 0.062801932367, 0.199435559737, 0.167730653, 0.082125603865, 0.31326434619, 0.249606099111], [7, 37, 0.178743961353, 0.287864534337, 0.281964827749, 0.260869565217, 0.601128880527, 0.531570926861], [8, 62, 0.299516908213, 0.251175917215, 0.278808823028, 0.56038647343, 0.852304797742, 0.810379749889], [9, 53, 0.256038647343, 0.111947318909, 0.139194524128, 0.816425120773, 0.964252116651, 0.949574274017], [10, 38, 0.183574879227, 0.035747883349, 0.050425725983, 1.0, 1.0, 1.0]], [['r', 35, 5, '00001'], ['triage', 31, 5, '00011'], ['int', 29, 5, '00000'], ['str', 26, 5, '00010'], ['thresholds', 24, 6, '010100'], ['anomalies', 22, 6, '001001'], ['float', 20, 6, '001111'], ['path', 19, 6, '010001'], ['DataError', 16, 6, '001000'], ['append', 15, 6, '001010']], [['ArgumentParser', 1, 10, '1111011010'], ['DictReader', 1, 10, '1111011011'], ['Error', 1, 10, '1111011100'], ['Exception', 1, 10, '1111011101'], ['JSONDecodeError', 1, 10, '1111011110'], ['TemporaryDirectory', 1, 10, '1111011111'], ['TypeError', 1, 10, '1111100000'], ['__doc__', 1, 10, '1111100001'], ['__file__', 1, 10, '1111100010'], ['__name__', 1, 10, '1111100011']], [['r', 35, 5, '10110'], ['triage', 31, 5, '01100'], ['int', 29, 5, '01010'], ['str', 26, 5, '00010'], ['thresholds', 24, 6, '111010'], ['anomalies', 22, 6, '111001'], ['float', 20, 6, '110010'], ['path', 19, 6, '110000'], ['DataError', 16, 6, '011011'], ['append', 15, 6, '010111']], [['ArgumentParser', 1, 10, '1010001100'], ['DictReader', 1, 10, '1010001101'], ['Error', 1, 10, '1010001110'], ['Exception', 1, 10, '1010001111'], ['JSONDecodeError', 1, 10, '1010010000'], ['TemporaryDirectory', 1, 10, '1010010001'], ['TypeError', 1, 10, '1010010010'], ['__doc__', 1, 10, '1010010011'], ['__file__', 1, 10, '1010010100'], ['__name__', 1, 10, '1010010101']], 7.748824082785, 0.621379457869, 0.6630859375, [150, 0.724637681159, 0.593603010348], [57, 0.275362318841, 0.406396989652], [0, 0.0, 0.0], 0.724637681159, 0.593603010348, 8, 8.0, 0.844778927563, 0.894402634055, 898.0, 898.0, 5.332718793265, 142.539807652199], [['laplace-f+1', 7.325196850394, 0.03222655269, 9, 1.0, 0.169975777957, 1.023755489346, 0], ['jeffreys-f+0.5', 7.251607372482, 0.029787143775, 10, 1.0, 0.096386300045, 1.013470764784, 0], ['perks-f+1/V', 7.156260215757, 0.0277568581, 10, 1.0, 0.00103914332, 1.000145228681, 0], ['wolpert-wolf-f+1/sqrtN', 7.16178556761, 0.027675266268, 10, 1.0, 0.006564495174, 1.000917441279, 0], ['jelinek-mercer-lambda0.1', 7.263494985026, 0.030439472109, 10, 1.0, 0.108273912589, 1.015132154757, 0], ['kneser-ney-D0.75', 7.155221072437, 0.027776447521, 10, 1.0, 0.0, 1.0, 0], ['witten-bell+unseen', 7.125340599455, 0.027345679944, 10, 1.0, -0.029880472981, 0.995823962296, 5], ['simple-good-turing-q', 7.149065535703, 0.027586241178, 10, 1.0, -0.006155536734, 0.99913971397, 0], ['hapax-merged', 6.96801505174, 0.028172727399, 9, 1.0, -0.187206020696, 0.973836444912, 0], ['hapax-removed', 6.994146341463, 0.027713342955, 9, 1.0, -0.161074730973, 0.977488503941, 0], ['cap-2', 7.739361702128, 0.083709020663, 8, 1.0, 0.584140629691, 1.081638376198, 0], ['cap-5', 7.543731778426, 0.030622639132, 9, 1.0, 0.388510705989, 1.054297512551, 0], ['cap-10', 7.397536394177, 0.041289669259, 10, 1.0, 0.24231532174, 1.033865525508, 0], ['floor-2', 7.237965485922, 0.027871342514, 9, 1.0, 0.082744413485, 1.011564200833, 0], ['shannon-fano', 7.1768579492, 0.049413324284, 11, 1.0, 0.021636876764, 1.003023928478, 5], ['N-half-weights', 7.155221072437, 0.027776447521, 10, 1.0, 0.0, 1.0, 0], ['N-double-weights', 7.155221072437, 0.027776447521, 10, 1.0, 0.0, 1.0, 0], ['V=V1-evenness-only', 1.358144640271, 0.431718864249, 0, 0.0, 0.431718864249, 1.466004806238, 0], ['V=V-V1-evenness-only', 0.96305374061, 0.036627964588, 0, 0.0, 0.036627964588, 1.039536858253, 0]], [['V1+1-add-hapax', 7.15977443609, 0.004553363654, 1.000636369388, 7.131551631195, 0.004107006279, 1.000576224228, 0.028222804895, 0.000446357375, 10], ['max(V1-1,0)-remove-hapax', 7.151600753296, -0.003620319141, 0.999494031127, 7.123331162121, -0.004113462795, 0.999422869905, 0.028269591175, 0.000493143654, 10]], [4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.23767929802, 0.121727271593, -0.08544089216, 0.118221091732, 0.07783444048, -0.027776447521, 0.06058051278, -0.224849683466, 0.123901227193, -0.157400634084, 0.025667176558, -0.054351639345, -0.151270710973, 0.118576172503, 0.112014323139, 0.10262015825, 0.143483667652, 0.148903855497, 0.152811299578, 0.150456686202, -0.53256969133, 0.966782396293, 1.017012370458, 0.988058944469, 1.016522353472, 1.010877992405, 0.996118016866, 1.008466616498, 0.968575438664, 1.017316198331, 0.978001988689, 1.003587195462, 0.992403918929, 0.978858695009, 1.016571978881, 1.015654907375, 1.014341996873, 1.020053002723, 1.020810517801, 1.021356614706, 1.021027538448, 0.925569079426, -0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -5.785328095367, 2.962951381073, -2.079708237216, 2.877607806662, 1.894560355278, -0.676103739658, 1.474584221411, -5.473043726681, 3.015867417586, -3.831273140669, 0.624762185461, -1.322967834182, -3.682065293414, 2.886250792305, 2.726529471189, 2.497867040249, 3.492521648322, 3.624453900242, 3.71956460704, 3.662251197615, -12.963225756992, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, 82.510192347801, 81.606533811216, 102.424444464452, 100.465801317902, 85.744276830313, 72.134338689265, 93.173251968711, 224.875942003923, 110.693362256754, 92.460192347801, 92.460192347801, -112.979695321445, -136.190831245635, -142.345075761324, 1.578857188787, 1.572517496378, 1.718567298157, 1.704826272553, 1.601546180275, 1.506064515432, 1.653664779709, 2.577636070287, 1.77657858587, 1.648662250011, 1.648662250011, 0.207381452365, 0.044541777565, 0.001366157946], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 10.0, 10, 10, 0.049960557455, 0.049960557455], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 9.0, 9, 9, 0.094662108861, 0.144622666316], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 8.481481481481, 8, 9, 0.090323428872, 0.234946095188], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 8.0, 8, 8, 0.096765711281, 0.331711806469], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 8.0, 8, 8, 0.089403102814, 0.421114909282], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 8.0, 8, 8, 0.050486458059, 0.471601367342], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 7.0, 7, 7, 0.115961083355, 0.587562450697], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 7.0, 7, 7, 0.036813042335, 0.624375493032], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 7.0, 7, 7, 0.057980541678, 0.682356034709], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 7.0, 7, 7, 0.027609781751, 0.709965816461], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 6.0, 5, 7, 0.290034183539, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 9, '110111000', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 9, '110111001', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 9, '110111010', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 9, '110111011', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 9, '110111100', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 9, '110111101', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['DataError', 16, 0.015051740357, 6, '001000', 0.06316104092, 0.012784683054, 7.156308851224, 0.001087778788, 1.000152025881, 7.128412745045, 0.000968120129, 1.000135829905, 0.027896106179, 0.000119658658, 10, 7.149952244508, -0.005268827928, 0.999263638695, 7.121969723319, -0.005474901597, 0.999231856312, 0.027982521189, 0.000206073669, 10], ['Optional', 9, 0.008466603951, 7, '0101010', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['Path', 9, 0.008466603951, 7, '0101011', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['SeedTriage', 9, 0.008466603951, 7, '0101100', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['Sequence', 6, 0.005644402634, 8, '10011110', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['TORQUE_COLUMNS', 3, 0.002822201317, 9, '111000001', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['Thresholds', 7, 0.006585136406, 7, '0101101', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['_parse_finite', 4, 0.003762935089, 8, '10011111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['_runs', 3, 0.002822201317, 9, '111000100', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['_write_fixture', 5, 0.004703668862, 8, '10100000', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['add_argument', 10, 0.009407337723, 7, '0101110', 0.043897133446, 0.008885397231, 7.155367231638, 0.000146159202, 1.00002042693, 7.127747316486, 0.00030269157, 1.000042468456, 0.027619915153, -0.000156532368, 10, 7.145299145299, -0.009921927137, 0.998613330457, 7.117563894973, -0.009880729943, 0.99861370653, 0.027735250326, -4.1197195e-05, 10], ['anomalies', 22, 0.020696142992, 6, '001001', 0.080255667309, 0.016244875874, 7.156308851224, 0.001087778788, 1.000152025881, 7.128857367141, 0.001412742225, 1.000198211603, 0.027451484083, -0.000324963437, 10, 7.156580211335, 0.001359138899, 1.000189950651, 7.129669742183, 0.002225117267, 1.000312190046, 0.026910469152, -0.000865978369, 10], ['append', 15, 0.014111006585, 6, '001010', 0.060124179359, 0.01216997956, 7.156308851224, 0.001087778788, 1.000152025881, 7.12832211318, 0.000877488264, 1.000123114007, 0.027986738044, 0.000210290523, 10, 7.148854961832, -0.006366110604, 0.999110284568, 7.120974321339, -0.006470303577, 0.999092198689, 0.027880640493, 0.000104192972, 10], ['args', 12, 0.011288805268, 7, '0101111', 0.050618367585, 0.010245869556, 7.155367231638, 0.000146159202, 1.00002042693, 7.128007058734, 0.000562433818, 1.000078911005, 0.027360172904, -0.000416274616, 10, 7.145575642245, -0.009645430191, 0.998651973141, 7.118584036956, -0.00886058796, 0.998756835244, 0.026991605289, -0.000784842231, 10], ['bad', 3, 0.002822201317, 9, '111001010', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['beside_script', 3, 0.002822201317, 9, '111001011', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['bool', 5, 0.004703668862, 8, '10100001', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['breach', 8, 0.007525870179, 7, '0110000', 0.036797056156, 0.007448241723, 7.155367231638, 0.000146159202, 1.00002042693, 7.127425809527, -1.8815389e-05, 0.999997360149, 0.027941422111, 0.000164974591, 10, 7.145023696682, -0.010197375754, 0.998574834285, 7.117103515081, -0.010341109835, 0.99854911397, 0.027920181602, 0.000143734081, 10], ['burst', 5, 0.004703668862, 8, '10100010', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['burst_rows', 7, 0.006585136406, 7, '0110001', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['c', 13, 0.01222953904, 6, '001011', 0.053857679465, 0.010901551842, 7.156308851224, 0.001087778788, 1.000152025881, 7.12812039595, 0.000675771034, 1.000094812527, 0.028188455274, 0.000412007753, 10, 7.146666666667, -0.00855440577, 0.998804452625, 7.119274698795, -0.008169926121, 0.998853736991, 0.027391967871, -0.000384479649, 10], ['check', 14, 0.013170272813, 6, '001100', 0.057024555675, 0.011542572129, 7.156308851224, 0.001087778788, 1.000152025881, 7.128224996935, 0.000780372019, 1.000109488331, 0.028083854289, 0.000307406768, 10, 7.147759771211, -0.007461301226, 0.998957222824, 7.120073884529, -0.007370740387, 0.998965864938, 0.027685886682, -9.0560838e-05, 10], ['checks', 6, 0.005644402634, 8, '10100011', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['clean', 3, 0.002822201317, 9, '111001110', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['closure', 14, 0.013170272813, 6, '001101', 0.057024555675, 0.011542572129, 7.156308851224, 0.001087778788, 1.000152025881, 7.128224996935, 0.000780372019, 1.000109488331, 0.028083854289, 0.000307406768, 10, 7.147759771211, -0.007461301226, 0.998957222824, 7.120073884529, -0.007370740387, 0.998965864938, 0.027685886682, -9.0560838e-05, 10], ['closure_breach_episodes', 4, 0.003762935089, 8, '10100100', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['closure_breach_rows', 5, 0.004703668862, 8, '10100101', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['closure_fail_mm', 7, 0.006585136406, 7, '0110010', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['closure_max_mm', 3, 0.002822201317, 9, '111001111', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['closure_warn_mm', 7, 0.006585136406, 7, '0110011', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['closure_warn_rows', 4, 0.003762935089, 8, '10100110', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['column', 3, 0.002822201317, 9, '111010000', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['cubes', 7, 0.006585136406, 7, '0110100', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['current', 7, 0.006585136406, 7, '0110101', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['d', 7, 0.006585136406, 7, '0110110', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['default', 8, 0.007525870179, 7, '0110111', 0.036797056156, 0.007448241723, 7.155367231638, 0.000146159202, 1.00002042693, 7.127425809527, -1.8815389e-05, 0.999997360149, 0.027941422111, 0.000164974591, 10, 7.145023696682, -0.010197375754, 0.998574834285, 7.117103515081, -0.010341109835, 0.99854911397, 0.027920181602, 0.000143734081, 10], ['deltas', 4, 0.003762935089, 8, '10100111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['detail', 4, 0.003762935089, 8, '10101000', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['dict', 4, 0.003762935089, 8, '10101001', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['directory', 14, 0.013170272813, 6, '001110', 0.057024555675, 0.011542572129, 7.156308851224, 0.001087778788, 1.000152025881, 7.128224996935, 0.000780372019, 1.000109488331, 0.028083854289, 0.000307406768, 10, 7.147759771211, -0.007461301226, 0.998957222824, 7.120073884529, -0.007370740387, 0.998965864938, 0.027685886682, -9.0560838e-05, 10], ['encoding', 4, 0.003762935089, 8, '10101010', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['entry', 7, 0.006585136406, 7, '0111000', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['events', 3, 0.002822201317, 8, '10101011', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['exc', 3, 0.002822201317, 8, '10101100', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['failed', 3, 0.002822201317, 8, '10101101', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['fieldnames', 4, 0.003762935089, 8, '10101110', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['final', 3, 0.002822201317, 8, '10101111', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['final_outside_box', 4, 0.003762935089, 8, '10110000', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['float', 20, 0.018814675447, 6, '001111', 0.074752927654, 0.015131043971, 7.156308851224, 0.001087778788, 1.000152025881, 7.128724701803, 0.001280076887, 1.000179598293, 0.027584149421, -0.000192298099, 10, 7.154362416107, -0.000858656329, 0.999879995835, 7.126800514539, -0.000644110377, 0.99990962955, 0.027561901569, -0.000214545952, 10], ['frozen', 8, 0.007525870179, 7, '0111001', 0.036797056156, 0.007448241723, 7.155367231638, 0.000146159202, 1.00002042693, 7.127425809527, -1.8815389e-05, 0.999997360149, 0.027941422111, 0.000164974591, 10, 7.145023696682, -0.010197375754, 0.998574834285, 7.117103515081, -0.010341109835, 0.99854911397, 0.027920181602, 0.000143734081, 10], ['frozen_rows', 3, 0.002822201317, 8, '10110001', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['get', 10, 0.009407337723, 7, '0111010', 0.043897133446, 0.008885397231, 7.155367231638, 0.000146159202, 1.00002042693, 7.127747316486, 0.00030269157, 1.000042468456, 0.027619915153, -0.000156532368, 10, 7.145299145299, -0.009921927137, 0.998613330457, 7.117563894973, -0.009880729943, 0.99861370653, 0.027735250326, -4.1197195e-05, 10], ['help', 4, 0.003762935089, 8, '10110010', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['i', 13, 0.01222953904, 6, '010000', 0.053857679465, 0.010901551842, 7.156308851224, 0.001087778788, 1.000152025881, 7.12812039595, 0.000675771034, 1.000094812527, 0.028188455274, 0.000412007753, 10, 7.146666666667, -0.00855440577, 0.998804452625, 7.119274698795, -0.008169926121, 0.998853736991, 0.027391967871, -0.000384479649, 10], ['int', 29, 0.027281279398, 5, '00000', 0.098255015901, 0.019888197193, 7.15725047081, 0.002029398373, 1.000283624832, 7.129240306227, 0.001795681311, 1.000251939006, 0.028010164583, 0.000233717062, 10, 7.169245647969, 0.014024575533, 1.001960047829, 7.141710869809, 0.014266244893, 1.002001593228, 0.02753477816, -0.00024166936, 10], ['isinstance', 5, 0.004703668862, 8, '10110011', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['isolated', 5, 0.004703668862, 8, '10110100', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['join', 6, 0.005644402634, 8, '10110101', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['json', 5, 0.004703668862, 8, '10110110', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['key', 4, 0.003762935089, 8, '10110111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['len', 9, 0.008466603951, 7, '0111011', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['lengths', 4, 0.003762935089, 8, '10111000', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['lines', 8, 0.007525870179, 7, '0111100', 0.036797056156, 0.007448241723, 7.155367231638, 0.000146159202, 1.00002042693, 7.127425809527, -1.8815389e-05, 0.999997360149, 0.027941422111, 0.000164974591, 10, 7.145023696682, -0.010197375754, 0.998574834285, 7.117103515081, -0.010341109835, 0.99854911397, 0.027920181602, 0.000143734081, 10], ['list', 12, 0.011288805268, 7, '0111101', 0.050618367585, 0.010245869556, 7.155367231638, 0.000146159202, 1.00002042693, 7.128007058734, 0.000562433818, 1.000078911005, 0.027360172904, -0.000416274616, 10, 7.145575642245, -0.009645430191, 0.998651973141, 7.118584036956, -0.00886058796, 0.998756835244, 0.026991605289, -0.000784842231, 10], ['main', 7, 0.006585136406, 7, '0111110', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['max', 5, 0.004703668862, 8, '10111001', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['max_saturation_pct', 6, 0.005644402634, 8, '10111010', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['missed', 7, 0.006585136406, 7, '0111111', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['missed_pick', 7, 0.006585136406, 7, '1000000', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['missing', 3, 0.002822201317, 8, '10111011', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['missing_events', 3, 0.002822201317, 8, '10111100', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['name', 6, 0.005644402634, 8, '10111101', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['ok', 5, 0.004703668862, 8, '10111110', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['outcome', 9, 0.008466603951, 7, '1000001', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['parser', 12, 0.011288805268, 7, '1000010', 0.050618367585, 0.010245869556, 7.155367231638, 0.000146159202, 1.00002042693, 7.128007058734, 0.000562433818, 1.000078911005, 0.027360172904, -0.000416274616, 10, 7.145575642245, -0.009645430191, 0.998651973141, 7.118584036956, -0.00886058796, 0.998756835244, 0.026991605289, -0.000784842231, 10], ['part', 3, 0.002822201317, 8, '10111111', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['path', 19, 0.017873941675, 6, '010001', 0.071932094623, 0.01456006769, 7.156308851224, 0.001087778788, 1.000152025881, 7.12865317034, 0.001208545425, 1.000169562233, 0.027655680884, -0.000120766637, 10, 7.153256704981, -0.001964367456, 0.999725463765, 7.125474049226, -0.001970575689, 0.999723522834, 0.027782655754, 6.208234e-06, 10], ['payload', 3, 0.002822201317, 8, '11000000', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['pose', 5, 0.004703668862, 8, '11000001', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['positive', 3, 0.002822201317, 8, '11000010', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['previous', 4, 0.003762935089, 8, '11000011', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['print', 5, 0.004703668862, 8, '11000100', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['r', 35, 0.032925682032, 5, '00001', 0.1123918919, 0.022749699733, 7.15725047081, 0.002029398373, 1.000283624832, 7.129499871151, 0.002055246235, 1.000288356675, 0.027750599659, -2.5847862e-05, 10, 7.181906614786, 0.026685542349, 1.003729520315, 7.154141406987, 0.026696782071, 1.003745631636, 0.027765207799, -1.1239721e-05, 10], ['range', 5, 0.004703668862, 8, '11000101', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['raw', 7, 0.006585136406, 7, '1000011', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['reader', 3, 0.002822201317, 8, '11000110', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['result', 11, 0.010348071496, 7, '1000100', 0.047300570236, 0.009574300707, 7.155367231638, 0.000146159202, 1.00002042693, 7.127883390799, 0.000438765883, 1.000061560055, 0.02748384084, -0.000292606681, 10, 7.145437262357, -0.009783810079, 0.998632633432, 7.118010407565, -0.009434217351, 0.998676353469, 0.027426854792, -0.000349592728, 10], ['results', 7, 0.006585136406, 7, '1000101', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['results_dir', 8, 0.007525870179, 7, '1000110', 0.036797056156, 0.007448241723, 7.155367231638, 0.000146159202, 1.00002042693, 7.127425809527, -1.8815389e-05, 0.999997360149, 0.027941422111, 0.000164974591, 10, 7.145023696682, -0.010197375754, 0.998574834285, 7.117103515081, -0.010341109835, 0.99854911397, 0.027920181602, 0.000143734081, 10], ['row', 7, 0.006585136406, 7, '1000111', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['row_number', 7, 0.006585136406, 7, '1001000', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['rows', 9, 0.008466603951, 7, '1001001', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['saturated', 4, 0.003762935089, 8, '11000111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['saturated_rows', 5, 0.004703668862, 8, '11001000', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['saturation_bursts', 5, 0.004703668862, 8, '11001001', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['saturation_max_run', 5, 0.004703668862, 8, '11001010', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['saturation_pct', 4, 0.003762935089, 8, '11001011', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['saturation_runs', 4, 0.003762935089, 8, '11001100', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['seed', 14, 0.013170272813, 6, '010010', 0.057024555675, 0.011542572129, 7.156308851224, 0.001087778788, 1.000152025881, 7.128224996935, 0.000780372019, 1.000109488331, 0.028083854289, 0.000307406768, 10, 7.147759771211, -0.007461301226, 0.998957222824, 7.120073884529, -0.007370740387, 0.998965864938, 0.027685886682, -9.0560838e-05, 10], ['seeds', 4, 0.003762935089, 8, '11001101', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['self', 14, 0.013170272813, 6, '010011', 0.057024555675, 0.011542572129, 7.156308851224, 0.001087778788, 1.000152025881, 7.128224996935, 0.000780372019, 1.000109488331, 0.028083854289, 0.000307406768, 10, 7.147759771211, -0.007461301226, 0.998957222824, 7.120073884529, -0.007370740387, 0.998965864938, 0.027685886682, -9.0560838e-05, 10], ['self_test', 3, 0.002822201317, 8, '11001110', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['stale', 4, 0.003762935089, 8, '11001111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['stale_frozen_rows', 5, 0.004703668862, 8, '11010000', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['stale_gap_factor', 6, 0.005644402634, 8, '11010001', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['stale_gaps', 5, 0.004703668862, 8, '11010010', 0.025208901533, 0.005102636238, 7.154425612053, -0.000795460384, 0.999888827979, 7.126730070289, -0.000714554627, 0.999899746029, 0.027695541764, -8.0905756e-05, 10, 7.145557655955, -0.009663416482, 0.998649459411, 7.117785598969, -0.009659025947, 0.998644812208, 0.027772056986, -4.390535e-06, 10], ['stale_nonincreasing_t', 4, 0.003762935089, 8, '11010011', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['stale_rows', 4, 0.003762935089, 8, '11010100', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['str', 26, 0.024459078081, 5, '00010', 0.090761617919, 0.018371428046, 7.15725047081, 0.002029398373, 1.000283624832, 7.129089192184, 0.001644567268, 1.000230737291, 0.028161278626, 0.000384831105, 10, 7.162970106075, 0.007749033639, 1.001082990108, 7.136196183528, 0.008751558613, 1.00122786764, 0.026773922547, -0.001002524974, 10], ['sum', 7, 0.006585136406, 7, '1001010', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['taus', 7, 0.006585136406, 7, '1001011', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['thresholds', 24, 0.022577610536, 6, '010100', 0.085587128083, 0.017324038522, 7.156308851224, 0.001087778788, 1.000152025881, 7.128978219586, 0.00153359467, 1.000215167532, 0.027330631638, -0.000445815882, 10, 7.158806544755, 0.003585472318, 1.000501098748, 7.132808162422, 0.005363537506, 1.000752519001, 0.025998382332, -0.001778065188, 10], ['times', 10, 0.009407337723, 7, '1001100', 0.043897133446, 0.008885397231, 7.155367231638, 0.000146159202, 1.00002042693, 7.127747316486, 0.00030269157, 1.000042468456, 0.027619915153, -0.000156532368, 10, 7.145299145299, -0.009921927137, 0.998613330457, 7.117563894973, -0.009880729943, 0.99861370653, 0.027735250326, -4.1197195e-05, 10], ['torque_cap', 6, 0.005644402634, 8, '11010101', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['triage', 31, 0.029162746943, 5, '00011', 0.103086320216, 0.02086612114, 7.15725047081, 0.002029398373, 1.000283624832, 7.129332450024, 0.001887825108, 1.000264867033, 0.027918020785, 0.000141573265, 10, 7.173449612403, 0.018228539967, 1.002547585851, 7.145656044028, 0.018211419112, 1.002555111975, 0.027793568375, 1.7120855e-05, 10], ['triage_seed', 3, 0.002822201317, 8, '11010110', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['tuple', 4, 0.003762935089, 8, '11010111', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['type', 6, 0.005644402634, 8, '11011000', 0.029221585564, 0.005914859925, 7.154425612053, -0.000795460384, 0.999888827979, 7.127003605181, -0.000441019735, 0.999938123723, 0.027422006872, -0.000354440649, 10, 7.144749290445, -0.010471781992, 0.998536483795, 7.117339793097, -0.010104831819, 0.998582264423, 0.027409497347, -0.000366950173, 10], ['unsorted', 3, 0.002822201317, 8, '11011001', 0.016566993668, 0.003353392536, 7.153483992467, -0.001737079969, 0.999757229029, 7.125925218149, -0.001519406767, 0.99978682307, 0.027558774318, -0.000217673203, 10, 7.147169811321, -0.008051261116, 0.998874771159, 7.119570541639, -0.007874083276, 0.998895244552, 0.027599269681, -0.000177177839, 10], ['v', 4, 0.003762935089, 8, '11011010', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10], ['value', 7, 0.006585136406, 7, '1001101', 0.033076746571, 0.006695198736, 7.155367231638, 0.000146159202, 1.00002042693, 7.127231076857, -0.000213548059, 0.999970038623, 0.028136154781, 0.000359707261, 10, 7.144886363636, -0.0103347088, 0.998555640882, 7.117123199541, -0.010321425375, 0.998551875754, 0.027763164096, -1.3283425e-05, 10], ['verified', 9, 0.008466603951, 7, '1001110', 0.04039946586, 0.008177420116, 7.155367231638, 0.000146159202, 1.00002042693, 7.127596063263, 0.000151438347, 1.000021247215, 0.027771168376, -5.279145e-06, 10, 7.145161290323, -0.010059782114, 0.998594064109, 7.117256636676, -0.01018798824, 0.998570597349, 0.027904653646, 0.000128206126, 10], ['warn_only', 4, 0.003762935089, 8, '11011011', 0.021006795926, 0.00425207096, 7.154425612053, -0.000795460384, 0.999888827979, 7.126386823606, -0.00105780131, 0.999851587579, 0.028038788446, 0.000262340926, 10, 7.146364494806, -0.00885657763, 0.998762221664, 7.118506160317, -0.008938464599, 0.998745908938, 0.027858334489, 8.1886969e-05, 10]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.008079803435, -0.00885657763, -0.010471781992, 0.026685542349], [-0.000445090305, -0.000795460384, -0.001737079969, 0.002029398373]])
        self.assertEqual(self.bands, [['Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'breach', 'burst_rows', 'checks', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'entry', 'frozen', 'join', 'len', 'lines', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'raw', 'results', 'results_dir', 'row', 'row_number', 'rows', 'stale_gap_factor', 'sum', 'taus', 'torque_cap', 'type', 'value', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'burst', 'c', 'check', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'json', 'key', 'lengths', 'list', 'max', 'missing', 'missing_events', 'ok', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'reader', 'result', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'times', 'triage_seed', 'tuple', 'unsorted', 'v', 'warn_only'], ['float'], [], ['anomalies', 'str', 'thresholds'], ['int', 'r', 'triage']])
        self.assertEqual(self.band_counts, [38, 84, 1, 0, 3, 3])
        self.assertEqual(self.top_elig, [['r', 35, 5, 0.026685542349, 0.002029398373], ['triage', 31, 5, 0.018228539967, 0.002029398373], ['int', 29, 5, 0.014024575533, 0.002029398373], ['str', 26, 5, 0.007749033639, 0.002029398373], ['thresholds', 24, 6, 0.003585472318, 0.001087778788], ['anomalies', 22, 6, 0.001359138899, 0.001087778788], ['float', 20, 6, -0.000858656329, 0.001087778788], ['path', 19, 6, -0.001964367456, 0.001087778788], ['DataError', 16, 6, -0.005268827928, 0.001087778788], ['append', 15, 6, -0.006366110604, 0.001087778788]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 9, -0.008051261116, -0.001737079969], ['DEFAULT_CLOSURE_FAIL_MM', 3, 9, -0.008051261116, -0.001737079969], ['DEFAULT_CLOSURE_WARN_MM', 3, 9, -0.008051261116, -0.001737079969], ['DEFAULT_MAX_SATURATION_PCT', 3, 9, -0.008051261116, -0.001737079969], ['DEFAULT_STALE_GAP_FACTOR', 3, 9, -0.008051261116, -0.001737079969], ['DEFAULT_TORQUE_CAP', 3, 9, -0.008051261116, -0.001737079969], ['TORQUE_COLUMNS', 3, 9, -0.008051261116, -0.001737079969], ['_runs', 3, 9, -0.008051261116, -0.001737079969], ['bad', 3, 9, -0.008051261116, -0.001737079969], ['beside_script', 3, 9, -0.008051261116, -0.001737079969]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-huffman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

