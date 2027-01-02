"""Identifier-grassberger parity for kinematics.py (Issue #5990, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Digamma psi(x) x>0: recurrence psi(x)=psi(x+1)-1/x shifting to
x>=20, then ln x-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6).
G(k)=psi(k)+0.5*(-1)^k*(psi((k+1)/2)-psi(k/2)), k>=1 integer.
Plugin H=-sum p_i ln p_i; primary Grassberger
H_g=ln N-(1/N)*sum_i f_i*G(f_i).
Indices [core,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,H_g,H_g/ln2,H_g/ln10,exp(H_g),
evenness H_g/lnV,redundancy 1-evenness,gap lnV-H_g,
correction H_g-H,(H_g-H)/H_g,(H_g-H)/H,lnV,exp(H),psi(N),
sum_i f_i*G(f_i),A] A=-(1/N)*sum_i f_i*0.5*(-1)^f_i*
(psi((f_i+1)/2)-psi(f_i/2)).
variants rows [value,diff vs H_g,ratio]: psi(N) for ln N;
digamma-only G=psi with ln N; digamma-only with psi(N);
A alone; H_g-A; H+0.5*(H_g-H); H+2*(H_g-H); then G table
[[k,G(k),psi(k)] k=1..10] and [[f,G(f),psi(f)] distinct f>10].
sens [label,new N,H_g',delta,ratio] N+1, max(N-1,1); only
ln N and 1/N changed, sum_i f_i*G(f_i) held fixed.
comparators [Miller-Madow H+(V-1)/(2N), Panzeri-Treves
H+(V-1)/(2N)+(1/(12N^2))*(1-sum_i(1/p_i)), Chao-Shen
sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i C=1-V_1/N,
jackknife entropy N*H-(N-1)*mean delete-one-occurrence H,
Simpson D=sum p_i^2, Gini-Simpson 1-D, Renyi-2 -ln D,
Berger-Parker max p_i, richness Chao1 classic
V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2, Chao1_bc
V+V_1(V_1-1)/(2(V_2+1)), Zelterman V/q_z q_z=1-exp(-2V_2/V_1)
(V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10
A10=sum k<=10 kV_k B10=sum k<=10 k(k-1)V_k (unseen 0 if
B10<=0), Chao-Lee V/C+N(1-C)/C*max(gamma2_raw,0)
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1) (V if C<=0),
Efron-Thisted S_10(1.0)=V+sum k<=10 (-1)^(k+1)V_k,
Good-Toulmin S_10(1.0) same form, abundance jack1
V+V_1(N-1)/N, jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (V if C<=0),
Margalef (V-1)/lnN, Menhinick V/sqrtN, TTR].
pairs_vs: entropy comparators [H_mm,H_pt,H_cs,H_jack,
Renyi-2,H] diffs then ratios vs H_g; richness comparators
(same list as comparators richness part) diffs then ratios
vs exp(H_g). shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,entropy term share
V_k*(k/N)*(-ln(k/N))/H (f_i>10 summed per type),cumulative,
Grassberger term share -(V_k*k*G(k)/N)/H_g (0.0 if H_g==0;
f_i>10 summed per type -(f_i*G(f_i)/N)/H_g),cumulative,
G(k),psi(k)]; f_i>10 G/psi frequency-weighted means
(0.0 if empty), cumulative full totals.
Eligible f_i>=3: per-id [id,f_i,p_i,-p_i ln p_i,share of H,
-(f_i*G(f_i)/N),share of H_g,loo H_g,delta,ratio,
lot H_g,delta,ratio] loo=remove one occurrence
(N,V,spectrum rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta,loo delta.
Zero identifier-grassberger anchors in repo Markdown (code search
total_count=0) -- code-only divergence pinned, no anchors invented.
"""
import ast
import collections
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
        while x<20:
            acc-=1.0/x; x+=1.0
        inv=1.0/x; inv2=inv*inv
        return acc+math.log(x)-0.5*inv-inv2/12.0+inv2*inv2/120.0-inv2*inv2*inv2/252.0
    def G(k):
        return psi(k)+0.5*((-1)**k)*(psi((k+1)/2)-psi(k/2))
    def entropy(fr):
        N=sum(fr.values())
        if N<=0: return 0.0
        return -sum((f/N)*math.log(f/N) for f in fr.values() if f>0)
    def hg(fr):
        N=sum(fr.values())
        if N<=0 or not fr: return 0.0
        return math.log(N)-sum(f*G(f) for f in fr.values())/N
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq); Hg=hg(freq)
    S=sum(f*G(f) for f in freq.values())
    Spsi=sum(f*psi(f) for f in freq.values())
    A=-(1/total)*sum(f*0.5*((-1)**f)*(psi((f+1)/2)-psi(f/2)) for f in freq.values()) if total>0 else 0.0
    lnV=math.log(n) if n>1 else 0.0; corr=Hg-H
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(Hg),
          r(div(Hg,math.log(2))),r(div(Hg,math.log(10))),r(math.exp(Hg)),
          r(div(Hg,lnV)),r(1-div(Hg,lnV)) if lnV>0 else 0.0,r(lnV-Hg),
          r(corr),r(div(corr,Hg)),r(div(corr,H)),r(lnV),r(math.exp(H)),
          r(psi(total)),r(S),r(A)]
    def vrow(v): return [r(v),r(v-Hg),r(div(v,Hg))]
    variants=[vrow(psi(total)-div(S,total)),
              vrow((math.log(total) if total>0 else 0.0)-div(Spsi,total)),
              vrow(psi(total)-div(Spsi,total)),
              vrow(A),vrow(Hg-A),
              vrow(H+0.5*corr),vrow(H+2.0*corr),
              [[k,r(G(k)),r(psi(k))] for k in range(1,11)],
              [[f,r(G(f)),r(psi(f))] for f in sorted(set(freq.values())) if f>10]]
    sens=[]
    for label,Np in [("N+1",total+1),("max(N-1,1)",max(total-1,1))]:
        Hp=math.log(Np)-S/Np if Np>0 else 0.0
        sens.append([label,Np,r(Hp),r(Hp-Hg),r(div(Hp,Hg))])
    # richness estimators (shared definitions, see docstring)
    C=1-div(V1,total) if total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    U10=sum(((-1)**(k+1))*Vk[k] for k in range(1,11)); S10=n+U10
    B1=div(n-1,2*total) if total>0 else 0.0
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hmm=H+B1; Hpt=H+B1+B2
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    D=sum(div(f,total)**2 for f in freq.values())
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(D) if D>0 else 0.0
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    ent_comp=[Hmm,Hpt,Hcs,Hjack,renyi2,H]
    rich=[Sc,Sbc,Sz,Scb,Scl,S10,S10,jack1,jack2,boot,GT,marg,menh,div(n,total)]
    comparators=[r(Hmm),r(Hpt),r(Hcs),r(Hjack),r(D),r(1-D),r(renyi2),r(BP)]+[r(x) for x in rich]
    eff=math.exp(Hg)
    pairs_vs=([r(x-Hg) for x in ent_comp]+[r(div(x,Hg)) for x in ent_comp]
              +[r(x-eff) for x in rich]+[r(div(x,eff)) for x in rich])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0;cum_term=0.0;cum_g=0.0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        term=v*div(k,total)*(-math.log(div(k,total))) if total>0 and k<total else 0.0
        cum_term+=term
        gshare=div(-(v*k*G(k)/total),Hg) if total>0 and Hg!=0 else 0.0
        cum_g+=gshare
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),
                         r(div(cum_tok,total)),r(div(term,H)),r(div(cum_term,H)),
                         r(gshare),r(cum_g),r(G(k)),r(psi(k))])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    g_gt=div(-(sum(f*G(f) for f in gt)/total),Hg) if total>0 and Hg!=0 else 0.0
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum_term+term_gt,H)),r(g_gt),r(cum_g+g_gt),
                     r(div(sum(f*G(f) for f in gt),tok_gt)),r(div(sum(f*psi(f) for f in gt),tok_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); term=-p*math.log(p) if p>0 else 0.0
        gterm=-(f*G(f)/total) if total>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=hg(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=hg(lot_fr)
        per_id.append([v,f,r(p),r(term),r(div(term,H)),r(gterm),r(div(gterm,Hg)),
                       r(loo),r(loo-Hg),r(div(loo,Hg)),
                       r(lot),r(lot-Hg),r(div(lot,Hg))])
    agg=[len(per_id),agg4([p[11] for p in per_id]),agg4([p[12] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[11]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[11]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[11]<0),
           sorted(p[0] for p in per_id if 0<=p[11]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[11]<0.1),
           sorted(p[0] for p in per_id if p[11]>=0.1)]
    top_elig=[[p[0],p[1],p[11],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[11],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentGrassberger(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 3.904061602007, 5.632370312541, 1.695512410762, 49.603510230714, 0.961486614113, 0.038513385887, 0.156381408539, 0.193536120565, 0.049573019152, 0.052158682519, 4.060443010546, 40.875280085633, 5.30081528322, 281.247904516411, 0.038260360466], [[3.901571977168, -0.002489624839, 0.999362298782], [3.865801241542, -0.038260360466, 0.990199857388], [3.863311616702, -0.040749985305, 0.98956215617], [0.038260360466, -3.865801241542, 0.009800142612], [3.865801241542, -0.038260360466, 0.990199857388], [3.807293541725, -0.096768060283, 0.975213490424], [4.097597722573, 0.193536120565, 1.049573019152], [[1, -1.270362845462, -0.577215664902], [2, 0.729637154538, 0.422784335098], [3, 0.729637154538, 0.922784335098], [4, 1.396303821205, 1.256117668432], [5, 1.396303821205, 1.506117668432], [6, 1.796303821205, 1.706117668432], [7, 1.796303821205, 1.872784335098], [8, 2.082018106919, 2.015641477955], [9, 2.082018106919, 2.140641477955], [10, 2.304240329142, 2.251752589067]], [[15, 2.639904664806, 2.674346661661], [26, 3.258342831835, 3.238742512852]]], [['N+1', 202, 3.915951338409, 0.011889736402, 1.003045478687], ['max(N-1,1)', 200, 3.892077843966, -0.011983758041, 0.996930438281]], [3.852316526218, 3.840854756731, 3.930553880262, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [-0.051745075789, -0.063206845276, 0.026492278255, -0.005379771042, -0.631128181547, -0.193536120565, 0.986745835219, 0.983809977475, 1.006785824855, 0.99862200662, 0.838340619107, 0.950426980848, 12.896489769286, 12.278842710462, 12.727460751176, 62.864574875669, 25.360863666993, 20.396489769286, 20.396489769286, 20.336788276748, 16.455793251873, 15.779373210999, 12.079029451825, -38.85549536297, -45.512505658735, -49.314953016784, 1.259991474581, 1.247539794126, 1.256583872633, 2.267341254344, 1.511271552135, 1.411190451531, 1.411190451531, 1.409986877585, 1.331746547277, 1.318110011521, 1.243511586088, 0.216678513632, 0.082474094131, 0.005817274072], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.019426578182, 0.019426578182, -1.270362845462, -0.577215664902], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, -0.029753920627, -0.010327342446, 0.729637154538, 0.422784335098], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, -0.041841450882, -0.052168793328, 0.729637154538, 0.922784335098], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, -0.028469981832, -0.080638775161, 1.396303821205, 1.256117668432], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, -0.044484346613, -0.125123121774, 1.396303821205, 1.506117668432], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, -0.013734673029, -0.138857794803, 1.796303821205, 1.706117668432], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, -0.0160237852, -0.154881580003, 1.796303821205, 1.872784335098], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, -0.021225687697, -0.1761072677, 2.082018106919, 2.015641477955], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, -0.023878898659, -0.19998616636, 2.082018106919, 2.140641477955], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, -0.19998616636, 2.304240329142, 2.251752589067], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, -0.158420910345, -0.358407076705, 3.032084965849, 3.032256225831]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.077950458646, 0.021007929749, -0.02778714072, -0.007117495458, 3.909059363072, 0.004997761065, 1.001280144008, 3.883900737715, -0.020160864293, 0.994835925672], ['L1', 4, 0.019900497512, 0.077950458646, 0.021007929749, -0.02778714072, -0.007117495458, 3.909059363072, 0.004997761065, 1.001280144008, 3.883900737715, -0.020160864293, 0.994835925672], ['L2', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['PHIS', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['Rp', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['S', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['ValueError', 5, 0.024875621891, 0.091887238697, 0.024763942239, -0.034733925901, -0.008896869323, 3.899059363072, -0.005002238935, 0.998718709015, 3.87879636632, -0.025265235687, 0.993528474122], ['a', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['array', 9, 0.044776119403, 0.139078223764, 0.037482082918, -0.093224691355, -0.023878898659, 3.902487934501, -0.001573667507, 0.999596915298, 3.890257134767, -0.013804467241, 0.996464075456], ['b', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['base', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['c', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['cos', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['d', 4, 0.019900497512, 0.077950458646, 0.021007929749, -0.02778714072, -0.007117495458, 3.909059363072, 0.004997761065, 1.001280144008, 3.883900737715, -0.020160864293, 0.994835925672], ['dt', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['du', 5, 0.024875621891, 0.091887238697, 0.024763942239, -0.034733925901, -0.008896869323, 3.899059363072, -0.005002238935, 0.998718709015, 3.87879636632, -0.025265235687, 0.993528474122], ['dz', 5, 0.024875621891, 0.091887238697, 0.024763942239, -0.034733925901, -0.008896869323, 3.899059363072, -0.005002238935, 0.998718709015, 3.87879636632, -0.025265235687, 0.993528474122], ['e', 4, 0.019900497512, 0.077950458646, 0.021007929749, -0.02778714072, -0.007117495458, 3.909059363072, 0.004997761065, 1.001280144008, 3.883900737715, -0.020160864293, 0.994835925672], ['elbows', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['h2', 5, 0.024875621891, 0.091887238697, 0.024763942239, -0.034733925901, -0.008896869323, 3.899059363072, -0.005002238935, 0.998718709015, 3.87879636632, -0.025265235687, 0.993528474122], ['i', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['max', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['np', 26, 0.129353233831, 0.264554316522, 0.071298342471, -0.421477182227, -0.107958640307, 3.918369558125, 0.014307956118, 1.003664889947, 4.041751740274, 0.137690138266, 1.035268433827], ['p', 15, 0.074626865672, 0.1936757244, 0.052196306256, -0.197007810806, -0.050462270038, 3.90527736729, 0.001215765283, 1.000311410374, 3.926556703045, 0.022495101038, 1.005761973896], ['perp', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['phi', 8, 0.039800995025, 0.128312969806, 0.034580808149, -0.082866392315, -0.021225687697, 3.912487934501, 0.008426332493, 1.002158350291, 3.891748429003, -0.012313173004, 0.99684606078], ['qs', 6, 0.029850746269, 0.104822251905, 0.028249974951, -0.053621009588, -0.013734673029, 3.911059363072, 0.006997761065, 1.001792431006, 3.885973499132, -0.018088102875, 0.995366850035], ['r2', 5, 0.024875621891, 0.091887238697, 0.024763942239, -0.034733925901, -0.008896869323, 3.899059363072, -0.005002238935, 0.998718709015, 3.87879636632, -0.025265235687, 0.993528474122], ['sin', 3, 0.014925373134, 0.06275660626, 0.016913131731, -0.010890106784, -0.002789430059, 3.895726029739, -0.008335572269, 0.997864897351, 3.878878176893, -0.025183425115, 0.993549429368], ['u', 7, 0.034825870647, 0.116924195587, 0.031511492421, -0.06255784452, -0.0160237852, 3.901059363072, -0.003002238935, 0.999230996014, 3.882941778816, -0.021119823191, 0.994590294584]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016328711311, -0.025183425115, -0.025265235687, 0.137690138266], [0.995817506747, 0.993549429368, 0.993528474122, 1.035268433827], [-0.003456060864, -0.006668905602, -0.008335572269, 0.014307956118]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.137690138266, 0.014307956118], ['p', 15, 0.022495101038, 0.001215765283], ['array', 9, -0.013804467241, -0.001573667507], ['phi', 8, -0.012313173004, 0.008426332493], ['u', 7, -0.021119823191, -0.003002238935], ['qs', 6, -0.018088102875, 0.006997761065], ['ValueError', 5, -0.025265235687, -0.005002238935], ['du', 5, -0.025265235687, -0.005002238935], ['dz', 5, -0.025265235687, -0.005002238935], ['h2', 5, -0.025265235687, -0.005002238935]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.025183425115, -0.008335572269], ['PHIS', 3, -0.025183425115, -0.008335572269], ['Rp', 3, -0.025183425115, -0.008335572269], ['S', 3, -0.025183425115, -0.008335572269], ['a', 3, -0.025183425115, -0.008335572269], ['b', 3, -0.025183425115, -0.008335572269], ['base', 3, -0.025183425115, -0.008335572269], ['c', 3, -0.025183425115, -0.008335572269], ['cos', 3, -0.025183425115, -0.008335572269], ['dt', 3, -0.025183425115, -0.008335572269]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-grassberger" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

