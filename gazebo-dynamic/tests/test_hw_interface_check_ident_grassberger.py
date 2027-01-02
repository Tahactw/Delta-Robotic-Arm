"""Identifier-grassberger parity for hw_interface_check.py (Issue #5989, static, no sim).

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


class TestHwInterfaceCheckIdentGrassberger(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 3.945541128871, 5.692212620245, 1.713526740391, 51.704309237895, 0.967628423564, 0.032371576436, 0.131996315035, 0.169959314224, 0.043076300227, 0.045015396982, 4.077537443906, 43.622881365092, 5.29581528322, 270.555247535492, 0.010649067562], [[3.943039045542, -0.002502083328, 0.999365845331], [3.934892061309, -0.010649067562, 0.997300986807], [3.932389977981, -0.01315115089, 0.996666832138], [0.010649067562, -3.934892061309, 0.002699013193], [3.934892061309, -0.010649067562, 0.997300986807], [3.860561471758, -0.084979657112, 0.978461849887], [4.115500443095, 0.169959314224, 1.043076300227], [[1, -1.270362845462, -0.577215664902], [2, 0.729637154538, 0.422784335098], [3, 0.729637154538, 0.922784335098], [4, 1.396303821205, 1.256117668432], [5, 1.396303821205, 1.506117668432], [6, 1.796303821205, 1.706117668432], [7, 1.796303821205, 1.872784335098], [8, 2.082018106919, 2.015641477955], [9, 2.082018106919, 2.140641477955], [10, 2.304240329142, 2.251752589067]], [[15, 2.639904664806, 2.674346661661], [16, 2.773237998139, 2.741013328327]]], [['N+1', 201, 3.95725890042, 0.011717771549, 1.002969876923], ['max(N-1,1)', 199, 3.933730716506, -0.011810412365, 0.997006643201]], [3.920581814646, 3.908198067953, 3.978791107857, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [-0.024959314224, -0.037343060917, 0.033249978986, 0.029501450721, -0.453871844044, -0.169959314224, 0.993674045357, 0.990535376594, 1.008427229092, 1.007477162132, 0.884965881936, 0.956923699773, 16.438547904963, 15.295690762105, 19.704719238395, 57.579141466331, 23.562145911197, 8.295690762105, 8.295690762105, 23.215690762105, 25.265339003311, 15.654422584354, 12.426125544714, -40.757437620465, -47.532379228894, -51.409309237895, 1.317933807593, 1.295830095935, 1.381104003299, 2.113623647913, 1.455709519351, 1.160444862031, 1.160444862031, 1.449008817723, 1.488650547231, 1.302768237601, 1.240330559055, 0.211720682063, 0.080688245728, 0.005705520572], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.025757944048, 0.025757944048, -1.270362845462, -0.577215664902], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, -0.025889782491, -0.000131838443, 0.729637154538, 0.422784335098], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, -0.024965147402, -0.025096985845, 0.729637154538, 0.922784335098], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, -0.063700942306, -0.088797928151, 1.396303821205, 1.256117668432], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, -0.008847353098, -0.097645281249, 1.396303821205, 1.506117668432], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, -0.040974694884, -0.138619976133, 1.796303821205, 1.706117668432], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, -0.031869207132, -0.170489183265, 1.796303821205, 1.872784335098], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, -0.042215108933, -0.212704292198, 2.082018106919, 2.015641477955], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, -0.023745998775, -0.236450290973, 2.082018106919, 2.140641477955], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, -0.236450290973, 2.304240329142, 2.251752589067], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, -0.106411738212, -0.342862029185, 2.708721869107, 2.708755263811]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['__file__', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['append', 9, 0.045, 0.139549175515, 0.036960972471, -0.093690814811, -0.023745998775, 3.944193119053, -0.001348009817, 0.999658346023, 3.933859372689, -0.011681756181, 0.997039251195], ['args', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['argv', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['check', 5, 0.025, 0.092221986353, 0.024425900664, -0.03490759553, -0.008847353098, 3.940747318623, -0.004793810248, 0.998785005633, 3.921339412772, -0.024201716099, 0.993866059101], ['cols', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['contract', 6, 0.03, 0.10519673692, 0.027862391039, -0.053889114636, -0.013658231628, 3.95280762013, 0.00726649126, 1.001841697, 3.92879926933, -0.016741859541, 0.995756764663], ['errors', 15, 0.075, 0.194270037408, 0.051454331265, -0.19799284986, -0.050181418313, 3.946996569093, 0.001455440222, 1.000368882284, 3.971941351763, 0.026400222892, 1.006691153895], ['freeze', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['get', 16, 0.08, 0.202058291545, 0.053517127019, -0.221859039851, -0.056230319899, 3.9577168371, 0.012175708229, 1.003085941277, 3.985677933885, 0.040136805014, 1.010172699689], ['good', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['i', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['isinstance', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['items', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['json', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['key', 8, 0.04, 0.128755032995, 0.034102037597, -0.083280724277, -0.021107554466, 3.95424337031, 0.008702241439, 1.002205588829, 3.935104212235, -0.010436916635, 0.997354756599], ['limits', 7, 0.035, 0.117334252612, 0.031077131518, -0.062870633742, -0.015934603566, 3.942757368874, -0.002783759997, 0.999294454194, 3.926000443894, -0.019540684976, 0.995047400512], ['missing', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['parent', 6, 0.03, 0.10519673692, 0.027862391039, -0.053889114636, -0.013658231628, 3.95280762013, 0.00726649126, 1.001841697, 3.92879926933, -0.016741859541, 0.995756764663], ['path', 8, 0.04, 0.128755032995, 0.034102037597, -0.083280724277, -0.021107554466, 3.95424337031, 0.008702241439, 1.002205588829, 3.935104212235, -0.010436916635, 0.997354756599], ['print', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['resolve', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['suction', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['sys', 3, 0.015, 0.062995576168, 0.016684998302, -0.010944557318, -0.002773905267, 3.93739723487, -0.008143894, 0.997935924697, 3.920938063399, -0.024603065472, 0.993764336838], ['v', 7, 0.035, 0.117334252612, 0.031077131518, -0.062870633742, -0.015934603566, 3.942757368874, -0.002783759997, 0.999294454194, 3.926000443894, -0.019540684976, 0.995047400512], ['walk', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303], ['want', 6, 0.03, 0.10519673692, 0.027862391039, -0.053889114636, -0.013658231628, 3.95280762013, 0.00726649126, 1.001841697, 3.92879926933, -0.016741859541, 0.995756764663], ['x', 4, 0.02, 0.078240460109, 0.020722755843, -0.027926076424, -0.007077882478, 3.950797569879, 0.005256441008, 1.001332248439, 3.926226739584, -0.019314389286, 0.995104755303]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.01637187307, -0.019314389286, -0.024603065472, 0.040136805014], [0.995850537978, 0.995104755303, 0.993764336838, 1.010172699689], [0.000522023728, 0.005256441008, -0.008143894, 0.012175708229]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 0.040136805014, 0.012175708229], ['errors', 15, 0.026400222892, 0.001455440222], ['append', 9, -0.011681756181, -0.001348009817], ['key', 8, -0.010436916635, 0.008702241439], ['path', 8, -0.010436916635, 0.008702241439], ['limits', 7, -0.019540684976, -0.002783759997], ['v', 7, -0.019540684976, -0.002783759997], ['contract', 6, -0.016741859541, 0.00726649126], ['parent', 6, -0.016741859541, 0.00726649126], ['want', 6, -0.016741859541, 0.00726649126]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.024603065472, -0.008143894], ['cols', 3, -0.024603065472, -0.008143894], ['freeze', 3, -0.024603065472, -0.008143894], ['isinstance', 3, -0.024603065472, -0.008143894], ['items', 3, -0.024603065472, -0.008143894], ['json', 3, -0.024603065472, -0.008143894], ['missing', 3, -0.024603065472, -0.008143894], ['resolve', 3, -0.024603065472, -0.008143894], ['sys', 3, -0.024603065472, -0.008143894], ['Path', 4, -0.019314389286, 0.005256441008]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-grassberger" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

