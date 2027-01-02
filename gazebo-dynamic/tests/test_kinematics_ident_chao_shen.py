"""Identifier-chao-shen parity for kinematics.py (Issue #5870, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Chao-Shen: coverage C=1-V_1/N (0 if N=0), uncovered 1-C,
q_i=C*p_i, d_i=1-(1-q_i)^N, t_i=-q_i*ln(q_i)/d_i
(0 if q_i<=0 or d_i<=0), primary H_cs=sum t_i nats.
Indices [core,variants,successive,extra,sens,comparators,pairs_vs,shares]:
core [C,1-C,H_cs,bits H/ln2,log10 H/ln10,exp(H),exp(H)/V,
evenness H/lnV (0 if V<=1),redundancy 1-evenness,lnV (0 if V<=1),
gap lnV-H,sum q_i,sum t_i/H_cs].
variants C scaled 0.5/0.75/0.9/1.0 (cap scaled C at 1.0,
q/d/t/H recomputed): [scale,C_scaled,H,exp(H),evenness,
H-H_cs,H/H_cs]; successive diff,ratio across scaled chain.
extra [label,H,exp(H),evenness,diff,ratio vs primary] for
no_detection -sum q_i ln q_i and no_coverage_shannon -sum p_i ln p_i.
sens: V_1+1 and max(V_1-1,0), N/V/frequencies unchanged,
C recomputed: [delta,C_new,H_new,delta vs primary,ratio].
comparators entropy then richness:
[Shannon H, Miller-Madow H+(V-1)/(2N) (H if N=0),
jackknife entropy N*H-(N-1)*occurrence-weighted mean
leave-one-occurrence Shannon H (rebuilt; H if N<=1),
Simpson sum p_i^2, Gini-Simpson 1-sum p_i^2,
inverse Simpson 1/sum p_i^2, Renyi H_2=-ln(sum p_i^2),
Berger-Parker max p_i,
Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)),
Zelterman lambda_z=2V_2/V_1 (0 if V_1=0), q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Chao-Lee S_cl=V/C+N(1-C)/C*max(gamma2_raw,0),
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1)
(fallback V if C<=0),
Efron-Thisted S_10(1.0)=V+sum (-1)^(k+1)V_k k<=10,
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (V if C<=0),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios H_cs vs entropy comparators,
then diffs then ratios exp(H_cs) vs richness comparators;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,summed t_i for f_i==k (aggregated f_i>10),
that sum / H_cs].
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,d_i,t_i,t_i/H_cs,
loo H_cs,delta,ratio,lot H_cs,delta,ratio]
loo=remove one occurrence (N,V,spectrum,C rebuilt),
lot=exclude type entirely (rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,inf);
top/bottom-10 eligible by f_i incl t_i,lot delta,loo delta.
Zero identifier-chao-shen anchors in repo Markdown (code search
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
        v=round(x,12); return 0.0 if v==0 else v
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
    c0=collections.Counter(freq.values())
    Vk={k:c0.get(k,0) for k in range(1,11)}
    V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    def cs(fr,C=None):
        NN=sum(fr.values()); VV=len(fr); cc=collections.Counter(fr.values())
        if C is None: C=1-div(cc.get(1,0),NN) if NN>0 else 0.0
        terms={}
        for v,f in fr.items():
            qq=C*div(f,NN); d=1-(1-qq)**NN if NN>0 else 0.0
            t=-qq*math.log(qq)/d if qq>0 and d>0 else 0.0
            terms[v]=(qq,d,t)
        return C,sum(t for _,_,t in terms.values()),terms
    C,primary,terms=cs(freq)
    lnV=math.log(n) if n>1 else 0.0
    even=div(primary,lnV) if n>1 else 0.0
    core=[r(C),r(1-C),r(primary),r(primary/math.log(2)),r(primary/math.log(10)),
          r(math.exp(primary)),r(div(math.exp(primary),n)),r(even),r(1-even),
          r(lnV),r(lnV-primary),r(sum(qq for qq,_,_ in terms.values())),
          r(sum(div(t,primary) for _,_,t in terms.values()))]
    variants=[]; chain=[]
    for scale in [0.5,0.75,0.9,1.0]:
        Cs=min(C*scale,1.0); _,H,_=cs(freq,Cs); chain.append(H)
        ev=div(H,lnV) if n>1 else 0.0
        variants.append([r(scale),r(Cs),r(H),r(math.exp(H)),r(ev),r(H-primary),r(div(H,primary))])
    successive=[]
    for a,b in zip(chain,chain[1:]): successive+=[r(b-a),r(div(b,a))]
    # no-detection: -sum q ln q ; no-coverage Shannon
    Hnodet=-sum(qq*math.log(qq) for qq,_,_ in terms.values() if qq>0)
    Hsh=-sum(div(f,total)*math.log(div(f,total)) for f in freq.values()) if total>0 else 0.0
    extra=[]
    for lab,H in [("no_detection",Hnodet),("no_coverage_shannon",Hsh)]:
        ev=div(H,lnV) if n>1 else 0.0
        extra.append([lab,r(H),r(math.exp(H)),r(ev),r(H-primary),r(div(H,primary))])
    sens=[]
    for delta in [1,-1]:
        v1p=V1+delta if delta>0 else max(V1-1,0)
        Cp=1-div(v1p,total) if total>0 else 0.0
        _,Hp,_=cs(freq,Cp)
        sens.append([delta,r(Cp),r(Hp),r(Hp-primary),r(div(Hp,primary))])
    # comparators
    MM=Hsh+div(n-1,2*total) if total>0 else Hsh
    # jackknife entropy weighted by occurrence
    loo_H={}
    for v,f in freq.items():
        fr=dict(freq); fr[v]=f-1
        if fr[v]==0: del fr[v]
        loo_H[v]=cs(fr)[1] if fr else 0.0
        # note: loo entropy for jackknife uses Shannon of rebuilt, recompute below
    def shannon(fr):
        NN=sum(fr.values())
        return -sum(div(f,NN)*math.log(div(f,NN)) for f in fr.values()) if NN>0 else 0.0
    loo_sh={}
    for v,f in freq.items():
        fr=dict(freq); fr[v]=f-1
        if fr[v]==0: del fr[v]
        loo_sh[v]=shannon(fr)
    jackH=total*Hsh-(total-1)*(sum(freq[v]*loo_sh[v] for v in freq)/total) if total>1 else Hsh
    simp=sum(div(f,total)**2 for f in freq.values()) if total>0 else 0.0
    bp=div(max(freq.values()),total) if freq and total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    # Chao-Lee
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    Set_=n+sum(((-1)**(k+1))*Vk[k] for k in range(1,11))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    ent=[Hsh,MM,jackH,simp,1-simp,div(1,simp),-math.log(simp) if simp>0 else 0.0,bp]
    rich=[Sc,Sbc,lam,qz,Sz,Scb,Scl,float(Set_),jack1,jack2,boot,GT,marg,menh,div(n,total)]
    comparators=[r(x) for x in ent+rich]
    eff=math.exp(primary)
    pairs_vs=([r(primary-x) for x in ent]+[r(div(primary,x)) for x in ent]
              +[r(eff-x) for x in rich]+[r(div(eff,x)) for x in rich])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,successive,extra,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        tsum=sum(terms[x][2] for x,f in freq.items() if f==k)
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),r(tsum),r(div(tsum,primary))])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    t_gt=sum(terms[x][2] for x,f in freq.items() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),r(t_gt),r(div(t_gt,primary))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; qq,d,t=terms[v]
        loo=loo_H[v]
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=cs(lot_fr)[1] if lot_fr else 0.0
        per_id.append([v,f,r(div(f,total)),r(qq),r(d),r(t),r(div(t,primary)),
                       r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[11] for p in per_id]),agg4([p[12] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[11]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[11]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[11]<0),
           sorted(p[0] for p in per_id if 0<=p[11]<0.01),
           sorted(p[0] for p in per_id if p[11]>=0.01)]
    top_elig=[[p[0],p[1],p[5],p[11],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[5],p[11],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentChaoShen(unittest.TestCase):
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
        self.assertEqual(self.indices, [[0.940298507463, 0.059701492537, 3.930553880262, 5.670590591001, 1.707017861021, 50.935181849482, 0.878192790508, 0.968011093876, 0.031988906124, 4.060443010546, 0.129889130284, 0.940298507463, 1.0], [[0.5, 0.470149253731, 2.873269085933, 17.694769473444, 0.707624532217, -1.057284794329, 0.731008700927], [0.75, 0.705223880597, 3.39822114265, 29.910845567892, 0.836908961368, -0.532332737612, 0.864565464861], [0.9, 0.846268656716, 3.718105376755, 41.186287642849, 0.915689585372, -0.212448503508, 0.945949474303], [1.0, 0.940298507463, 3.930553880262, 50.935181849482, 0.968011093876, 0.0, 1.0]], [0.524952056717, 1.182702016768, 0.319884234105, 1.094132847945, 0.212448503508, 1.057138914038], [['no_detection', 3.546884367012, 34.705020761245, 0.87352152408, -0.38366951325, 0.902387926756], ['no_coverage_shannon', 3.710525481442, 40.875280085633, 0.913822819777, -0.22002839882, 0.94402101955]], [[1, 0.935323383085, 3.919346714551, -0.011207165711, 0.997148705742], [-1, 0.945273631841, 3.941756638096, 0.011202757834, 1.002850172819]], [3.710525481442, 3.852316526218, 3.898681830966, 0.037895101606, 0.962104898394, 26.388634879164, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 2.666666666667, 0.930516548777, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [0.22002839882, 0.078237354044, 0.031872049296, 3.892658778656, 2.968448981868, -22.458080998902, 0.657620459802, 3.801200646431, 1.059298447058, 1.020309170732, 1.008175083446, 103.721951219117, 4.085369367545, 0.148948738662, 1.200926928635, 30.386204997411, -11.564818150518, -10.947171091695, 48.268515182815, 50.004665300705, -11.395789132408, -61.532903256901, -24.029192048225, -19.064818150518, -19.005116657981, -15.124121633105, -14.447701592232, -10.747357833058, 40.187166981738, 46.844177277502, 50.646624635551, 0.814962909592, 0.823097045096, 19.100693193556, 54.738609341678, 0.817172924585, 0.452885650194, 0.679458510772, 0.727645454993, 0.728266577874, 0.771052359989, 0.779029298928, 0.825763370179, 4.739031577109, 12.45053163674, 176.51675089217], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.493436242515, 0.12553860284], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.823886977333, 0.209610910429], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.953784614501, 0.242659086621], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.304630851388, 0.07750328851], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.443011248433, 0.112709623612], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.100621241764, 0.025599761466], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.112098519116, 0.028519776736], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.123013873363, 0.031296829177], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.133390266952, 0.033936760827], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.442680044899, 0.11262535978]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.018712408109, 0.977558195402, 0.076157712847, 0.019375822128, 3.931797605105, 0.001243724843, 1.00031642483, 3.909384086612, -0.02116979365, 0.994614043136], ['L1', 4, 0.019900497512, 0.018712408109, 0.977558195402, 0.076157712847, 0.019375822128, 3.931797605105, 0.001243724843, 1.00031642483, 3.909384086612, -0.02116979365, 0.994614043136], ['L2', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['PHIS', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['Rp', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['S', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['ValueError', 5, 0.024875621891, 0.023390510136, 0.991411665422, 0.088602249687, 0.022541924722, 3.931926222649, 0.001372342387, 1.000349147329, 3.910776257822, -0.01977762244, 0.994968235256], ['a', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['array', 9, 0.044776119403, 0.042102918245, 0.999824171656, 0.133390266952, 0.033936760827, 3.934004260792, 0.00345038053, 1.000877835703, 3.921939620858, -0.008614259405, 0.997808385366], ['b', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['base', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['c', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['cos', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['d', 4, 0.019900497512, 0.018712408109, 0.977558195402, 0.076157712847, 0.019375822128, 3.931797605105, 0.001243724843, 1.00031642483, 3.909384086612, -0.02116979365, 0.994614043136], ['dt', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['du', 5, 0.024875621891, 0.023390510136, 0.991411665422, 0.088602249687, 0.022541924722, 3.931926222649, 0.001372342387, 1.000349147329, 3.910776257822, -0.01977762244, 0.994968235256], ['dz', 5, 0.024875621891, 0.023390510136, 0.991411665422, 0.088602249687, 0.022541924722, 3.931926222649, 0.001372342387, 1.000349147329, 3.910776257822, -0.01977762244, 0.994968235256], ['e', 4, 0.019900497512, 0.018712408109, 0.977558195402, 0.076157712847, 0.019375822128, 3.931797605105, 0.001243724843, 1.00031642483, 3.909384086612, -0.02116979365, 0.994614043136], ['elbows', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['h2', 5, 0.024875621891, 0.023390510136, 0.991411665422, 0.088602249687, 0.022541924722, 3.931926222649, 0.001372342387, 1.000349147329, 3.910776257822, -0.01977762244, 0.994968235256], ['i', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['max', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['np', 26, 0.129353233831, 0.121630652707, 0.999999999995, 0.256247355675, 0.065193701316, 3.939135848794, 0.008581968532, 1.002183399285, 4.056464862783, 0.125910982521, 1.032033903199], ['p', 15, 0.074626865672, 0.070171530408, 0.999999554374, 0.186432689225, 0.047431658464, 3.936482063916, 0.005928183654, 1.001508231113, 3.955504720099, 0.024950839837, 1.006347919555], ['perp', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['phi', 8, 0.039800995025, 0.037424816217, 0.999531869602, 0.123013873363, 0.031296829177, 3.933462781939, 0.002908901677, 1.00074007424, 3.918218628566, -0.012335251696, 0.996861701411], ['qs', 6, 0.029850746269, 0.028068612163, 0.996728423164, 0.100621241764, 0.025599761466, 3.932353930023, 0.001800049761, 1.000457963385, 3.91264444266, -0.017909437602, 0.995443533368], ['r2', 5, 0.024875621891, 0.023390510136, 0.991411665422, 0.088602249687, 0.022541924722, 3.931926222649, 0.001372342387, 1.000349147329, 3.910776257822, -0.01977762244, 0.994968235256], ['sin', 3, 0.014925373134, 0.014034306082, 0.941625571451, 0.063585640967, 0.016177272441, 3.932278113986, 0.001724233724, 1.000438674491, 3.908159261941, -0.022394618321, 0.994302426833], ['u', 7, 0.034825870647, 0.03274671419, 0.99875953945, 0.112098519116, 0.028519776736, 3.932898224566, 0.002344344304, 1.000596441208, 3.915115342468, -0.015438537794, 0.996072172456]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.014097407525, -0.021782205985, -0.022394618321, 0.125910982521], [0.996413378889, 0.994458234984, 0.994302426833, 1.032033903199], [0.002090464854, 0.001724233724, 0.001243724843, 0.008581968532]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], ['array'], [], ['np', 'p']])
        self.assertEqual(self.band_counts, [0, 27, 1, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, 0.256247355675, 0.125910982521, 0.008581968532], ['p', 15, 0.186432689225, 0.024950839837, 0.005928183654], ['array', 9, 0.133390266952, -0.008614259405, 0.00345038053], ['phi', 8, 0.123013873363, -0.012335251696, 0.002908901677], ['u', 7, 0.112098519116, -0.015438537794, 0.002344344304], ['qs', 6, 0.100621241764, -0.017909437602, 0.001800049761], ['ValueError', 5, 0.088602249687, -0.01977762244, 0.001372342387], ['du', 5, 0.088602249687, -0.01977762244, 0.001372342387], ['dz', 5, 0.088602249687, -0.01977762244, 0.001372342387], ['h2', 5, 0.088602249687, -0.01977762244, 0.001372342387]])
        self.assertEqual(self.bot_elig, [['L2', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['PHIS', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['Rp', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['S', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['a', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['b', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['base', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['c', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['cos', 3, 0.063585640967, -0.022394618321, 0.001724233724], ['dt', 3, 0.063585640967, -0.022394618321, 0.001724233724]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-shen" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

