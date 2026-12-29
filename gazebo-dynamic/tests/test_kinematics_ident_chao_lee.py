"""Identifier-chao-lee parity for kinematics.py (Issue #5840, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Chao-Lee: coverage C=1-V_1/N (0 if N=0), uncovered 1-C,
coverage-only V/C (fallback V if C<=0), pair sum P=sum f_i(f_i-1),
gamma2_raw=(V/C)P/(N(N-1))-1 (0 if N<=1 or C<=0),
gamma2=max(gamma2_raw,0), gamma=sqrt(gamma2),
H=N(1-C)/C*gamma2 (0 if C<=0), primary S_cl=V/C+H (fallback V if C<=0),
unseen U_cl=S_cl-V.
Indices [core,variants,successive,sens,comparators,pairs_vs,shares]:
core [C,1-C,V/C,P,gamma2_raw,gamma2,gamma,H,S_cl,U_cl,U_cl/S_cl,
V/S_cl,log S_cl (0 if S_cl<=0),H/S_cl,H/U_cl,(V/C)/S_cl].
variants raw/halved/doubled gamma2: [label,S,S-V,V/S,S-S_cl,S/S_cl]
(raw uses gamma2_raw untruncated; halved/doubled use gamma2/2,2*gamma2;
S=V/C+N(1-C)/C*g, fallback V if C<=0).
successive diff,ratio across coverage-only->halved->primary->doubled.
sens: primary recomputed at (V_1+1),(max(V_1-1,0)),(V_2+1),
(max(V_2-1,0)),(V_3+1),(max(V_3-1,0)), V,N unchanged,
P adjusted by actual delta*k*(k-1), C recomputed from changed V_1,
[k,delta,C_new,gamma2_new,S_new,delta vs primary,ratio] each.
comparators [Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), lambda_z=2V_2/V_1 (0 if V_1=0),
q_z=1-exp(-lambda_z), S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Efron-Thisted S_10(1.0)=V+sum (-1)^(k+1)V_k k<=10,
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (=coverage-only),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios primary vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,pair contribution k(k-1)V_k
(aggregated sum f_i(f_i-1) for f_i>10),pair share of P].
Eligible f_i>=3: per-id [id,f_i,p_i,pair f_i(f_i-1),pair/P,
loo primary,delta,ratio,lot primary,delta,ratio]
loo=remove one occurrence (N,V,spectrum,P rebuilt),
lot=exclude type entirely (N,V,spectrum,P rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-lee anchors in repo Markdown (code search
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
    V1,V2,V3=Vk[1],Vk[2],Vk[3]
    mu=div(total,n)
    def cl(V,N,v1,P):
        # returns C,cov_only,gamma2_raw,gamma2,H,primary
        C=1-div(v1,N) if N>0 else 0.0
        if C<=0:
            return C,float(V),0.0,0.0,0.0,float(V)
        cov=V/C
        g2raw=(V/C)*P/(N*(N-1))-1 if N>1 else 0.0
        g2=max(g2raw,0.0)
        H=N*(1-C)/C*g2
        return C,cov,g2raw,g2,H,cov+H
    P=sum(f*(f-1) for f in freq.values())
    C,cov,g2raw,g2,H,primary=cl(n,total,V1,P)
    unseen=primary-n
    core=[r(C),r(1-C),r(cov),r(P),r(g2raw),r(g2),r(math.sqrt(g2)),r(H),r(primary),
          r(unseen),r(div(unseen,primary)),r(div(n,primary)),
          r(math.log(primary)) if primary>0 else 0.0,r(div(H,primary)),
          r(div(H,unseen)),r(div(cov,primary))]
    def variant(g):
        if C<=0: s=float(n)
        else: s=cov+total*(1-C)/C*g
        return s
    var_vals=[("raw",variant(g2raw)),("halved",variant(g2/2)),("doubled",variant(g2*2))]
    variants=[[lab,r(s),r(s-n),r(div(n,s)),r(s-primary),r(div(s,primary))] for lab,s in var_vals]
    chain=[cov,var_vals[1][1],primary,var_vals[2][1]]
    successive=[]
    for a,b in zip(chain,chain[1:]):
        successive+=[r(b-a),r(div(b,a))]
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            actual=vk[k]-Vk[k]
            Pp=P+actual*k*(k-1)
            Cp,covp,g2rawp,g2p,Hp,sp=cl(n,total,vk[1],Pp)
            sens.append([k,delta,r(Cp),r(g2p),r(sp),r(sp-primary),r(div(sp,primary))])
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    Set_=n+sum(((-1)**(k+1))*Vk[k] for k in range(1,11))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,lam,qz,Sz,Scb,float(Set_),jack1,jack2,boot,cov,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,successive,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v; pair=k*(k-1)*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),
                         r(pair),r(div(pair,P))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    pair_gt=sum(f*(f-1) for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),r(pair_gt),r(div(pair_gt,P))])
    def primary_of_freq(fr):
        vv=len(fr); NN=sum(fr.values()); cc=collections.Counter(fr.values())
        PP=sum(f*(f-1) for f in fr.values())
        return cl(vv,NN,cc.get(1,0),PP)[5]
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; pair=f*(f-1)
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=primary_of_freq(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=primary_of_freq(lot_fr)
        per_id.append([v,f,r(div(f,total)),r(pair),r(div(pair,P)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[9] for p in per_id]),agg4([p[10] for p in per_id]),agg4([p[6] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[9]<-1),
           sorted(p[0] for p in per_id if -1<=p[9]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[9]<0),
           sorted(p[0] for p in per_id if 0<=p[9]<0.1),
           sorted(p[0] for p in per_id if p[9]>=0.1)]
    top_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentChaoLee(unittest.TestCase):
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
        self.assertEqual(self.indices, [[0.940298507463, 0.059701492537, 61.68253968254, 1330, 1.040740740741, 1.040740740741, 1.020167016101, 13.281834215168, 74.964373897707, 16.964373897707, 0.22629914739, 0.77370085261, 4.317012985984, 0.177175283733, 0.782925105003, 0.822824716267], [['raw', 74.964373897707, 16.964373897707, 0.77370085261, 0.0, 1.0], ['halved', 68.323456790123, 10.323456790123, 0.848903183839, -6.640917107584, 0.911412358134], ['doubled', 88.246208112875, 30.246208112875, 0.65725203655, 13.281834215168, 1.177175283733]], [6.640917107584, 1.107662835249, 6.640917107584, 1.097198201314, 13.281834215168, 1.177175283733], [[1, 1, 0.935323383085, 1.051595744681, 76.626700430059, 1.662326532352, 1.022174887162], [1, -1, 0.945273631841, 1.03, 73.343842105263, -1.620531792444, 0.978382640871], [2, 1, 0.940298507463, 1.04380952381, 75.003537414966, 0.039163517259, 1.000522428391], [2, -1, 0.940298507463, 1.037671957672, 74.925210380448, -0.039163517259, 0.999477571609], [3, 1, 0.940298507463, 1.049947089947, 75.081864449483, 0.117490551776, 1.001567285174], [3, -1, 0.940298507463, 1.031534391534, 74.846883345931, -0.117490551776, 0.998432714826]], [62.5, 61.882352941176, 2.666666666667, 0.930516548777, 62.33097098189, 112.468085106383, 70.0, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [12.464373897707, 13.082020956531, 72.297707231041, 74.03385734893, 12.633402915817, -37.503711208676, 4.964373897707, 5.024075390245, 8.90507041512, 9.581490455993, 13.281834215168, 64.216359029963, 70.873369325727, 74.675816683777, 1.199429982363, 1.211401479336, 28.11164021164, 80.562107139544, 1.202682594492, 0.666539079302, 1.07091962711, 1.071833771051, 1.134804182691, 1.146544324013, 1.215325670498, 6.974718105637, 18.324197047139, 259.790330231709], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.0, 0.0], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 32, 0.024060150376], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 90, 0.067669172932], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 48, 0.036090225564], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 100, 0.075187969925], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 30, 0.022556390977], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 42, 0.031578947368], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 56, 0.042105263158], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 72, 0.054135338346], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 860, 0.646616541353]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 12, 0.009022556391, 75.139618418029, 0.175244520322, 1.002337704048, 74.394055544789, -0.570318352918, 0.99239214145], ['L1', 4, 0.019900497512, 12, 0.009022556391, 75.139618418029, 0.175244520322, 1.002337704048, 74.394055544789, -0.570318352918, 0.99239214145], ['L2', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['PHIS', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['Rp', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['S', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['ValueError', 5, 0.024875621891, 20, 0.015037593985, 75.100036169985, 0.135662272278, 1.001809689926, 74.536716591537, -0.42765730617, 0.994295192717], ['a', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['array', 9, 0.044776119403, 72, 0.054135338346, 74.941707177808, -0.022666719899, 0.999697633439, 74.696823734729, -0.267550162978, 0.996430969152], ['b', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['base', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['c', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['cos', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['d', 4, 0.019900497512, 12, 0.009022556391, 75.139618418029, 0.175244520322, 1.002337704048, 74.394055544789, -0.570318352918, 0.99239214145], ['dt', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['du', 5, 0.024875621891, 20, 0.015037593985, 75.100036169985, 0.135662272278, 1.001809689926, 74.536716591537, -0.42765730617, 0.994295192717], ['dz', 5, 0.024875621891, 20, 0.015037593985, 75.100036169985, 0.135662272278, 1.001809689926, 74.536716591537, -0.42765730617, 0.994295192717], ['e', 4, 0.019900497512, 12, 0.009022556391, 75.139618418029, 0.175244520322, 1.002337704048, 74.394055544789, -0.570318352918, 0.99239214145], ['elbows', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['h2', 5, 0.024875621891, 20, 0.015037593985, 75.100036169985, 0.135662272278, 1.001809689926, 74.536716591537, -0.42765730617, 0.994295192717], ['i', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['max', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['np', 26, 0.129353233831, 650, 0.488721804511, 74.268808961057, -0.69556493665, 0.99072139337, 65.919609448917, -9.04476444879, 0.879345828178], ['p', 15, 0.074626865672, 210, 0.157894736842, 74.704213689543, -0.260160208164, 0.996529548709, 73.54343285021, -1.420941047497, 0.981045115518], ['perp', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['phi', 8, 0.039800995025, 56, 0.042105263158, 74.981289425853, 0.016915528145, 1.000225647561, 74.721150911144, -0.243222986563, 0.996755485654], ['qs', 6, 0.029850746269, 30, 0.022556390977, 75.060453921941, 0.096080024234, 1.001281675805, 74.639687812555, -0.324686085153, 0.995668794812], ['r2', 5, 0.024875621891, 20, 0.015037593985, 75.100036169985, 0.135662272278, 1.001809689926, 74.536716591537, -0.42765730617, 0.994295192717], ['sin', 3, 0.014925373134, 6, 0.004511278195, 75.179200666074, 0.214826768367, 1.00286571817, 74.213002530148, -0.751371367559, 0.989976954005], ['u', 7, 0.034825870647, 42, 0.031578947368, 75.020871673897, 0.05649777619, 1.000753661683, 74.701627985406, -0.262745912301, 0.99649505627]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.90846803664, -0.751371367559, -9.04476444879, -0.243222986563], [0.987881336301, 0.989976954005, 0.879345828178, 0.996755485654], [0.126426414401, 0.195035644344, -0.69556493665, 0.214826768367]])
        self.assertEqual(self.bands, [['np', 'p'], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], []])
        self.assertEqual(self.band_counts, [2, 28, 0, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, -9.04476444879, 0.879345828178, -0.69556493665], ['p', 15, -1.420941047497, 0.981045115518, -0.260160208164], ['array', 9, -0.267550162978, 0.996430969152, -0.022666719899], ['phi', 8, -0.243222986563, 0.996755485654, 0.016915528145], ['u', 7, -0.262745912301, 0.99649505627, 0.05649777619], ['qs', 6, -0.324686085153, 0.995668794812, 0.096080024234], ['ValueError', 5, -0.42765730617, 0.994295192717, 0.135662272278], ['du', 5, -0.42765730617, 0.994295192717, 0.135662272278], ['dz', 5, -0.42765730617, 0.994295192717, 0.135662272278], ['h2', 5, -0.42765730617, 0.994295192717, 0.135662272278]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['PHIS', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['Rp', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['S', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['a', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['b', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['base', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['c', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['cos', 3, -0.751371367559, 0.989976954005, 0.214826768367], ['dt', 3, -0.751371367559, 0.989976954005, 0.214826768367]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-lee" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

