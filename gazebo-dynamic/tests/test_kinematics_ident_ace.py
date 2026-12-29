"""Identifier-ace parity for kinematics.py (Issue #5660, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [ace_rows,pairs,comparators,pairs_vs,shares]: ace_rows for
t in 5,10,15 [t,S_rare,S_abund,n_rare,C_ace,gamma2,S_ace,unseen,
completeness,unseen share,rare type share,rare token share,abundant
type share,abundant token share] S_rare=#{f_i<=t}, S_abund=#{f_i>t},
n_rare=sum f_i over f_i<=t, C_ace=1-V_1/n_rare,
gamma2=max(S_rare/C_ace*(sum k(k-1)V_k k=1..t)/(n_rare(n_rare-1))-1,0)
(0.0 if C_ace<=0 or n_rare<2), S_ace=S_abund+S_rare/C_ace+(V_1/C_ace)gamma2
(V if C_ace<=0); pairs diffs then ratios among S_ace(5),S_ace(10),
S_ace(15),V; comparators [Chao1 S_c,S_bc,Good-Turing 1-V_1/N,V_1/N,
jackknife-1,jackknife-2 (0.0 if N<2),bootstrap,Margalef,Menhinick,TTR]
S_c=V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
S_bc=V+V_1(V_1-1)/(2(V_2+1)), jack1 V+V_1(N-1)/N,
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), boot V+sum(1-p_i)^N,
Margalef (V-1)/ln N, Menhinick V/sqrt N; pairs_vs diffs then ratios
S_ace(10) vs each comparator; shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_ace(10),delta,ratio,
lot S_ace(10),delta,ratio] loo=leave-one-occurrence-out (f_i-1,N-1,V),
lot=leave-one-type-out (excluded,N-f_i,V-1); aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio, loo delta.
Zero identifier-ace anchors in repo Markdown (code search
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
    def vk(k,fr=None):
        fr=freq if fr is None else fr
        return sum(1 for f in fr.values() if f==k)
    V1,V2=vk(1),vk(2)
    mu=div(total,n)
    def ace_raw(fr,t=10):
        V=len(fr); v1=sum(1 for f in fr.values() if f==1)
        s_rare=sum(1 for f in fr.values() if f<=t)
        s_abund=V-s_rare
        n_rare=sum(f for f in fr.values() if f<=t)
        c=1-div(v1,n_rare) if n_rare>0 else 0.0
        if c<=0 or n_rare<2:
            gamma=0.0
        else:
            s=sum(k*(k-1)*sum(1 for f in fr.values() if f==k) for k in range(1,t+1))
            gamma=max(s_rare/c * s/(n_rare*(n_rare-1)) - 1, 0.0)
        s_ace=float(V) if c<=0 else s_abund + s_rare/c + (v1/c)*gamma
        return s_rare,s_abund,n_rare,c,gamma,s_ace
    ace_rows=[]; ace_vals=[]
    for t in (5,10,15):
        s_rare,s_abund,n_rare,c,gamma,s_ace=ace_raw(freq,t)
        ace_vals.append(s_ace)
        ace_rows.append([t,s_rare,s_abund,n_rare,r(c),r(gamma),r(s_ace),
            r(s_ace-n),r(div(n,s_ace)),r(div(s_ace-n,s_ace)),
            r(div(s_rare,n)),r(div(n_rare,total)),
            r(div(s_abund,n)),r(div(total-n_rare,total))])
    vals4=ace_vals+[float(n)]
    pairs=[r(vals4[i]-vals4[j]) for i in range(4) for j in range(i+1,4)]+[r(div(vals4[i],vals4[j])) for i in range(4) for j in range(i+1,4)]
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    Sj1=n + div(V1*(total-1),total)
    Sj2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    Sboot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,1-div(V1,total),div(V1,total),Sj1,Sj2,Sboot,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    ace10=ace_vals[1]
    pairs_vs=[r(ace10-x) for x in comps]+[r(div(ace10,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[ace_rows,pairs,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=vk(k);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo=dict(freq);loo[v]=f-1
        loo_ace=ace_raw(loo,10)[5]
        lot={k2:f2 for k2,f2 in freq.items() if k2!=v}
        lot_ace=ace_raw(lot,10)[5]
        per_id.append([v,f,r(div(f,total)),
            r(loo_ace),r(loo_ace-ace10),r(div(loo_ace,ace10)),
            r(lot_ace),r(lot_ace-ace10),r(div(lot_ace,ace10))])
    agg=[len(per_id),agg4([p[7] for p in per_id]),agg4([p[8] for p in per_id]),agg4([p[4] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[7]<-1),
           sorted(p[0] for p in per_id if -1<=p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<0),
           sorted(p[0] for p in per_id if 0<=p[7]<0.1),
           sorted(p[0] for p in per_id if p[7]>=0.1)]
    top_elig=[[p[0],p[1],p[7],p[8],p[4]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8],p[4]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
    ttr=r(div(n,total))
    if n==0 or total==0:
        return (indices,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,
            eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
            agg,bands,[len(b) for b in bands],top_elig,bot_elig,
            ttr,r(mu),r(q(fs,0.5)),r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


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


class TestKinematicsIdentAce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[[5, 52, 6, 130, 0.907692307692, 0.0, 63.28813559322, 5.28813559322, 0.916443492234, 0.083556507766, 0.896551724138, 0.646766169154, 0.103448275862, 0.353233830846], [10, 56, 2, 160, 0.925, 0.118476967534, 64.077539038273, 6.077539038273, 0.905153363729, 0.094846636271, 0.965517241379, 0.796019900498, 0.034482758621, 0.203980099502], [15, 57, 1, 175, 0.931428571429, 0.366617304845, 66.919609448917, 8.919609448917, 0.866711573448, 0.133288426552, 0.98275862069, 0.870646766169, 0.01724137931, 0.129353233831]], [-0.789403445053, -3.631473855697, 5.28813559322, -2.842070410644, 6.077539038273, 8.919609448917, 0.987680496834, 0.945733785872, 1.091174751607, 0.957530080733, 1.104785155832, 1.153786369809], [62.5, 61.882352941176, 0.940298507463, 0.059701492537, 69.940298507463, 66.059303482587, 65.382883441714, 10.748014867744, 4.09100457198, 0.28855721393], [1.577539038273, 2.195186097097, 63.137240530811, 64.017837545736, -5.862759469189, -1.981764444314, -1.30534440344, 53.329524170529, 59.986534466293, 63.788981824343, 1.025240624612, 1.035473539592, 68.145954215307, 1073.298778891079, 0.91617480059, 0.970000221924, 0.98003538029, 5.961802232948, 15.663032859253, 222.061816322292], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 64.112706203639, 0.035167165365, 1.000548822035, 63.254928315412, -0.822610722861, 0.987162260986], ['L1', 4, 0.019900497512, 64.112706203639, 0.035167165365, 1.000548822035, 63.254928315412, -0.822610722861, 0.987162260986], ['L2', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['PHIS', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['Rp', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['S', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['ValueError', 5, 0.024875621891, 64.050116249031, -0.027422789242, 0.999572037415, 63.226640492375, -0.850898545899, 0.986720798603], ['a', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['array', 9, 0.044776119403, 63.799756430601, -0.277782607672, 0.995664898936, 62.398436933906, -1.679102104367, 0.973795777279], ['b', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['base', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['c', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['cos', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['d', 4, 0.019900497512, 64.112706203639, 0.035167165365, 1.000548822035, 63.254928315412, -0.822610722861, 0.987162260986], ['dt', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['du', 5, 0.024875621891, 64.050116249031, -0.027422789242, 0.999572037415, 63.226640492375, -0.850898545899, 0.986720798603], ['dz', 5, 0.024875621891, 64.050116249031, -0.027422789242, 0.999572037415, 63.226640492375, -0.850898545899, 0.986720798603], ['e', 4, 0.019900497512, 64.112706203639, 0.035167165365, 1.000548822035, 63.254928315412, -0.822610722861, 0.987162260986], ['elbows', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['h2', 5, 0.024875621891, 64.050116249031, -0.027422789242, 0.999572037415, 63.226640492375, -0.850898545899, 0.986720798603], ['i', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['max', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['np', 26, 0.129353233831, 64.077539038273, 0.0, 1.0, 63.077539038273, -1.0, 0.984393907522], ['p', 15, 0.074626865672, 64.077539038273, 0.0, 1.0, 63.077539038273, -1.0, 0.984393907522], ['perp', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['phi', 8, 0.039800995025, 63.862346385209, -0.215192653065, 0.996641683556, 62.718853899176, -1.358685139098, 0.978796234071], ['qs', 6, 0.029850746269, 63.987526294424, -0.09001274385, 0.998595252795, 63.129837294966, -0.947701743308, 0.985210078952], ['r2', 5, 0.024875621891, 64.050116249031, -0.027422789242, 0.999572037415, 63.226640492375, -0.850898545899, 0.986720798603], ['sin', 3, 0.014925373134, 64.175296158246, 0.097757119973, 1.001525606655, 63.2175066313, -0.860032406974, 0.986578254723], ['u', 7, 0.034825870647, 63.924936339816, -0.152602698457, 0.997618468175, 62.961592528174, -1.115946510099, 0.982584435563]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.918228574081, -0.860032406974, -1.679102104367, -0.822610722861], [0.985670039957, 0.986578254723, 0.973795777279, 0.987162260986], [0.024477360393, 0.066462142669, -0.277782607672, 0.097757119973]])
        self.assertEqual(self.bands, [['array', 'phi', 'u'], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'qs', 'r2', 'sin'], [], [], []])
        self.assertEqual(self.band_counts, [3, 27, 0, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, -1.0, 0.984393907522, 0.0], ['p', 15, -1.0, 0.984393907522, 0.0], ['array', 9, -1.679102104367, 0.973795777279, -0.277782607672], ['phi', 8, -1.358685139098, 0.978796234071, -0.215192653065], ['u', 7, -1.115946510099, 0.982584435563, -0.152602698457], ['qs', 6, -0.947701743308, 0.985210078952, -0.09001274385], ['ValueError', 5, -0.850898545899, 0.986720798603, -0.027422789242], ['du', 5, -0.850898545899, 0.986720798603, -0.027422789242], ['dz', 5, -0.850898545899, 0.986720798603, -0.027422789242], ['h2', 5, -0.850898545899, 0.986720798603, -0.027422789242]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['PHIS', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['Rp', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['S', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['a', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['b', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['base', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['c', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['cos', 3, -0.860032406974, 0.986578254723, 0.097757119973], ['dt', 3, -0.860032406974, 0.986578254723, 0.097757119973]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ace" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

