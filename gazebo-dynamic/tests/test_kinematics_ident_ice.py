"""Identifier-ice parity for kinematics.py (Issue #5690, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Incidence: ordered sequence in m=10 contiguous near-equal blocks
(first N%10 one extra; m=N size1 if N<10; m=0 if N==0), g_i blocks
containing i, Q_k=#{g_i==k}. Incidence pin [m,block sizes,Q_1..Q_10,
type shares,cumulative shares,g mean/median/pop-std,Q_1/V,Q_m/V,
sum g_i,full incidence-of-incidences [k,Q_k] k=1..m].
Indices [incidence,ice_rows,pairs,comparators,pairs_vs,shares]:
ice_rows t in 3,5,10 [t,S_infreq,S_freq,n_infreq,C_ice,gamma2,S_ice,
unseen,completeness,unseen share,infreq type share,infreq incidence
share,freq type share,freq incidence share] S_infreq=#{g_i<=t},
S_freq=#{g_i>t}, n_infreq=sum g_i over g_i<=t, C_ice=1-Q_1/n_infreq,
gamma2=max(S_infreq/C_ice*(sum k(k-1)Q_k k=1..t)/(n_infreq(n_infreq-1))-1,0)
(0.0 if C_ice<=0 or n_infreq<2), S_ice=S_freq+S_infreq/C_ice+(Q_1/C_ice)gamma2
(V if C_ice<=0); primary S_ice(5); pairs diffs then ratios among
S_ice(3),S_ice(5),S_ice(10),V; comparators [Chao2,Chao2_bc,
incidence jackknife-1,jackknife-2 (0.0 if m<2),incidence bootstrap,
abundance ACE(10),Chao1,Chao1_bc,Good-Turing 1-V_1/N,Margalef,
Menhinick,TTR] Chao2=V+((m-1)/m)Q_1^2/(2Q_2) if Q_2>0 else
V+((m-1)/m)Q_1(Q_1-1)/2, Chao2_bc=V+((m-1)/m)Q_1(Q_1-1)/(2(Q_2+1)),
jack1 V+Q_1(m-1)/m, jack2 V+Q_1(2m-3)/m-Q_2(m-2)^2/(m(m-1)),
boot V+sum(1-g_i/m)^m, ACE/Chao1 as identifier-ace/chao1 tickets,
Margalef (V-1)/ln N, Menhinick V/sqrt N; pairs_vs diffs then ratios
S_ice(5) vs each comparator; shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,g_i,loo S_ice(5),delta,ratio,
lot S_ice(5),delta,ratio] loo=remove LAST occurrence, rebuild
blocks/incidence (N-1); lot=exclude all occurrences, rebuild
(N-f_i,V-1); aggregate count + mean/median/min/max of rounded
lot delta, lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl g_i,lot delta/ratio,loo delta.
Zero identifier-ice anchors in repo Markdown (code search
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
    def blocks(s):
        N=len(s)
        if N==0: return 0,[]
        if N<10: return N,[1]*N
        base,extra=divmod(N,10)
        return 10,[base+1 if i<extra else base for i in range(10)]
    def incidence(s):
        m,sizes=blocks(s); g={}; pos=0
        for size in sizes:
            for v in set(s[pos:pos+size]): g[v]=g.get(v,0)+1
            pos+=size
        return m,sizes,g
    def ice_raw(s,t=5):
        V=len(set(s)); m,sizes,g=incidence(s)
        Q=lambda k: sum(1 for x in g.values() if x==k)
        q1=Q(1)
        s_in=sum(1 for x in g.values() if x<=t); s_fr=V-s_in
        n_in=sum(x for x in g.values() if x<=t)
        c=1-div(q1,n_in) if n_in>0 else 0.0
        if c<=0 or n_in<2: gamma=0.0
        else:
            ss=sum(k*(k-1)*Q(k) for k in range(1,t+1))
            gamma=max(s_in/c * ss/(n_in*(n_in-1)) - 1, 0.0)
        s_ice=float(V) if c<=0 else s_fr + s_in/c + (q1/c)*gamma
        return s_in,s_fr,n_in,c,gamma,s_ice,m,g,q1
    def ace_raw(fr,t=10):
        V=len(fr); v1=sum(1 for f in fr.values() if f==1)
        s_rare=sum(1 for f in fr.values() if f<=t); s_abund=V-s_rare
        n_rare=sum(f for f in fr.values() if f<=t)
        c=1-div(v1,n_rare) if n_rare>0 else 0.0
        if c<=0 or n_rare<2: gamma=0.0
        else:
            ss=sum(k*(k-1)*sum(1 for f in fr.values() if f==k) for k in range(1,t+1))
            gamma=max(s_rare/c * ss/(n_rare*(n_rare-1)) - 1, 0.0)
        return float(V) if c<=0 else s_abund + s_rare/c + (v1/c)*gamma
    m,sizes,gmap=incidence(seq)
    gvals=list(gmap.values()); sum_g=sum(gvals)
    Qlist=[sum(1 for x in gvals if x==k) for k in range(1,11)]
    cum=[]; acc=0
    for x in Qlist: acc+=x; cum.append(r(div(acc,n)))
    incidence_pin=[m,sizes,Qlist,[r(div(x,n)) for x in Qlist],cum,
        r(mean(gvals)),r(q(gvals,0.5)),r(pstd(gvals)),
        r(div(Qlist[0] if Qlist else 0,n)),
        r(div(sum(1 for x in gvals if x==m),n)) if m>0 else 0.0,
        sum_g,[[k,sum(1 for x in gvals if x==k)] for k in range(1,m+1)]]
    ice_rows=[]; ice_vals=[]
    for t in (3,5,10):
        s_in,s_fr,n_in,c,gamma,s_ice,_,_,_=ice_raw(seq,t)
        ice_vals.append(s_ice)
        ice_rows.append([t,s_in,s_fr,n_in,r(c),r(gamma),r(s_ice),
            r(s_ice-n),r(div(n,s_ice)),r(div(s_ice-n,s_ice)),
            r(div(s_in,n)),r(div(n_in,sum_g)),
            r(div(s_fr,n)),r(div(sum_g-n_in,sum_g))])
    vals4=ice_vals+[float(n)]
    pairs=[r(vals4[i]-vals4[j]) for i in range(4) for j in range(i+1,4)]+[r(div(vals4[i],vals4[j])) for i in range(4) for j in range(i+1,4)]
    Q1=Qlist[0]; Q2=Qlist[1]
    chao2=n + div(m-1,m)*(Q1*Q1/(2*Q2) if Q2>0 else Q1*(Q1-1)/2) if m>0 else 0.0
    chao2bc=n + div(m-1,m)*Q1*(Q1-1)/(2*(Q2+1)) if m>0 else 0.0
    jack1=n + div(Q1*(m-1),m) if m>0 else 0.0
    jack2=(n + Q1*(2*m-3)/m - Q2*(m-2)**2/(m*(m-1))) if m>=2 else 0.0
    boot=n + sum((1-div(x,m))**m for x in gvals) if m>0 else 0.0
    ace10=ace_raw(freq,10)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[chao2,chao2bc,jack1,jack2,boot,ace10,Sc,Sbc,1-div(V1,total),marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    ice5=ice_vals[1]
    pairs_vs=[r(ice5-x) for x in comps]+[r(div(ice5,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[incidence_pin,ice_rows,pairs,comparators,pairs_vs,shares]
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
        last=max(i for i,x in enumerate(seq) if x==v)
        loo_seq=seq[:last]+seq[last+1:]
        loo_ice=ice_raw(loo_seq,5)[5]
        lot_seq=[x for x in seq if x!=v]
        lot_ice=ice_raw(lot_seq,5)[5]
        per_id.append([v,f,r(div(f,total)),gmap.get(v,0),
            r(loo_ice),r(loo_ice-ice5),r(div(loo_ice,ice5)),
            r(lot_ice),r(lot_ice-ice5),r(div(lot_ice,ice5))])
    agg=[len(per_id),agg4([p[8] for p in per_id]),agg4([p[9] for p in per_id]),agg4([p[5] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[8]<-1),
           sorted(p[0] for p in per_id if -1<=p[8]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[8]<0),
           sorted(p[0] for p in per_id if 0<=p[8]<0.1),
           sorted(p[0] for p in per_id if p[8]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[8],p[9],p[5]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[8],p[9],p[5]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentIce(unittest.TestCase):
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
        self.assertEqual(self.indices, [[10, [21, 20, 20, 20, 20, 20, 20, 20, 20, 20], [18, 21, 11, 3, 2, 1, 0, 1, 1, 0], [0.310344827586, 0.362068965517, 0.189655172414, 0.051724137931, 0.034482758621, 0.01724137931, 0.0, 0.01724137931, 0.01724137931, 0.0], [0.310344827586, 0.672413793103, 0.862068965517, 0.913793103448, 0.948275862069, 0.965517241379, 0.965517241379, 0.98275862069, 1.0, 1.0], 2.379310344828, 2.0, 1.617017115544, 0.310344827586, 0.0, 138, [[1, 18], [2, 21], [3, 11], [4, 3], [5, 2], [6, 1], [7, 0], [8, 1], [9, 1], [10, 0]]], [[3, 50, 8, 93, 0.806451612903, 0.0, 70.0, 12.0, 0.828571428571, 0.171428571429, 0.862068965517, 0.673913043478, 0.137931034483, 0.326086956522], [5, 55, 3, 115, 0.84347826087, 0.0, 68.20618556701, 10.20618556701, 0.850362756953, 0.149637243047, 0.948275862069, 0.833333333333, 0.051724137931, 0.166666666667], [10, 58, 0, 138, 0.869565217391, 0.206569343066, 70.97598540146, 12.97598540146, 0.817177805591, 0.182822194409, 1.0, 1.0, 0.0, 0.0]], [1.79381443299, -0.97598540146, 12.0, -2.76979983445, 10.20618556701, 12.97598540146, 1.026299879081, 0.986249075713, 1.206896551724, 0.960975535334, 1.175968716673, 1.223723886232], [64.942857142857, 64.259090909091, 74.2, 73.666666666667, 66.861990464, 64.077539038273, 62.5, 61.882352941176, 0.940298507463, 10.748014867744, 4.09100457198, 0.28855721393], [3.263328424153, 3.947094657919, -5.99381443299, -5.460481099656, 1.34419510301, 4.128646528737, 5.70618556701, 6.323832625834, 67.265887059548, 57.458170699266, 64.11518099503, 67.91762835308, 1.050249227825, 1.061424688742, 0.919220829744, 0.925875822177, 1.020104024629, 1.064432039537, 1.091298969072, 1.102191211634, 72.536737031582, 6.345933310132, 16.672234011707, 236.369712051191], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 2, 67.639175257732, -0.567010309278, 0.991686819831, 67.914893617021, -0.291291949989, 0.995729244385], ['L1', 4, 0.019900497512, 4, 67.842105263158, -0.364080303852, 0.99466206326, 69.741573033708, 1.535387466698, 1.02251097102], ['L2', 3, 0.014925373134, 2, 68.3125, 0.10631443299, 1.001558721282, 69.592035822805, 1.385850255795, 1.020318542142], ['PHIS', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 68.032258064516, -0.173927502494, 0.997449974646], ['Rp', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 68.032258064516, -0.173927502494, 0.997449974646], ['S', 3, 0.014925373134, 3, 67.842105263158, -0.364080303852, 0.99466206326, 68.032258064516, -0.173927502494, 0.997449974646], ['ValueError', 5, 0.024875621891, 4, 67.842105263158, -0.364080303852, 0.99466206326, 68.032258064516, -0.173927502494, 0.997449974646], ['a', 3, 0.014925373134, 2, 68.531914893617, 0.325729326607, 1.004775656693, 66.663157894737, -1.543027672273, 0.977377012665], ['array', 9, 0.044776119403, 6, 67.333333333333, -0.872852233677, 0.98720274083, 67.3125, -0.89368556701, 0.986897294438], ['b', 3, 0.014925373134, 2, 68.531914893617, 0.325729326607, 1.004775656693, 66.663157894737, -1.543027672273, 0.977377012665], ['base', 3, 0.014925373134, 1, 68.421052631579, 0.214867064569, 1.003150257748, 67.340425531915, -0.865760035095, 0.987306722581], ['c', 3, 0.014925373134, 3, 68.531914893617, 0.325729326607, 1.004775656693, 68.152173913043, -0.054011653967, 0.999208112087], ['cos', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 68.032258064516, -0.173927502494, 0.997449974646], ['d', 4, 0.019900497512, 2, 69.117021276596, 0.910835709585, 1.013354151123, 69.6, 1.39381443299, 1.020435308343], ['dt', 3, 0.014925373134, 1, 68.3125, 0.10631443299, 1.001558721282, 68.739130434783, 0.532944867772, 1.007813732191], ['du', 5, 0.024875621891, 4, 68.421052631579, 0.214867064569, 1.003150257748, 70.971991015986, 2.765805448976, 1.040550654255], ['dz', 5, 0.024875621891, 3, 68.421052631579, 0.214867064569, 1.003150257748, 70.971991015986, 2.765805448976, 1.040550654255], ['e', 4, 0.019900497512, 3, 67.739583333333, -0.466602233677, 0.993158945486, 66.765957446808, -1.440228120202, 0.978884200777], ['elbows', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 67.340425531915, -0.865760035095, 0.987306722581], ['h2', 5, 0.024875621891, 2, 69.236559139785, 1.030373572775, 1.015106746759, 69.134831460674, 0.928645893664, 1.013615273834], ['i', 3, 0.014925373134, 2, 67.639175257732, -0.567010309278, 0.991686819831, 66.663157894737, -1.543027672273, 0.977377012665], ['max', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 68.274725274725, 0.068539707715, 1.001004889911], ['np', 26, 0.129353233831, 9, 67.639175257732, -0.567010309278, 0.991686819831, 68.95652173913, 0.75033617212, 1.011000998896], ['p', 15, 0.074626865672, 8, 67.639175257732, -0.567010309278, 0.991686819831, 68.827956989247, 0.621771422237, 1.009116056221], ['perp', 3, 0.014925373134, 2, 68.421052631579, 0.214867064569, 1.003150257748, 67.340425531915, -0.865760035095, 0.987306722581], ['phi', 8, 0.039800995025, 5, 67.639175257732, -0.567010309278, 0.991686819831, 69.272727272727, 1.066541705717, 1.015637023194], ['qs', 6, 0.029850746269, 3, 67.739583333333, -0.466602233677, 0.993158945486, 66.663157894737, -1.543027672273, 0.977377012665], ['r2', 5, 0.024875621891, 2, 68.421052631579, 0.214867064569, 1.003150257748, 70.813953488372, 2.607767921362, 1.038233598605], ['sin', 3, 0.014925373134, 3, 67.739583333333, -0.466602233677, 0.993158945486, 68.032258064516, -0.173927502494, 0.997449974646], ['u', 7, 0.034825870647, 5, 67.739583333333, -0.466602233677, 0.993158945486, 70.341176470588, 2.134990903578, 1.031302012945]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [0.20220095157, -0.173927502494, -1.543027672273, 2.765805448976], [1.002964554459, 0.997449974646, 0.977377012665, 1.040550654255], [-0.159806778124, -0.415341268765, -0.872852233677, 1.030373572775]])
        self.assertEqual(self.bands, [['a', 'b', 'e', 'i', 'qs'], ['A', 'PHIS', 'Rp', 'S', 'ValueError', 'array', 'base', 'cos', 'elbows', 'perp', 'sin'], ['c'], ['max'], ['L1', 'L2', 'd', 'dt', 'du', 'dz', 'h2', 'np', 'p', 'phi', 'r2', 'u']])
        self.assertEqual(self.band_counts, [5, 11, 1, 1, 12])
        self.assertEqual(self.top_elig, [['np', 26, 9, 0.75033617212, 1.011000998896, -0.567010309278], ['p', 15, 8, 0.621771422237, 1.009116056221, -0.567010309278], ['array', 9, 6, -0.89368556701, 0.986897294438, -0.872852233677], ['phi', 8, 5, 1.066541705717, 1.015637023194, -0.567010309278], ['u', 7, 5, 2.134990903578, 1.031302012945, -0.466602233677], ['qs', 6, 3, -1.543027672273, 0.977377012665, -0.466602233677], ['ValueError', 5, 4, -0.173927502494, 0.997449974646, -0.364080303852], ['du', 5, 4, 2.765805448976, 1.040550654255, 0.214867064569], ['dz', 5, 3, 2.765805448976, 1.040550654255, 0.214867064569], ['h2', 5, 2, 0.928645893664, 1.013615273834, 1.030373572775]])
        self.assertEqual(self.bot_elig, [['L2', 3, 2, 1.385850255795, 1.020318542142, 0.10631443299], ['PHIS', 3, 3, -0.173927502494, 0.997449974646, -0.466602233677], ['Rp', 3, 3, -0.173927502494, 0.997449974646, -0.466602233677], ['S', 3, 3, -0.173927502494, 0.997449974646, -0.364080303852], ['a', 3, 2, -1.543027672273, 0.977377012665, 0.325729326607], ['b', 3, 2, -1.543027672273, 0.977377012665, 0.325729326607], ['base', 3, 1, -0.865760035095, 0.987306722581, 0.214867064569], ['c', 3, 3, -0.054011653967, 0.999208112087, 0.325729326607], ['cos', 3, 3, -0.173927502494, 0.997449974646, -0.466602233677], ['dt', 3, 1, 0.532944867772, 1.007813732191, 0.10631443299]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ice" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

