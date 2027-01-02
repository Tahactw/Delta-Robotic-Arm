"""Identifier-ice parity for hw_interface_check.py (Issue #5689, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentIce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[10, [20, 20, 20, 20, 20, 20, 20, 20, 20, 20], [27, 20, 7, 3, 0, 1, 1, 0, 0, 0], [0.457627118644, 0.338983050847, 0.118644067797, 0.050847457627, 0.0, 0.016949152542, 0.016949152542, 0.0, 0.0, 0.0], [0.457627118644, 0.796610169492, 0.915254237288, 0.966101694915, 0.966101694915, 0.983050847458, 1.0, 1.0, 1.0, 1.0], 1.915254237288, 2.0, 1.211360568489, 0.457627118644, 0.0, 113, [[1, 27], [2, 20], [3, 7], [4, 3], [5, 0], [6, 1], [7, 1], [8, 0], [9, 0], [10, 0]]], [[3, 54, 5, 88, 0.693181818182, 0.0, 82.901639344262, 23.901639344262, 0.711686770813, 0.288313229187, 0.915254237288, 0.778761061947, 0.084745762712, 0.221238938053], [5, 57, 2, 100, 0.73, 0.0, 80.082191780822, 21.082191780822, 0.736743072186, 0.263256927814, 0.966101694915, 0.884955752212, 0.033898305085, 0.115044247788], [10, 59, 0, 113, 0.761061946903, 0.163828903654, 83.335371919184, 24.335371919184, 0.707982680598, 0.292017319402, 1.0, 1.0, 0.0, 0.0]], [2.81944756344, -0.433732574922, 23.901639344262, -3.253180138362, 21.082191780822, 24.335371919184, 1.035206923047, 0.994795336423, 1.405112531259, 0.960962793308, 1.357325284421, 1.412463930834], [75.4025, 74.042857142857, 83.3, 90.677777777778, 70.7777848203, 69.548226262182, 68.142857142857, 67.0, 0.92, 10.94687161743, 4.171930009001, 0.295], [4.679691780822, 6.039334637965, -3.217808219178, -10.595585996956, 9.304406960522, 10.533965518639, 11.939334637965, 13.082191780822, 79.162191780822, 69.135320163392, 75.910261771821, 79.787191780822, 1.062062819944, 1.081565391599, 0.96137084971, 0.883151238852, 1.131459425922, 1.151462748725, 1.175210361563, 1.195256593744, 87.045860631328, 7.315532197648, 19.195478257797, 271.465056884142], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 2, 80.082191780822, 0.0, 1.0, 79.295774647887, -0.786417132935, 0.990179875008], ['__file__', 3, 0.015, 2, 81.478873239437, 1.396681458615, 1.017440599808, 77.945205479452, -2.13698630137, 0.973315087239], ['append', 9, 0.045, 6, 77.617283950617, -2.464907830205, 0.969220275127, 77.0, -3.082191780822, 0.961512145056], ['args', 4, 0.02, 1, 80.082191780822, 0.0, 1.0, 79.295774647887, -0.786417132935, 0.990179875008], ['argv', 4, 0.02, 2, 80.082191780822, 0.0, 1.0, 79.295774647887, -0.786417132935, 0.990179875008], ['check', 5, 0.025, 3, 80.375, 0.292808219178, 1.00365634622, 79.6, -0.482191780822, 0.993978788915], ['cols', 3, 0.015, 2, 78.76, -1.322191780822, 0.983489565515, 75.948717948718, -4.133473832104, 0.948384606612], ['contract', 6, 0.03, 4, 78.5, -1.582191780822, 0.980242901129, 79.6, -0.482191780822, 0.993978788915], ['errors', 15, 0.075, 7, 80.082191780822, 0.0, 1.0, 79.082191780822, -1.0, 0.987512829285], ['freeze', 3, 0.015, 2, 80.082191780822, 0.0, 1.0, 77.157894736842, -2.92429704398, 0.96348380359], ['get', 16, 0.08, 4, 78.76, -1.322191780822, 0.983489565515, 77.413333333333, -2.668858447489, 0.966673508952], ['good', 4, 0.02, 2, 78.76, -1.322191780822, 0.983489565515, 77.945205479452, -2.13698630137, 0.973315087239], ['i', 4, 0.02, 3, 78.76, -1.322191780822, 0.983489565515, 76.181818181818, -3.900373599004, 0.951295369017], ['isinstance', 3, 0.015, 2, 80.082191780822, 0.0, 1.0, 77.413333333333, -2.668858447489, 0.966673508952], ['items', 3, 0.015, 3, 79.027027027027, -1.055164753795, 0.986823977587, 80.642474226804, 0.560282445982, 1.006996342552], ['json', 3, 0.015, 2, 81.478873239437, 1.396681458615, 1.017440599808, 77.413333333333, -2.668858447489, 0.966673508952], ['key', 8, 0.04, 2, 80.082191780822, 0.0, 1.0, 75.454545454545, -4.627646326276, 0.942213790315], ['limits', 7, 0.035, 3, 79.027027027027, -1.055164753795, 0.986823977587, 75.454545454545, -4.627646326276, 0.942213790315], ['missing', 3, 0.015, 1, 80.082191780822, 0.0, 1.0, 77.413333333333, -2.668858447489, 0.966673508952], ['parent', 6, 0.03, 3, 80.082191780822, 0.0, 1.0, 77.945205479452, -2.13698630137, 0.973315087239], ['path', 8, 0.04, 4, 80.375, 0.292808219178, 1.00365634622, 81.402985074627, 1.320793293805, 1.016492971339], ['print', 4, 0.02, 3, 80.082191780822, 0.0, 1.0, 81.058823529412, 0.97663174859, 1.01219536737], ['resolve', 3, 0.015, 2, 81.478873239437, 1.396681458615, 1.017440599808, 77.945205479452, -2.13698630137, 0.973315087239], ['suction', 4, 0.02, 1, 78.76, -1.322191780822, 0.983489565515, 73.901234567901, -6.180957212921, 0.9228173321], ['sys', 3, 0.015, 2, 80.082191780822, 0.0, 1.0, 80.724637681159, 0.642445900338, 1.008022331633], ['v', 7, 0.035, 2, 78.76, -1.322191780822, 0.983489565515, 76.181818181818, -3.900373599004, 0.951295369017], ['walk', 4, 0.02, 3, 78.76, -1.322191780822, 0.983489565515, 76.181818181818, -3.900373599004, 0.951295369017], ['want', 6, 0.03, 2, 80.082191780822, 0.0, 1.0, 75.454545454545, -4.627646326276, 0.942213790315], ['x', 4, 0.02, 1, 78.76, -1.322191780822, 0.983489565515, 75.012658227848, -5.069533552974, 0.936695869079]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-2.311081853993, -2.668858447489, -6.180957212921, 1.320793293805], [0.971141126353, 0.966673508952, 0.9228173321, 1.016492971339], [-0.412389743138, 0.0, -2.464907830205, 1.396681458615]])
        self.assertEqual(self.bands, [['__file__', 'append', 'cols', 'freeze', 'get', 'good', 'i', 'isinstance', 'json', 'key', 'limits', 'missing', 'parent', 'resolve', 'suction', 'v', 'walk', 'want', 'x'], ['Path', 'args', 'argv', 'check', 'contract', 'errors'], [], [], ['items', 'path', 'print', 'sys']])
        self.assertEqual(self.band_counts, [19, 6, 0, 0, 4])
        self.assertEqual(self.top_elig, [['get', 16, 4, -2.668858447489, 0.966673508952, -1.322191780822], ['errors', 15, 7, -1.0, 0.987512829285, 0.0], ['append', 9, 6, -3.082191780822, 0.961512145056, -2.464907830205], ['key', 8, 2, -4.627646326276, 0.942213790315, 0.0], ['path', 8, 4, 1.320793293805, 1.016492971339, 0.292808219178], ['limits', 7, 3, -4.627646326276, 0.942213790315, -1.055164753795], ['v', 7, 2, -3.900373599004, 0.951295369017, -1.322191780822], ['contract', 6, 4, -0.482191780822, 0.993978788915, -1.582191780822], ['parent', 6, 3, -2.13698630137, 0.973315087239, 0.0], ['want', 6, 2, -4.627646326276, 0.942213790315, 0.0]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 2, -2.13698630137, 0.973315087239, 1.396681458615], ['cols', 3, 2, -4.133473832104, 0.948384606612, -1.322191780822], ['freeze', 3, 2, -2.92429704398, 0.96348380359, 0.0], ['isinstance', 3, 2, -2.668858447489, 0.966673508952, 0.0], ['items', 3, 3, 0.560282445982, 1.006996342552, -1.055164753795], ['json', 3, 2, -2.668858447489, 0.966673508952, 1.396681458615], ['missing', 3, 1, -2.668858447489, 0.966673508952, 0.0], ['resolve', 3, 2, -2.13698630137, 0.973315087239, 1.396681458615], ['sys', 3, 2, 0.642445900338, 1.008022331633, 0.0], ['Path', 4, 2, -0.786417132935, 0.990179875008, 0.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ice" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

