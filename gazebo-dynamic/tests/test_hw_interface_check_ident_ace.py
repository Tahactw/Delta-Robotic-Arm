"""Identifier-ace parity for hw_interface_check.py (Issue #5659, static, no sim).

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


class TestHwInterfaceCheckIdentAce(unittest.TestCase):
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
        self.assertEqual(self.indices, [[[5, 49, 10, 112, 0.857142857143, 0.0, 67.166666666667, 8.166666666667, 0.87841191067, 0.12158808933, 0.830508474576, 0.56, 0.169491525424, 0.44], [10, 57, 2, 169, 0.905325443787, 0.259570494865, 69.548226262182, 10.548226262182, 0.848332203004, 0.151667796996, 0.966101694915, 0.845, 0.033898305085, 0.155], [15, 58, 1, 184, 0.913043478261, 0.467733541504, 72.720283013023, 13.720283013023, 0.811327975572, 0.188672024428, 0.983050847458, 0.92, 0.016949152542, 0.08]], [-2.381559595516, -5.553616346356, 8.166666666667, -3.172056750841, 10.548226262182, 13.720283013023, 0.965756716979, 0.923630435468, 1.138418079096, 0.956380027423, 1.178783495969, 1.232547169712], [68.142857142857, 67.0, 0.92, 0.08, 74.92, 76.969648241206, 67.358731822249, 10.94687161743, 4.171930009001, 0.295], [1.405369119325, 2.548226262182, 68.628226262182, 69.468226262182, -5.371773737818, -7.421421979024, 2.189494439933, 58.601354644753, 65.376296253182, 69.253226262182, 1.020623865483, 1.038033227794, 75.595898111068, 869.35282827728, 0.928299870024, 0.903579889624, 1.032504983106, 6.353251293406, 16.670516071012, 235.756699193839], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['__file__', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['append', 9, 0.045, 69.235739048219, -0.312487213963, 0.995506898871, 68.011336283873, -1.536889978309, 0.977901809134], ['args', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['argv', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['check', 5, 0.025, 69.553419476836, 0.005193214653, 1.000074670699, 68.878210327721, -0.670015934461, 0.990366167903], ['cols', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['contract', 6, 0.03, 69.473999369682, -0.074226892501, 0.998932727742, 68.799185753078, -0.749040509104, 0.989229912115], ['errors', 15, 0.075, 69.548226262182, 0.0, 1.0, 68.548226262182, -1.0, 0.985621488085], ['freeze', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['get', 16, 0.08, 69.548226262182, 0.0, 1.0, 68.548226262182, -1.0, 0.985621488085], ['good', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['i', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['isinstance', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['items', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['json', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['key', 8, 0.04, 69.315159155373, -0.233067106809, 0.996648841828, 68.369521997622, -1.178704264561, 0.983051986687], ['limits', 7, 0.035, 69.394579262528, -0.153646999655, 0.997790784785, 68.63085496096, -0.917371301222, 0.986809565815], ['missing', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['parent', 6, 0.03, 69.473999369682, -0.074226892501, 0.998932727742, 68.799185753078, -0.749040509104, 0.989229912115], ['path', 8, 0.04, 69.315159155373, -0.233067106809, 0.996648841828, 68.369521997622, -1.178704264561, 0.983051986687], ['print', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['resolve', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['suction', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['sys', 3, 0.015, 69.712259691144, 0.164033428962, 1.002358556613, 68.782392457912, -0.76583380427, 0.98898844952], ['v', 7, 0.035, 69.394579262528, -0.153646999655, 0.997790784785, 68.63085496096, -0.917371301222, 0.986809565815], ['walk', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154], ['want', 6, 0.03, 69.473999369682, -0.074226892501, 0.998932727742, 68.799185753078, -0.749040509104, 0.989229912115], ['x', 4, 0.02, 69.63283958399, 0.084613321807, 1.001216613656, 68.871476894581, -0.676749367602, 0.990269351154]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.814807831672, -0.76583380427, -1.536889978309, -0.670015934461], [0.988284275884, 0.98898844952, 0.977901809134, 0.990366167903], [0.032221305765, 0.084613321807, -0.312487213963, 0.164033428962]])
        self.assertEqual(self.bands, [['append', 'key', 'path'], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'limits', 'missing', 'parent', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], []])
        self.assertEqual(self.band_counts, [3, 26, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -1.0, 0.985621488085, 0.0], ['errors', 15, -1.0, 0.985621488085, 0.0], ['append', 9, -1.536889978309, 0.977901809134, -0.312487213963], ['key', 8, -1.178704264561, 0.983051986687, -0.233067106809], ['path', 8, -1.178704264561, 0.983051986687, -0.233067106809], ['limits', 7, -0.917371301222, 0.986809565815, -0.153646999655], ['v', 7, -0.917371301222, 0.986809565815, -0.153646999655], ['contract', 6, -0.749040509104, 0.989229912115, -0.074226892501], ['parent', 6, -0.749040509104, 0.989229912115, -0.074226892501], ['want', 6, -0.749040509104, 0.989229912115, -0.074226892501]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['cols', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['freeze', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['isinstance', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['items', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['json', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['missing', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['resolve', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['sys', 3, -0.76583380427, 0.98898844952, 0.164033428962], ['Path', 4, -0.676749367602, 0.990269351154, 0.084613321807]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ace" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

