"""Identifier-ice parity for log_triage.py (Issue #5691, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "log_triage.py"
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


class TestLogTriageIdentIce(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[10, [107, 107, 107, 106, 106, 106, 106, 106, 106, 106], [85, 57, 20, 25, 11, 8, 1, 0, 0, 0], [0.410628019324, 0.275362318841, 0.096618357488, 0.12077294686, 0.053140096618, 0.038647342995, 0.004830917874, 0.0, 0.0, 0.0], [0.410628019324, 0.685990338164, 0.782608695652, 0.903381642512, 0.95652173913, 0.995169082126, 1.0, 1.0, 1.0, 1.0], 2.265700483092, 2.0, 1.46189353986, 0.410628019324, 0.0, 469, [[1, 85], [2, 57], [3, 20], [4, 25], [5, 11], [6, 8], [7, 1], [8, 0], [9, 0], [10, 0]]], [[3, 162, 45, 259, 0.671814671815, 0.0, 286.137931034483, 79.137931034483, 0.723427331887, 0.276572668113, 0.782608695652, 0.55223880597, 0.217391304348, 0.44776119403], [5, 198, 9, 414, 0.794685990338, 0.098728997549, 268.715116789539, 61.715116789539, 0.770332545757, 0.229667454243, 0.95652173913, 0.882729211087, 0.04347826087, 0.117270788913], [10, 207, 0, 469, 0.818763326226, 0.193309294872, 272.8887370835, 65.8887370835, 0.758550910574, 0.241449089426, 1.0, 1.0, 0.0, 0.0]], [17.422814244944, 13.249193950983, 79.137931034483, -4.173620293962, 61.715116789539, 65.8887370835, 1.064837492037, 1.048551633507, 1.382308845577, 0.984705780317, 1.298140660819, 1.318303077698], [264.039473684211, 262.396551724138, 283.5, 310.966666666667, 243.4856986965, 227.196890702591, 225.05, 224.146341463415, 0.964252116651, 29.560112330753, 6.348976406564, 0.194731890875], [4.675643105328, 6.318565065401, -14.784883210461, -42.251549877128, 25.229418093039, 41.518226086948, 43.665116789539, 44.568775326124, 267.750864672888, 239.155004458786, 262.366140382975, 268.520384898664, 1.017708121593, 1.024080213798, 0.947848736471, 0.864128363564, 1.103617658976, 1.182741172023, 1.194024069271, 1.198837844219, 278.677238192468, 9.090463317014, 42.324163704836, 1379.923522450626], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 2, 274.197310197642, 5.482193408103, 1.020401507268, 271.809158285967, 3.094041496428, 1.011514207066], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 2, 274.197310197642, 5.482193408103, 1.020401507268, 271.809158285967, 3.094041496428, 1.011514207066], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 2, 274.197310197642, 5.482193408103, 1.020401507268, 271.809158285967, 3.094041496428, 1.011514207066], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 2, 274.197310197642, 5.482193408103, 1.020401507268, 271.809158285967, 3.094041496428, 1.011514207066], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 2, 274.274969295733, 5.559852506195, 1.020690508865, 271.883364644759, 3.16824785522, 1.011790359594], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 2, 274.197310197642, 5.482193408103, 1.020401507268, 271.809158285967, 3.094041496428, 1.011514207066], ['DataError', 16, 0.015051740357, 5, 271.9024181206, 3.187301331061, 1.011861265451, 265.746059081596, -2.969057707943, 0.988950909263], ['Optional', 9, 0.008466603951, 4, 272.189747064137, 3.474630274598, 1.012930535193, 261.531382171871, -7.183734617668, 0.973266354705], ['Path', 9, 0.008466603951, 6, 272.389515904018, 3.674399114479, 1.013673957604, 265.997688171068, -2.71742861847, 0.989887325094], ['SeedTriage', 9, 0.008466603951, 5, 270.04294863148, 1.327831841941, 1.00494141103, 269.221281692521, 0.506164902983, 1.001883648784], ['Sequence', 6, 0.005644402634, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.342554696737, 2.627437907198, 1.00977778228], ['TORQUE_COLUMNS', 3, 0.002822201317, 2, 272.326241955686, 3.611125166147, 1.013438489093, 269.963942848896, 1.248826059357, 1.004647397862], ['Thresholds', 7, 0.006585136406, 5, 271.9024181206, 3.187301331061, 1.011861265451, 269.221281692521, 0.506164902983, 1.001883648784], ['_parse_finite', 4, 0.003762935089, 2, 270.499202583113, 1.784085793574, 1.006639320537, 269.642365155145, 0.927248365606, 1.003450674367], ['_runs', 3, 0.002822201317, 2, 270.499202583113, 1.784085793574, 1.006639320537, 269.642365155145, 0.927248365606, 1.003450674367], ['_write_fixture', 5, 0.004703668862, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.67396566377, 2.958848874231, 1.011011099448], ['add_argument', 10, 0.009407337723, 2, 272.389515904018, 3.674399114479, 1.013673957604, 266.137211083078, -2.577905706461, 0.990406547509], ['anomalies', 22, 0.020696142992, 6, 272.389515904018, 3.674399114479, 1.013673957604, 267.128152229807, -1.586964559732, 0.994094249037], ['append', 15, 0.014111006585, 6, 272.326241955686, 3.611125166147, 1.013438489093, 272.527640304861, 3.812523515322, 1.014187975581], ['args', 12, 0.011288805268, 1, 272.389515904018, 3.674399114479, 1.013673957604, 266.18809462506, -2.527022164478, 0.990595906197], ['bad', 3, 0.002822201317, 1, 270.499202583113, 1.784085793574, 1.006639320537, 266.225118363917, -2.489998425622, 0.99073368683], ['beside_script', 3, 0.002822201317, 1, 272.389515904018, 3.674399114479, 1.013673957604, 264.539587438695, -4.175529350843, 0.984461129687], ['bool', 5, 0.004703668862, 4, 270.499202583113, 1.784085793574, 1.006639320537, 271.725086495536, 3.009969705997, 1.01120134119], ['breach', 8, 0.007525870179, 2, 272.326241955686, 3.611125166147, 1.013438489093, 269.642365155145, 0.927248365606, 1.003450674367], ['burst', 5, 0.004703668862, 1, 272.326241955686, 3.611125166147, 1.013438489093, 267.978233400282, -0.736883389257, 0.997257752381], ['burst_rows', 7, 0.006585136406, 5, 272.389515904018, 3.674399114479, 1.013673957604, 264.110556632978, -4.604560156561, 0.982864528756], ['c', 13, 0.01222953904, 3, 272.326241955686, 3.611125166147, 1.013438489093, 266.272350486546, -2.442766302993, 0.990909457078], ['check', 14, 0.013170272813, 3, 272.518736826257, 3.803620036718, 1.014154842058, 274.250459927081, 5.535343137542, 1.020599299376], ['checks', 6, 0.005644402634, 2, 272.326241955686, 3.611125166147, 1.013438489093, 271.612439358961, 2.897322569423, 1.010782134641], ['clean', 3, 0.002822201317, 1, 270.499202583113, 1.784085793574, 1.006639320537, 266.225118363917, -2.489998425622, 0.99073368683], ['closure', 14, 0.013170272813, 6, 272.236691433566, 3.521574644028, 1.013105234592, 274.974233111213, 6.259116321675, 1.023292758504], ['closure_breach_episodes', 4, 0.003762935089, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.534111430609, 2.81899464107, 1.01049064405], ['closure_breach_rows', 5, 0.004703668862, 5, 271.860757302017, 3.145640512479, 1.011706228329, 271.0539453125, 2.338828522961, 1.008703747489], ['closure_fail_mm', 7, 0.006585136406, 5, 272.389515904018, 3.674399114479, 1.013673957604, 264.110556632978, -4.604560156561, 0.982864528756], ['closure_max_mm', 3, 0.002822201317, 3, 270.685405278585, 1.970288489046, 1.007332257718, 269.830158314915, 1.115041525376, 1.004149530323], ['closure_warn_mm', 7, 0.006585136406, 5, 272.389515904018, 3.674399114479, 1.013673957604, 264.110556632978, -4.604560156561, 0.982864528756], ['closure_warn_rows', 4, 0.003762935089, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.534111430609, 2.81899464107, 1.01049064405], ['column', 3, 0.002822201317, 1, 266.972941815618, -1.742174973921, 0.993516646943, 264.685532662789, -4.02958412675, 0.98500425218], ['cubes', 7, 0.006585136406, 4, 270.364176955032, 1.649060165493, 1.006136834374, 264.556245820963, -4.158870968575, 0.984523122412], ['current', 7, 0.006585136406, 1, 266.972941815618, -1.742174973921, 0.993516646943, 261.165690734295, -7.549426055244, 0.971905465738], ['d', 7, 0.006585136406, 1, 270.499202583113, 1.784085793574, 1.006639320537, 267.04209178793, -1.673025001609, 0.993773982567], ['default', 8, 0.007525870179, 2, 274.274969295733, 5.559852506195, 1.020690508865, 267.84834394171, -0.866772847829, 0.996774380027], ['deltas', 4, 0.003762935089, 1, 270.499202583113, 1.784085793574, 1.006639320537, 267.978233400282, -0.736883389257, 0.997257752381], ['detail', 4, 0.003762935089, 2, 272.326241955686, 3.611125166147, 1.013438489093, 271.612439358961, 2.897322569423, 1.010782134641], ['dict', 4, 0.003762935089, 2, 268.715116789539, 0.0, 1.0, 266.272350486546, -2.442766302993, 0.990909457078], ['directory', 14, 0.013170272813, 4, 272.326241955686, 3.611125166147, 1.013438489093, 271.57583343586, 2.860716646321, 1.010645908874], ['encoding', 4, 0.003762935089, 3, 270.499202583113, 1.784085793574, 1.006639320537, 271.867592483105, 3.152475693566, 1.011731664862], ['entry', 7, 0.006585136406, 2, 272.389515904018, 3.674399114479, 1.013673957604, 266.294468989182, -2.420647800356, 0.990991769167], ['events', 3, 0.002822201317, 1, 268.715116789539, 0.0, 1.0, 264.556245820963, -4.158870968575, 0.984523122412], ['exc', 3, 0.002822201317, 3, 272.577777777778, 3.862660988239, 1.014374557838, 271.924411749935, 3.209294960396, 1.011943112835], ['failed', 3, 0.002822201317, 1, 272.326241955686, 3.611125166147, 1.013438489093, 266.225118363917, -2.489998425622, 0.99073368683], ['fieldnames', 4, 0.003762935089, 1, 268.715116789539, 0.0, 1.0, 262.880657376728, -5.834459412811, 0.97828756535], ['final', 3, 0.002822201317, 1, 268.715116789539, 0.0, 1.0, 264.556245820963, -4.158870968575, 0.984523122412], ['final_outside_box', 4, 0.003762935089, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.725086495536, 3.009969705997, 1.01120134119], ['float', 20, 0.018814675447, 5, 272.326241955686, 3.611125166147, 1.013438489093, 262.157655401969, -6.55746138757, 0.975596976211], ['frozen', 8, 0.007525870179, 4, 272.326241955686, 3.611125166147, 1.013438489093, 271.534111430609, 2.81899464107, 1.01049064405], ['frozen_rows', 3, 0.002822201317, 3, 270.685405278585, 1.970288489046, 1.007332257718, 268.029976021936, -0.685140767602, 0.997450308059], ['get', 10, 0.009407337723, 3, 270.499202583113, 1.784085793574, 1.006639320537, 266.096674240859, -2.618442548679, 0.990255693167], ['help', 4, 0.003762935089, 2, 272.389515904018, 3.674399114479, 1.013673957604, 268.029034826819, -0.68608196272, 0.997446805483], ['i', 13, 0.01222953904, 2, 272.326241955686, 3.611125166147, 1.013438489093, 274.074532565442, 5.359415775903, 1.019944600959], ['int', 29, 0.027281279398, 6, 272.326241955686, 3.611125166147, 1.013438489093, 266.895512296656, -1.819604492882, 0.993228499704], ['isinstance', 5, 0.004703668862, 2, 268.715116789539, 0.0, 1.0, 264.513285024155, -4.201831765384, 0.984363247533], ['isolated', 5, 0.004703668862, 1, 272.326241955686, 3.611125166147, 1.013438489093, 267.978233400282, -0.736883389257, 0.997257752381], ['join', 6, 0.005644402634, 3, 270.685405278585, 1.970288489046, 1.007332257718, 269.830158314915, 1.115041525376, 1.004149530323], ['json', 5, 0.004703668862, 3, 272.389515904018, 3.674399114479, 1.013673957604, 270.209674950848, 1.494558161309, 1.005561868566], ['key', 4, 0.003762935089, 1, 266.972941815618, -1.742174973921, 0.993516646943, 263.422359897477, -5.292756892062, 0.980303464296], ['len', 9, 0.008466603951, 4, 272.326241955686, 3.611125166147, 1.013438489093, 267.893222030931, -0.821894758607, 0.996941389943], ['lengths', 4, 0.003762935089, 1, 266.972941815618, -1.742174973921, 0.993516646943, 263.422359897477, -5.292756892062, 0.980303464296], ['lines', 8, 0.007525870179, 3, 270.499202583113, 1.784085793574, 1.006639320537, 269.963942848896, 1.248826059357, 1.004647397862], ['list', 12, 0.011288805268, 6, 272.236691433566, 3.521574644028, 1.013105234592, 260.670905876422, -8.044210913116, 0.970064166805], ['main', 7, 0.006585136406, 3, 272.577777777778, 3.862660988239, 1.014374557838, 268.162304459295, -0.552812330243, 0.997942756861], ['max', 5, 0.004703668862, 2, 270.499202583113, 1.784085793574, 1.006639320537, 264.386327821668, -4.328788967871, 0.983890787316], ['max_saturation_pct', 6, 0.005644402634, 4, 272.389515904018, 3.674399114479, 1.013673957604, 270.060469700222, 1.345352910683, 1.005006614167], ['missed', 7, 0.006585136406, 2, 272.326241955686, 3.611125166147, 1.013438489093, 269.773654861294, 1.058538071756, 1.003939257621], ['missed_pick', 7, 0.006585136406, 5, 271.860757302017, 3.145640512479, 1.011706228329, 271.0539453125, 2.338828522961, 1.008703747489], ['missing', 3, 0.002822201317, 1, 268.715116789539, 0.0, 1.0, 264.556245820963, -4.158870968575, 0.984523122412], ['missing_events', 3, 0.002822201317, 3, 270.685405278585, 1.970288489046, 1.007332257718, 270.017407789348, 1.302290999809, 1.004846363001], ['name', 6, 0.005644402634, 4, 272.326241955686, 3.611125166147, 1.013438489093, 271.867592483105, 3.152475693566, 1.011731664862], ['ok', 5, 0.004703668862, 2, 272.326241955686, 3.611125166147, 1.013438489093, 271.612439358961, 2.897322569423, 1.010782134641], ['outcome', 9, 0.008466603951, 2, 272.326241955686, 3.611125166147, 1.013438489093, 269.830158314915, 1.115041525376, 1.004149530323], ['parser', 12, 0.011288805268, 2, 272.389515904018, 3.674399114479, 1.013673957604, 267.952076250123, -0.763040539416, 0.997160410815], ['part', 3, 0.002822201317, 1, 272.326241955686, 3.611125166147, 1.013438489093, 266.225118363917, -2.489998425622, 0.99073368683], ['path', 19, 0.017873941675, 3, 270.499202583113, 1.784085793574, 1.006639320537, 265.315664412801, -3.399452376738, 0.987349232833], ['payload', 3, 0.002822201317, 1, 272.389515904018, 3.674399114479, 1.013673957604, 264.539587438695, -4.175529350843, 0.984461129687], ['pose', 5, 0.004703668862, 1, 270.499202583113, 1.784085793574, 1.006639320537, 267.978233400282, -0.736883389257, 0.997257752381], ['positive', 3, 0.002822201317, 1, 270.499202583113, 1.784085793574, 1.006639320537, 266.225118363917, -2.489998425622, 0.99073368683], ['previous', 4, 0.003762935089, 2, 270.499202583113, 1.784085793574, 1.006639320537, 267.84834394171, -0.866772847829, 0.996774380027], ['print', 5, 0.004703668862, 2, 272.389515904018, 3.674399114479, 1.013673957604, 266.263313331013, -2.451803458526, 0.990875826087], ['r', 35, 0.032925682032, 3, 272.389515904018, 3.674399114479, 1.013673957604, 270.577643040621, 1.862526251082, 1.006931229896], ['range', 5, 0.004703668862, 2, 272.326241955686, 3.611125166147, 1.013438489093, 269.773654861294, 1.058538071756, 1.003939257621], ['raw', 7, 0.006585136406, 2, 272.326241955686, 3.611125166147, 1.013438489093, 265.10809178744, -3.607025002099, 0.986576769312], ['reader', 3, 0.002822201317, 1, 268.715116789539, 0.0, 1.0, 264.556245820963, -4.158870968575, 0.984523122412], ['result', 11, 0.010348071496, 4, 270.364176955032, 1.649060165493, 1.006136834374, 264.810688405797, -3.904428383742, 0.985470008422], ['results', 7, 0.006585136406, 3, 272.389515904018, 3.674399114479, 1.013673957604, 268.209089554602, -0.506027234937, 0.998116863536], ['results_dir', 8, 0.007525870179, 2, 272.389515904018, 3.674399114479, 1.013673957604, 266.263313331013, -2.451803458526, 0.990875826087], ['row', 7, 0.006585136406, 1, 270.499202583113, 1.784085793574, 1.006639320537, 263.91847826087, -4.796638528669, 0.982149725754], ['row_number', 7, 0.006585136406, 2, 270.499202583113, 1.784085793574, 1.006639320537, 264.215881642512, -4.499235147027, 0.983256486644], ['rows', 9, 0.008466603951, 4, 270.499202583113, 1.784085793574, 1.006639320537, 265.963972609283, -2.751144180256, 0.989761855555], ['saturated', 4, 0.003762935089, 2, 270.499202583113, 1.784085793574, 1.006639320537, 267.84834394171, -0.866772847829, 0.996774380027], ['saturated_rows', 5, 0.004703668862, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.534111430609, 2.81899464107, 1.01049064405], ['saturation_bursts', 5, 0.004703668862, 5, 271.860757302017, 3.145640512479, 1.011706228329, 271.0539453125, 2.338828522961, 1.008703747489], ['saturation_max_run', 5, 0.004703668862, 4, 272.326241955686, 3.611125166147, 1.013438489093, 271.534111430609, 2.81899464107, 1.01049064405], ['saturation_pct', 4, 0.003762935089, 4, 270.364176955032, 1.649060165493, 1.006136834374, 271.534111430609, 2.81899464107, 1.01049064405], ['saturation_runs', 4, 0.003762935089, 1, 270.499202583113, 1.784085793574, 1.006639320537, 266.096674240859, -2.618442548679, 0.990255693167], ['seed', 14, 0.013170272813, 5, 272.389515904018, 3.674399114479, 1.013673957604, 267.606137741872, -1.108979047667, 0.995873030662], ['seeds', 4, 0.003762935089, 2, 274.274969295733, 5.559852506195, 1.020690508865, 267.978233400282, -0.736883389257, 0.997257752381], ['self', 14, 0.013170272813, 2, 266.972941815618, -1.742174973921, 0.993516646943, 264.113705345706, -4.601411443833, 0.982876246417], ['self_test', 3, 0.002822201317, 2, 272.389515904018, 3.674399114479, 1.013673957604, 266.263313331013, -2.451803458526, 0.990875826087], ['stale', 4, 0.003762935089, 1, 272.326241955686, 3.611125166147, 1.013438489093, 267.978233400282, -0.736883389257, 0.997257752381], ['stale_frozen_rows', 5, 0.004703668862, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.867592483105, 3.152475693566, 1.011731664862], ['stale_gap_factor', 6, 0.005644402634, 4, 272.389515904018, 3.674399114479, 1.013673957604, 270.060469700222, 1.345352910683, 1.005006614167], ['stale_gaps', 5, 0.004703668862, 4, 272.189747064137, 3.474630274598, 1.012930535193, 271.867592483105, 3.152475693566, 1.011731664862], ['stale_nonincreasing_t', 4, 0.003762935089, 3, 270.685405278585, 1.970288489046, 1.007332257718, 272.005376630804, 3.290259841265, 1.012244416617], ['stale_rows', 4, 0.003762935089, 4, 272.240097949189, 3.52498115965, 1.013117911645, 269.691831496854, 0.976714707315, 1.003634759067], ['str', 26, 0.024459078081, 7, 272.326241955686, 3.611125166147, 1.013438489093, 270.405027169873, 1.689910380334, 1.006288854905], ['sum', 7, 0.006585136406, 3, 270.499202583113, 1.784085793574, 1.006639320537, 265.790169957851, -2.924946831688, 0.989115064063], ['taus', 7, 0.006585136406, 3, 272.326241955686, 3.611125166147, 1.013438489093, 269.963942848896, 1.248826059357, 1.004647397862], ['thresholds', 24, 0.022577610536, 6, 272.389515904018, 3.674399114479, 1.013673957604, 272.432047485814, 3.716930696275, 1.013832235196], ['times', 10, 0.009407337723, 6, 272.236691433566, 3.521574644028, 1.013105234592, 269.179937835531, 0.464821045993, 1.001729791206], ['torque_cap', 6, 0.005644402634, 4, 272.389515904018, 3.674399114479, 1.013673957604, 270.060469700222, 1.345352910683, 1.005006614167], ['triage', 31, 0.029162746943, 4, 270.499202583113, 1.784085793574, 1.006639320537, 268.86067308795, 0.145556298411, 1.00054167514], ['triage_seed', 3, 0.002822201317, 3, 272.577777777778, 3.862660988239, 1.014374557838, 270.024047067901, 1.308930278362, 1.0048710705], ['tuple', 4, 0.003762935089, 2, 272.326241955686, 3.611125166147, 1.013438489093, 271.612439358961, 2.897322569423, 1.010782134641], ['type', 6, 0.005644402634, 1, 272.326241955686, 3.611125166147, 1.013438489093, 267.978233400282, -0.736883389257, 0.997257752381], ['unsorted', 3, 0.002822201317, 3, 270.685405278585, 1.970288489046, 1.007332257718, 270.017407789348, 1.302290999809, 1.004846363001], ['v', 4, 0.003762935089, 1, 270.499202583113, 1.784085793574, 1.006639320537, 266.096674240859, -2.618442548679, 0.990255693167], ['value', 7, 0.006585136406, 2, 266.972941815618, -1.742174973921, 0.993516646943, 262.793882920874, -5.921233868665, 0.977964641739], ['verified', 9, 0.008466603951, 4, 272.326241955686, 3.611125166147, 1.013438489093, 269.876488919697, 1.161372130158, 1.00432194565], ['warn_only', 4, 0.003762935089, 2, 272.326241955686, 3.611125166147, 1.013438489093, 267.978233400282, -0.736883389257, 0.997257752381]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.472644877799, -0.68608196272, -8.044210913116, 6.259116321675], [0.998241093082, 0.997446805483, 0.970064166805, 1.023292758504], [2.807578531954, 3.611125166147, -1.742174973921, 5.559852506195]])
        self.assertEqual(self.bands, [['DataError', 'Optional', 'Path', 'add_argument', 'anomalies', 'args', 'bad', 'beside_script', 'burst_rows', 'c', 'clean', 'closure_fail_mm', 'closure_warn_mm', 'column', 'cubes', 'current', 'd', 'dict', 'entry', 'events', 'failed', 'fieldnames', 'final', 'float', 'get', 'int', 'isinstance', 'key', 'lengths', 'list', 'max', 'missing', 'part', 'path', 'payload', 'positive', 'print', 'raw', 'reader', 'result', 'results_dir', 'row', 'row_number', 'rows', 'saturation_runs', 'seed', 'self', 'self_test', 'sum', 'v', 'value'], ['burst', 'default', 'deltas', 'frozen_rows', 'help', 'isolated', 'len', 'main', 'parser', 'pose', 'previous', 'results', 'saturated', 'seeds', 'stale', 'type', 'warn_only'], [], [], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'append', 'bool', 'breach', 'check', 'checks', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'detail', 'directory', 'encoding', 'exc', 'final_outside_box', 'frozen', 'i', 'join', 'json', 'lines', 'max_saturation_pct', 'missed', 'missed_pick', 'missing_events', 'name', 'ok', 'outcome', 'r', 'range', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'unsorted', 'verified']])
        self.assertEqual(self.band_counts, [51, 17, 0, 0, 61])
        self.assertEqual(self.top_elig, [['r', 35, 3, 1.862526251082, 1.006931229896, 3.674399114479], ['triage', 31, 4, 0.145556298411, 1.00054167514, 1.784085793574], ['int', 29, 6, -1.819604492882, 0.993228499704, 3.611125166147], ['str', 26, 7, 1.689910380334, 1.006288854905, 3.611125166147], ['thresholds', 24, 6, 3.716930696275, 1.013832235196, 3.674399114479], ['anomalies', 22, 6, -1.586964559732, 0.994094249037, 3.674399114479], ['float', 20, 5, -6.55746138757, 0.975596976211, 3.611125166147], ['path', 19, 3, -3.399452376738, 0.987349232833, 1.784085793574], ['DataError', 16, 5, -2.969057707943, 0.988950909263, 3.187301331061], ['append', 15, 6, 3.812523515322, 1.014187975581, 3.611125166147]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 2, 3.094041496428, 1.011514207066, 5.482193408103], ['DEFAULT_CLOSURE_FAIL_MM', 3, 2, 3.094041496428, 1.011514207066, 5.482193408103], ['DEFAULT_CLOSURE_WARN_MM', 3, 2, 3.094041496428, 1.011514207066, 5.482193408103], ['DEFAULT_MAX_SATURATION_PCT', 3, 2, 3.094041496428, 1.011514207066, 5.482193408103], ['DEFAULT_STALE_GAP_FACTOR', 3, 2, 3.16824785522, 1.011790359594, 5.559852506195], ['DEFAULT_TORQUE_CAP', 3, 2, 3.094041496428, 1.011514207066, 5.482193408103], ['TORQUE_COLUMNS', 3, 2, 1.248826059357, 1.004647397862, 3.611125166147], ['_runs', 3, 2, 0.927248365606, 1.003450674367, 1.784085793574], ['bad', 3, 1, -2.489998425622, 0.99073368683, 1.784085793574], ['beside_script', 3, 1, -4.175529350843, 0.984461129687, 3.674399114479]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ice" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

