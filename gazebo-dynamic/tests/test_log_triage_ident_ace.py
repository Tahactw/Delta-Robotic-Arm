"""Identifier-ace parity for log_triage.py (Issue #5661, static, no sim).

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


class TestLogTriageIdentAce(unittest.TestCase):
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
        self.assertEqual(self.indices, [[[5, 145, 62, 376, 0.898936170213, 0.0, 223.301775147929, 16.301775147929, 0.92699666119, 0.07300333881, 0.700483091787, 0.353715898401, 0.299516908213, 0.646284101599], [10, 186, 21, 683, 0.944363103953, 0.229598308668, 227.196890702591, 20.196890702591, 0.911104018017, 0.088895981983, 0.898550724638, 0.64252116651, 0.101449275362, 0.35747883349], [15, 198, 9, 841, 0.9548156956, 0.422504892368, 233.184821108709, 26.184821108709, 0.8877078663, 0.1122921337, 0.95652173913, 0.79115710254, 0.04347826087, 0.20884289746]], [-3.895115554662, -9.88304596078, 16.301775147929, -5.987930406118, 20.196890702591, 26.184821108709, 0.982855770858, 0.957617112839, 1.078752536947, 0.974321096984, 1.097569520302, 1.126496720332], [225.05, 224.146341463415, 0.964252116651, 0.035747883349, 244.964252116651, 243.0056089701, 228.284084482512, 29.560112330753, 6.348976406564, 0.194731890875], [2.146890702591, 3.050549239176, 226.23263858594, 227.161142819242, -17.76736141406, -15.808718267509, -1.087193779921, 197.636778371838, 220.847914296028, 227.002158811716, 1.009539616541, 1.013609632079, 235.619799821321, 6355.534074127745, 0.927469574599, 0.934945047834, 0.99523754018, 7.685927853062, 35.784806266994, 1166.716400081422], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['DataError', 16, 0.015051740357, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['Optional', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['Path', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['SeedTriage', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['Sequence', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['TORQUE_COLUMNS', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['Thresholds', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['_parse_finite', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['_runs', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['_write_fixture', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['add_argument', 10, 0.009407337723, 227.057103530602, -0.139787171989, 0.99938473114, 226.000198326587, -1.196692376004, 0.99473279598], ['anomalies', 22, 0.020696142992, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['append', 15, 0.014111006585, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['args', 12, 0.011288805268, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['bad', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['beside_script', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['bool', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['breach', 8, 0.007525870179, 227.125372297766, -0.071518404825, 0.999685213981, 226.25380726882, -0.943083433771, 0.995849047798], ['burst', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['burst_rows', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['c', 13, 0.01222953904, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['check', 14, 0.013170272813, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['checks', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['clean', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['closure', 14, 0.013170272813, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['closure_breach_episodes', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['closure_breach_rows', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['closure_fail_mm', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['closure_max_mm', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['closure_warn_mm', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['closure_warn_rows', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['column', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['cubes', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['current', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['d', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['default', 8, 0.007525870179, 227.125372297766, -0.071518404825, 0.999685213981, 226.25380726882, -0.943083433771, 0.995849047798], ['deltas', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['detail', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['dict', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['directory', 14, 0.013170272813, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['encoding', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['entry', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['events', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['exc', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['failed', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['fieldnames', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['final', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['final_outside_box', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['float', 20, 0.018814675447, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['frozen', 8, 0.007525870179, 227.125372297766, -0.071518404825, 0.999685213981, 226.25380726882, -0.943083433771, 0.995849047798], ['frozen_rows', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['get', 10, 0.009407337723, 227.057103530602, -0.139787171989, 0.99938473114, 226.000198326587, -1.196692376004, 0.99473279598], ['help', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['i', 13, 0.01222953904, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['int', 29, 0.027281279398, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['isinstance', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['isolated', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['join', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['json', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['key', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['len', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['lengths', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['lines', 8, 0.007525870179, 227.125372297766, -0.071518404825, 0.999685213981, 226.25380726882, -0.943083433771, 0.995849047798], ['list', 12, 0.011288805268, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['main', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['max', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['max_saturation_pct', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['missed', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['missed_pick', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['missing', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['missing_events', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['name', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['ok', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['outcome', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['parser', 12, 0.011288805268, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['part', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['path', 19, 0.017873941675, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['payload', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['pose', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['positive', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['previous', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['print', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['r', 35, 0.032925682032, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['range', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['raw', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['reader', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['result', 11, 0.010348071496, 227.372318211781, 0.17542750919, 1.000772138688, 226.196890702591, -1.0, 0.995598531314], ['results', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['results_dir', 8, 0.007525870179, 227.125372297766, -0.071518404825, 0.999685213981, 226.25380726882, -0.943083433771, 0.995849047798], ['row', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['row_number', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['rows', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['saturated', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['saturated_rows', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['saturation_bursts', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['saturation_max_run', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['saturation_pct', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['saturation_runs', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['seed', 14, 0.013170272813, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['seeds', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['self', 14, 0.013170272813, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['self_test', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['stale', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['stale_frozen_rows', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['stale_gap_factor', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['stale_gaps', 5, 0.004703668862, 227.227775448512, 0.030884745921, 1.000135938242, 226.368332833272, -0.828557869319, 0.996353128484], ['stale_nonincreasing_t', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['stale_rows', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['str', 26, 0.024459078081, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['sum', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['taus', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['thresholds', 24, 0.022577610536, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['times', 10, 0.009407337723, 227.057103530602, -0.139787171989, 0.99938473114, 226.000198326587, -1.196692376004, 0.99473279598], ['torque_cap', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['triage', 31, 0.029162746943, 227.196890702591, 0.0, 1.0, 226.196890702591, -1.0, 0.995598531314], ['triage_seed', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['tuple', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['type', 6, 0.005644402634, 227.19364106493, -0.003249637661, 0.999985696822, 226.36516734883, -0.831723353762, 0.996339195703], ['unsorted', 3, 0.002822201317, 227.296044215676, 0.099153513085, 1.000436421083, 226.271265185074, -0.925625517517, 0.99592588827], ['v', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379], ['value', 7, 0.006585136406, 227.159506681348, -0.037384021243, 0.999835455401, 226.327101883971, -0.86978881862, 0.996171651751], ['verified', 9, 0.008466603951, 227.091237914184, -0.105652788407, 0.99953497256, 226.144951223728, -1.051939478863, 0.995369921324], ['warn_only', 4, 0.003762935089, 227.261909832094, 0.065019129503, 1.000286179663, 226.33692442972, -0.859966272871, 0.996214885379]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.913454676291, -0.86978881862, -1.196692376004, -0.828557869319], [0.995979457846, 0.996171651751, 0.99473279598, 0.996353128484], [0.02060170914, 0.030884745921, -0.139787171989, 0.17542750919]])
        self.assertEqual(self.bands, [['Optional', 'Path', 'SeedTriage', 'add_argument', 'get', 'len', 'outcome', 'rows', 'times', 'verified'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'warn_only'], [], [], []])
        self.assertEqual(self.band_counts, [10, 119, 0, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, -1.0, 0.995598531314, 0.0], ['triage', 31, -1.0, 0.995598531314, 0.0], ['int', 29, -1.0, 0.995598531314, 0.0], ['str', 26, -1.0, 0.995598531314, 0.0], ['thresholds', 24, -1.0, 0.995598531314, 0.0], ['anomalies', 22, -1.0, 0.995598531314, 0.0], ['float', 20, -1.0, 0.995598531314, 0.0], ['path', 19, -1.0, 0.995598531314, 0.0], ['DataError', 16, -1.0, 0.995598531314, 0.0], ['append', 15, -1.0, 0.995598531314, 0.0]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['DEFAULT_TORQUE_CAP', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['TORQUE_COLUMNS', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['_runs', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['bad', 3, -0.925625517517, 0.99592588827, 0.099153513085], ['beside_script', 3, -0.925625517517, 0.99592588827, 0.099153513085]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-ace" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

