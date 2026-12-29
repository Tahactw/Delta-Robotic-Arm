"""Identifier-brillouin parity for log_triage.py (Issue #5511, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [H_B=(lgamma(N+1)-sum lgamma(f_i+1))/N,H_B/ln2,H_B/ln10,
H_B_uniform=(lgamma(N+1)-V*lgamma(mu+1))/N,E_B=H_B/H_B_uniform,
Shannon H nats,H/ln2,H-H_B,H/H_B,H_B_uniform-H_B,Miller-Madow (V-1)/(2N),
H_MM,H_MM-H_B,H_MM/H_B,exp(H_B),exp(H),2**(H_B/ln2),exp(H_B)/exp(H),
exp(H_B)/2**(H_B/ln2),exp(H)/2**(H_B/ln2),V1/V,V2/V,(V-V1)/V,V1/N,2*V2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,H_occ leave-one-occurrence-out
Brillouin,delta_occ,ratio_occ,H_type leave-one-type-out Brillouin,
delta_type,ratio_type] per Issue lgamma formulas; aggregate count +
mean/median/min/max of rounded delta_type and ratio_type; delta_type
bands (-inf,-0.01),[-0.01,-0.001),[-0.001,0),[0,inf); top/bottom-10
eligible by delta_type.
Zero identifier-brillouin anchors in repo Markdown (code search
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
    V1=sum(1 for f in freq.values() if f==1)
    V2=sum(1 for f in freq.values() if f==2)
    mu=div(total,n)
    s_lgamma=sum(math.lgamma(f+1) for f in freq.values())
    hb=div(math.lgamma(total+1)-s_lgamma,total) if total>0 else 0.0
    hb_bits=hb/math.log(2); hb_log10=hb/math.log(10)
    hb_uniform=div(math.lgamma(total+1)-n*math.lgamma(mu+1),total) if total>0 else 0.0
    eb=div(hb,hb_uniform)
    h=-sum((f/total)*math.log(f/total) for f in freq.values()) if total>0 else 0.0
    h_bits=h/math.log(2)
    mm=div(n-1,2*total); h_mm=h+mm
    eff=[math.exp(hb),math.exp(h),2**hb_bits]
    indices=[r(hb),r(hb_bits),r(hb_log10),r(hb_uniform),r(eb),r(h),r(h_bits),
             r(h-hb),r(div(h,hb)),r(hb_uniform-hb),r(mm),r(h_mm),
             r(h_mm-hb),r(div(h_mm,hb)),r(eff[0]),r(eff[1]),r(eff[2]),
             r(div(eff[0],eff[1])),r(div(eff[0],eff[2])),r(div(eff[1],eff[2])),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
             r(div(2*V2,total))]
    spectrum=[]; cum_type=0; cum_tok=0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        cum_type+=vk; cum_tok+=k*vk
        spectrum.append([k,vk,r(div(vk,n)),r(div(k*vk,total)),
                         r(div(cum_type,n)),r(div(cum_tok,total))])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",vk_gt,r(div(vk_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+vk_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        h_occ=div(math.lgamma(total)-(s_lgamma-math.lgamma(f+1)+math.lgamma(f)),total-1) if total>1 else 0.0
        h_type=div(math.lgamma(total-f+1)-(s_lgamma-math.lgamma(f+1)),total-f) if total-f>0 else 0.0
        per_id.append([v,f,r(div(f,total)),r(h_occ),r(h_occ-hb),
                       r(div(h_occ,hb)),r(h_type),r(h_type-hb),
                       r(div(h_type,hb))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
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


class TestLogTriageIdentBrillouin(unittest.TestCase):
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
        self.assertEqual(self.indices, [4.637719075412, 6.690814311133, 2.014135803069, 4.995455032967, 0.928387713393, 4.940368146358, 7.127444624916, 0.302649070946, 1.065258172396, 0.357735957555, 0.096895578551, 5.037263724909, 0.399544649497, 1.086151110708, 103.308439881043, 139.821714941096, 103.308439881043, 0.738858337738, 1.0, 1.353439419878, 0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['DataError', 16, 0.015051740357, 4.638134760364, 0.000415684952, 1.000089631335, 4.631498636091, -0.006220439321, 0.998658728737], ['Optional', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['Path', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['SeedTriage', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['Sequence', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['TORQUE_COLUMNS', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['Thresholds', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['_parse_finite', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['_runs', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['_write_fixture', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['add_argument', 10, 0.009407337723, 4.637692195742, -2.687967e-05, 0.999994204118, 4.629965570415, -0.007753504997, 0.998328164153], ['anomalies', 22, 0.020696142992, 4.638434622635, 0.000715547223, 1.000154288608, 4.635226359046, -0.002492716366, 0.999462512428], ['append', 15, 0.014111006585, 4.638073989629, 0.000354914217, 1.000076527752, 4.631069773025, -0.006649302387, 0.998566255895], ['args', 12, 0.011288805268, 4.63786387329, 0.000144797878, 1.000031221787, 4.630179543924, -0.007539531488, 0.998374301814], ['bad', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['beside_script', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['bool', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['breach', 8, 0.007525870179, 4.637482079403, -0.000236996009, 0.999948898153, 4.63011903294, -0.007600042472, 0.99836125424], ['burst', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['burst_rows', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['c', 13, 0.01222953904, 4.637939243072, 0.00022016766, 1.000047473263, 4.630405859667, -0.007313215745, 0.998423100747], ['check', 14, 0.013170272813, 4.63800902459, 0.000289949178, 1.00006251978, 4.630704160665, -0.007014914747, 0.998487421374], ['checks', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['clean', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['closure', 14, 0.013170272813, 4.63800902459, 0.000289949178, 1.00006251978, 4.630704160665, -0.007014914747, 0.998487421374], ['closure_breach_episodes', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['closure_breach_rows', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['closure_fail_mm', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['closure_max_mm', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['closure_warn_mm', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['closure_warn_rows', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['column', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['cubes', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['current', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['d', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['default', 8, 0.007525870179, 4.637482079403, -0.000236996009, 0.999948898153, 4.63011903294, -0.007600042472, 0.99836125424], ['deltas', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['detail', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['dict', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['directory', 14, 0.013170272813, 4.63800902459, 0.000289949178, 1.00006251978, 4.630704160665, -0.007014914747, 0.998487421374], ['encoding', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['entry', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['events', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['exc', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['failed', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['fieldnames', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['final', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['final_outside_box', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['float', 20, 0.018814675447, 4.638344876703, 0.000625801291, 1.0001349373, 4.63378123543, -0.003937839982, 0.999150910196], ['frozen', 8, 0.007525870179, 4.637482079403, -0.000236996009, 0.999948898153, 4.63011903294, -0.007600042472, 0.99836125424], ['frozen_rows', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['get', 10, 0.009407337723, 4.637692195742, -2.687967e-05, 0.999994204118, 4.629965570415, -0.007753504997, 0.998328164153], ['help', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['i', 13, 0.01222953904, 4.637939243072, 0.00022016766, 1.000047473263, 4.630405859667, -0.007313215745, 0.998423100747], ['int', 29, 0.027281279398, 4.638694748225, 0.000975672813, 1.00021037773, 4.64162587324, 0.003906797828, 1.000842396395], ['isinstance', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['isolated', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['join', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['json', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['key', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['len', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['lengths', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['lines', 8, 0.007525870179, 4.637482079403, -0.000236996009, 0.999948898153, 4.63011903294, -0.007600042472, 0.99836125424], ['list', 12, 0.011288805268, 4.63786387329, 0.000144797878, 1.000031221787, 4.630179543924, -0.007539531488, 0.998374301814], ['main', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['max', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['max_saturation_pct', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['missed', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['missed_pick', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['missing', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['missing_events', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['name', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['ok', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['outcome', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['parser', 12, 0.011288805268, 4.63786387329, 0.000144797878, 1.000031221787, 4.630179543924, -0.007539531488, 0.998374301814], ['part', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['path', 19, 0.017873941675, 4.638296577932, 0.00057750252, 1.000124522963, 4.633131140851, -0.004587934561, 0.999010734698], ['payload', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['pose', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['positive', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['previous', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['print', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['r', 35, 0.032925682032, 4.638871821889, 0.001152746477, 1.000248558927, 4.648528873342, 0.01080979793, 1.002330843623], ['range', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['raw', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['reader', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['result', 11, 0.010348071496, 4.637781941674, 6.2866262e-05, 1.000013555427, 4.630030648676, -0.007688426736, 0.998342196539], ['results', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['results_dir', 8, 0.007525870179, 4.637482079403, -0.000236996009, 0.999948898153, 4.63011903294, -0.007600042472, 0.99836125424], ['row', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['row_number', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['rows', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['saturated', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['saturated_rows', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['saturation_bursts', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['saturation_max_run', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['saturation_pct', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['saturation_runs', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['seed', 14, 0.013170272813, 4.63800902459, 0.000289949178, 1.00006251978, 4.630704160665, -0.007014914747, 0.998487421374], ['seeds', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['self', 14, 0.013170272813, 4.63800902459, 0.000289949178, 1.00006251978, 4.630704160665, -0.007014914747, 0.998487421374], ['self_test', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['stale', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['stale_frozen_rows', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['stale_gap_factor', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['stale_gaps', 5, 0.004703668862, 4.637039514781, -0.000679560631, 0.999853470937, 4.631236330486, -0.006482744926, 0.998602169554], ['stale_nonincreasing_t', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['stale_rows', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['str', 26, 0.024459078081, 4.638591924033, 0.000872848621, 1.000188206445, 4.638645305748, 0.000926230336, 1.000199716783], ['sum', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['taus', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['thresholds', 24, 0.022577610536, 4.638516554251, 0.000797478839, 1.000171954969, 4.636852044998, -0.000867030414, 0.999813048095], ['times', 10, 0.009407337723, 4.637692195742, -2.687967e-05, 0.999994204118, 4.629965570415, -0.007753504997, 0.998328164153], ['torque_cap', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['triage', 31, 0.029162746943, 4.638757546129, 0.001038470717, 1.000223918418, 4.643793531969, 0.006074456557, 1.001309793987], ['triage_seed', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['tuple', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['type', 6, 0.005644402634, 4.637211192329, -0.000507883083, 0.999890488606, 4.63072437229, -0.006994703121, 0.99849177947], ['unsorted', 3, 0.002822201317, 4.636558511368, -0.001160564044, 0.999749755424, 4.632814537654, -0.004904537758, 0.998942467692], ['v', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049], ['value', 7, 0.006585136406, 4.637356343629, -0.000362731783, 0.999921786599, 4.630358315979, -0.007360759433, 0.998412849223], ['verified', 9, 0.008466603951, 4.637592986216, -0.000126089195, 0.99997281224, 4.629991943343, -0.007727132069, 0.998333850769], ['warn_only', 4, 0.003762935089, 4.636829398442, -0.00088967697, 0.999808164972, 4.631920377797, -0.005798697615, 0.998749666049]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005913544045, -0.006482744926, -0.007753504997, 0.01080979793], [0.99872490249, 0.998602169554, 0.998328164153, 1.002330843623]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['thresholds'], ['int', 'r', 'str', 'triage']])
        self.assertEqual(self.band_counts, [0, 124, 1, 4])
        self.assertEqual(self.top_elig, [['r', 35, 0.01080979793, 1.002330843623], ['triage', 31, 0.006074456557, 1.001309793987], ['int', 29, 0.003906797828, 1.000842396395], ['str', 26, 0.000926230336, 1.000199716783], ['thresholds', 24, -0.000867030414, 0.999813048095], ['anomalies', 22, -0.002492716366, 0.999462512428], ['float', 20, -0.003937839982, 0.999150910196], ['path', 19, -0.004587934561, 0.999010734698], ['DEFAULT_BURST_ROWS', 3, -0.004904537758, 0.998942467692], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.004904537758, 0.998942467692]])
        self.assertEqual(self.bot_elig, [['add_argument', 10, -0.007753504997, 0.998328164153], ['get', 10, -0.007753504997, 0.998328164153], ['times', 10, -0.007753504997, 0.998328164153], ['Optional', 9, -0.007727132069, 0.998333850769], ['Path', 9, -0.007727132069, 0.998333850769], ['SeedTriage', 9, -0.007727132069, 0.998333850769], ['len', 9, -0.007727132069, 0.998333850769], ['outcome', 9, -0.007727132069, 0.998333850769], ['rows', 9, -0.007727132069, 0.998333850769], ['verified', 9, -0.007727132069, 0.998333850769]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-brillouin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

