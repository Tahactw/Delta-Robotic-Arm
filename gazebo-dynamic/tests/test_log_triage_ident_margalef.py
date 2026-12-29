"""Identifier-margalef parity for log_triage.py (Issue #5481, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [D_Mg=(V-1)/ln(N),(V-1)/log10(N),(V-1)/log2(N),Gleason V/ln(N),
Menhinick V/sqrt(N),TTR V/N,ln(N),log10(N),log2(N),sqrt(N),V1/V,V2/V,
(V-V1)/V,V1/N,2*V2/N]. Pairs: differences then ratios for ordered pairs
(D_Mg,D_Mn),(D_Mg,Gleason),(D_Mg,TTR),(D_Mn,Gleason),(D_Mn,TTR),
(Gleason,TTR).
Sensitivity [dD_Mg/dV=1/ln(N),dD_Mg/dN=-(V-1)/(N*ln(N)**2),
elasticity V/(V-1),elasticity -1/ln(N),one-token FD D_Mg(N+1,V)-D_Mg,
one-type FD D_Mg(N,V+1)-D_Mg,FD_token/FD_type,FD_token-FD_type].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,D_occ=(V-1)/ln(N-1),delta_occ,
ratio_occ,D_type=(V-2)/ln(N-f_i),delta_type,ratio_type]; aggregate
count + mean/median/min/max of rounded delta_type and ratio_type;
delta_type bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,inf);
top/bottom-10 eligible by delta_type.
Zero identifier-margalef anchors in repo Markdown (code search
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
    def div(a,b): return a/b if b else 0.0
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
    lnN=math.log(total) if total>0 else 0.0
    log10N=math.log10(total) if total>0 else 0.0
    log2N=math.log2(total) if total>0 else 0.0
    sqrtN=math.sqrt(total) if total>0 else 0.0
    d_mg=div(n-1,lnN) if lnN>0 else 0.0
    d_mg10=div(n-1,log10N) if log10N>0 else 0.0
    d_mg2=div(n-1,log2N) if log2N>0 else 0.0
    gleason=div(n,lnN) if lnN>0 else 0.0
    d_mn=div(n,sqrtN)
    ttr_v=div(n,total)
    indices=[r(d_mg),r(d_mg10),r(d_mg2),r(gleason),r(d_mn),r(ttr_v),
             r(lnN),r(log10N),r(log2N),r(sqrtN),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),
             r(div(V1,total)),r(div(2*V2,total))]
    vals=[d_mg,d_mn,gleason,ttr_v]
    pairs=[r(vals[i]-vals[j]) for i in range(4) for j in range(i+1,4)]
    pairs+=[r(div(vals[i],vals[j])) for i in range(4) for j in range(i+1,4)]
    d_dv=div(1,lnN) if lnN>0 else 0.0
    d_dn=-(n-1)/(total*lnN**2) if total>0 and lnN>0 else 0.0
    elast_v=div(n,n-1) if n>1 else 0.0
    elast_n=div(-1,lnN) if lnN>0 else 0.0
    def mg(nn,vv):
        return (vv-1)/math.log(nn) if nn>1 else 0.0
    fd_token=mg(total+1,n)-d_mg if total>0 else 0.0
    fd_type=mg(total,n+1)-d_mg if total>1 else 0.0
    sensitivity=[r(d_dv),r(d_dn),r(elast_v),r(elast_n),r(fd_token),r(fd_type),
                 r(div(fd_token,fd_type)),r(fd_token-fd_type)]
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
    d_occ=mg(total-1,n) if total>2 else 0.0
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        d_type=mg(total-f,n-1) if total-f>1 else 0.0
        per_id.append([v,f,r(div(f,total)),r(d_occ),r(d_occ-d_mg),
                       r(div(d_occ,d_mg)),r(d_type),r(d_type-d_mg),
                       r(div(d_type,d_mg))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
    ttr=r(ttr_v)
    if n==0 or total==0:
        return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    mu=total/n; fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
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


class TestLogTriageIdentMargalef(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.pairs,cls.sensitivity,cls.spectrum,cls.per_id,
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

    def test_indices_pairs_sensitivity(self):
        self.assertEqual(self.indices, [29.560112330753, 68.064674000022, 20.489508519097, 29.703608021679, 6.348976406564, 0.194731890875, 6.968850378342, 3.026533264523, 10.053925881531, 32.603680773802, 0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787])
        self.assertEqual(self.pairs, [23.21113592419, -0.143495690926, 29.365380439878, -23.354631615116, 6.154244515689, 29.508876130804, 4.655886309515, 0.995169082126, 151.799030954544, 0.213744283251, 32.603680773802, 152.535919454324])
        self.assertEqual(self.sensitivity, [0.143495690926, -0.003990356296, 1.004854368932, -0.143495690926, -0.003987942457, 0.143495690926, -0.027791374298, -0.147483633383])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['DataError', 16, 0.015051740357, 29.564105104402, 0.003992773649, 1.00013507302, 29.480775051523, -0.07933727923, 0.997316069765], ['Optional', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['Path', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['SeedTriage', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['Sequence', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['TORQUE_COLUMNS', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['Thresholds', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['_parse_finite', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['_runs', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['_write_fixture', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['add_argument', 10, 0.009407337723, 29.564105104402, 0.003992773649, 1.00013507302, 29.456568644916, -0.103543685837, 0.996497182261], ['anomalies', 22, 0.020696142992, 29.564105104402, 0.003992773649, 1.00013507302, 29.505160736993, -0.05495159376, 0.99814102216], ['append', 15, 0.014111006585, 29.564105104402, 0.003992773649, 1.00013507302, 29.476728264812, -0.083384065941, 0.997179169517], ['args', 12, 0.011288805268, 29.564105104402, 0.003992773649, 1.00013507302, 29.464617673892, -0.095494656861, 0.996769475847], ['bad', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['beside_script', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['bool', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['breach', 8, 0.007525870179, 29.564105104402, 0.003992773649, 1.00013507302, 29.448539273149, -0.111573057605, 0.996225553667], ['burst', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['burst_rows', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['c', 13, 0.01222953904, 29.564105104402, 0.003992773649, 1.00013507302, 29.46864958696, -0.091462743793, 0.996905872929], ['check', 14, 0.013170272813, 29.564105104402, 0.003992773649, 1.00013507302, 29.472686446952, -0.087425883801, 0.997042437362], ['checks', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['clean', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['closure', 14, 0.013170272813, 29.564105104402, 0.003992773649, 1.00013507302, 29.472686446952, -0.087425883801, 0.997042437362], ['closure_breach_episodes', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['closure_breach_rows', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['closure_fail_mm', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['closure_max_mm', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['closure_warn_mm', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['closure_warn_rows', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['column', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['cubes', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['current', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['d', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['default', 8, 0.007525870179, 29.564105104402, 0.003992773649, 1.00013507302, 29.448539273149, -0.111573057605, 0.996225553667], ['deltas', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['detail', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['dict', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['directory', 14, 0.013170272813, 29.564105104402, 0.003992773649, 1.00013507302, 29.472686446952, -0.087425883801, 0.997042437362], ['encoding', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['entry', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['events', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['exc', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['failed', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['fieldnames', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['final', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['final_outside_box', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['float', 20, 0.018814675447, 29.564105104402, 0.003992773649, 1.00013507302, 29.497012107709, -0.063100223044, 0.997865359159], ['frozen', 8, 0.007525870179, 29.564105104402, 0.003992773649, 1.00013507302, 29.448539273149, -0.111573057605, 0.996225553667], ['frozen_rows', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['get', 10, 0.009407337723, 29.564105104402, 0.003992773649, 1.00013507302, 29.456568644916, -0.103543685837, 0.996497182261], ['help', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['i', 13, 0.01222953904, 29.564105104402, 0.003992773649, 1.00013507302, 29.46864958696, -0.091462743793, 0.996905872929], ['int', 29, 0.027281279398, 29.564105104402, 0.003992773649, 1.00013507302, 29.533840504815, -0.026271825938, 0.99911124066], ['isinstance', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['isolated', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['join', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['json', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['key', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['len', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['lengths', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['lines', 8, 0.007525870179, 29.564105104402, 0.003992773649, 1.00013507302, 29.448539273149, -0.111573057605, 0.996225553667], ['list', 12, 0.011288805268, 29.564105104402, 0.003992773649, 1.00013507302, 29.464617673892, -0.095494656861, 0.996769475847], ['main', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['max', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['max_saturation_pct', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['missed', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['missed_pick', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['missing', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['missing_events', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['name', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['ok', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['outcome', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['parser', 12, 0.011288805268, 29.564105104402, 0.003992773649, 1.00013507302, 29.464617673892, -0.095494656861, 0.996769475847], ['part', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['path', 19, 0.017873941675, 29.564105104402, 0.003992773649, 1.00013507302, 29.492945335088, -0.067166995665, 0.9977277828], ['payload', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['pose', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['positive', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['previous', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['print', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['r', 35, 0.032925682032, 29.564105104402, 0.003992773649, 1.00013507302, 29.558622945338, -0.001489385415, 0.999949615029], ['range', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['raw', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['reader', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['result', 11, 0.010348071496, 29.564105104402, 0.003992773649, 1.00013507302, 29.460590696836, -0.099521633917, 0.996633245747], ['results', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['results_dir', 8, 0.007525870179, 29.564105104402, 0.003992773649, 1.00013507302, 29.448539273149, -0.111573057605, 0.996225553667], ['row', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['row_number', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['rows', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['saturated', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['saturated_rows', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['saturation_bursts', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['saturation_max_run', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['saturation_pct', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['saturation_runs', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['seed', 14, 0.013170272813, 29.564105104402, 0.003992773649, 1.00013507302, 29.472686446952, -0.087425883801, 0.997042437362], ['seeds', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['self', 14, 0.013170272813, 29.564105104402, 0.003992773649, 1.00013507302, 29.472686446952, -0.087425883801, 0.997042437362], ['self_test', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['stale', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['stale_frozen_rows', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['stale_gap_factor', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['stale_gaps', 5, 0.004703668862, 29.564105104402, 0.003992773649, 1.00013507302, 29.436531884079, -0.123580446674, 0.99581935125], ['stale_nonincreasing_t', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['stale_rows', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['str', 26, 0.024459078081, 29.564105104402, 0.003992773649, 1.00013507302, 29.521518646403, -0.03859368435, 0.998694399943], ['sum', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['taus', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['thresholds', 24, 0.022577610536, 29.564105104402, 0.003992773649, 1.00013507302, 29.513329553135, -0.046782777618, 0.99841736807], ['times', 10, 0.009407337723, 29.564105104402, 0.003992773649, 1.00013507302, 29.456568644916, -0.103543685837, 0.996497182261], ['torque_cap', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['triage', 31, 0.029162746943, 29.564105104402, 0.003992773649, 1.00013507302, 29.54208068966, -0.018031641093, 0.999390000928], ['triage_seed', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['tuple', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['type', 6, 0.005644402634, 29.564105104402, 0.003992773649, 1.00013507302, 29.440529472266, -0.119582858487, 0.995954587143], ['unsorted', 3, 0.002822201317, 29.564105104402, 0.003992773649, 1.00013507302, 29.428551278856, -0.131561051898, 0.995549372397], ['v', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788], ['value', 7, 0.006585136406, 29.564105104402, 0.003992773649, 1.00013507302, 29.444531931721, -0.115580399033, 0.996089987828], ['verified', 9, 0.008466603951, 29.564105104402, 0.003992773649, 1.00013507302, 29.452551507289, -0.107560823464, 0.996361285023], ['warn_only', 4, 0.003762935089, 29.564105104402, 0.003992773649, 1.00013507302, 29.432539156488, -0.127573174265, 0.995684279788]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.114193032141, -0.123580446674, -0.131561051898, -0.001489385415], [0.996136921577, 0.99581935125, 0.995549372397, 0.999949615029]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'int', 'list', 'parser', 'path', 'result', 'seed', 'self', 'str', 'thresholds', 'triage'], ['r'], []])
        self.assertEqual(self.band_counts, [108, 20, 1, 0])
        self.assertEqual(self.top_elig, [['r', 35, -0.001489385415, 0.999949615029], ['triage', 31, -0.018031641093, 0.999390000928], ['int', 29, -0.026271825938, 0.99911124066], ['str', 26, -0.03859368435, 0.998694399943], ['thresholds', 24, -0.046782777618, 0.99841736807], ['anomalies', 22, -0.05495159376, 0.99814102216], ['float', 20, -0.063100223044, 0.997865359159], ['path', 19, -0.067166995665, 0.9977277828], ['DataError', 16, -0.07933727923, 0.997316069765], ['append', 15, -0.083384065941, 0.997179169517]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.131561051898, 0.995549372397], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.131561051898, 0.995549372397], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.131561051898, 0.995549372397], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.131561051898, 0.995549372397], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.131561051898, 0.995549372397], ['DEFAULT_TORQUE_CAP', 3, -0.131561051898, 0.995549372397], ['TORQUE_COLUMNS', 3, -0.131561051898, 0.995549372397], ['_runs', 3, -0.131561051898, 0.995549372397], ['bad', 3, -0.131561051898, 0.995549372397], ['beside_script', 3, -0.131561051898, 0.995549372397]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-margalef" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

