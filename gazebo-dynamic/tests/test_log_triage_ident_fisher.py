"""Identifier-fisher parity for log_triage.py (Issue #5451, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp.
Fisher alpha solves V=alpha*ln(1+N/alpha) by 200-iteration bisection
on [1e-12,1e12] if 0<V<N else 0.0; pin alpha,alpha/N,alpha/V,V_hat,
residual,x=N/(N+alpha),1-x,-ln(1-x),V/alpha.
Log-series spectrum k=1..10 and f_i>10: V_k,type share,token share,
E_k=alpha*x**k/k (aggregated expected V_hat-sum E_1..10),diff,ratio,
chi contribution; total chi. Coverage C=1-V1/N, unseen V1/N, Chao1,
bias-corrected Chao1, unseen estimates and ratios.
Eligible f_i>=3: per-id [id,f_i,E_f,V_f,ratio,tail T_i,tail share,
-log10(tail share)], T_i=sum_{k=f_i}^{10000} alpha*x**k/k stopping
when a term <1e-15; aggregate count + mean/median/min/max of tail
share and -log10 over rounded per-id values; tail-share bands
[0,0.001),[0.001,0.01),[0.01,0.05),[0.05,inf); top/bottom-10 eligible
by tail share.
Zero identifier-fisher anchors in repo Markdown (code search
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
    if 0<n<total:
        lo,hi=1e-12,1e12
        for _ in range(200):
            mid=(lo+hi)/2
            if mid*math.log(1+total/mid)<n: lo=mid
            else: hi=mid
        alpha=(lo+hi)/2
    else:
        alpha=0.0
    vhat=alpha*math.log(1+total/alpha) if alpha else 0.0
    x=total/(total+alpha) if (total+alpha) else 0.0
    fisher=[r(alpha),r(alpha/total) if total else 0.0,r(alpha/n) if n else 0.0,
            r(vhat),r(n-vhat),r(x),r(1-x),
            r(-math.log(1-x)) if 0<=x<1 else 0.0,
            r(n/alpha) if alpha else 0.0]
    spectrum=[]; chi_total=0.0; e_sum=0.0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        ek=alpha*(x**k)/k if alpha else 0.0
        e_sum+=ek
        chi=(vk-ek)**2/ek if ek else 0.0
        chi_total+=chi
        spectrum.append([k,vk,r(vk/n) if n else 0.0,r(k*vk/total) if total else 0.0,
                         r(ek),r(vk-ek),r(vk/ek) if ek else 0.0,r(chi)])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    e_gt=vhat-e_sum
    chi_gt=(vk_gt-e_gt)**2/e_gt if e_gt else 0.0
    chi_total+=chi_gt
    spectrum.append([">10",vk_gt,r(vk_gt/n) if n else 0.0,
                     r(tok_gt/total) if total else 0.0,r(e_gt),r(vk_gt-e_gt),
                     r(vk_gt/e_gt) if e_gt else 0.0,r(chi_gt)])
    chao1=n+V1**2/(2*V2) if V2 else 0.0
    chao1_bc=n+V1*(V1-1)/(2*(V2+1))
    coverage=[r(1-V1/total) if total else 0.0,r(V1/total) if total else 0.0,
              r(chao1),r(chao1_bc),r(chao1-n),r(chao1_bc-n),
              r(chao1/n) if n else 0.0,r(chao1_bc/n) if n else 0.0]
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        ef=alpha*(x**f)/f if alpha else 0.0
        vf=sum(1 for g in freq.values() if g==f)
        tail=0.0
        if alpha:
            for k in range(f,10001):
                term=alpha*(x**k)/k
                tail+=term
                if term<1e-15: break
        share=tail/n if n else 0.0
        per_id.append([v,f,r(ef),vf,r(vf/ef) if ef else 0.0,r(tail),r(share),
                       r(-math.log10(share)) if share>0 else 0.0])
    tails=[p[6] for p in per_id]; negs=[p[7] for p in per_id]
    agg=[len(per_id),agg4(tails),agg4(negs)]
    bands=[sorted(p[0] for p in per_id if p[6]<0.001),
           sorted(p[0] for p in per_id if 0.001<=p[6]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[6]<0.05),
           sorted(p[0] for p in per_id if p[6]>=0.05)]
    top_elig=[[p[0],p[1],p[6],p[7]] for p in sorted(per_id,key=lambda p:(-p[6],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[6],p[7]] for p in sorted(per_id,key=lambda p:(p[6],p[0]))[:10]]
    ttr=r(n/total) if total else 0.0
    if n==0 or total==0:
        return (fisher,spectrum,r(chi_total),coverage,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    mu=total/n; fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (fisher,spectrum,r(chi_total),coverage,per_id,singletons,exactly_two,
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


class TestLogTriageIdentFisher(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.fisher,cls.spectrum,cls.chi_total,cls.coverage,cls.per_id,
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

    def test_fisher(self):
        self.assertEqual(self.fisher, [76.709032551768, 0.072162777565, 0.370575036482, 207.0, 0.0, 0.932694196184, 0.067305803816, 2.698508808077, 2.698508808077])

    def test_spectrum_coverage(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 71.546069455956, -33.546069455956, 0.531126311885, 15.728869307581], [2, 40, 0.193236714976, 0.075258701787, 33.365301870689, 6.634698129311, 1.198850235344, 1.31931128445], [3, 27, 0.130434782609, 0.07619943556, 20.746415605822, 6.253584394178, 1.301429630689, 1.885015634418], [4, 23, 0.111111111111, 0.086547507056, 14.512546070385, 8.487453929615, 1.584835623498, 4.963765410836], [5, 17, 0.082125603865, 0.079962370649, 10.828613993366, 6.171386006634, 1.569914673329, 3.517163439958], [6, 8, 0.038647342995, 0.045155221072, 8.416487853611, -0.416487853611, 0.950515243311, 0.0206098001], [7, 18, 0.086956521739, 0.118532455315, 6.728579462846, 11.271420537154, 2.675156041389, 18.881388207853], [8, 5, 0.024154589372, 0.037629350894, 5.491243636867, -0.491243636867, 0.910540549764, 0.043946385686], [9, 7, 0.033816425121, 0.059266227658, 4.552578728836, 2.447421271164, 1.53759010375, 1.315709455085], [10, 3, 0.014492753623, 0.02822201317, 3.821547382252, -0.821547382252, 0.785022322092, 0.176614348528], ['>10', 21, 0.101449275362, 0.35747883349, 26.99061593937, -5.99061593937, 0.778048194497, 1.329628023816]])
        self.assertEqual(self.chi_total, 49.18202129831)
        self.assertEqual(self.coverage, [0.964252116651, 0.035747883349, 225.05, 224.146341463415, 18.05, 17.146341463415, 1.087198067633, 1.082832567456])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DEFAULT_CLOSURE_FAIL_MM', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DEFAULT_CLOSURE_WARN_MM', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DEFAULT_MAX_SATURATION_PCT', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DEFAULT_STALE_GAP_FACTOR', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DEFAULT_TORQUE_CAP', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['DataError', 16, 1.572370589296, 1, 0.6359823866, 14.730878594514, 0.071163664708, 1.147741695195], ['Optional', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['Path', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['SeedTriage', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['Sequence', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['TORQUE_COLUMNS', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['Thresholds', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['_parse_finite', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['_runs', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['_write_fixture', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['add_argument', 10, 3.821547382252, 3, 0.785022322092, 30.812163321622, 0.148851030539, 0.827248154259], ['anomalies', 22, 0.75281429916, 1, 1.328348838639, 7.690550002383, 0.03715241547, 1.430012945258], ['append', 15, 1.798226366273, 1, 0.556103513304, 16.529104960787, 0.079850748603, 1.097721007984], ['args', 12, 2.77036218944, 3, 1.082890898322, 23.750311335852, 0.114735803555, 0.94030103842], ['bad', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['beside_script', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['bool', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['breach', 8, 5.491243636867, 5, 0.910540549764, 40.855985687325, 0.197371911533, 0.704714652752], ['burst', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['burst_rows', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['c', 13, 2.385139140388, 2, 0.838525504082, 20.979949146411, 0.101352411335, 0.994165914291], ['check', 14, 2.065705045237, 5, 2.420481090236, 18.594810006024, 0.089830000029, 1.046578600178], ['checks', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['clean', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['closure', 14, 2.065705045237, 5, 2.420481090236, 18.594810006024, 0.089830000029, 1.046578600178], ['closure_breach_episodes', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['closure_breach_rows', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['closure_fail_mm', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['closure_max_mm', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['closure_warn_mm', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['closure_warn_rows', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['column', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['cubes', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['current', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['d', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['default', 8, 5.491243636867, 5, 0.910540549764, 40.855985687325, 0.197371911533, 0.704714652752], ['deltas', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['detail', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['dict', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['directory', 14, 2.065705045237, 5, 2.420481090236, 18.594810006024, 0.089830000029, 1.046578600178], ['encoding', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['entry', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['events', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['exc', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['failed', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['fieldnames', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['final', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['final_outside_box', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['float', 20, 0.951923385616, 1, 1.050504709844, 9.488048070833, 0.045835981019, 1.338793469095], ['frozen', 8, 5.491243636867, 5, 0.910540549764, 40.855985687325, 0.197371911533, 0.704714652752], ['frozen_rows', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['get', 10, 3.821547382252, 3, 0.785022322092, 30.812163321622, 0.148851030539, 0.827248154259], ['help', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['i', 13, 2.385139140388, 2, 0.838525504082, 20.979949146411, 0.101352411335, 0.994165914291], ['int', 29, 0.350660996577, 1, 2.851757137982, 3.82389202422, 0.01847290833, 1.733464724914], ['isinstance', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['isolated', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['join', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['json', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['key', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['len', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['lengths', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['lines', 8, 5.491243636867, 5, 0.910540549764, 40.855985687325, 0.197371911533, 0.704714652752], ['list', 12, 2.77036218944, 3, 1.082890898322, 23.750311335852, 0.114735803555, 0.94030103842], ['main', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['max', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['max_saturation_pct', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['missed', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['missed_pick', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['missing', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['missing_events', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['name', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['ok', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['outcome', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['parser', 12, 2.77036218944, 3, 1.082890898322, 23.750311335852, 0.114735803555, 0.94030103842], ['part', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['path', 19, 1.074333495948, 1, 0.930809663639, 10.562381566781, 0.051025997907, 1.292208493102], ['payload', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['pose', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['positive', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['previous', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['print', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['r', 35, 0.191272732492, 1, 5.228136739458, 2.169558512319, 0.010480958997, 1.979598978047], ['range', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['raw', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['reader', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['result', 11, 3.240304603518, 1, 0.308612961545, 26.99061593937, 0.130389448982, 0.88475754997], ['results', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['results_dir', 8, 5.491243636867, 5, 0.910540549764, 40.855985687325, 0.197371911533, 0.704714652752], ['row', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['row_number', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['rows', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['saturated', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['saturated_rows', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['saturation_bursts', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['saturation_max_run', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['saturation_pct', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['saturation_runs', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['seed', 14, 2.065705045237, 5, 2.420481090236, 18.594810006024, 0.089830000029, 1.046578600178], ['seeds', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['self', 14, 2.065705045237, 5, 2.420481090236, 18.594810006024, 0.089830000029, 1.046578600178], ['self_test', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['stale', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['stale_frozen_rows', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['stale_gap_factor', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['stale_gaps', 5, 10.828613993366, 17, 1.569914673329, 66.829666997148, 0.322848632836, 0.491001048356], ['stale_nonincreasing_t', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['stale_rows', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['str', 26, 0.482052444718, 1, 2.074463081676, 5.12829286947, 0.024774361688, 1.605997526301], ['sum', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['taus', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['thresholds', 24, 0.600313136957, 1, 1.665797295507, 6.26611824201, 0.030271102618, 1.518971759672], ['times', 10, 3.821547382252, 3, 0.785022322092, 30.812163321622, 0.148851030539, 0.827248154259], ['torque_cap', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['triage', 31, 0.285366057618, 1, 3.504270999662, 3.157073533852, 0.015251562965, 1.816685647957], ['triage_seed', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['tuple', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['type', 6, 8.416487853611, 8, 0.950515243311, 56.001053003782, 0.270536487941, 0.567774152211], ['unsorted', 3, 20.746415605822, 27, 1.301429630689, 102.088628673355, 0.493181781031, 0.306992975353], ['v', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431], ['value', 7, 6.728579462846, 18, 2.675156041389, 47.58456515017, 0.229877126329, 0.638504240576], ['verified', 9, 4.552578728836, 7, 1.53759010375, 35.364742050458, 0.170844164495, 0.76739985076], ['warn_only', 4, 14.512546070385, 23, 1.584835623498, 81.342213067533, 0.392957551051, 0.405654361431]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.296779006846, 0.322848632836, 0.010480958997, 0.493181781031], [0.614467801873, 0.491001048356, 0.306992975353, 1.979598978047]])
        self.assertEqual(self.bands, [[], [], ['anomalies', 'float', 'int', 'r', 'str', 'thresholds', 'triage'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only']])
        self.assertEqual(self.band_counts, [0, 0, 7, 122])
        self.assertEqual(self.top_elig, [['DEFAULT_BURST_ROWS', 3, 0.493181781031, 0.306992975353], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.493181781031, 0.306992975353], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.493181781031, 0.306992975353], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.493181781031, 0.306992975353], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.493181781031, 0.306992975353], ['DEFAULT_TORQUE_CAP', 3, 0.493181781031, 0.306992975353], ['TORQUE_COLUMNS', 3, 0.493181781031, 0.306992975353], ['_runs', 3, 0.493181781031, 0.306992975353], ['bad', 3, 0.493181781031, 0.306992975353], ['beside_script', 3, 0.493181781031, 0.306992975353]])
        self.assertEqual(self.bot_elig, [['r', 35, 0.010480958997, 1.979598978047], ['triage', 31, 0.015251562965, 1.816685647957], ['int', 29, 0.01847290833, 1.733464724914], ['str', 26, 0.024774361688, 1.605997526301], ['thresholds', 24, 0.030271102618, 1.518971759672], ['anomalies', 22, 0.03715241547, 1.430012945258], ['float', 20, 0.045835981019, 1.338793469095], ['path', 19, 0.051025997907, 1.292208493102], ['DataError', 16, 0.071163664708, 1.147741695195], ['append', 15, 0.079850748603, 1.097721007984]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-fisher" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

