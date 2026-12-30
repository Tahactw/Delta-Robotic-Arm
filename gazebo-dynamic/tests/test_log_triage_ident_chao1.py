"""Identifier-chao1 parity for log_triage.py (Issue #5631, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V1..V4 counts at f_i==1..4,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [core,pairs,variance,sensitivity,shares]: core
[V1,V2,V3,V4,S_c,S_bc,S_c-V,S_bc-V,V/S_c,V/S_bc,(S_c-V)/S_c,
(S_bc-V)/S_bc,S_c/S_bc,S_c-S_bc,1-V1/N,V1/N,S_j1,S_j2,S_boot,
Margalef,Menhinick,TTR] with S_c=V+V1^2/(2V2) if V2>0 else
V+V1(V1-1)/2, S_bc=V+V1(V1-1)/(2(V2+1)), S_j1=V+V1(N-1)/N,
S_j2=V+V1(2N-3)/N-V2(N-2)^2/(N(N-1)) (0.0 if N<2),
S_boot=V+sum(1-p_i)^N, Margalef (V-1)/ln N, Menhinick V/sqrt N;
pairs pairwise diffs then ratios among (S_c,S_bc,S_j1,S_j2,S_boot,V);
variance [r=V1/V2,var_c,sqrt(var_c),sqrt(var_c)/S_c,T=S_c-V,K,
V+T/K,V+T*K] var_c=V2(0.5r^2+r^3+0.25r^4) if V2>0 else 0.0,
K=exp(1.96 sqrt(ln(1+var_c/T^2))) if T>0,var_c>0 else 1.0;
sensitivity [[S_c values,S_c deltas],[S_bc values,S_bc deltas]] at
(V1+1,V2),(V1-1,V2),(V1,V2+1),(V1,V2-1) (0.0 invalid);
shares [V1/V,V2/V,(V-V1)/V,V1/N,2V2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_c,delta,ratio,loo S_bc,
delta,ratio,lot S_c,delta,ratio,lot S_bc,delta,ratio] loo=
leave-one-occurrence-out (f_i-1,N-1,V), lot=leave-one-type-out
(excluded,N-f_i,V-1); aggregate count + mean/median/min/max of rounded
lot S_bc delta, lot S_bc ratio, loo S_bc delta; lot S_bc delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf); top/bottom-10 eligible
by f_i incl lot S_bc delta/ratio, loo S_bc delta.
Zero identifier-chao1 anchors in repo Markdown (code search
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
    V1,V2,V3,V4=vk(1),vk(2),vk(3),vk(4)
    mu=div(total,n)
    def sc_of(V,a,b):
        return V + (a*a/(2*b) if b>0 else a*(a-1)/2)
    def sbc_of(V,a,b):
        return V + a*(a-1)/(2*(b+1))
    Sc=sc_of(n,V1,V2); Sbc=sbc_of(n,V1,V2)
    Sj1=n + div(V1*(total-1),total)
    Sj2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    Sboot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    core=[V1,V2,V3,V4,r(Sc),r(Sbc),r(Sc-n),r(Sbc-n),r(div(n,Sc)),r(div(n,Sbc)),
          r(div(Sc-n,Sc)),r(div(Sbc-n,Sbc)),r(div(Sc,Sbc)),r(Sc-Sbc),
          r(1-div(V1,total)),r(div(V1,total)),r(Sj1),r(Sj2),r(Sboot),
          r(marg),r(menh),r(div(n,total))]
    vals=[Sc,Sbc,Sj1,Sj2,Sboot,float(n)]
    pairs=[r(vals[i]-vals[j]) for i in range(6) for j in range(i+1,6)]+[r(div(vals[i],vals[j])) for i in range(6) for j in range(i+1,6)]
    ratio_r=div(V1,V2)
    var_c=V2*(0.5*ratio_r**2+ratio_r**3+0.25*ratio_r**4) if V2>0 else 0.0
    sd=math.sqrt(var_c); T=Sc-n
    K=math.exp(1.96*math.sqrt(math.log(1+var_c/(T*T)))) if T>0 and var_c>0 else 1.0
    variance=[r(ratio_r),r(var_c),r(sd),r(div(sd,Sc)),r(T),r(K),r(n+div(T,K)),r(n+T*K)]
    perts=[(V1+1,V2),(V1-1,V2),(V1,V2+1),(V1,V2-1)]
    def sens(fn,base):
        out_v=[];out_d=[]
        for a,b in perts:
            if a<0 or b<0:
                out_v.append(0.0);out_d.append(0.0)
            else:
                v=fn(n,a,b);out_v.append(r(v));out_d.append(r(v-base))
        return [out_v,out_d]
    sensitivity=[sens(sc_of,Sc),sens(sbc_of,Sbc)]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,pairs,variance,sensitivity,shares]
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
        loo_sc=sc_of(n,vk(1,loo),vk(2,loo));loo_sbc=sbc_of(n,vk(1,loo),vk(2,loo))
        lot={k2:f2 for k2,f2 in freq.items() if k2!=v}
        lot_sc=sc_of(n-1,vk(1,lot),vk(2,lot));lot_sbc=sbc_of(n-1,vk(1,lot),vk(2,lot))
        per_id.append([v,f,r(div(f,total)),
            r(loo_sc),r(loo_sc-Sc),r(div(loo_sc,Sc)),
            r(loo_sbc),r(loo_sbc-Sbc),r(div(loo_sbc,Sbc)),
            r(lot_sc),r(lot_sc-Sc),r(div(lot_sc,Sc)),
            r(lot_sbc),r(lot_sbc-Sbc),r(div(lot_sbc,Sbc))])
    agg=[len(per_id),agg4([p[13] for p in per_id]),agg4([p[14] for p in per_id]),agg4([p[7] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[13]<-1),
           sorted(p[0] for p in per_id if -1<=p[13]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[13]<0),
           sorted(p[0] for p in per_id if 0<=p[13]<0.1),
           sorted(p[0] for p in per_id if p[13]>=0.1)]
    top_elig=[[p[0],p[1],p[13],p[14],p[7]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[13],p[14],p[7]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentChao1(unittest.TestCase):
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
        self.assertEqual(self.indices, [[38, 40, 27, 23, 225.05, 224.146341463415, 18.05, 17.146341463415, 0.919795600978, 0.923503808487, 0.080204399022, 0.076496191513, 1.004031556039, 0.903658536585, 0.964252116651, 0.035747883349, 244.964252116651, 243.0056089701, 228.284084482512, 29.560112330753, 6.348976406564, 0.194731890875], [0.903658536585, -19.914252116651, -17.9556089701, -3.234084482512, 18.05, -20.817910653236, -18.859267506686, -4.137743019097, 17.146341463415, 1.958643146551, 16.680167634139, 37.964252116651, 14.721524487589, 36.0056089701, 21.284084482512, 1.004031556039, 0.918705476638, 0.926110310597, 0.985833070712, 1.087198067633, 0.915016536195, 0.922391637022, 0.981874588286, 1.082832567456, 1.008060073818, 1.073067588886, 1.183402184138, 1.06448773913, 1.173940139952, 1.102821664167], [0.95, 60.4900625, 7.777535760124, 0.03455914579, 18.05, 2.245324609984, 215.038926718987, 247.528109210211], [[[226.0125, 224.1125, 224.609756097561, 225.512820512821], [0.9625, -0.9375, -0.440243902439, 0.462820512821]], [[225.073170731707, 223.243902439024, 223.738095238095, 224.575], [0.926829268293, -0.90243902439, -0.408246225319, 0.428658536585]]], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['DataError', 16, 0.015051740357, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['Optional', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['Path', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['SeedTriage', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['Sequence', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['TORQUE_COLUMNS', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['Thresholds', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['_parse_finite', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['_runs', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['_write_fixture', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['add_argument', 10, 0.009407337723, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['anomalies', 22, 0.020696142992, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['append', 15, 0.014111006585, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['args', 12, 0.011288805268, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['bad', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['beside_script', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['bool', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['breach', 8, 0.007525870179, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['burst', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['burst_rows', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['c', 13, 0.01222953904, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['check', 14, 0.013170272813, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['checks', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['clean', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure', 14, 0.013170272813, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_breach_episodes', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_breach_rows', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_fail_mm', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_max_mm', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_warn_mm', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['closure_warn_rows', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['column', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['cubes', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['current', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['d', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['default', 8, 0.007525870179, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['deltas', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['detail', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['dict', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['directory', 14, 0.013170272813, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['encoding', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['entry', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['events', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['exc', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['failed', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['fieldnames', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['final', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['final_outside_box', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['float', 20, 0.018814675447, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['frozen', 8, 0.007525870179, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['frozen_rows', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['get', 10, 0.009407337723, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['help', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['i', 13, 0.01222953904, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['int', 29, 0.027281279398, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['isinstance', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['isolated', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['join', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['json', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['key', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['len', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['lengths', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['lines', 8, 0.007525870179, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['list', 12, 0.011288805268, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['main', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['max', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['max_saturation_pct', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['missed', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['missed_pick', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['missing', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['missing_events', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['name', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['ok', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['outcome', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['parser', 12, 0.011288805268, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['part', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['path', 19, 0.017873941675, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['payload', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['pose', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['positive', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['previous', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['print', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['r', 35, 0.032925682032, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['range', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['raw', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['reader', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['result', 11, 0.010348071496, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['results', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['results_dir', 8, 0.007525870179, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['row', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['row_number', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['rows', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturated', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturated_rows', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturation_bursts', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturation_max_run', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturation_pct', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['saturation_runs', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['seed', 14, 0.013170272813, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['seeds', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['self', 14, 0.013170272813, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['self_test', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale_frozen_rows', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale_gap_factor', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale_gaps', 5, 0.004703668862, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale_nonincreasing_t', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['stale_rows', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['str', 26, 0.024459078081, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['sum', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['taus', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['thresholds', 24, 0.022577610536, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['times', 10, 0.009407337723, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['torque_cap', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['triage', 31, 0.029162746943, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['triage_seed', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['tuple', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['type', 6, 0.005644402634, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['unsorted', 3, 0.002822201317, 224.609756097561, -0.440243902439, 0.998043795146, 223.738095238095, -0.408246225319, 0.998178662107, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['v', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['value', 7, 0.006585136406, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['verified', 9, 0.008466603951, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945], ['warn_only', 4, 0.003762935089, 225.05, 0.0, 1.0, 224.146341463415, 0.0, 1.0, 224.05, -1.0, 0.99555654299, 223.146341463415, -1.0, 0.995538628945]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-1.0, -1.0, -1.0, -1.0], [0.995538628945, 0.995538628945, 0.995538628945, 0.995538628945], [-0.085446884369, 0.0, -0.408246225319, 0.0]])
        self.assertEqual(self.bands, [[], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], []])
        self.assertEqual(self.band_counts, [0, 129, 0, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, -1.0, 0.995538628945, 0.0], ['triage', 31, -1.0, 0.995538628945, 0.0], ['int', 29, -1.0, 0.995538628945, 0.0], ['str', 26, -1.0, 0.995538628945, 0.0], ['thresholds', 24, -1.0, 0.995538628945, 0.0], ['anomalies', 22, -1.0, 0.995538628945, 0.0], ['float', 20, -1.0, 0.995538628945, 0.0], ['path', 19, -1.0, 0.995538628945, 0.0], ['DataError', 16, -1.0, 0.995538628945, 0.0], ['append', 15, -1.0, 0.995538628945, 0.0]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -1.0, 0.995538628945, -0.408246225319], ['DEFAULT_CLOSURE_FAIL_MM', 3, -1.0, 0.995538628945, -0.408246225319], ['DEFAULT_CLOSURE_WARN_MM', 3, -1.0, 0.995538628945, -0.408246225319], ['DEFAULT_MAX_SATURATION_PCT', 3, -1.0, 0.995538628945, -0.408246225319], ['DEFAULT_STALE_GAP_FACTOR', 3, -1.0, 0.995538628945, -0.408246225319], ['DEFAULT_TORQUE_CAP', 3, -1.0, 0.995538628945, -0.408246225319], ['TORQUE_COLUMNS', 3, -1.0, 0.995538628945, -0.408246225319], ['_runs', 3, -1.0, 0.995538628945, -0.408246225319], ['bad', 3, -1.0, 0.995538628945, -0.408246225319], ['beside_script', 3, -1.0, 0.995538628945, -0.408246225319]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao1" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

