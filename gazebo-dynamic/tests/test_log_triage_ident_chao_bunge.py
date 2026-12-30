"""Identifier-chao-bunge parity for log_triage.py (Issue #5751, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]:
rows for cutoff r=3,5,10,15,inf: [r,D_r=sum_{k<=r}V_k,A_r=sum kV_k,
B_r=sum k(k-1)V_k,unseen_r=A_r^2/B_r (0 if B_r<=0),S_cb(r)=V+unseen_r,
completeness V/S_cb,unseen share,unseen/observed,log S_cb,log unseen
(0 if unseen<=0),D_r/V,A_r/N,B_r/N]; primary S_cb(10).
pairs: diffs then ratios S_cb(r) vs S_cb(10) for r=3,5,15,inf.
succ: successive diff,ratio 3->5->10->15->inf.
gamma at r=10: [truncated mean m=A_10/D_10,second moment
sum k^2 V_k/D_10,variance, variance/mean,shape m^2/var,scale var/m
(0 if var<=0),CV sqrt(var)/m].
sens: S_cb(10) at (V_1+1),(max(V_1-1,0)),(V_2+1),(max(V_2-1,0))
adjusting V_k, V and N unchanged: [S,delta,ratio] each.
comparators [lambda_z=2V_2/V_1 (0 if V_1=0),q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0),Chao1,Chao1_bc,jackknife-1,jackknife-2
(0 if N<2),bootstrap,Good-Turing 1-V_1/N,GT richness V/(1-V_1/N)
(V if denom<=0),Margalef (V-1)/ln N,Menhinick V/sqrt N,TTR];
pairs_vs diffs then ratios S_cb(10) vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_cb(10),delta,ratio,
lot S_cb(10),delta,ratio] loo=f_i-1 (N-1,V unchanged), lot=exclude
type (N-f_i,V-1), V_k rebuilt, same fallback; aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-bunge anchors in repo Markdown (code search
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
    def vk_of(fr):
        c=collections.Counter(fr.values())
        return c
    def cb(fr, V):
        # returns S_cb(10) raw
        c=vk_of(fr)
        A=sum(k*c.get(k,0) for k in range(1,11))
        B=sum(k*(k-1)*c.get(k,0) for k in range(1,11))
        unseen=A*A/B if B>0 else 0.0
        return V+unseen
    c0=vk_of(freq); V1,V2=c0.get(1,0),c0.get(2,0)
    mu=div(total,n)
    cutoffs=[3,5,10,15,None]
    rows=[]; S={}
    for rr in cutoffs:
        ks=range(1,rr+1) if rr is not None else sorted(c0)
        D=sum(c0.get(k,0) for k in ks)
        A=sum(k*c0.get(k,0) for k in ks)
        B=sum(k*(k-1)*c0.get(k,0) for k in ks)
        unseen=A*A/B if B>0 else 0.0
        s=n+unseen; S[rr]=s
        rows.append([rr if rr is not None else "inf",D,A,B,r(unseen),r(s),r(div(n,s)),r(div(unseen,s)),r(div(unseen,n)),
            r(math.log(s)) if s>0 else 0.0, r(math.log(unseen)) if unseen>0 else 0.0,
            r(div(D,n)),r(div(A,total)),r(div(B,total))])
    primary=S[10]
    pairs=[r(S[rr]-primary) for rr in [3,5,15,None]]+[r(div(S[rr],primary)) for rr in [3,5,15,None]]
    succ=[]
    order=[3,5,10,15,None]
    for a,b in zip(order,order[1:]):
        succ += [r(S[b]-S[a]),r(div(S[b],S[a]))]
    # gamma diagnostics r=10
    D10=sum(c0.get(k,0) for k in range(1,11))
    A10=sum(k*c0.get(k,0) for k in range(1,11))
    m=div(A10,D10)
    second=div(sum(k*k*c0.get(k,0) for k in range(1,11)),D10)
    var=second-m*m
    gamma=[r(m),r(second),r(var),r(div(var,m)),
        r(div(m*m,var)) if var>0 else 0.0,
        r(div(var,m)) if var>0 else 0.0,
        r(div(math.sqrt(var),m)) if var>0 and m>0 else 0.0]
    # sensitivity V1/V2 perturbations, V,N unchanged: adjust freq counter manually via cb on synthetic freq dict
    sens=[]
    for dv1,dv2 in [(1,0),(-1,0),(0,1),(0,-1)]:
        # build synthetic frequency multiset: adjust counts V1,V2 then cb needs fr values; construct list
        vals=[]
        for k,cnt in c0.items():
            cc=cnt
            if k==1: cc=max(cnt+dv1,0) if dv1<0 else cnt+dv1
            if k==2: cc=max(cnt+dv2,0) if dv2<0 else cnt+dv2
            vals += [k]*cc
        # cb from vals: A,B truncated
        A=sum(k for k in vals if k<=10); B=sum(k*(k-1) for k in vals if k<=10)
        unseen=A*A/B if B>0 else 0.0; sp=n+unseen
        sens += [r(sp),r(sp-primary),r(div(sp,primary))]
    lam=2*V2/V1 if V1>0 else 0.0
    qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    jack1=n + div(V1*(total-1),total) if total>0 else 0.0
    jack2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    boot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[lam,qz,Sz,Sc,Sbc,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=c0.get(k,0);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1; loo=cb(loo_fr,n)
        lot_fr={k:x for k,x in freq.items() if k!=v}; lot=cb(lot_fr,n-1)
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),r(lot),r(lot-primary),r(div(lot,primary))])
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
        return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
                [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
                [len(b) for b in bands],top_elig,bot_elig,ttr,0.0,0.0,0.0,
                [[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
            [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
            [len(b) for b in bands],top_elig,bot_elig,ttr,r(mu),r(q(fs,0.5)),
            r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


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


class TestLogTriageIdentChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,cls.exactly_two,
         cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,cls.band_counts,
         cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,cls.median,cls.pop_std,
         cls.lists,cls.counts,cls.top_shares)=_profile(cls.seq,cls.freq)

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
        self.assertEqual(self.indices, [[[3, 105, 199, 242, 163.640495867769, 370.640495867769, 0.558492669603, 0.441507330397, 0.790533796463, 5.915232578977, 5.097671923292, 0.507246376812, 0.187206020696, 0.227657572907], [5, 145, 376, 858, 164.773892773893, 371.773892773893, 0.556790038309, 0.443209961691, 0.796009143835, 5.918285854355, 5.104574187292, 0.700483091787, 0.353715898401, 0.80714957667], [10, 186, 683, 2908, 160.415749656121, 367.415749656121, 0.563394465789, 0.436605534211, 0.774955312348, 5.906494039734, 5.077768880488, 0.898550724638, 0.64252116651, 2.735653809972], [15, 198, 841, 4846, 145.951506397028, 352.951506397028, 0.586482834747, 0.413517165253, 0.705079741048, 5.866330671851, 4.983274418569, 0.95652173913, 0.79115710254, 4.558795860771], ['inf', 207, 1063, 10404, 108.609092656671, 315.60909265667, 0.655874639915, 0.344125360085, 0.524681607037, 5.754504399256, 4.687755130115, 1.0, 1.0, 9.787394167451]], [3.224746211648, 4.358143117772, -14.464243259093, -51.806656999451, 1.008776831735, 1.011861612143, 0.960632489836, 0.858997179495], [1.133396906124, 1.003057941371, -4.358143117772, 0.98827743636, -14.464243259093, 0.960632489836, -37.342413740358, 0.894199590982], [3.672043010753, 19.306451612903, 5.822551740086, 1.585643665675, 2.315805934362, 1.585643665675, 0.657126405243], [367.88583218707, 0.470082530949, 1.001279429451, 366.946354883081, -0.46939477304, 0.998722442428, 368.245704467354, 0.829954811233, 1.002258898297, 366.587405368204, -0.828344287917, 0.997745485084], [2.105263157895, 0.878186386163, 235.71305962091, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 0.964252116651, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875], [365.310486498226, 366.537563269958, 131.702690035211, 142.365749656121, 143.269408192706, 122.45149753947, 124.410140686021, 139.131665173609, 366.45149753947, 152.741603314658, 337.855637325368, 361.066773249558, 367.221017765246, 174.522481086658, 418.380147364031, 1.558741591353, 1.63259608823, 1.639177990849, 1.499874967394, 1.511964070349, 1.609467214891, 381.037016472641, 1.711504416893, 12.429443621358, 57.870076391572, 1886.777497026361], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['DataError', 16, 0.015051740357, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['Optional', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['Path', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['SeedTriage', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['Sequence', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['TORQUE_COLUMNS', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['Thresholds', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['_parse_finite', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['_runs', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['_write_fixture', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['add_argument', 10, 0.009407337723, 367.942560553633, 0.526810897512, 1.00143382775, 366.727111426544, -0.688638229577, 0.998125724795], ['anomalies', 22, 0.020696142992, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['append', 15, 0.014111006585, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['args', 12, 0.011288805268, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['bad', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['beside_script', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['bool', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['breach', 8, 0.007525870179, 367.720110573601, 0.304360917479, 1.000828382882, 365.756311360449, -1.659438295672, 0.995483486222], ['burst', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['burst_rows', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['c', 13, 0.01222953904, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['check', 14, 0.013170272813, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['checks', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['clean', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['closure', 14, 0.013170272813, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['closure_breach_episodes', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['closure_breach_rows', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['closure_fail_mm', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['closure_max_mm', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['closure_warn_mm', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['closure_warn_rows', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['column', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['cubes', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['current', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['d', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['default', 8, 0.007525870179, 367.720110573601, 0.304360917479, 1.000828382882, 365.756311360449, -1.659438295672, 0.995483486222], ['deltas', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['detail', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['dict', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['directory', 14, 0.013170272813, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['encoding', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['entry', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['events', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['exc', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['failed', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['fieldnames', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['final', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['final_outside_box', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['float', 20, 0.018814675447, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['frozen', 8, 0.007525870179, 367.720110573601, 0.304360917479, 1.000828382882, 365.756311360449, -1.659438295672, 0.995483486222], ['frozen_rows', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['get', 10, 0.009407337723, 367.942560553633, 0.526810897512, 1.00143382775, 366.727111426544, -0.688638229577, 0.998125724795], ['help', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['i', 13, 0.01222953904, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['int', 29, 0.027281279398, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['isinstance', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['isolated', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['join', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['json', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['key', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['len', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['lengths', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['lines', 8, 0.007525870179, 367.720110573601, 0.304360917479, 1.000828382882, 365.756311360449, -1.659438295672, 0.995483486222], ['list', 12, 0.011288805268, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['main', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['max', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['max_saturation_pct', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['missed', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['missed_pick', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['missing', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['missing_events', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['name', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['ok', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['outcome', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['parser', 12, 0.011288805268, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['part', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['path', 19, 0.017873941675, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['payload', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['pose', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['positive', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['previous', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['print', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['r', 35, 0.032925682032, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['range', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['raw', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['reader', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['result', 11, 0.010348071496, 367.189793195464, -0.225956460657, 0.9993850115, 366.415749656121, -1.0, 0.997278287605], ['results', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['results_dir', 8, 0.007525870179, 367.720110573601, 0.304360917479, 1.000828382882, 365.756311360449, -1.659438295672, 0.995483486222], ['row', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['row_number', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['rows', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['saturated', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['saturated_rows', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['saturation_bursts', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['saturation_max_run', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['saturation_pct', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['saturation_runs', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['seed', 14, 0.013170272813, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['seeds', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['self', 14, 0.013170272813, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['self_test', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['stale', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['stale_frozen_rows', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['stale_gap_factor', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['stale_gaps', 5, 0.004703668862, 367.387586206897, -0.028163449225, 0.999923347191, 365.170360110803, -2.245389545318, 0.993888695443], ['stale_nonincreasing_t', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['stale_rows', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['str', 26, 0.024459078081, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['sum', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['taus', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['thresholds', 24, 0.022577610536, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['times', 10, 0.009407337723, 367.942560553633, 0.526810897512, 1.00143382775, 366.727111426544, -0.688638229577, 0.998125724795], ['torque_cap', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['triage', 31, 0.029162746943, 367.415749656121, 0.0, 1.0, 366.415749656121, -1.0, 0.997278287605], ['triage_seed', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['tuple', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['type', 6, 0.005644402634, 367.498274672188, 0.082525016067, 1.000224609359, 365.252605976372, -2.163143679749, 0.994112545034], ['unsorted', 3, 0.002822201317, 367.166666666667, -0.249082989454, 0.99932206774, 365.33838731909, -2.077362337031, 0.994346017178], ['v', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097], ['value', 7, 0.006585136406, 367.609116022099, 0.193366365978, 1.000526287635, 365.447313328681, -1.96843632744, 0.994642482449], ['verified', 9, 0.008466603951, 367.831258644537, 0.415508988416, 1.001130895964, 366.181946403385, -1.233803252736, 0.996641942394], ['warn_only', 4, 0.003762935089, 367.277050310131, -0.13869934599, 0.999622500271, 365.199240331492, -2.216509324629, 0.993967299097]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-1.844781799263, -2.077362337031, -2.245389545318, -0.688638229577], [0.994979034511, 0.994346017178, 0.993888695443, 0.998125724795], [-0.00363151826, -0.028163449225, -0.249082989454, 0.526810897512]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'checks', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'help', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['DataError', 'add_argument', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'get', 'i', 'int', 'list', 'parser', 'path', 'r', 'result', 'seed', 'self', 'str', 'thresholds', 'times', 'triage'], [], [], []])
        self.assertEqual(self.band_counts, [105, 24, 0, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, -1.0, 0.997278287605, 0.0], ['triage', 31, -1.0, 0.997278287605, 0.0], ['int', 29, -1.0, 0.997278287605, 0.0], ['str', 26, -1.0, 0.997278287605, 0.0], ['thresholds', 24, -1.0, 0.997278287605, 0.0], ['anomalies', 22, -1.0, 0.997278287605, 0.0], ['float', 20, -1.0, 0.997278287605, 0.0], ['path', 19, -1.0, 0.997278287605, 0.0], ['DataError', 16, -1.0, 0.997278287605, 0.0], ['append', 15, -1.0, 0.997278287605, 0.0]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['DEFAULT_CLOSURE_FAIL_MM', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['DEFAULT_CLOSURE_WARN_MM', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['DEFAULT_MAX_SATURATION_PCT', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['DEFAULT_STALE_GAP_FACTOR', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['DEFAULT_TORQUE_CAP', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['TORQUE_COLUMNS', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['_runs', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['bad', 3, -2.077362337031, 0.994346017178, -0.249082989454], ['beside_script', 3, -2.077362337031, 0.994346017178, -0.249082989454]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-bunge" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

