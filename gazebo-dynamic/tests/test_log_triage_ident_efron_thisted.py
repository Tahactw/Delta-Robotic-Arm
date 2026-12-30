"""Identifier-efron-thisted parity for log_triage.py (Issue #5811, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Efron-Thisted: t in 0.25,0.5,1.0,2.0,4.0, K in 1..10,
a_k(t)=(-1)^(k+1) V_k t^k, U_K(t)=sum a_k(t) k<=K, S_K(t)=V+U_K(t).
Indices [rows,pairs_K,succ_K,pairs_t,succ_t,damped,sens,comparators,
pairs_vs,shares]:
rows per (t,K): [t,K,terms a_1..a_K,U_K,S_K,unseen share U_K/S_K,
completeness V/S_K,log S_K (0 if S_K<=0),sum abs a_k,
cancellation abs(U_K)/sum abs a_k]; primary S_10(1.0), unseen U_10(1.0).
pairs_K diffs then ratios S_K(1.0) vs primary K=1..9;
succ_K successive diff,ratio K=1->...->10 at t=1.0;
pairs_t diffs then ratios S_10(t) vs primary t=0.25,0.5,2.0,4.0;
succ_t successive diff,ratio t=0.25->0.5->1.0->2.0->4.0 at K=10.
damped d in 0.5,0.75,0.9: [d,U_d=sum (-1)^(k+1)V_k d^(k-1) k<=10,
S_d=V+U_d,unseen share,completeness,diff vs primary,ratio].
sens: primary recomputed at (V_1+1),(max(V_1-1,0)),(V_2+1),
(max(V_2-1,0)),(V_3+1),(max(V_3-1,0)), V/other V_k unchanged,
[k,delta,S,delta vs primary,ratio] each.
comparators [Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), lambda_z=2V_2/V_1 (0 if V_1=0),
q_z=1-exp(-lambda_z), S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing 1-V_1/N,
GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios primary vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,Efron-Thisted signed term at t=1.0
(0.0 beyond truncation),abs share V_k/sum V_j j<=10
(0.0 beyond truncation)].
Eligible f_i>=3: per-id [id,f_i,p_i,loo primary,delta,ratio,
lot primary,delta,ratio] loo=remove one occurrence (spectrum rebuilt,
V drops only if f_i becomes 0), lot=exclude type entirely
(V and spectrum rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-efron-thisted anchors in repo Markdown (code search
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
    c0=collections.Counter(freq.values())
    Vk={k:c0.get(k,0) for k in range(1,11)}
    V1,V2,V3=Vk[1],Vk[2],Vk[3]
    mu=div(total,n)
    def U_of(vk,K,t):
        return sum(((-1)**(k+1))*vk.get(k,0)*(t**k) for k in range(1,K+1))
    def primary_of_freq(fr):
        vv=len(fr); cc=collections.Counter(fr.values())
        vk={k:cc.get(k,0) for k in range(1,11)}
        return vv+U_of(vk,10,1.0)
    rows=[]; S={}
    for t in [0.25,0.5,1.0,2.0,4.0]:
        for K in range(1,11):
            terms=[((-1)**(k+1))*Vk[k]*(t**k) for k in range(1,K+1)]
            U=sum(terms); s=n+U; S[(t,K)]=s
            abs_sum=sum(abs(x) for x in terms)
            rows.append([t,K,[r(x) for x in terms],r(U),r(s),r(div(U,s)),r(div(n,s)),
                         r(math.log(s)) if s>0 else 0.0,r(abs_sum),r(div(abs(U),abs_sum))])
    primary=S[(1.0,10)]
    pairs_K=[r(S[(1.0,K)]-primary) for K in range(1,10)]+[r(div(S[(1.0,K)],primary)) for K in range(1,10)]
    succ_K=[]
    for K in range(1,10):
        succ_K+=[r(S[(1.0,K+1)]-S[(1.0,K)]),r(div(S[(1.0,K+1)],S[(1.0,K)]))]
    pairs_t=[r(S[(t,10)]-primary) for t in [0.25,0.5,2.0,4.0]]+[r(div(S[(t,10)],primary)) for t in [0.25,0.5,2.0,4.0]]
    succ_t=[]
    for a,b in zip([0.25,0.5,1.0,2.0],[0.5,1.0,2.0,4.0]):
        succ_t+=[r(S[(b,10)]-S[(a,10)]),r(div(S[(b,10)],S[(a,10)]))]
    damped=[]
    for d in [0.5,0.75,0.9]:
        Ud=sum(((-1)**(k+1))*Vk[k]*(d**(k-1)) for k in range(1,11))
        sd=n+Ud
        damped.append([d,r(Ud),r(sd),r(div(Ud,sd)),r(div(n,sd)),r(sd-primary),r(div(sd,primary))])
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            sp=n+U_of(vk,10,1.0)
            sens.append([k,delta,r(sp),r(sp-primary),r(div(sp,primary))])
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,lam,qz,Sz,Scb,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[rows,pairs_K,succ_K,pairs_t,succ_t,damped,sens,comparators,pairs_vs,shares]
    denom10=sum(Vk.values())
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),
                         r(((-1)**(k+1))*v),r(div(v,denom10))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),0.0,0.0])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=primary_of_freq(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=primary_of_freq(lot_fr)
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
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


class TestLogTriageIdentEfronThisted(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[[0.25, 1, [9.5], 9.5, 216.5, 0.043879907621, 0.956120092379, 5.377590547443, 9.5, 1.0], [0.25, 2, [9.5, -2.5], 7.0, 214.0, 0.032710280374, 0.967289719626, 5.365976015022, 12.0, 0.583333333333], [0.25, 3, [9.5, -2.5, 0.421875], 7.421875, 214.421875, 0.034613422721, 0.965386577279, 5.36794545291, 12.421875, 0.59748427673], [0.25, 4, [9.5, -2.5, 0.421875, -0.08984375], 7.33203125, 214.33203125, 0.034208751754, 0.965791248246, 5.367526360512, 12.51171875, 0.586013112707], [0.25, 5, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625], 7.3486328125, 214.3486328125, 0.034283553462, 0.965716446538, 5.367603814729, 12.5283203125, 0.586561696157], [0.25, 6, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625, -0.001953125], 7.3466796875, 214.3466796875, 0.034274753862, 0.965725246138, 5.367594702779, 12.5302734375, 0.586314394825], [0.25, 7, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625, -0.001953125, 0.001098632812], 7.347778320312, 214.347778320312, 0.034279703657, 0.965720296343, 5.367599828261, 12.531372070312, 0.586350662887], [0.25, 8, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625, -0.001953125, 0.001098632812, -7.6293945e-05], 7.347702026367, 214.347702026367, 0.034279359923, 0.965720640077, 5.367599472326, 12.531448364258, 0.586341004869], [0.25, 9, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625, -0.001953125, 0.001098632812, -7.6293945e-05, 2.6702881e-05], 7.347728729248, 214.347728729248, 0.03427948023, 0.96572051977, 5.367599596903, 12.531475067139, 0.586341886321], [0.25, 10, [9.5, -2.5, 0.421875, -0.08984375, 0.0166015625, -0.001953125, 0.001098632812, -7.6293945e-05, 2.6702881e-05, -2.861023e-06], 7.347725868225, 214.347725868225, 0.03427946734, 0.96572053266, 5.367599583556, 12.531477928162, 0.586341524148], [0.5, 1, [19.0], 19.0, 226.0, 0.08407079646, 0.91592920354, 5.420534999272, 19.0, 1.0], [0.5, 2, [19.0, -10.0], 9.0, 216.0, 0.041666666667, 0.958333333333, 5.375278407684, 29.0, 0.310344827586], [0.5, 3, [19.0, -10.0, 3.375], 12.375, 219.375, 0.05641025641, 0.94358974359, 5.39078259422, 32.375, 0.382239382239], [0.5, 4, [19.0, -10.0, 3.375, -1.4375], 10.9375, 217.9375, 0.050186406653, 0.949813593347, 5.384208324436, 33.8125, 0.323475046211], [0.5, 5, [19.0, -10.0, 3.375, -1.4375, 0.53125], 11.46875, 218.46875, 0.052496066371, 0.947503933629, 5.386642983712, 34.34375, 0.333939945405], [0.5, 6, [19.0, -10.0, 3.375, -1.4375, 0.53125, -0.125], 11.34375, 218.34375, 0.051953628167, 0.948046371833, 5.386070655753, 34.46875, 0.329102447869], [0.5, 7, [19.0, -10.0, 3.375, -1.4375, 0.53125, -0.125, 0.140625], 11.484375, 218.484375, 0.052563827505, 0.947436172495, 5.386714501681, 34.609375, 0.331828442438], [0.5, 8, [19.0, -10.0, 3.375, -1.4375, 0.53125, -0.125, 0.140625, -0.01953125], 11.46484375, 218.46484375, 0.052479124573, 0.947520875427, 5.386625103421, 34.62890625, 0.331077270164], [0.5, 9, [19.0, -10.0, 3.375, -1.4375, 0.53125, -0.125, 0.140625, -0.01953125, 0.013671875], 11.478515625, 218.478515625, 0.052538418215, 0.947461581785, 5.386687683042, 34.642578125, 0.331341264024], [0.5, 10, [19.0, -10.0, 3.375, -1.4375, 0.53125, -0.125, 0.140625, -0.01953125, 0.013671875, -0.0029296875], 11.4755859375, 218.4755859375, 0.05252571306, 0.94747428694, 5.386674273453, 34.6455078125, 0.331228683372], [1.0, 1, [38.0], 38.0, 245.0, 0.155102040816, 0.844897959184, 5.501258210545, 38.0, 1.0], [1.0, 2, [38.0, -40.0], -2.0, 205.0, -0.009756097561, 1.009756097561, 5.323009979138, 78.0, 0.025641025641], [1.0, 3, [38.0, -40.0, 27.0], 25.0, 232.0, 0.10775862069, 0.89224137931, 5.446737371666, 105.0, 0.238095238095], [1.0, 4, [38.0, -40.0, 27.0, -23.0], 2.0, 209.0, 0.00956937799, 0.99043062201, 5.342334251965, 128.0, 0.015625], [1.0, 5, [38.0, -40.0, 27.0, -23.0, 17.0], 19.0, 226.0, 0.08407079646, 0.91592920354, 5.420534999272, 145.0, 0.131034482759], [1.0, 6, [38.0, -40.0, 27.0, -23.0, 17.0, -8.0], 11.0, 218.0, 0.050458715596, 0.949541284404, 5.384495062789, 153.0, 0.071895424837], [1.0, 7, [38.0, -40.0, 27.0, -23.0, 17.0, -8.0, 18.0], 29.0, 236.0, 0.122881355932, 0.877118644068, 5.463831805026, 171.0, 0.169590643275], [1.0, 8, [38.0, -40.0, 27.0, -23.0, 17.0, -8.0, 18.0, -5.0], 24.0, 231.0, 0.103896103896, 0.896103896104, 5.442417710522, 176.0, 0.136363636364], [1.0, 9, [38.0, -40.0, 27.0, -23.0, 17.0, -8.0, 18.0, -5.0, 7.0], 31.0, 238.0, 0.13025210084, 0.86974789916, 5.472270673671, 183.0, 0.169398907104], [1.0, 10, [38.0, -40.0, 27.0, -23.0, 17.0, -8.0, 18.0, -5.0, 7.0, -3.0], 28.0, 235.0, 0.11914893617, 0.88085106383, 5.459585514144, 186.0, 0.150537634409], [2.0, 1, [76.0], 76.0, 283.0, 0.268551236749, 0.731448763251, 5.645446897643, 76.0, 1.0], [2.0, 2, [76.0, -160.0], -84.0, 123.0, -0.682926829268, 1.682926829268, 4.812184355372, 236.0, 0.35593220339], [2.0, 3, [76.0, -160.0, 216.0], 132.0, 339.0, 0.389380530973, 0.610619469027, 5.82600010738, 452.0, 0.29203539823], [2.0, 4, [76.0, -160.0, 216.0, -368.0], -236.0, -29.0, 0.0, 0.0, 0.0, 820.0, 0.287804878049], [2.0, 5, [76.0, -160.0, 216.0, -368.0, 544.0], 308.0, 515.0, 0.598058252427, 0.401941747573, 6.244166900664, 1364.0, 0.225806451613], [2.0, 6, [76.0, -160.0, 216.0, -368.0, 544.0, -512.0], -204.0, 3.0, -68.0, 69.0, 1.098612288668, 1876.0, 0.108742004264], [2.0, 7, [76.0, -160.0, 216.0, -368.0, 544.0, -512.0, 2304.0], 2100.0, 2307.0, 0.910273081925, 0.089726918075, 7.743703258174, 4180.0, 0.502392344498], [2.0, 8, [76.0, -160.0, 216.0, -368.0, 544.0, -512.0, 2304.0, -1280.0], 820.0, 1027.0, 0.798442064265, 0.201557935735, 6.934397209929, 5460.0, 0.150183150183], [2.0, 9, [76.0, -160.0, 216.0, -368.0, 544.0, -512.0, 2304.0, -1280.0, 3584.0], 4404.0, 4611.0, 0.955107351984, 0.044892648016, 8.436200032207, 9044.0, 0.486952675807], [2.0, 10, [76.0, -160.0, 216.0, -368.0, 544.0, -512.0, 2304.0, -1280.0, 3584.0, -3072.0], 1332.0, 1539.0, 0.865497076023, 0.134502923977, 7.338888133839, 12116.0, 0.109937273027], [4.0, 1, [152.0], 152.0, 359.0, 0.423398328691, 0.576601671309, 5.883322388488, 152.0, 1.0], [4.0, 2, [152.0, -640.0], -488.0, -281.0, 0.0, 0.0, 0.0, 792.0, 0.616161616162], [4.0, 3, [152.0, -640.0, 1728.0], 1240.0, 1447.0, 0.856945404285, 0.143054595715, 7.277247726631, 2520.0, 0.492063492063], [4.0, 4, [152.0, -640.0, 1728.0, -5888.0], -4648.0, -4441.0, 0.0, 0.0, 0.0, 8408.0, 0.552806850618], [4.0, 5, [152.0, -640.0, 1728.0, -5888.0, 17408.0], 12760.0, 12967.0, 0.984036400093, 0.015963599907, 9.470162947549, 25816.0, 0.494267121165], [4.0, 6, [152.0, -640.0, 1728.0, -5888.0, 17408.0, -32768.0], -20008.0, -19801.0, 0.0, 0.0, 0.0, 58584.0, 0.341526696709], [4.0, 7, [152.0, -640.0, 1728.0, -5888.0, 17408.0, -32768.0, 294912.0], 274904.0, 275111.0, 0.999247576433, 0.000752423567, 12.524929931573, 353496.0, 0.777672166022], [4.0, 8, [152.0, -640.0, 1728.0, -5888.0, 17408.0, -32768.0, 294912.0, -327680.0], -52776.0, -52569.0, 0.0, 0.0, 0.0, 681176.0, 0.077477773732], [4.0, 9, [152.0, -640.0, 1728.0, -5888.0, 17408.0, -32768.0, 294912.0, -327680.0, 1835008.0], 1782232.0, 1782439.0, 0.999883866993, 0.000116133007, 14.393493209086, 2516184.0, 0.708307500564], [4.0, 10, [152.0, -640.0, 1728.0, -5888.0, 17408.0, -32768.0, 294912.0, -327680.0, 1835008.0, -3145728.0], -1363496.0, -1363289.0, 0.0, 0.0, 0.0, 5661912.0, 0.240819002485]], [10.0, -30.0, -3.0, -26.0, -9.0, -17.0, 1.0, -4.0, 3.0, 1.042553191489, 0.872340425532, 0.987234042553, 0.889361702128, 0.96170212766, 0.927659574468, 1.004255319149, 0.982978723404, 1.012765957447], [-40.0, 0.836734693878, 27.0, 1.131707317073, -23.0, 0.900862068966, 17.0, 1.081339712919, -8.0, 0.964601769912, 18.0, 1.082568807339, -5.0, 0.978813559322, 7.0, 1.030303030303, -3.0, 0.987394957983], [-20.652274131775, -16.5244140625, 1304.0, -1363524.0, 0.912117982418, 0.929683344415, 6.548936170213, -5801.229787234042], [4.127860069275, 1.019257774033, 16.5244140625, 1.075635060053, 1304.0, 6.548936170213, -1364828.0, -885.827810266407], [[0.5, 22.951171875, 229.951171875, 0.099808892853, 0.900191107147, -5.048828125, 0.978515625], [0.75, 19.976573944092, 226.976573944092, 0.088011611053, 0.911988388947, -8.023426055908, 0.965857761464], [0.9, 22.558242503, 229.558242503, 0.098268057191, 0.901731942809, -5.441757497, 0.976843585119]], [[1, 1, 236.0, 1.0, 1.004255319149], [1, -1, 234.0, -1.0, 0.995744680851], [2, 1, 234.0, -1.0, 0.995744680851], [2, -1, 236.0, 1.0, 1.004255319149], [3, 1, 236.0, 1.0, 1.004255319149], [3, -1, 234.0, -1.0, 0.995744680851]], [225.05, 224.146341463415, 2.105263157895, 0.878186386163, 235.71305962091, 367.415749656121, 244.964252116651, 243.0056089701, 228.284084482512, 0.964252116651, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875], [9.95, 10.853658536585, 232.894736842105, 234.121813613837, -0.71305962091, -132.415749656121, -9.964252116651, -8.0056089701, 6.715915517488, 234.035747883349, 20.325853658537, 205.439887669247, 228.651023593436, 234.805268109125, 1.044212397245, 1.048422198041, 111.625, 267.596951743545, 0.996974882842, 0.639602412852, 0.959323648122, 0.967055867541, 1.029419114051, 243.712195121951, 1.094682354652, 7.949902130633, 37.013840491998, 1206.787439613527], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 38, 0.204301075269], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, -40, 0.215053763441], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 27, 0.145161290323], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, -23, 0.123655913978], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 17, 0.091397849462], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, -8, 0.043010752688], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 18, 0.096774193548], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, -5, 0.02688172043], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 7, 0.037634408602], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, -3, 0.016129032258], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DataError', 16, 0.015051740357, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['Optional', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Path', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['SeedTriage', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Sequence', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['TORQUE_COLUMNS', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Thresholds', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['_parse_finite', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['_runs', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['_write_fixture', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['add_argument', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['anomalies', 22, 0.020696142992, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['append', 15, 0.014111006585, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['args', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['bad', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['beside_script', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['bool', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['breach', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['burst', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['burst_rows', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['c', 13, 0.01222953904, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['check', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['checks', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['clean', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['closure_breach_episodes', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['closure_breach_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_fail_mm', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_max_mm', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_warn_mm', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_warn_rows', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['column', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['cubes', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['current', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['d', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['default', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['deltas', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['detail', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['dict', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['directory', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['encoding', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['entry', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['events', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['exc', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['failed', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['fieldnames', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['final', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['final_outside_box', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['float', 20, 0.018814675447, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['frozen', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['frozen_rows', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['get', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['help', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['i', 13, 0.01222953904, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['int', 29, 0.027281279398, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['isinstance', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['isolated', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['join', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['json', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['key', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['len', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['lengths', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['lines', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['list', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['main', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['max', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['max_saturation_pct', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['missed', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missed_pick', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missing', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missing_events', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['name', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['ok', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['outcome', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['parser', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['part', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['path', 19, 0.017873941675, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['payload', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['pose', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['positive', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['previous', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['print', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['r', 35, 0.032925682032, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['range', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['raw', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['reader', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['result', 11, 0.010348071496, 234.0, -1.0, 0.995744680851, 234.0, -1.0, 0.995744680851], ['results', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['results_dir', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['row', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['row_number', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['rows', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturated', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['saturated_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_bursts', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_max_run', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_pct', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['saturation_runs', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['seed', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['seeds', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['self', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['self_test', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_frozen_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale_gap_factor', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_gaps', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale_nonincreasing_t', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_rows', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['str', 26, 0.024459078081, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['sum', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['taus', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['thresholds', 24, 0.022577610536, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['times', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['torque_cap', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['triage', 31, 0.029162746943, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['triage_seed', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['tuple', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['type', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['unsorted', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['v', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['value', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['verified', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['warn_only', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-1.232558139535, -2.0, -2.0, 0.0], [0.994755071747, 0.991489361702, 0.991489361702, 1.0], [-0.472868217054, -2.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'TORQUE_COLUMNS', 'Thresholds', '_runs', '_write_fixture', 'bad', 'beside_script', 'bool', 'burst', 'burst_rows', 'clean', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'column', 'cubes', 'current', 'd', 'entry', 'events', 'exc', 'failed', 'final', 'frozen_rows', 'isinstance', 'isolated', 'json', 'len', 'main', 'max', 'missed', 'missed_pick', 'missing', 'missing_events', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'print', 'range', 'raw', 'reader', 'results', 'row', 'row_number', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'self_test', 'stale_frozen_rows', 'stale_gaps', 'sum', 'taus', 'triage_seed', 'unsorted', 'value', 'verified'], ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'int', 'list', 'parser', 'path', 'r', 'result', 'seed', 'self', 'str', 'thresholds', 'triage'], [], ['Sequence', '_parse_finite', 'add_argument', 'breach', 'checks', 'closure_breach_episodes', 'closure_warn_rows', 'default', 'deltas', 'detail', 'dict', 'encoding', 'fieldnames', 'final_outside_box', 'frozen', 'get', 'help', 'join', 'key', 'lengths', 'lines', 'max_saturation_pct', 'name', 'previous', 'results_dir', 'saturated', 'saturation_pct', 'saturation_runs', 'seeds', 'stale', 'stale_gap_factor', 'stale_nonincreasing_t', 'stale_rows', 'times', 'torque_cap', 'tuple', 'type', 'v', 'warn_only'], []])
        self.assertEqual(self.band_counts, [69, 21, 0, 39, 0])
        self.assertEqual(self.top_elig, [['r', 35, -1.0, 0.995744680851, 0.0], ['triage', 31, -1.0, 0.995744680851, 0.0], ['int', 29, -1.0, 0.995744680851, 0.0], ['str', 26, -1.0, 0.995744680851, 0.0], ['thresholds', 24, -1.0, 0.995744680851, 0.0], ['anomalies', 22, -1.0, 0.995744680851, 0.0], ['float', 20, -1.0, 0.995744680851, 0.0], ['path', 19, -1.0, 0.995744680851, 0.0], ['DataError', 16, -1.0, 0.995744680851, 0.0], ['append', 15, -1.0, 0.995744680851, 0.0]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -2.0, 0.991489361702, -2.0], ['DEFAULT_CLOSURE_FAIL_MM', 3, -2.0, 0.991489361702, -2.0], ['DEFAULT_CLOSURE_WARN_MM', 3, -2.0, 0.991489361702, -2.0], ['DEFAULT_MAX_SATURATION_PCT', 3, -2.0, 0.991489361702, -2.0], ['DEFAULT_STALE_GAP_FACTOR', 3, -2.0, 0.991489361702, -2.0], ['DEFAULT_TORQUE_CAP', 3, -2.0, 0.991489361702, -2.0], ['TORQUE_COLUMNS', 3, -2.0, 0.991489361702, -2.0], ['_runs', 3, -2.0, 0.991489361702, -2.0], ['bad', 3, -2.0, 0.991489361702, -2.0], ['beside_script', 3, -2.0, 0.991489361702, -2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-efron-thisted" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

