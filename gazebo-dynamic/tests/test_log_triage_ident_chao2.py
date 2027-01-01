"""Identifier-chao2 parity for log_triage.py (Issue #5781, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Incidence: m in 5,10,15,20,25 contiguous blocks
[floor(j*N/m),floor((j+1)*N/m)); y_i(m) blocks containing i,
Q_k(m) counts at y_i==k, Y(m)=sum y_i.
Indices [rows,pairs,succ,uncertainty,sens,comparators,pairs_vs,shares]:
rows per m: [m,Q_1,Q_2,Y,Y/V,Y/(mV),Q_1/V,Q_2/V,A=(m-1)/m,
Chao2 classic S_c2(m)=V+A Q_1^2/(2Q_2) if Q_2>0 else
V+A Q_1(Q_1-1)/2, bias-corrected V+A Q_1(Q_1-1)/(2(Q_2+1)),
unseen=S_c2-V,completeness V/S_c2,unseen share,unseen/V,
log S_c2,log unseen (0 if unseen<=0)]; primary S_c2(10).
pairs diffs then ratios vs S_c2(10) m=5,15,20,25;
succ successive diff,ratio 5->10->15->20->25.
uncertainty m=10: [r=Q_1/Q_2,var=Q_2(0.5(Ar)^2+A^2 r^3+0.25A^2 r^4)
(0 if Q_2=0),sd,CV=sd/S_c2,C=exp(1.96 sqrt(log(1+var/unseen^2)))
(1 if unseen<=0 or var<=0),lower=V+unseen/C,upper=V+unseen*C,
width,width/S_c2].
sens: S_c2(10) at (Q_1+1),(max(Q_1-1,0)),(Q_2+1),(max(Q_2-1,0))
V,m unchanged [S,delta,ratio] each, same fallback.
comparators [inc jack1 V+Q_1*9/10, inc jack2 V+Q_1*17/10-Q_2*64/90,
inc bootstrap V+sum(1-y_i(10)/10)^10, Chao1, Chao1_bc,
lambda_z=2V_2/V_1 (0 if V_1=0),q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10
A10=sum_{k<=10}kV_k B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Good-Turing 1-V_1/N, GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N, Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios S_c2(10) vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N,Q_1(10)/V,Q_2(10)/V].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token]; incidence spectrum m=10 k=1..10:
[k,Q_k,type share,incidence share kQ_k/Y,cumulative type,incidence].
Eligible f_i>=3: per-id [id,f_i,p_i,y_i(10),loo S_c2(10),delta,ratio,
lot S_c2(10),delta,ratio] loo=remove LAST occurrence, blocks rebuilt
m=10; lot=exclude type entirely, blocks rebuilt; same fallback.
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl y_i,lot delta/ratio,loo delta.
Zero identifier-chao2 anchors in repo Markdown (code search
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
    def incidence(s,m):
        # y per distinct id, Q counter, Y
        N=len(s); blocks=[set() for _ in range(m)]
        for j in range(m):
            lo=(j*N)//m; hi=((j+1)*N)//m
            blocks[j]=set(s[lo:hi])
        y={}
        for v in set(s):
            y[v]=sum(1 for b in blocks if v in b)
        Q=collections.Counter(y.values())
        return y,Q,sum(y.values())
    def chao2(V,m,Q1,Q2):
        A=(m-1)/m if m>0 else 0.0
        if Q2>0: return V+A*Q1*Q1/(2*Q2)
        return V+A*Q1*(Q1-1)/2
    def chao2_bc(V,m,Q1,Q2):
        A=(m-1)/m if m>0 else 0.0
        return V+A*Q1*(Q1-1)/(2*(Q2+1))
    def s_of_seq(s):
        if not s: return 0.0
        y,Q,Y=incidence(s,10)
        return chao2(len(set(s)),10,Q.get(1,0),Q.get(2,0))
    c0=collections.Counter(freq.values()); V1,V2=c0.get(1,0),c0.get(2,0)
    mu=div(total,n)
    rows=[]; S={}
    inc={}
    for m in [5,10,15,20,25]:
        y,Q,Y=incidence(seq,m); inc[m]=(y,Q,Y)
        Q1,Q2=Q.get(1,0),Q.get(2,0); A=(m-1)/m
        s=chao2(n,m,Q1,Q2); S[m]=s; unseen=s-n
        rows.append([m,Q1,Q2,Y,r(div(Y,n)),r(div(Y,m*n)),r(div(Q1,n)),r(div(Q2,n)),r(A),r(s),r(chao2_bc(n,m,Q1,Q2)),r(unseen),r(div(n,s)),r(div(unseen,s)),r(div(unseen,n)),r(math.log(s)) if s>0 else 0.0,r(math.log(unseen)) if unseen>0 else 0.0])
    primary=S[10]
    pairs=[r(S[m]-primary) for m in [5,15,20,25]]+[r(div(S[m],primary)) for m in [5,15,20,25]]
    succ=[]
    for a,b in zip([5,10,15,20],[10,15,20,25]):
        succ+=[r(S[b]-S[a]),r(div(S[b],S[a]))]
    y10,Q10,Y10=inc[10]; Q1,Q2=Q10.get(1,0),Q10.get(2,0); A=0.9
    unseen=primary-n
    rr=div(Q1,Q2)
    var=Q2*(0.5*(A*rr)**2 + A*A*rr**3 + 0.25*A*A*rr**4) if Q2>0 else 0.0
    sd=math.sqrt(var)
    C=math.exp(1.96*math.sqrt(math.log(1+var/(unseen*unseen)))) if unseen>0 and var>0 else 1.0
    lower=n+unseen/C if C>0 else float(n); upper=n+unseen*C
    uncertainty=[r(rr),r(var),r(sd),r(div(sd,primary)),r(C),r(lower),r(upper),r(upper-lower),r(div(upper-lower,primary))]
    sens=[]
    for dq1,dq2 in [(1,0),(-1,0),(0,1),(0,-1)]:
        sp=chao2(n,10,max(Q1+dq1,0) if dq1<0 else Q1+dq1,max(Q2+dq2,0) if dq2<0 else Q2+dq2)
        sens+=[r(sp),r(sp-primary),r(div(sp,primary))]
    jack1=n+Q1*9/10
    jack2=n+Q1*17/10-Q2*64/90
    boot=n+sum((1-div(y10.get(v,0),10))**10 for v in freq)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=2*V2/V1 if V1>0 else 0.0
    qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*c0.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*c0.get(k,0) for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[jack1,jack2,boot,Sc,Sbc,lam,qz,Sz,Scb,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total)),r(div(Q1,n)),r(div(Q2,n))]
    indices=[rows,pairs,succ,uncertainty,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=c0.get(k,0);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    inc_spectrum=[];cum_type=0;cum_inc=0
    for k in range(1,11):
        v=Q10.get(k,0);cum_type+=v;cum_inc+=k*v
        inc_spectrum.append([k,v,r(div(v,n)),r(div(k*v,Y10)),r(div(cum_type,n)),r(div(cum_inc,Y10))])
    # note y can be 0? no, distinct in seq so y>=1; k>10 none at m=10
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        # loo: remove LAST occurrence
        idx=len(seq)-1-seq[::-1].index(v)
        loo_seq=seq[:idx]+seq[idx+1:]
        loo=s_of_seq(loo_seq)
        lot_seq=[x for x in seq if x!=v]
        lot=s_of_seq(lot_seq)
        per_id.append([v,f,r(div(f,total)),y10.get(v,0),r(loo),r(loo-primary),r(div(loo,primary)),r(lot),r(lot-primary),r(div(lot,primary))])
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
        return (indices,spectrum,inc_spectrum,per_id,singletons,exactly_two,eligible_ids,
                [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
                [len(b) for b in bands],top_elig,bot_elig,ttr,0.0,0.0,0.0,
                [[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,inc_spectrum,per_id,singletons,exactly_two,eligible_ids,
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


class TestLogTriageIdentChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.inc_spectrum,cls.per_id,cls.singletons,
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
        N=len(self.seq); blocks=[set(self.seq[(j*N)//10:((j+1)*N)//10]) for j in range(10)]
        y={v:sum(1 for b in blocks if v in b) for v in self.freq}
        self.assertEqual(dict(sorted(collections.Counter(y.values()).items())), {1: 86, 2: 55, 3: 22, 4: 24, 5: 10, 6: 9, 7: 1})
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])

    def test_indices(self):
        self.assertEqual(self.indices, [[[5, 105, 48, 393, 1.898550724638, 0.379710144928, 0.507246376812, 0.231884057971, 0.8, 298.875, 296.142857142857, 91.875, 0.692597239649, 0.307402760351, 0.44384057971, 5.700025425778, 4.520428957533], [10, 86, 55, 469, 2.265700483092, 0.226570048309, 0.415458937198, 0.265700483092, 0.9, 267.512727272727, 265.741071428571, 60.512727272727, 0.773794959628, 0.226205040372, 0.29233201581, 5.589167143794, 4.102853711057], [15, 76, 55, 512, 2.473429951691, 0.164895330113, 0.367149758454, 0.265700483092, 0.933333333333, 256.008484848485, 254.5, 49.008484848485, 0.808566950906, 0.191433049094, 0.236755965452, 5.54521058787, 3.891993443293], [20, 76, 55, 536, 2.589371980676, 0.129468599034, 0.367149758454, 0.265700483092, 0.95, 256.883636363636, 255.348214285714, 49.883636363636, 0.805812323939, 0.194187676061, 0.240983750549, 5.548623205566, 3.909693020393], [25, 68, 55, 571, 2.75845410628, 0.110338164251, 0.328502415459, 0.265700483092, 0.96, 247.354909090909, 246.051428571429, 40.354909090909, 0.836854221979, 0.163145778021, 0.194951251647, 5.510824184216, 3.69771305004]], [31.362272727273, -11.504242424242, -10.629090909091, -20.157818181818, 1.117236563086, 0.956995532356, 0.960266971155, 0.924647255526], [-31.362272727273, 0.89506558686, -11.504242424242, 0.956995532356, 0.875151515152, 1.003418447305, -9.528727272727, 0.962906445083], [1.563636363636, 291.355278978212, 17.069132344036, 0.063806804701, 1.719992200582, 242.181977716096, 311.081418945024, 68.899441228928, 0.257555750455], [268.928181818182, 1.415454545455, 1.005291167115, 266.113636363636, -1.399090909091, 0.994770002447, 266.432142857143, -1.080584415584, 0.995960624279, 268.633333333333, 1.120606060606, 1.004188982229], [284.4, 314.088888888889, 243.6692054991, 225.05, 224.146341463415, 2.105263157895, 0.878186386163, 235.71305962091, 367.415749656121, 0.964252116651, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875], [-16.887272727273, -46.576161616162, 23.843521773627, 42.462727272727, 43.366385809313, 265.407464114833, 266.634540886564, 31.799667651818, -99.903022383394, 266.548475156076, 52.838580931264, 237.952614941974, 261.163750866164, 267.317995381852, 0.940621403913, 0.851710253804, 1.097852010987, 1.188681303145, 1.193473538431, 127.068545454545, 304.619533492698, 1.134908382688, 0.72809270567, 277.430272283814, 1.246133881661, 9.049787236242, 42.134780497243, 1373.748932806324], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787, 0.415458937198, 0.265700483092]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0]])
        self.assertEqual(self.inc_spectrum, [[1, 86, 0.415458937198, 0.183368869936, 0.415458937198, 0.183368869936], [2, 55, 0.265700483092, 0.234541577825, 0.68115942029, 0.417910447761], [3, 22, 0.106280193237, 0.140724946695, 0.787439613527, 0.558635394456], [4, 24, 0.115942028986, 0.204690831557, 0.903381642512, 0.763326226013], [5, 10, 0.048309178744, 0.106609808102, 0.951690821256, 0.869936034115], [6, 9, 0.04347826087, 0.115138592751, 0.995169082126, 0.985074626866], [7, 1, 0.004830917874, 0.014925373134, 1.0, 1.0], [8, 0, 0.0, 0.0, 1.0, 1.0], [9, 0, 0.0, 0.0, 1.0, 1.0], [10, 0, 0.0, 0.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 2, 265.058035714286, -2.454691558442, 0.990824019539, 269.075, 1.562272727273, 1.005839994019], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['DataError', 16, 0.015051740357, 5, 262.705263157895, -4.807464114832, 0.982029026567, 260.386842105263, -7.125885167464, 0.973362444321], ['Optional', 9, 0.008466603951, 4, 265.058035714286, -2.454691558442, 0.990824019539, 258.543220338983, -8.969506933744, 0.966470728233], ['Path', 9, 0.008466603951, 6, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['SeedTriage', 9, 0.008466603951, 5, 267.512727272727, 0.0, 1.0, 264.058035714286, -3.454691558442, 0.987085879638], ['Sequence', 6, 0.005644402634, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['TORQUE_COLUMNS', 3, 0.002822201317, 2, 270.075, 2.562272727273, 1.009578133921, 266.512727272727, -1.0, 0.996261860098], ['Thresholds', 7, 0.006585136406, 5, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['_parse_finite', 4, 0.003762935089, 2, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['_runs', 3, 0.002822201317, 2, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['_write_fixture', 5, 0.004703668862, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['add_argument', 10, 0.009407337723, 2, 262.705263157895, -4.807464114832, 0.982029026567, 262.056034482759, -5.456692789969, 0.979602118951], ['anomalies', 22, 0.020696142992, 6, 262.705263157895, -4.807464114832, 0.982029026567, 267.928181818182, 0.415454545455, 1.001553027214], ['append', 15, 0.014111006585, 6, 262.705263157895, -4.807464114832, 0.982029026567, 270.533333333333, 3.020606060606, 1.011291448042], ['args', 12, 0.011288805268, 1, 262.705263157895, -4.807464114832, 0.982029026567, 262.056034482759, -5.456692789969, 0.979602118951], ['bad', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 262.7, -4.812727272727, 0.982009352146], ['beside_script', 3, 0.002822201317, 1, 262.705263157895, -4.807464114832, 0.982029026567, 260.386842105263, -7.125885167464, 0.973362444321], ['bool', 5, 0.004703668862, 4, 267.512727272727, 0.0, 1.0, 266.512727272727, -1.0, 0.996261860098], ['breach', 8, 0.007525870179, 2, 265.058035714286, -2.454691558442, 0.990824019539, 269.075, 1.562272727273, 1.005839994019], ['burst', 5, 0.004703668862, 1, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['burst_rows', 7, 0.006585136406, 5, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['c', 13, 0.01222953904, 3, 265.058035714286, -2.454691558442, 0.990824019539, 261.705263157895, -5.807464114832, 0.978290886665], ['check', 14, 0.013170272813, 3, 265.058035714286, -2.454691558442, 0.990824019539, 270.808181818182, 3.295454545455, 1.01231887013], ['checks', 6, 0.005644402634, 2, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['clean', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 262.7, -4.812727272727, 0.982009352146], ['closure', 14, 0.013170272813, 6, 265.058035714286, -2.454691558442, 0.990824019539, 273.253773584906, 5.741046312178, 1.021460834296], ['closure_breach_episodes', 4, 0.003762935089, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['closure_breach_rows', 5, 0.004703668862, 5, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['closure_fail_mm', 7, 0.006585136406, 5, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['closure_max_mm', 3, 0.002822201317, 3, 266.432142857143, -1.080584415584, 0.995960624279, 266.512727272727, -1.0, 0.996261860098], ['closure_warn_mm', 7, 0.006585136406, 5, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['closure_warn_rows', 4, 0.003762935089, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['column', 3, 0.002822201317, 1, 270.075, 2.562272727273, 1.009578133921, 259.449137931034, -8.063589341693, 0.969857174932], ['cubes', 7, 0.006585136406, 3, 266.432142857143, -1.080584415584, 0.995960624279, 265.432142857143, -2.080584415584, 0.992222484377], ['current', 7, 0.006585136406, 1, 270.075, 2.562272727273, 1.009578133921, 255.2075, -12.305227272727, 0.954001338934], ['d', 7, 0.006585136406, 1, 267.512727272727, 0.0, 1.0, 264.058035714286, -3.454691558442, 0.987085879638], ['default', 8, 0.007525870179, 2, 265.058035714286, -2.454691558442, 0.990824019539, 264.389473684211, -3.123253588517, 0.988324841138], ['deltas', 4, 0.003762935089, 1, 267.512727272727, 0.0, 1.0, 265.113636363636, -2.399090909091, 0.991031862545], ['detail', 4, 0.003762935089, 2, 265.058035714286, -2.454691558442, 0.990824019539, 267.633333333333, 0.120606060606, 1.000450842328], ['dict', 4, 0.003762935089, 3, 266.432142857143, -1.080584415584, 0.995960624279, 264.058035714286, -3.454691558442, 0.987085879638], ['directory', 14, 0.013170272813, 4, 265.058035714286, -2.454691558442, 0.990824019539, 268.228571428571, 0.715844155844, 1.002675925602], ['encoding', 4, 0.003762935089, 3, 267.512727272727, 0.0, 1.0, 266.512727272727, -1.0, 0.996261860098], ['entry', 7, 0.006585136406, 2, 262.705263157895, -4.807464114832, 0.982029026567, 265.113636363636, -2.399090909091, 0.991031862545], ['events', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 259.449137931034, -8.063589341693, 0.969857174932], ['exc', 3, 0.002822201317, 3, 261.744827586207, -5.76789968652, 0.978438784033, 267.928181818182, 0.415454545455, 1.001553027214], ['failed', 3, 0.002822201317, 1, 265.058035714286, -2.454691558442, 0.990824019539, 262.7, -4.812727272727, 0.982009352146], ['fieldnames', 4, 0.003762935089, 1, 267.512727272727, 0.0, 1.0, 261.705263157895, -5.807464114832, 0.978290886665], ['final', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 259.449137931034, -8.063589341693, 0.969857174932], ['final_outside_box', 4, 0.003762935089, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['float', 20, 0.018814675447, 6, 262.705263157895, -4.807464114832, 0.982029026567, 260.744827586207, -6.76789968652, 0.974700644132], ['frozen', 8, 0.007525870179, 4, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['frozen_rows', 3, 0.002822201317, 3, 266.432142857143, -1.080584415584, 0.995960624279, 264.058035714286, -3.454691558442, 0.987085879638], ['get', 10, 0.009407337723, 3, 267.512727272727, 0.0, 1.0, 261.705263157895, -5.807464114832, 0.978290886665], ['help', 4, 0.003762935089, 2, 262.705263157895, -4.807464114832, 0.982029026567, 265.113636363636, -2.399090909091, 0.991031862545], ['i', 13, 0.01222953904, 2, 265.058035714286, -2.454691558442, 0.990824019539, 269.36, 1.847272727273, 1.006905363891], ['int', 29, 0.027281279398, 6, 265.058035714286, -2.454691558442, 0.990824019539, 265.909433962264, -1.603293310463, 0.994006665302], ['isinstance', 5, 0.004703668862, 2, 267.512727272727, 0.0, 1.0, 261.705263157895, -5.807464114832, 0.978290886665], ['isolated', 5, 0.004703668862, 1, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['join', 6, 0.005644402634, 3, 266.432142857143, -1.080584415584, 0.995960624279, 266.512727272727, -1.0, 0.996261860098], ['json', 5, 0.004703668862, 3, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['key', 4, 0.003762935089, 2, 270.075, 2.562272727273, 1.009578133921, 261.705263157895, -5.807464114832, 0.978290886665], ['len', 9, 0.008466603951, 4, 265.058035714286, -2.454691558442, 0.990824019539, 269.075, 1.562272727273, 1.005839994019], ['lengths', 4, 0.003762935089, 1, 270.075, 2.562272727273, 1.009578133921, 261.705263157895, -5.807464114832, 0.978290886665], ['lines', 8, 0.007525870179, 3, 267.512727272727, 0.0, 1.0, 265.432142857143, -2.080584415584, 0.992222484377], ['list', 12, 0.011288805268, 6, 265.058035714286, -2.454691558442, 0.990824019539, 256.43, -11.082727272727, 0.958571214963], ['main', 7, 0.006585136406, 3, 261.744827586207, -5.76789968652, 0.978438784033, 264.389473684211, -3.123253588517, 0.988324841138], ['max', 5, 0.004703668862, 2, 267.512727272727, 0.0, 1.0, 264.058035714286, -3.454691558442, 0.987085879638], ['max_saturation_pct', 6, 0.005644402634, 4, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['missed', 7, 0.006585136406, 2, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['missed_pick', 7, 0.006585136406, 5, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['missing', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 259.449137931034, -8.063589341693, 0.969857174932], ['missing_events', 3, 0.002822201317, 3, 266.432142857143, -1.080584415584, 0.995960624279, 265.432142857143, -2.080584415584, 0.992222484377], ['name', 6, 0.005644402634, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['ok', 5, 0.004703668862, 2, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['outcome', 9, 0.008466603951, 2, 265.058035714286, -2.454691558442, 0.990824019539, 264.389473684211, -3.123253588517, 0.988324841138], ['parser', 12, 0.011288805268, 2, 262.705263157895, -4.807464114832, 0.982029026567, 264.389473684211, -3.123253588517, 0.988324841138], ['part', 3, 0.002822201317, 1, 265.058035714286, -2.454691558442, 0.990824019539, 262.7, -4.812727272727, 0.982009352146], ['path', 19, 0.017873941675, 3, 267.512727272727, 0.0, 1.0, 270.003846153846, 2.491118881119, 1.009312150889], ['payload', 3, 0.002822201317, 1, 262.705263157895, -4.807464114832, 0.982029026567, 260.386842105263, -7.125885167464, 0.973362444321], ['pose', 5, 0.004703668862, 1, 267.512727272727, 0.0, 1.0, 264.058035714286, -3.454691558442, 0.987085879638], ['positive', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 262.7, -4.812727272727, 0.982009352146], ['previous', 4, 0.003762935089, 2, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['print', 5, 0.004703668862, 2, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['r', 35, 0.032925682032, 3, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['range', 5, 0.004703668862, 2, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['raw', 7, 0.006585136406, 2, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['reader', 3, 0.002822201317, 1, 267.512727272727, 0.0, 1.0, 259.449137931034, -8.063589341693, 0.969857174932], ['result', 11, 0.010348071496, 4, 267.512727272727, 0.0, 1.0, 259.449137931034, -8.063589341693, 0.969857174932], ['results', 7, 0.006585136406, 3, 262.705263157895, -4.807464114832, 0.982029026567, 263.039473684211, -4.473253588517, 0.983278352271], ['results_dir', 8, 0.007525870179, 2, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['row', 7, 0.006585136406, 1, 267.512727272727, 0.0, 1.0, 261.705263157895, -5.807464114832, 0.978290886665], ['row_number', 7, 0.006585136406, 2, 267.512727272727, 0.0, 1.0, 265.113636363636, -2.399090909091, 0.991031862545], ['rows', 9, 0.008466603951, 4, 267.512727272727, 0.0, 1.0, 262.7, -4.812727272727, 0.982009352146], ['saturated', 4, 0.003762935089, 2, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['saturated_rows', 5, 0.004703668862, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['saturation_bursts', 5, 0.004703668862, 5, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['saturation_max_run', 5, 0.004703668862, 4, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['saturation_pct', 4, 0.003762935089, 4, 267.512727272727, 0.0, 1.0, 264.058035714286, -3.454691558442, 0.987085879638], ['saturation_runs', 4, 0.003762935089, 1, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['seed', 14, 0.013170272813, 5, 262.705263157895, -4.807464114832, 0.982029026567, 265.432142857143, -2.080584415584, 0.992222484377], ['seeds', 4, 0.003762935089, 2, 265.058035714286, -2.454691558442, 0.990824019539, 267.633333333333, 0.120606060606, 1.000450842328], ['self', 14, 0.013170272813, 2, 270.075, 2.562272727273, 1.009578133921, 265.909433962264, -1.603293310463, 0.994006665302], ['self_test', 3, 0.002822201317, 2, 262.705263157895, -4.807464114832, 0.982029026567, 262.7, -4.812727272727, 0.982009352146], ['stale', 4, 0.003762935089, 1, 265.058035714286, -2.454691558442, 0.990824019539, 265.113636363636, -2.399090909091, 0.991031862545], ['stale_frozen_rows', 5, 0.004703668862, 4, 265.058035714286, -2.454691558442, 0.990824019539, 269.075, 1.562272727273, 1.005839994019], ['stale_gap_factor', 6, 0.005644402634, 4, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['stale_gaps', 5, 0.004703668862, 4, 265.058035714286, -2.454691558442, 0.990824019539, 269.075, 1.562272727273, 1.005839994019], ['stale_nonincreasing_t', 4, 0.003762935089, 3, 266.432142857143, -1.080584415584, 0.995960624279, 266.512727272727, -1.0, 0.996261860098], ['stale_rows', 4, 0.003762935089, 4, 262.705263157895, -4.807464114832, 0.982029026567, 266.512727272727, -1.0, 0.996261860098], ['str', 26, 0.024459078081, 7, 265.058035714286, -2.454691558442, 0.990824019539, 270.808181818182, 3.295454545455, 1.01231887013], ['sum', 7, 0.006585136406, 3, 267.512727272727, 0.0, 1.0, 269.075, 1.562272727273, 1.005839994019], ['taus', 7, 0.006585136406, 3, 265.058035714286, -2.454691558442, 0.990824019539, 266.822321428571, -0.690405844156, 0.997419166366], ['thresholds', 24, 0.022577610536, 6, 262.705263157895, -4.807464114832, 0.982029026567, 269.075, 1.562272727273, 1.005839994019], ['times', 10, 0.009407337723, 6, 265.058035714286, -2.454691558442, 0.990824019539, 265.432142857143, -2.080584415584, 0.992222484377], ['torque_cap', 6, 0.005644402634, 4, 262.705263157895, -4.807464114832, 0.982029026567, 264.058035714286, -3.454691558442, 0.987085879638], ['triage', 31, 0.029162746943, 4, 267.512727272727, 0.0, 1.0, 273.015384615385, 5.502657342657, 1.020569702977], ['triage_seed', 3, 0.002822201317, 3, 261.744827586207, -5.76789968652, 0.978438784033, 266.512727272727, -1.0, 0.996261860098], ['tuple', 4, 0.003762935089, 2, 265.058035714286, -2.454691558442, 0.990824019539, 267.633333333333, 0.120606060606, 1.000450842328], ['type', 6, 0.005644402634, 1, 265.058035714286, -2.454691558442, 0.990824019539, 264.058035714286, -3.454691558442, 0.987085879638], ['unsorted', 3, 0.002822201317, 3, 266.432142857143, -1.080584415584, 0.995960624279, 265.432142857143, -2.080584415584, 0.992222484377], ['v', 4, 0.003762935089, 1, 267.512727272727, 0.0, 1.0, 267.633333333333, 0.120606060606, 1.000450842328], ['value', 7, 0.006585136406, 2, 270.075, 2.562272727273, 1.009578133921, 255.2075, -12.305227272727, 0.954001338934], ['verified', 9, 0.008466603951, 4, 265.058035714286, -2.454691558442, 0.990824019539, 266.512727272727, -1.0, 0.996261860098], ['warn_only', 4, 0.003762935089, 1, 265.058035714286, -2.454691558442, 0.990824019539, 265.113636363636, -2.399090909091, 0.991031862545]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-2.36206634011, -2.080584415584, -12.305227272727, 5.741046312178], [0.991170265564, 0.992222484377, 0.954001338934, 1.021460834296], [-1.980909086798, -2.454691558442, -5.76789968652, 2.562272727273]])
        self.assertEqual(self.bands, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Thresholds', 'add_argument', 'args', 'bad', 'beside_script', 'burst', 'c', 'clean', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'dict', 'entry', 'events', 'failed', 'fieldnames', 'final', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'int', 'isinstance', 'isolated', 'key', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed_pick', 'missing', 'missing_events', 'outcome', 'parser', 'part', 'payload', 'pose', 'positive', 'print', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturation_max_run', 'saturation_pct', 'seed', 'self', 'self_test', 'stale', 'stale_gap_factor', 'times', 'torque_cap', 'type', 'unsorted', 'value', 'warn_only'], ['Sequence', 'TORQUE_COLUMNS', '_write_fixture', 'bool', 'burst_rows', 'checks', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'encoding', 'final_outside_box', 'join', 'json', 'missed', 'name', 'ok', 'r', 'range', 'raw', 'saturated_rows', 'saturation_bursts', 'stale_nonincreasing_t', 'stale_rows', 'taus', 'triage_seed', 'verified'], [], [], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', '_parse_finite', '_runs', 'anomalies', 'append', 'breach', 'check', 'closure', 'detail', 'directory', 'exc', 'i', 'len', 'path', 'previous', 'saturated', 'saturation_runs', 'seeds', 'stale_frozen_rows', 'stale_gaps', 'str', 'sum', 'thresholds', 'triage', 'tuple', 'v']])
        self.assertEqual(self.band_counts, [69, 29, 0, 0, 31])
        self.assertEqual(self.top_elig, [['r', 35, 3, -1.0, 0.996261860098, -4.807464114832], ['triage', 31, 4, 5.502657342657, 1.020569702977, 0.0], ['int', 29, 6, -1.603293310463, 0.994006665302, -2.454691558442], ['str', 26, 7, 3.295454545455, 1.01231887013, -2.454691558442], ['thresholds', 24, 6, 1.562272727273, 1.005839994019, -4.807464114832], ['anomalies', 22, 6, 0.415454545455, 1.001553027214, -4.807464114832], ['float', 20, 6, -6.76789968652, 0.974700644132, -4.807464114832], ['path', 19, 3, 2.491118881119, 1.009312150889, 0.0], ['DataError', 16, 5, -7.125885167464, 0.973362444321, -4.807464114832], ['append', 15, 6, 3.020606060606, 1.011291448042, -4.807464114832]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 2, 1.562272727273, 1.005839994019, 0.0], ['DEFAULT_CLOSURE_FAIL_MM', 3, 2, 1.562272727273, 1.005839994019, 0.0], ['DEFAULT_CLOSURE_WARN_MM', 3, 2, 1.562272727273, 1.005839994019, 0.0], ['DEFAULT_MAX_SATURATION_PCT', 3, 2, 1.562272727273, 1.005839994019, 0.0], ['DEFAULT_STALE_GAP_FACTOR', 3, 2, 1.562272727273, 1.005839994019, -2.454691558442], ['DEFAULT_TORQUE_CAP', 3, 2, 1.562272727273, 1.005839994019, 0.0], ['TORQUE_COLUMNS', 3, 2, -1.0, 0.996261860098, 2.562272727273], ['_runs', 3, 2, 0.120606060606, 1.000450842328, 0.0], ['bad', 3, 1, -4.812727272727, 0.982009352146, 0.0], ['beside_script', 3, 1, -7.125885167464, 0.973362444321, -4.807464114832]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao2" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

