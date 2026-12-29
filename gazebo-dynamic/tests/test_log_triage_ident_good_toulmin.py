"""Identifier-good-toulmin parity for log_triage.py (Issue #5901, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated;
raw signed values pinned even if negative).
Good-Toulmin: t in 0.25/0.5/1/2/4, K=1..10,
term_k(t)=(-1)^(k+1)*t^k*V_k, U_K(t)=sum k<=K term_k(t),
S_K(t)=V+U_K(t); primary S_10(1.0) (Efron-Thisted form).
Indices [core,rows,pairs_t,succ,damped,sens,comparators,pairs_vs,shares]:
core [U_10(1),S_10(1),U/S,V/S,ln S (0 if S<=0),
cancellation sum k<=10 |term_k(1)|, |U|/cancellation].
rows per t,K [t,K,U_K,S_K,U/S,V/S,ln S,cancellation,|U|/cancellation].
pairs_t pairwise t<j at K=10: U diff,ratio,S diff,ratio.
succ per t,K>1 [t,K,U_K-U_(K-1),ratio,S diff,ratio].
damped d=0.5/0.75/0.9 U=sum term_k(1)*d^(k-1), S=V+U:
[d,U,S,S-primary,S/primary,U-U_primary,U/U_primary].
sens V_k k=1,2,3 plus 1 / max(V_k-1,0), only that V_k changed:
[k,delta,V_k_new,U,S,U delta,ratio,S delta,ratio].
comparators richness [Chao1 classic V+V_1^2/(2V_2) if V_2>0
else V+V_1(V_1-1)/2, Chao1_bc V+V_1(V_1-1)/(2(V_2+1)),
Zelterman S_z=V/q_z q_z=1-exp(-2V_2/V_1) (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 (unseen 0 if B10<=0),
Chao-Lee S_cl=V/C+N(1-C)/C*max(gamma2_raw,0) C=1-V_1/N
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1) (V if C<=0),
Efron-Thisted S_10(1.0), Chao-Shen effective exp(H_cs)
H_cs=sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i,
abundance jack1 V+V_1(N-1)/N, jack2
V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap V+sum(1-p_i)^N,
Good-Turing V/C (V if C<=0), Margalef (V-1)/ln N,
Menhinick V/sqrt N, TTR]; pairs_vs diffs then ratios vs primary;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,term_k(1.0),cumulative U_k(1.0)];
f_i>10 term 0.0, cumulative full totals.
Eligible f_i>=3: per-id [id,f_i,p_i,loo S,delta,ratio,
lot S,delta,ratio] loo=remove one occurrence (rebuilt),
lot=exclude type entirely (rebuilt), primary S_10(1.0).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,1),[1,inf);
top/bottom-10 eligible by f_i incl lot delta,loo delta.
Zero identifier-good-toulmin anchors in repo Markdown (code search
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
        v=round(float(x),12); return 0.0 if v==0 else v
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
        c=collections.Counter(fr.values()); return {k:c.get(k,0) for k in range(1,11)}
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    def gt(fr,t=1.0,K=10,Vk_override=None):
        VV=len(fr); vk=Vk_override if Vk_override is not None else vk_of(fr)
        U=sum(((-1)**(k+1))*(t**k)*vk[k] for k in range(1,K+1))
        return U,VV+U
    Uprim,primary=gt(freq)
    ts=[0.25,0.5,1.0,2.0,4.0]
    rows=[]; at10=[]
    for t in ts:
        for K in range(1,11):
            U,S=gt(freq,t,K)
            canc=sum(abs(((-1)**(k+1))*(t**k)*Vk[k]) for k in range(1,K+1))
            row=[r(t),K,r(U),r(S),r(div(U,S)),r(div(n,S)),
                 r(math.log(S) if S>0 else 0.0),r(canc),r(div(abs(U),canc))]
            rows.append(row)
            if K==10: at10.append((U,S))
    pairs_t=[]
    for i in range(len(ts)):
        for j in range(i+1,len(ts)):
            pairs_t+=[r(at10[j][0]-at10[i][0]),r(div(at10[j][0],at10[i][0])),
                      r(at10[j][1]-at10[i][1]),r(div(at10[j][1],at10[i][1]))]
    succ=[]
    for t in ts:
        prev=None
        for K in range(1,11):
            U,S=gt(freq,t,K)
            if prev is not None:
                succ+=[r(t),K,r(U-prev[0]),r(div(U,prev[0])),r(S-prev[1]),r(div(S,prev[1]))]
            prev=(U,S)
    damped=[]
    for d in [0.5,0.75,0.9]:
        U=sum(((-1)**(k+1))*Vk[k]*(d**(k-1)) for k in range(1,11)); S=n+U
        damped.append([r(d),r(U),r(S),r(S-primary),r(div(S,primary)),r(U-Uprim),r(div(U,Uprim))])
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            U,S=gt(freq,1.0,10,vk)
            sens.append([k,delta,vk[k],r(U),r(S),r(U-Uprim),r(div(U,Uprim)),r(S-primary),r(div(S,primary))])
    # comparators
    C=1-div(V1,total) if total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    Set_=float(primary)
    # Chao-Shen effective
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    eff_cs=math.exp(Hcs)
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    rich=[Sc,Sbc,Sz,Scb,Scl,Set_,eff_cs,jack1,jack2,boot,GT,marg,menh,div(n,total)]
    comparators=[r(x) for x in rich]
    pairs_vs=[r(x-primary) for x in rich]+[r(div(x,primary)) for x in rich]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    canc10=sum(abs(((-1)**(k+1))*Vk[k]) for k in range(1,11))
    core=[r(Uprim),r(primary),r(div(Uprim,primary)),r(div(n,primary)),
          r(math.log(primary) if primary>0 else 0.0),r(canc10),r(div(abs(Uprim),canc10))]
    indices=[core,rows,pairs_t,succ,damped,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0;cumU=0.0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        term=((-1)**(k+1))*v; cumU+=term
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),r(term),r(cumU)])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),0.0,r(cumU)])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=gt(loo_fr)[1] if loo_fr else 0.0
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=gt(lot_fr)[1] if lot_fr else 0.0
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[7] for p in per_id]),agg4([p[8] for p in per_id]),agg4([p[4] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[7]<-1),
           sorted(p[0] for p in per_id if -1<=p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<0),
           sorted(p[0] for p in per_id if 0<=p[7]<0.1),
           sorted(p[0] for p in per_id if 0.1<=p[7]<1),
           sorted(p[0] for p in per_id if p[7]>=1)]
    top_elig=[[p[0],p[1],p[7],p[4]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[4]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentGoodToulmin(unittest.TestCase):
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
        self.assertEqual(self.indices, [[28.0, 235.0, 0.11914893617, 0.88085106383, 5.459585514144, 186.0, 0.150537634409], [[0.25, 1, 9.5, 216.5, 0.043879907621, 0.956120092379, 5.377590547443, 9.5, 1.0], [0.25, 2, 7.0, 214.0, 0.032710280374, 0.967289719626, 5.365976015022, 12.0, 0.583333333333], [0.25, 3, 7.421875, 214.421875, 0.034613422721, 0.965386577279, 5.36794545291, 12.421875, 0.59748427673], [0.25, 4, 7.33203125, 214.33203125, 0.034208751754, 0.965791248246, 5.367526360512, 12.51171875, 0.586013112707], [0.25, 5, 7.3486328125, 214.3486328125, 0.034283553462, 0.965716446538, 5.367603814729, 12.5283203125, 0.586561696157], [0.25, 6, 7.3466796875, 214.3466796875, 0.034274753862, 0.965725246138, 5.367594702779, 12.5302734375, 0.586314394825], [0.25, 7, 7.347778320312, 214.347778320312, 0.034279703657, 0.965720296343, 5.367599828261, 12.531372070312, 0.586350662887], [0.25, 8, 7.347702026367, 214.347702026367, 0.034279359923, 0.965720640077, 5.367599472326, 12.531448364258, 0.586341004869], [0.25, 9, 7.347728729248, 214.347728729248, 0.03427948023, 0.96572051977, 5.367599596903, 12.531475067139, 0.586341886321], [0.25, 10, 7.347725868225, 214.347725868225, 0.03427946734, 0.96572053266, 5.367599583556, 12.531477928162, 0.586341524148], [0.5, 1, 19.0, 226.0, 0.08407079646, 0.91592920354, 5.420534999272, 19.0, 1.0], [0.5, 2, 9.0, 216.0, 0.041666666667, 0.958333333333, 5.375278407684, 29.0, 0.310344827586], [0.5, 3, 12.375, 219.375, 0.05641025641, 0.94358974359, 5.39078259422, 32.375, 0.382239382239], [0.5, 4, 10.9375, 217.9375, 0.050186406653, 0.949813593347, 5.384208324436, 33.8125, 0.323475046211], [0.5, 5, 11.46875, 218.46875, 0.052496066371, 0.947503933629, 5.386642983712, 34.34375, 0.333939945405], [0.5, 6, 11.34375, 218.34375, 0.051953628167, 0.948046371833, 5.386070655753, 34.46875, 0.329102447869], [0.5, 7, 11.484375, 218.484375, 0.052563827505, 0.947436172495, 5.386714501681, 34.609375, 0.331828442438], [0.5, 8, 11.46484375, 218.46484375, 0.052479124573, 0.947520875427, 5.386625103421, 34.62890625, 0.331077270164], [0.5, 9, 11.478515625, 218.478515625, 0.052538418215, 0.947461581785, 5.386687683042, 34.642578125, 0.331341264024], [0.5, 10, 11.4755859375, 218.4755859375, 0.05252571306, 0.94747428694, 5.386674273453, 34.6455078125, 0.331228683372], [1.0, 1, 38.0, 245.0, 0.155102040816, 0.844897959184, 5.501258210545, 38.0, 1.0], [1.0, 2, -2.0, 205.0, -0.009756097561, 1.009756097561, 5.323009979138, 78.0, 0.025641025641], [1.0, 3, 25.0, 232.0, 0.10775862069, 0.89224137931, 5.446737371666, 105.0, 0.238095238095], [1.0, 4, 2.0, 209.0, 0.00956937799, 0.99043062201, 5.342334251965, 128.0, 0.015625], [1.0, 5, 19.0, 226.0, 0.08407079646, 0.91592920354, 5.420534999272, 145.0, 0.131034482759], [1.0, 6, 11.0, 218.0, 0.050458715596, 0.949541284404, 5.384495062789, 153.0, 0.071895424837], [1.0, 7, 29.0, 236.0, 0.122881355932, 0.877118644068, 5.463831805026, 171.0, 0.169590643275], [1.0, 8, 24.0, 231.0, 0.103896103896, 0.896103896104, 5.442417710522, 176.0, 0.136363636364], [1.0, 9, 31.0, 238.0, 0.13025210084, 0.86974789916, 5.472270673671, 183.0, 0.169398907104], [1.0, 10, 28.0, 235.0, 0.11914893617, 0.88085106383, 5.459585514144, 186.0, 0.150537634409], [2.0, 1, 76.0, 283.0, 0.268551236749, 0.731448763251, 5.645446897643, 76.0, 1.0], [2.0, 2, -84.0, 123.0, -0.682926829268, 1.682926829268, 4.812184355372, 236.0, 0.35593220339], [2.0, 3, 132.0, 339.0, 0.389380530973, 0.610619469027, 5.82600010738, 452.0, 0.29203539823], [2.0, 4, -236.0, -29.0, 0.0, 0.0, 0.0, 820.0, 0.287804878049], [2.0, 5, 308.0, 515.0, 0.598058252427, 0.401941747573, 6.244166900664, 1364.0, 0.225806451613], [2.0, 6, -204.0, 3.0, -68.0, 69.0, 1.098612288668, 1876.0, 0.108742004264], [2.0, 7, 2100.0, 2307.0, 0.910273081925, 0.089726918075, 7.743703258174, 4180.0, 0.502392344498], [2.0, 8, 820.0, 1027.0, 0.798442064265, 0.201557935735, 6.934397209929, 5460.0, 0.150183150183], [2.0, 9, 4404.0, 4611.0, 0.955107351984, 0.044892648016, 8.436200032207, 9044.0, 0.486952675807], [2.0, 10, 1332.0, 1539.0, 0.865497076023, 0.134502923977, 7.338888133839, 12116.0, 0.109937273027], [4.0, 1, 152.0, 359.0, 0.423398328691, 0.576601671309, 5.883322388488, 152.0, 1.0], [4.0, 2, -488.0, -281.0, 0.0, 0.0, 0.0, 792.0, 0.616161616162], [4.0, 3, 1240.0, 1447.0, 0.856945404285, 0.143054595715, 7.277247726631, 2520.0, 0.492063492063], [4.0, 4, -4648.0, -4441.0, 0.0, 0.0, 0.0, 8408.0, 0.552806850618], [4.0, 5, 12760.0, 12967.0, 0.984036400093, 0.015963599907, 9.470162947549, 25816.0, 0.494267121165], [4.0, 6, -20008.0, -19801.0, 0.0, 0.0, 0.0, 58584.0, 0.341526696709], [4.0, 7, 274904.0, 275111.0, 0.999247576433, 0.000752423567, 12.524929931573, 353496.0, 0.777672166022], [4.0, 8, -52776.0, -52569.0, 0.0, 0.0, 0.0, 681176.0, 0.077477773732], [4.0, 9, 1782232.0, 1782439.0, 0.999883866993, 0.000116133007, 14.393493209086, 2516184.0, 0.708307500564], [4.0, 10, -1363496.0, -1363289.0, 0.0, 0.0, 0.0, 5661912.0, 0.240819002485]], [4.127860069275, 1.561787435093, 4.127860069275, 1.019257774033, 20.652274131775, 3.810702862648, 20.652274131775, 1.096349396982, 1324.652274131775, 181.28057903741, 1324.652274131775, 7.179922221084, -1363503.3477258682, -185567.0753717658, -1363503.3477258682, -6360.174778985579, 16.5244140625, 2.439962556378, 16.5244140625, 1.075635060053, 1320.5244140625, 116.072504467705, 1320.5244140625, 7.04426535073, -1363507.4755859375, -118817.11377755084, -1363507.4755859375, -6240.006150572817, 1304.0, 47.571428571429, 1304.0, 6.548936170213, -1363524.0, -48696.28571428572, -1363524.0, -5801.229787234042, -1364828.0, -1023.645645645646, -1364828.0, -885.827810266407], [0.25, 2, -2.5, 0.736842105263, -2.5, 0.988452655889, 0.25, 3, 0.421875, 1.060267857143, 0.421875, 1.001971378505, 0.25, 4, -0.08984375, 0.987894736842, -0.08984375, 0.999580995409, 0.25, 5, 0.0166015625, 1.002264251465, 0.0166015625, 1.000077457216, 0.25, 6, -0.001953125, 0.999734219269, -0.001953125, 0.999990888092, 0.25, 7, 0.001098632812, 1.000149541406, 0.001098632812, 1.000005125495, 0.25, 8, -7.6293945e-05, 0.999989616733, -7.6293945e-05, 0.999999644065, 0.25, 9, 2.6702881e-05, 1.000003634181, 2.6702881e-05, 1.000000124577, 0.25, 10, -2.861023e-06, 0.999999610625, -2.861023e-06, 0.999999986652, 0.5, 2, -10.0, 0.473684210526, -10.0, 0.955752212389, 0.5, 3, 3.375, 1.375, 3.375, 1.015625, 0.5, 4, -1.4375, 0.883838383838, -1.4375, 0.993447293447, 0.5, 5, 0.53125, 1.048571428571, 0.53125, 1.002437625466, 0.5, 6, -0.125, 0.989100817439, -0.125, 0.999427835789, 0.5, 7, 0.140625, 1.012396694215, 0.140625, 1.000644053242, 0.5, 8, -0.01953125, 0.998299319728, -0.01953125, 0.999910605736, 0.5, 9, 0.013671875, 1.001192504259, 0.013671875, 1.00006258158, 0.5, 10, -0.0029296875, 0.999744767739, -0.0029296875, 0.999986590501, 1.0, 2, -40.0, -0.052631578947, -40.0, 0.836734693878, 1.0, 3, 27.0, 0.0, 27.0, 1.131707317073, 1.0, 4, -23.0, 0.08, -23.0, 0.900862068966, 1.0, 5, 17.0, 9.5, 17.0, 1.081339712919, 1.0, 6, -8.0, 0.578947368421, -8.0, 0.964601769912, 1.0, 7, 18.0, 2.636363636364, 18.0, 1.082568807339, 1.0, 8, -5.0, 0.827586206897, -5.0, 0.978813559322, 1.0, 9, 7.0, 1.291666666667, 7.0, 1.030303030303, 1.0, 10, -3.0, 0.903225806452, -3.0, 0.987394957983, 2.0, 2, -160.0, -1.105263157895, -160.0, 0.434628975265, 2.0, 3, 216.0, 0.0, 216.0, 2.756097560976, 2.0, 4, -368.0, -1.787878787879, -368.0, -0.085545722714, 2.0, 5, 544.0, 0.0, 544.0, 0.0, 2.0, 6, -512.0, -0.662337662338, -512.0, 0.005825242718, 2.0, 7, 2304.0, 0.0, 2304.0, 769.0, 2.0, 8, -1280.0, 0.390476190476, -1280.0, 0.445166883398, 2.0, 9, 3584.0, 5.370731707317, 3584.0, 4.489776046738, 2.0, 10, -3072.0, 0.302452316076, -3072.0, 0.333767078725, 4.0, 2, -640.0, -3.210526315789, -640.0, -0.782729805014, 4.0, 3, 1728.0, 0.0, 1728.0, 0.0, 4.0, 4, -5888.0, -3.748387096774, -5888.0, -3.069108500346, 4.0, 5, 17408.0, 0.0, 17408.0, 0.0, 4.0, 6, -32768.0, -1.56802507837, -32768.0, -1.527030153466, 4.0, 7, 294912.0, 0.0, 294912.0, 0.0, 4.0, 8, -327680.0, -0.191979745657, -327680.0, -0.191082872004, 4.0, 9, 1835008.0, 0.0, 1835008.0, 0.0, 4.0, 10, -3145728.0, -0.765049668057, -3145728.0, -0.764844687532], [[0.5, 22.951171875, 229.951171875, -5.048828125, 0.978515625, -5.048828125, 0.819684709821], [0.75, 19.976573944092, 226.976573944092, -8.023426055908, 0.965857761464, -8.023426055908, 0.713449069432], [0.9, 22.558242503, 229.558242503, -5.441757497, 0.976843585119, -5.441757497, 0.805651517964]], [[1, 1, 39, 29.0, 236.0, 1.0, 1.035714285714, 1.0, 1.004255319149], [1, -1, 37, 27.0, 234.0, -1.0, 0.964285714286, -1.0, 0.995744680851], [2, 1, 41, 27.0, 234.0, -1.0, 0.964285714286, -1.0, 0.995744680851], [2, -1, 39, 29.0, 236.0, 1.0, 1.035714285714, 1.0, 1.004255319149], [3, 1, 28, 29.0, 236.0, 1.0, 1.035714285714, 1.0, 1.004255319149], [3, -1, 26, 27.0, 234.0, -1.0, 0.964285714286, -1.0, 0.995744680851]], [225.05, 224.146341463415, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 158.466312944876, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875], [-9.95, -10.853658536585, 0.71305962091, 132.415749656121, 18.233169908953, 0.0, -76.533687055124, 9.964252116651, 8.0056089701, -6.715915517488, -20.325853658537, -205.439887669247, -228.651023593436, -234.805268109125, 0.957659574468, 0.953814218993, 1.003034296259, 1.563471275132, 1.077587957059, 1.0, 0.674324735936, 1.042401072837, 1.034066421149, 0.971421636096, 0.913507005708, 0.125787712046, 0.027016920879, 0.000828646344], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 38.0, 38.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, -40.0, -2.0], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 27.0, 25.0], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, -23.0, 2.0], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 17.0, 19.0], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, -8.0, 11.0], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 18.0, 29.0], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, -5.0, 24.0], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 7.0, 31.0], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, -3.0, 28.0], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.0, 28.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['DataError', 16, 0.015051740357, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['Optional', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Path', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['SeedTriage', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Sequence', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['TORQUE_COLUMNS', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['Thresholds', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['_parse_finite', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['_runs', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['_write_fixture', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['add_argument', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['anomalies', 22, 0.020696142992, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['append', 15, 0.014111006585, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['args', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['bad', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['beside_script', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['bool', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['breach', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['burst', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['burst_rows', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['c', 13, 0.01222953904, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['check', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['checks', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['clean', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['closure_breach_episodes', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['closure_breach_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_fail_mm', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_max_mm', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_warn_mm', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['closure_warn_rows', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['column', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['cubes', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['current', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['d', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['default', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['deltas', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['detail', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['dict', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['directory', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['encoding', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['entry', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['events', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['exc', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['failed', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['fieldnames', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['final', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['final_outside_box', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['float', 20, 0.018814675447, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['frozen', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['frozen_rows', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['get', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['help', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['i', 13, 0.01222953904, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['int', 29, 0.027281279398, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['isinstance', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['isolated', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['join', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['json', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['key', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['len', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['lengths', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['lines', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['list', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['main', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['max', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['max_saturation_pct', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['missed', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missed_pick', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missing', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['missing_events', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['name', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['ok', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['outcome', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['parser', 12, 0.011288805268, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['part', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['path', 19, 0.017873941675, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['payload', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['pose', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['positive', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['previous', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['print', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['r', 35, 0.032925682032, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['range', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['raw', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['reader', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['result', 11, 0.010348071496, 234.0, -1.0, 0.995744680851, 234.0, -1.0, 0.995744680851], ['results', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['results_dir', 8, 0.007525870179, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['row', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['row_number', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['rows', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturated', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['saturated_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_bursts', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_max_run', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['saturation_pct', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['saturation_runs', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['seed', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['seeds', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['self', 14, 0.013170272813, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['self_test', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_frozen_rows', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale_gap_factor', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_gaps', 5, 0.004703668862, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['stale_nonincreasing_t', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['stale_rows', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['str', 26, 0.024459078081, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['sum', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['taus', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['thresholds', 24, 0.022577610536, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['times', 10, 0.009407337723, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['torque_cap', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['triage', 31, 0.029162746943, 235.0, 0.0, 1.0, 234.0, -1.0, 0.995744680851], ['triage_seed', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['tuple', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['type', 6, 0.005644402634, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['unsorted', 3, 0.002822201317, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['v', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0], ['value', 7, 0.006585136406, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['verified', 9, 0.008466603951, 233.0, -2.0, 0.991489361702, 233.0, -2.0, 0.991489361702], ['warn_only', 4, 0.003762935089, 237.0, 2.0, 1.008510638298, 235.0, 0.0, 1.0]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-1.232558139535, -2.0, -2.0, 0.0], [0.994755071747, 0.991489361702, 0.991489361702, 1.0], [-0.472868217054, -2.0, -2.0, 2.0]])
        self.assertEqual(self.bands, [['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'TORQUE_COLUMNS', 'Thresholds', '_runs', '_write_fixture', 'bad', 'beside_script', 'bool', 'burst', 'burst_rows', 'clean', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'column', 'cubes', 'current', 'd', 'entry', 'events', 'exc', 'failed', 'final', 'frozen_rows', 'isinstance', 'isolated', 'json', 'len', 'main', 'max', 'missed', 'missed_pick', 'missing', 'missing_events', 'ok', 'outcome', 'part', 'payload', 'pose', 'positive', 'print', 'range', 'raw', 'reader', 'results', 'row', 'row_number', 'rows', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'self_test', 'stale_frozen_rows', 'stale_gaps', 'sum', 'taus', 'triage_seed', 'unsorted', 'value', 'verified'], ['DataError', 'anomalies', 'append', 'args', 'c', 'check', 'closure', 'directory', 'float', 'i', 'int', 'list', 'parser', 'path', 'r', 'result', 'seed', 'self', 'str', 'thresholds', 'triage'], [], ['Sequence', '_parse_finite', 'add_argument', 'breach', 'checks', 'closure_breach_episodes', 'closure_warn_rows', 'default', 'deltas', 'detail', 'dict', 'encoding', 'fieldnames', 'final_outside_box', 'frozen', 'get', 'help', 'join', 'key', 'lengths', 'lines', 'max_saturation_pct', 'name', 'previous', 'results_dir', 'saturated', 'saturation_pct', 'saturation_runs', 'seeds', 'stale', 'stale_gap_factor', 'stale_nonincreasing_t', 'stale_rows', 'times', 'torque_cap', 'tuple', 'type', 'v', 'warn_only'], [], []])
        self.assertEqual(self.band_counts, [69, 21, 0, 39, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, -1.0, 0.0], ['triage', 31, -1.0, 0.0], ['int', 29, -1.0, 0.0], ['str', 26, -1.0, 0.0], ['thresholds', 24, -1.0, 0.0], ['anomalies', 22, -1.0, 0.0], ['float', 20, -1.0, 0.0], ['path', 19, -1.0, 0.0], ['DataError', 16, -1.0, 0.0], ['append', 15, -1.0, 0.0]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -2.0, -2.0], ['DEFAULT_CLOSURE_FAIL_MM', 3, -2.0, -2.0], ['DEFAULT_CLOSURE_WARN_MM', 3, -2.0, -2.0], ['DEFAULT_MAX_SATURATION_PCT', 3, -2.0, -2.0], ['DEFAULT_STALE_GAP_FACTOR', 3, -2.0, -2.0], ['DEFAULT_TORQUE_CAP', 3, -2.0, -2.0], ['TORQUE_COLUMNS', 3, -2.0, -2.0], ['_runs', 3, -2.0, -2.0], ['bad', 3, -2.0, -2.0], ['beside_script', 3, -2.0, -2.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-good-toulmin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

