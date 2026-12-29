"""Identifier-chao-lee parity for log_triage.py (Issue #5841, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Chao-Lee: coverage C=1-V_1/N (0 if N=0), uncovered 1-C,
coverage-only V/C (fallback V if C<=0), pair sum P=sum f_i(f_i-1),
gamma2_raw=(V/C)P/(N(N-1))-1 (0 if N<=1 or C<=0),
gamma2=max(gamma2_raw,0), gamma=sqrt(gamma2),
H=N(1-C)/C*gamma2 (0 if C<=0), primary S_cl=V/C+H (fallback V if C<=0),
unseen U_cl=S_cl-V.
Indices [core,variants,successive,sens,comparators,pairs_vs,shares]:
core [C,1-C,V/C,P,gamma2_raw,gamma2,gamma,H,S_cl,U_cl,U_cl/S_cl,
V/S_cl,log S_cl (0 if S_cl<=0),H/S_cl,H/U_cl,(V/C)/S_cl].
variants raw/halved/doubled gamma2: [label,S,S-V,V/S,S-S_cl,S/S_cl]
(raw uses gamma2_raw untruncated; halved/doubled use gamma2/2,2*gamma2;
S=V/C+N(1-C)/C*g, fallback V if C<=0).
successive diff,ratio across coverage-only->halved->primary->doubled.
sens: primary recomputed at (V_1+1),(max(V_1-1,0)),(V_2+1),
(max(V_2-1,0)),(V_3+1),(max(V_3-1,0)), V,N unchanged,
P adjusted by actual delta*k*(k-1), C recomputed from changed V_1,
[k,delta,C_new,gamma2_new,S_new,delta vs primary,ratio] each.
comparators [Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), lambda_z=2V_2/V_1 (0 if V_1=0),
q_z=1-exp(-lambda_z), S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Efron-Thisted S_10(1.0)=V+sum (-1)^(k+1)V_k k<=10,
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (=coverage-only),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios primary vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,pair contribution k(k-1)V_k
(aggregated sum f_i(f_i-1) for f_i>10),pair share of P].
Eligible f_i>=3: per-id [id,f_i,p_i,pair f_i(f_i-1),pair/P,
loo primary,delta,ratio,lot primary,delta,ratio]
loo=remove one occurrence (N,V,spectrum,P rebuilt),
lot=exclude type entirely (N,V,spectrum,P rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-lee anchors in repo Markdown (code search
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
    def cl(V,N,v1,P):
        # returns C,cov_only,gamma2_raw,gamma2,H,primary
        C=1-div(v1,N) if N>0 else 0.0
        if C<=0:
            return C,float(V),0.0,0.0,0.0,float(V)
        cov=V/C
        g2raw=(V/C)*P/(N*(N-1))-1 if N>1 else 0.0
        g2=max(g2raw,0.0)
        H=N*(1-C)/C*g2
        return C,cov,g2raw,g2,H,cov+H
    P=sum(f*(f-1) for f in freq.values())
    C,cov,g2raw,g2,H,primary=cl(n,total,V1,P)
    unseen=primary-n
    core=[r(C),r(1-C),r(cov),r(P),r(g2raw),r(g2),r(math.sqrt(g2)),r(H),r(primary),
          r(unseen),r(div(unseen,primary)),r(div(n,primary)),
          r(math.log(primary)) if primary>0 else 0.0,r(div(H,primary)),
          r(div(H,unseen)),r(div(cov,primary))]
    def variant(g):
        if C<=0: s=float(n)
        else: s=cov+total*(1-C)/C*g
        return s
    var_vals=[("raw",variant(g2raw)),("halved",variant(g2/2)),("doubled",variant(g2*2))]
    variants=[[lab,r(s),r(s-n),r(div(n,s)),r(s-primary),r(div(s,primary))] for lab,s in var_vals]
    chain=[cov,var_vals[1][1],primary,var_vals[2][1]]
    successive=[]
    for a,b in zip(chain,chain[1:]):
        successive+=[r(b-a),r(div(b,a))]
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            actual=vk[k]-Vk[k]
            Pp=P+actual*k*(k-1)
            Cp,covp,g2rawp,g2p,Hp,sp=cl(n,total,vk[1],Pp)
            sens.append([k,delta,r(Cp),r(g2p),r(sp),r(sp-primary),r(div(sp,primary))])
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    Set_=n+sum(((-1)**(k+1))*Vk[k] for k in range(1,11))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,lam,qz,Sz,Scb,float(Set_),jack1,jack2,boot,cov,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,successive,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v; pair=k*(k-1)*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),
                         r(pair),r(div(pair,P))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    pair_gt=sum(f*(f-1) for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),r(pair_gt),r(div(pair_gt,P))])
    def primary_of_freq(fr):
        vv=len(fr); NN=sum(fr.values()); cc=collections.Counter(fr.values())
        PP=sum(f*(f-1) for f in fr.values())
        return cl(vv,NN,cc.get(1,0),PP)[5]
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; pair=f*(f-1)
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=primary_of_freq(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=primary_of_freq(lot_fr)
        per_id.append([v,f,r(div(f,total)),r(pair),r(div(pair,P)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[9] for p in per_id]),agg4([p[10] for p in per_id]),agg4([p[6] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[9]<-1),
           sorted(p[0] for p in per_id if -1<=p[9]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[9]<0),
           sorted(p[0] for p in per_id if 0<=p[9]<0.1),
           sorted(p[0] for p in per_id if p[9]>=0.1)]
    top_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentChaoLee(unittest.TestCase):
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
        self.assertEqual(self.indices, [[0.964252116651, 0.035747883349, 214.674146341463, 10404, 0.978437370814, 0.978437370814, 0.989159931869, 38.559023567489, 253.233169908953, 46.233169908953, 0.182571540393, 0.817428459607, 5.53431068449, 0.152266875549, 0.834012109562, 0.847733124451], [['raw', 253.233169908953, 46.233169908953, 0.817428459607, 0.0, 1.0], ['halved', 233.953658125208, 26.953658125208, 0.884790610494, -19.279511783745, 0.923866562225], ['doubled', 291.792193476442, 84.792193476442, 0.70940897196, 38.559023567489, 1.152266875549]], [19.279511783745, 1.089808261089, 19.279511783745, 1.082407396141, 38.559023567489, 1.152266875549], [[1, 1, 0.963311382879, 0.980369438559, 254.574390443705, 1.341220534752, 1.00529638568], [1, -1, 0.965192850423, 0.976509069283, 251.89871169979, -1.334458209163, 0.994730318269], [2, 1, 0.964252116651, 0.978817693262, 253.248157952792, 0.01498804384, 1.000059186732], [2, -1, 0.964252116651, 0.978057048367, 253.218181865113, -0.01498804384, 0.999940813268], [3, 1, 0.964252116651, 0.979578338156, 253.278134040472, 0.04496413152, 1.000177560197], [3, -1, 0.964252116651, 0.977296403473, 253.188205777433, -0.04496413152, 0.999822439803]], [225.05, 224.146341463415, 2.105263157895, 0.878186386163, 235.71305962091, 367.415749656121, 235.0, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875], [28.183169908953, 29.086828445538, 251.127906751058, 252.354983522789, 17.520110288043, -114.182579747169, 18.233169908953, 8.268917792302, 10.227560938852, 24.949085426441, 38.559023567489, 223.673057578199, 246.884193502389, 253.038438018078, 1.125230703883, 1.129767134523, 120.285755706752, 288.359252544642, 1.074328127242, 0.689227857396, 1.077587957059, 1.033755610138, 1.042087756666, 1.109289640068, 1.179616522178, 8.566718795771, 39.885668758693, 1300.419611658051], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.0, 0.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 80, 0.00768935025], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 162, 0.015570934256], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 276, 0.026528258362], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 340, 0.032679738562], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 240, 0.02306805075], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 756, 0.072664359862], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 280, 0.026912725875], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 504, 0.048442906574], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 270, 0.025951557093], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 7496, 0.720492118416]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['DataError', 16, 0.015051740357, 240, 0.02306805075, 253.166452744005, -0.066717164948, 0.999736538602, 252.552518719736, -0.680651189217, 0.997312156265], ['Optional', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['Path', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['SeedTriage', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['Sequence', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['TORQUE_COLUMNS', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['Thresholds', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['_parse_finite', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['_runs', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['_write_fixture', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['add_argument', 10, 0.009407337723, 90, 0.008650519031, 253.256556813836, 0.023386904883, 1.000092353245, 252.733431183173, -0.499738725779, 0.998026566875], ['anomalies', 22, 0.020696142992, 462, 0.044405997693, 253.076348674174, -0.156821234779, 0.99938072396, 251.800404041346, -1.432765867606, 0.994342108231], ['append', 15, 0.014111006585, 210, 0.020184544406, 253.181470088977, -0.051699819976, 0.999795841042, 252.621790470006, -0.611379438947, 0.997585705541], ['args', 12, 0.011288805268, 132, 0.012687427912, 253.226522123892, -0.00664778506, 0.999973748364, 252.735348861361, -0.497821047591, 0.998034139652], ['bad', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['beside_script', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['bool', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['breach', 8, 0.007525870179, 56, 0.005382545175, 253.28659150378, 0.053421594827, 1.000210958125, 252.670267233399, -0.562902675553, 0.997777136874], ['burst', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['burst_rows', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['c', 13, 0.01222953904, 156, 0.014994232987, 253.21150477892, -0.021665130032, 0.999914445923, 252.713112719001, -0.520057189952, 0.997946330687], ['check', 14, 0.013170272813, 182, 0.017493271819, 253.196487433949, -0.036682475004, 0.999855143483, 252.675290770723, -0.557879138229, 0.99779697447], ['checks', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['clean', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['closure', 14, 0.013170272813, 182, 0.017493271819, 253.196487433949, -0.036682475004, 0.999855143483, 252.675290770723, -0.557879138229, 0.99779697447], ['closure_breach_episodes', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['closure_breach_rows', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['closure_fail_mm', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['closure_max_mm', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['closure_warn_mm', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['closure_warn_rows', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['column', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['cubes', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['current', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['d', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['default', 8, 0.007525870179, 56, 0.005382545175, 253.28659150378, 0.053421594827, 1.000210958125, 252.670267233399, -0.562902675553, 0.997777136874], ['deltas', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['detail', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['dict', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['directory', 14, 0.013170272813, 182, 0.017493271819, 253.196487433949, -0.036682475004, 0.999855143483, 252.675290770723, -0.557879138229, 0.99779697447], ['encoding', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['entry', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['events', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['exc', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['failed', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['fieldnames', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['final', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['final_outside_box', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['float', 20, 0.018814675447, 380, 0.036524413687, 253.106383364118, -0.126786544835, 0.99949932884, 252.11583580555, -1.117334103402, 0.995587726111], ['frozen', 8, 0.007525870179, 56, 0.005382545175, 253.28659150378, 0.053421594827, 1.000210958125, 252.670267233399, -0.562902675553, 0.997777136874], ['frozen_rows', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['get', 10, 0.009407337723, 90, 0.008650519031, 253.256556813836, 0.023386904883, 1.000092353245, 252.733431183173, -0.499738725779, 0.998026566875], ['help', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['i', 13, 0.01222953904, 156, 0.014994232987, 253.21150477892, -0.021665130032, 0.999914445923, 252.713112719001, -0.520057189952, 0.997946330687], ['int', 29, 0.027281279398, 812, 0.078046905037, 252.971227259371, -0.261942649582, 0.998965606877, 250.173399913779, -3.059769995173, 0.987917183218], ['isinstance', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['isolated', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['join', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['json', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['key', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['len', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['lengths', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['lines', 8, 0.007525870179, 56, 0.005382545175, 253.28659150378, 0.053421594827, 1.000210958125, 252.670267233399, -0.562902675553, 0.997777136874], ['list', 12, 0.011288805268, 132, 0.012687427912, 253.226522123892, -0.00664778506, 0.999973748364, 252.735348861361, -0.497821047591, 0.998034139652], ['main', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['max', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['max_saturation_pct', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['missed', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['missed_pick', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['missing', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['missing_events', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['name', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['ok', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['outcome', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['parser', 12, 0.011288805268, 132, 0.012687427912, 253.226522123892, -0.00664778506, 0.999973748364, 252.735348861361, -0.497821047591, 0.998034139652], ['part', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['path', 19, 0.017873941675, 342, 0.032871972318, 253.121400709089, -0.111769199863, 0.999558631281, 252.249135464987, -0.984034443965, 0.996114117103], ['payload', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['pose', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['positive', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['previous', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['print', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['r', 35, 0.032925682032, 1190, 0.114379084967, 252.88112318954, -0.352046719413, 0.998609792234, 248.111807934071, -5.121361974881, 0.979776101303], ['range', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['raw', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['reader', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['result', 11, 0.010348071496, 110, 0.010572856594, 253.241539468864, 0.008369559912, 1.000033050804, 252.74209119736, -0.491078711592, 0.998060764663], ['results', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['results_dir', 8, 0.007525870179, 56, 0.005382545175, 253.28659150378, 0.053421594827, 1.000210958125, 252.670267233399, -0.562902675553, 0.997777136874], ['row', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['row_number', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['rows', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['saturated', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['saturated_rows', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['saturation_bursts', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['saturation_max_run', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['saturation_pct', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['saturation_runs', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['seed', 14, 0.013170272813, 182, 0.017493271819, 253.196487433949, -0.036682475004, 0.999855143483, 252.675290770723, -0.557879138229, 0.99779697447], ['seeds', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['self', 14, 0.013170272813, 182, 0.017493271819, 253.196487433949, -0.036682475004, 0.999855143483, 252.675290770723, -0.557879138229, 0.99779697447], ['self_test', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['stale', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['stale_frozen_rows', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['stale_gap_factor', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['stale_gaps', 5, 0.004703668862, 20, 0.001922337562, 253.331643538695, 0.098473629743, 1.000388865447, 252.462259235859, -0.770910673094, 0.996955727903], ['stale_nonincreasing_t', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['stale_rows', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['str', 26, 0.024459078081, 650, 0.06247597078, 253.016279294286, -0.216890614666, 0.999143514198, 250.97148908003, -2.261680828923, 0.991068781275], ['sum', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['taus', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['thresholds', 24, 0.022577610536, 552, 0.053056516724, 253.04631398423, -0.186855924722, 0.999262119079, 251.419216275401, -1.813953633552, 0.992836824519], ['times', 10, 0.009407337723, 90, 0.008650519031, 253.256556813836, 0.023386904883, 1.000092353245, 252.733431183173, -0.499738725779, 0.998026566875], ['torque_cap', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['triage', 31, 0.029162746943, 930, 0.089388696655, 252.941192569427, -0.291977339525, 0.998847001996, 249.555834567324, -3.677335341628, 0.985478461045], ['triage_seed', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['tuple', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['type', 6, 0.005644402634, 30, 0.002883506344, 253.316626193723, 0.083456284771, 1.000329563006, 252.546577928625, -0.686591980327, 0.997288696498], ['unsorted', 3, 0.002822201317, 6, 0.000576701269, 253.361678228639, 0.128508319686, 1.000507470328, 252.249115122115, -0.984054786838, 0.99611403677], ['v', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153], ['value', 7, 0.006585136406, 42, 0.004036908881, 253.301608848752, 0.068438939799, 1.000270260566, 252.61594352521, -0.617226383742, 0.997562616367], ['verified', 9, 0.008466603951, 72, 0.006920415225, 253.271574158808, 0.038404249855, 1.000151655685, 252.709459735159, -0.523710173794, 0.997931905311], ['warn_only', 4, 0.003762935089, 12, 0.001153402537, 253.346660883667, 0.113490974715, 1.000448167887, 252.363075716738, -0.870094192214, 0.996564059153]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.859255483508, -0.770910673094, -5.121361974881, -0.491078711592], [0.996606860453, 0.996955727903, 0.979776101303, 0.998060764663], [0.063549571669, 0.098473629743, -0.352046719413, 0.128508319686]])
        self.assertEqual(self.bands, [['anomalies', 'float', 'int', 'r', 'str', 'thresholds', 'triage'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], [], [], []])
        self.assertEqual(self.band_counts, [7, 122, 0, 0, 0])
        self.assertEqual(self.top_elig, [['r', 35, -5.121361974881, 0.979776101303, -0.352046719413], ['triage', 31, -3.677335341628, 0.985478461045, -0.291977339525], ['int', 29, -3.059769995173, 0.987917183218, -0.261942649582], ['str', 26, -2.261680828923, 0.991068781275, -0.216890614666], ['thresholds', 24, -1.813953633552, 0.992836824519, -0.186855924722], ['anomalies', 22, -1.432765867606, 0.994342108231, -0.156821234779], ['float', 20, -1.117334103402, 0.995587726111, -0.126786544835], ['path', 19, -0.984034443965, 0.996114117103, -0.111769199863], ['DataError', 16, -0.680651189217, 0.997312156265, -0.066717164948], ['append', 15, -0.611379438947, 0.997585705541, -0.051699819976]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['DEFAULT_TORQUE_CAP', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['TORQUE_COLUMNS', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['_runs', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['bad', 3, -0.984054786838, 0.99611403677, 0.128508319686], ['beside_script', 3, -0.984054786838, 0.99611403677, 0.128508319686]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-lee" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

