"""Identifier-panzeri-treves parity for log_triage.py (Issue #5961, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Panzeri-Treves second-order: H=-sum p_i ln p_i, B1=(V-1)/(2N),
B2=(1/(12N^2))*(1-sum_i(1/p_i)), primary H_pt=H+B1+B2.
Indices [core,variants,scaled,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,B1,B2,B1+B2,H_pt,H_pt/ln2,H_pt/ln10,
exp(H_pt),evenness H_pt/lnV,redundancy 1-evenness,gap lnV-H_pt,
B1/H_pt,B2/H_pt,(B1+B2)/H_pt,B2/B1,lnV,exp(H),sum_i(1/p_i)].
variants S in [Chao1 classic V+V_1^2/(2V_2) if V_2>0 else
V+V_1(V_1-1)/2, Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), abundance jack1
V+V_1(N-1)/N, jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap
V+sum(1-p_i)^N, Good-Turing V/C C=1-V_1/N (V if C<=0), Zelterman
V/q_z q_z=1-exp(-2V_2/V_1) (V if q_z<=0), Chao-Bunge S_cb(10)=
V+A10^2/B10 A10=sum k<=10 kV_k B10=sum k<=10 k(k-1)V_k (unseen 0
if B10<=0), Chao-Lee V/C+N(1-C)/C*max(gamma2_raw,0)
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1) (V if C<=0),
Efron-Thisted S_10(1.0)=V+sum k<=10 (-1)^(k+1)V_k,
Good-Toulmin S_10(1.0) same form]: each row
[S,H+(S-1)/(2N)+B2,exp,evenness,diff vs H_pt,ratio].
scaled rows label 0.5/2.0/4.0: H+c*(B1+B2); first-only H+B1;
second-only H+B2: [label,Hv,exp,evenness,diff,ratio].
sens [label,new value,B1',B2',H_pt',delta,ratio] for V+1,
max(V-1,1), N+1, max(N-1,1), V_1+1, max(V_1-1,0); only named
quantity changed, H and sum_i(1/p_i) held fixed except N changes
rescale B1/B2 denominators (V_1 does not enter, delta 0).
comparators [Miller-Madow H_mm=H+B1, Chao-Shen
H_cs=sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i, jackknife entropy
N*H-(N-1)*mean delete-one-occurrence H, Simpson D=sum p_i^2,
Gini-Simpson 1-D, Renyi-2 -ln D, Berger-Parker max p_i, richness
Chao1,Chao1_bc,Zelterman,Chao-Bunge,Chao-Lee,Efron-Thisted,
Good-Toulmin,jack1,jack2,bootstrap,Good-Turing V/C,
Margalef (V-1)/lnN,Menhinick V/sqrtN,TTR,exp(H_cs),exp(H),V].
pairs_vs: entropy comparators [H_mm,H_cs,H_jack,Renyi-2,
Renyi-inf -ln(BP),H] diffs then ratios vs H_pt; richness
comparators (same list) diffs then ratios vs exp(H_pt).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,entropy term share
V_k*(k/N)*(-ln(k/N))/H (f_i>10 summed per type),cumulative,
second-order contribution share
V_k*(1/(12N^2))*(-(N/k))/B2 (0.0 if B2==0; f_i>10 summed per
type with -(N/f_i)),cumulative]; f_i>10 cumulative full totals.
Eligible f_i>=3: per-id [id,f_i,p_i,-p_i ln p_i,share of H,
loo H_pt,delta,ratio,lot H_pt,delta,ratio] loo=remove one
occurrence (N,V,spectrum,sum_i(1/p_i) rebuilt), lot=exclude
type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta,loo delta.
Zero identifier-panzeri-treves anchors in repo Markdown (code search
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
    def entropy(fr):
        N=sum(fr.values())
        if N<=0: return 0.0
        return -sum((f/N)*math.log(f/N) for f in fr.values() if f>0)
    def hpt(fr):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V<=0: return 0.0
        sinv=sum(N/f for f in fr.values())
        return entropy(fr)+(V-1)/(2*N)+(1/(12*N*N))*(1-sinv)
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    H=entropy(freq)
    B1=div(n-1,2*total) if total>0 else 0.0
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    lnV=math.log(n) if n>1 else 0.0
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(B1),r(B2),r(B1+B2),r(Hpt),
          r(div(Hpt,math.log(2))),r(div(Hpt,math.log(10))),r(math.exp(Hpt)),
          r(div(Hpt,lnV)),r(1-div(Hpt,lnV)) if lnV>0 else 0.0,r(lnV-Hpt),
          r(div(B1,Hpt)),r(div(B2,Hpt)),r(div(B1+B2,Hpt)),r(div(B2,B1)),
          r(lnV),r(math.exp(H)),r(sinv)]
    # richness estimators (shared definitions, see docstring)
    C=1-div(V1,total) if total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    U10=sum(((-1)**(k+1))*Vk[k] for k in range(1,11)); S10=n+U10
    var_S=[Sc,Sbc,jack1,jack2,boot,GT,Sz,Scb,Scl,S10,S10]
    variants=[]
    for S in var_S:
        Hv=H+div(S-1,2*total)+B2
        variants.append([r(S),r(Hv),r(math.exp(Hv)),r(div(Hv,lnV)),r(Hv-Hpt),r(div(Hv,Hpt))])
    scaled=[]
    for label,Hc in [("0.5",H+0.5*(B1+B2)),("2.0",H+2.0*(B1+B2)),("4.0",H+4.0*(B1+B2)),
                     ("first-only",H+B1),("second-only",H+B2)]:
        scaled.append([label,r(Hc),r(math.exp(Hc)),r(div(Hc,lnV)),r(Hc-Hpt),r(div(Hc,Hpt))])
    sens=[]
    for label,Vp,Np in [("V+1",n+1,total),("max(V-1,1)",max(n-1,1),total),
                        ("N+1",n,total+1),("max(N-1,1)",n,max(total-1,1)),
                        ("V1+1",n,total),("max(V1-1,0)",n,total)]:
        B1p=div(Vp-1,2*Np); B2p=(1/(12*Np*Np))*(1-sinv) if Np>0 else 0.0; Hp=H+B1p+B2p
        newval={"V+1":n+1,"max(V-1,1)":max(n-1,1),"N+1":total+1,
                "max(N-1,1)":max(total-1,1),"V1+1":V1+1,"max(V1-1,0)":max(V1-1,0)}[label]
        sens.append([label,newval,r(B1p),r(B2p),r(Hp),r(Hp-Hpt),r(div(Hp,Hpt))])
    # comparators
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    # jackknife entropy: delete-one-occurrence
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    D=sum(div(f,total)**2 for f in freq.values())
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(D) if D>0 else 0.0
    renyi_inf=-math.log(BP) if BP>0 else 0.0
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    Hmm=H+B1
    ent_comp=[Hmm,Hcs,Hjack,renyi2,renyi_inf,H]
    rich=[Sc,Sbc,Sz,Scb,Scl,S10,S10,jack1,jack2,boot,GT,marg,menh,div(n,total),math.exp(Hcs),math.exp(H),float(n)]
    comparators=[r(Hmm),r(Hcs),r(Hjack),r(D),r(1-D),r(renyi2),r(BP)]+[r(x) for x in rich]
    eff=math.exp(Hpt)
    pairs_vs=([r(x-Hpt) for x in ent_comp]+[r(div(x,Hpt)) for x in ent_comp]
              +[r(x-eff) for x in rich]+[r(div(x,eff)) for x in rich])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,scaled,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0;cum_term=0.0;cum_b2=0.0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        term=v*div(k,total)*(-math.log(div(k,total))) if total>0 and k<total else 0.0
        cum_term+=term
        b2share=div(v*(1/(12*total*total))*(-div(total,k)),B2) if total>0 and B2!=0 else 0.0
        cum_b2+=b2share
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),
                         r(div(cum_tok,total)),r(div(term,H)),r(div(cum_term,H)),r(b2share),r(cum_b2)])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in freq.values() if f>10)
    b2_gt=div(sum((1/(12*total*total))*(-div(total,f)) for f in freq.values() if f>10),B2) if total>0 and B2!=0 else 0.0
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum_term+term_gt,H)),r(b2_gt),r(cum_b2+b2_gt)])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=hpt(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=hpt(lot_fr)
        per_id.append([v,f,r(p),r(term),r(div(term,H)),r(loo),r(loo-Hpt),r(div(loo,Hpt)),
                       r(lot),r(lot-Hpt),r(div(lot,Hpt))])
    agg=[len(per_id),agg4([p[9] for p in per_id]),agg4([p[10] for p in per_id]),agg4([p[6] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[9]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[9]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[9]<0),
           sorted(p[0] for p in per_id if 0<=p[9]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[9]<0.1),
           sorted(p[0] for p in per_id if p[9]>=0.1)]
    top_elig=[[p[0],p[1],p[9],p[6]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[9],p[6]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestLogTriageIdentPanzeriTreves(unittest.TestCase):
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
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 0.096895578551, -0.006511538907, 0.090384039644, 5.030752186002, 7.257841230686, 2.184827914203, 153.048090041338, 0.943374736421, 0.056625263579, 0.301966607264, 0.019260654266, -0.001294346982, 0.017966307284, -0.067201610274, 5.332718793265, 139.821714941096, 88295.04528738042], [[225.05, 5.039242308297, 154.353018706342, 0.944966817801, 0.008490122295, 1.001687644706], [224.146341463415, 5.038817257245, 154.28742473474, 0.944887111544, 0.008065071243, 1.00160315415], [244.964252116651, 5.048609313056, 155.805636886624, 0.94672333359, 0.017857127054, 1.003549593857], [243.0056089701, 5.047688032178, 155.662162233057, 0.946550573518, 0.016935846176, 1.00336646401], [228.284084482512, 5.040763514545, 154.58800016506, 0.945252076841, 0.010011328543, 1.001990026178], [214.674146341463, 5.03436185032, 153.601540555345, 0.944051626476, 0.003609664319, 1.000717519803], [235.71305962091, 5.044257858448, 155.129128694931, 0.945907341827, 0.013505672446, 1.002684622885], [367.415749656121, 5.10620644266, 165.043065464493, 0.957524039915, 0.075454256659, 1.014998603364], [253.233169908953, 5.05249873817, 156.412811257827, 0.947452684839, 0.021746552168, 1.004322723792], [235.0, 5.043922458815, 155.077107166503, 0.945844447149, 0.013170272813, 1.002617953007], [235.0, 5.043922458815, 155.077107166503, 0.945844447149, 0.013170272813, 1.002617953007]], [['0.5', 4.98556016618, 146.285496266852, 0.934900256221, -0.045192019822, 0.991016846358], ['2.0', 5.121136225646, 167.525608416185, 0.960323696819, 0.090384039644, 1.017966307284], ['4.0', 5.301904304934, 200.718675829688, 0.994221617617, 0.271152118933, 1.053898921852], ['first-only', 5.037263724909, 154.047920318426, 0.944595790663, 0.006511538907, 1.001294346982], ['second-only', 4.933856607451, 138.914218210834, 0.925204721779, -0.096895578551, 0.980739345734]], [['V+1', 208, 0.097365945437, -0.006511538907, 5.031222552888, 0.000470366886, 1.000093498322], ['max(V-1,1)', 206, 0.096425211665, -0.006511538907, 5.030281819116, -0.000470366886, 0.999906501678], ['N+1', 1064, 0.096804511278, -0.006499304924, 5.030673352712, -7.883329e-05, 0.999984329721], ['max(N-1,1)', 1062, 0.096986817326, -0.006523807466, 5.030831156218, 7.8970216e-05, 1.000015697497], ['V1+1', 39, 0.096895578551, -0.006511538907, 5.030752186002, 0.0, 1.0], ['max(V1-1,0)', 37, 0.096895578551, -0.006511538907, 5.030752186002, 0.0, 1.0]], [5.037263724909, 5.065542034103, 5.06390994048, 0.010148066009, 0.989851933991, 4.590472132646, 0.032925682032, 225.05, 224.146341463415, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 29.560112330753, 6.348976406564, 0.194731890875, 158.466312944876, 139.821714941096, 207.0], [0.006511538907, 0.034789848101, 0.033157754478, -0.440280053356, -1.617249869149, -0.090384039644, 1.001294346982, 1.006915436661, 1.006591013282, 0.912482261682, 0.678527224289, 0.982033692716, 72.001909958662, 71.098251422077, 82.664969579572, 214.367659614784, 100.185079867615, 81.951909958662, 81.951909958662, 91.916162075313, 89.957518928763, 75.235994441174, 61.626056300126, -123.487977710584, -146.699113634774, -152.853358150463, 5.418222903538, -13.226375100242, 53.951909958662, 1.470452848769, 1.464548439663, 1.540124150241, 2.400655568827, 1.654598694048, 1.535465094249, 1.535465094249, 1.600570461549, 1.58777289481, 1.491584014024, 1.402658120617, 0.193142641132, 0.041483538964, 0.001272357537, 1.035402094218, 0.913580266852, 1.352516061743], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.0, 0.0], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.0, 0.0], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.0, 0.0], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.0, 0.0], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.0, 0.0], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.0, 0.0], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.0, 0.0], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.0, 0.0], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.0, 0.0], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.0, 0.0], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['DataError', 16, 0.015051740357, 0.06316104092, 0.012784683054, 5.03150801624, 0.000755830238, 1.000150241994, 5.027865921118, -0.002886264883, 0.999426275679], ['Optional', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['Path', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['SeedTriage', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['Sequence', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['TORQUE_COLUMNS', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['Thresholds', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['_parse_finite', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['_runs', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['_write_fixture', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['add_argument', 10, 0.009407337723, 0.043897133446, 0.008885397231, 5.031046231392, 0.00029404539, 1.000058449587, 5.024294814651, -0.006457371351, 0.998716420306], ['anomalies', 22, 0.020696142992, 0.080255667309, 0.016244875874, 5.031816361899, 0.001064175897, 1.000211534152, 5.033727986052, 0.00297580005, 1.000591521892], ['append', 15, 0.014111006585, 0.060124179359, 0.01216997956, 5.031445148311, 0.000692962309, 1.000137745268, 5.027089180946, -0.003663005055, 0.999271877262], ['args', 12, 0.011288805268, 0.050618367585, 0.010245869556, 5.031226548412, 0.00047436241, 1.000094292542, 5.025173342979, -0.005578843023, 0.998891051911], ['bad', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['beside_script', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['bool', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['breach', 8, 0.007525870179, 0.036797056156, 0.007448241723, 5.0308228504, 7.0664398e-05, 1.000014046488, 5.023805592012, -0.00694659399, 0.998619173886], ['burst', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['burst_rows', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['c', 13, 0.01222953904, 0.053857679465, 0.010901551842, 5.031305199239, 0.000553013237, 1.000109926551, 5.025738180691, -0.005014005311, 0.999003328901], ['check', 14, 0.013170272813, 0.057024555675, 0.011542572129, 5.031377774974, 0.000625588972, 1.000124352969, 5.026378478353, -0.004373707649, 0.999130605626], ['checks', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['clean', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['closure', 14, 0.013170272813, 0.057024555675, 0.011542572129, 5.031377774974, 0.000625588972, 1.000124352969, 5.026378478353, -0.004373707649, 0.999130605626], ['closure_breach_episodes', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['closure_breach_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['closure_fail_mm', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['closure_max_mm', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['closure_warn_mm', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['closure_warn_rows', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['column', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['cubes', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['current', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['d', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['default', 8, 0.007525870179, 0.036797056156, 0.007448241723, 5.0308228504, 7.0664398e-05, 1.000014046488, 5.023805592012, -0.00694659399, 0.998619173886], ['deltas', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['detail', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['dict', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['directory', 14, 0.013170272813, 0.057024555675, 0.011542572129, 5.031377774974, 0.000625588972, 1.000124352969, 5.026378478353, -0.004373707649, 0.999130605626], ['encoding', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['entry', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['events', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['exc', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['failed', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['fieldnames', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['final', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['final_outside_box', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['float', 20, 0.018814675447, 0.074752927654, 0.015131043971, 5.031724368643, 0.000972182641, 1.000193247969, 5.031563487775, 0.000811301773, 1.000161268483], ['frozen', 8, 0.007525870179, 0.036797056156, 0.007448241723, 5.0308228504, 7.0664398e-05, 1.000014046488, 5.023805592012, -0.00694659399, 0.998619173886], ['frozen_rows', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['get', 10, 0.009407337723, 0.043897133446, 0.008885397231, 5.031046231392, 0.00029404539, 1.000058449587, 5.024294814651, -0.006457371351, 0.998716420306], ['help', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['i', 13, 0.01222953904, 0.053857679465, 0.010901551842, 5.031305199239, 0.000553013237, 1.000109926551, 5.025738180691, -0.005014005311, 0.999003328901], ['int', 29, 0.027281279398, 0.098255015901, 0.019888197193, 5.032081868255, 0.001329682254, 1.000264310824, 5.042694964521, 0.011942778519, 1.002373954844], ['isinstance', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['isolated', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['join', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['json', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['key', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['len', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['lengths', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['lines', 8, 0.007525870179, 0.036797056156, 0.007448241723, 5.0308228504, 7.0664398e-05, 1.000014046488, 5.023805592012, -0.00694659399, 0.998619173886], ['list', 12, 0.011288805268, 0.050618367585, 0.010245869556, 5.031226548412, 0.00047436241, 1.000094292542, 5.025173342979, -0.005578843023, 0.998891051911], ['main', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['max', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['max_saturation_pct', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['missed', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['missed_pick', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['missing', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['missing_events', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['name', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['ok', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['outcome', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['parser', 12, 0.011288805268, 0.050618367585, 0.010245869556, 5.031226548412, 0.00047436241, 1.000094292542, 5.025173342979, -0.005578843023, 0.998891051911], ['part', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['path', 19, 0.017873941675, 0.071932094623, 0.01456006769, 5.031674763867, 0.000922577866, 1.000183387659, 5.03055648256, -0.000195703442, 0.999961098572], ['payload', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['pose', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['positive', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['previous', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['print', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['r', 35, 0.032925682032, 0.1123918919, 0.022749699733, 5.032261815647, 0.001509629645, 1.000300080304, 5.051850200214, 0.021098014212, 1.004193809083], ['range', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['raw', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['reader', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['result', 11, 0.010348071496, 0.047300570236, 0.009574300707, 5.03114070944, 0.000388523438, 1.000077229691, 5.024689882005, -0.006062303996, 0.99879495078], ['results', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['results_dir', 8, 0.007525870179, 0.036797056156, 0.007448241723, 5.0308228504, 7.0664398e-05, 1.000014046488, 5.023805592012, -0.00694659399, 0.998619173886], ['row', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['row_number', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['rows', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['saturated', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['saturated_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['saturation_bursts', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['saturation_max_run', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['saturation_pct', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['saturation_runs', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['seed', 14, 0.013170272813, 0.057024555675, 0.011542572129, 5.031377774974, 0.000625588972, 1.000124352969, 5.026378478353, -0.004373707649, 0.999130605626], ['seeds', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['self', 14, 0.013170272813, 0.057024555675, 0.011542572129, 5.031377774974, 0.000625588972, 1.000124352969, 5.026378478353, -0.004373707649, 0.999130605626], ['self_test', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['stale', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['stale_frozen_rows', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['stale_gap_factor', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['stale_gaps', 5, 0.004703668862, 0.025208901533, 0.005102636238, 5.030338078513, -0.000414107489, 0.999917684777, 5.024027368696, -0.006724817306, 0.998663258086], ['stale_nonincreasing_t', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['stale_rows', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['str', 26, 0.024459078081, 0.090761617919, 0.018371428046, 5.031977099898, 0.001224913896, 1.000243485239, 5.038605374695, 0.007853188693, 1.001561036681], ['sum', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['taus', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['thresholds', 24, 0.022577610536, 0.085587128083, 0.017324038522, 5.031900158122, 0.00114797212, 1.00022819095, 5.036079811603, 0.005327625602, 1.001059011735], ['times', 10, 0.009407337723, 0.043897133446, 0.008885397231, 5.031046231392, 0.00029404539, 1.000058449587, 5.024294814651, -0.006457371351, 0.998716420306], ['torque_cap', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['triage', 31, 0.029162746943, 0.103086320216, 0.02086612114, 5.03214574973, 0.001393563728, 1.000277009019, 5.045608515236, 0.014856329234, 1.002953102972], ['triage_seed', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['tuple', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['type', 6, 0.005644402634, 0.029221585564, 0.005914859925, 5.030528986257, -0.000223199744, 0.999955632928, 5.023801213582, -0.006950972419, 0.998618303553], ['unsorted', 3, 0.002822201317, 0.016566993668, 0.003353392536, 5.029771042887, -0.000981143115, 0.999804970891, 5.025104598812, -0.00564758719, 0.998877387122], ['v', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785], ['value', 7, 0.006585136406, 0.033076746571, 0.006695198736, 5.030687404926, -6.4781076e-05, 0.999987122984, 5.023734844822, -0.007017341179, 0.998605110942], ['verified', 9, 0.008466603951, 0.04039946586, 0.008177420116, 5.030941172679, 0.000188986677, 1.000037566286, 5.023996593112, -0.00675559289, 0.998657140594], ['warn_only', 4, 0.003762935089, 0.021006795926, 0.00425207096, 5.030097542433, -0.000654643569, 0.999869871633, 5.024445437779, -0.006306748223, 0.998746360785]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [-0.005362414182, -0.006306748223, -0.007017341179, 0.021098014212], [0.99893407308, 0.998746360785, 0.998605110942, 1.004193809083], [-0.000247455142, -0.000414107489, -0.000981143115, 0.001509629645]])
        self.assertEqual(self.bands, [[], [], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'sum', 'taus', 'times', 'torque_cap', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'], ['anomalies', 'float', 'str', 'thresholds'], ['int', 'r', 'triage'], []])
        self.assertEqual(self.band_counts, [0, 0, 122, 4, 3, 0])
        self.assertEqual(self.top_elig, [['r', 35, 0.021098014212, 0.001509629645], ['triage', 31, 0.014856329234, 0.001393563728], ['int', 29, 0.011942778519, 0.001329682254], ['str', 26, 0.007853188693, 0.001224913896], ['thresholds', 24, 0.005327625602, 0.00114797212], ['anomalies', 22, 0.00297580005, 0.001064175897], ['float', 20, 0.000811301773, 0.000972182641], ['path', 19, -0.000195703442, 0.000922577866], ['DataError', 16, -0.002886264883, 0.000755830238], ['append', 15, -0.003663005055, 0.000692962309]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, -0.00564758719, -0.000981143115], ['DEFAULT_CLOSURE_FAIL_MM', 3, -0.00564758719, -0.000981143115], ['DEFAULT_CLOSURE_WARN_MM', 3, -0.00564758719, -0.000981143115], ['DEFAULT_MAX_SATURATION_PCT', 3, -0.00564758719, -0.000981143115], ['DEFAULT_STALE_GAP_FACTOR', 3, -0.00564758719, -0.000981143115], ['DEFAULT_TORQUE_CAP', 3, -0.00564758719, -0.000981143115], ['TORQUE_COLUMNS', 3, -0.00564758719, -0.000981143115], ['_runs', 3, -0.00564758719, -0.000981143115], ['bad', 3, -0.00564758719, -0.000981143115], ['beside_script', 3, -0.00564758719, -0.000981143115]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-panzeri-treves" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

