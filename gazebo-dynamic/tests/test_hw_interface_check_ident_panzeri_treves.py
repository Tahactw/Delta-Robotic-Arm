"""Identifier-panzeri-treves parity for hw_interface_check.py (Issue #5959, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentPanzeriTreves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 200)
        self.assertEqual(len(self.freq), 59)
        self.assertEqual(max(self.freq.values()), 16)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==16), ['get'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.ttr, 0.295)
        self.assertEqual(self.mean, 3.389830508475)
        self.assertEqual(self.median, 2.0)
        self.assertEqual(self.pop_std, 3.025411859636)
        self.assertEqual(self.top_shares, [0.08, 0.28, 0.44])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('get', 16), ('errors', 15), ('append', 9), ('key', 8), ('path', 8), ('limits', 7), ('v', 7), ('contract', 6), ('parent', 6), ('want', 6)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('count', 1), ('dict', 1), ('dumps', 1), ('ensure_ascii', 1), ('enumerate', 1), ('exit', 1), ('file', 1), ('float', 1), ('isfinite', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 16, 2: 14, 3: 9, 4: 9, 5: 1, 6: 3, 7: 2, 8: 2, 9: 1, 15: 1, 16: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_indices(self):
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 0.145, -0.012383746693, 0.132616253307, 3.908198067953, 5.638337971448, 1.697308855097, 49.809118414034, 0.958470184938, 0.041529815062, 0.169339375953, 0.037101497283, -0.003168658926, 0.033932838357, -0.085405149608, 4.077537443906, 43.622881365092, 5945.198412698413], [[68.142857142857, 3.93105521081, 50.96072361402, 0.964075809208, 0.022857142857, 1.005848511887], [67.0, 3.928198067953, 50.815329351549, 0.963375106174, 0.02, 1.005117447901], [74.92, 3.947998067953, 51.831499761699, 0.968230978198, 0.0398, 1.010183721323], [76.969648241206, 3.953122188556, 52.097772241045, 0.969487648596, 0.044924120603, 1.011494842334], [67.358731822249, 3.929094897509, 50.860922482368, 0.963595050091, 0.020896829556, 1.005346921827], [64.130434782609, 3.92102415491, 50.452089082404, 0.961615732253, 0.012826086957, 1.003281841589], [71.40902847629, 3.939220639144, 51.378543267255, 0.96607834835, 0.031022571191, 1.007937819591], [109.283450704225, 4.033906694714, 56.481135345753, 0.989299730587, 0.125708626761, 1.032165367408], [75.266455149091, 3.948864205826, 51.876412434119, 0.968443395101, 0.040666137873, 1.010405342095], [60.0, 3.910698067953, 49.933796993356, 0.959083300093, 0.0025, 1.000639680988], [60.0, 3.910698067953, 49.933796993356, 0.959083300093, 0.0025, 1.000639680988]], [['0.5', 3.8418899413, 46.613487999454, 0.942208378011, -0.066308126653, 0.983033580822], ['2.0', 4.04081432126, 56.872636550977, 0.990993798794, 0.132616253307, 1.033932838357], ['4.0', 4.306046827874, 74.146793770661, 1.056041026505, 0.397848759921, 1.101798515071], ['first-only', 3.920581814646, 50.429777027154, 0.961507250045, 0.012383746693, 1.003168658926], ['second-only', 3.763198067953, 43.085997828332, 0.922909505976, -0.145, 0.962898502717]], [['V+1', 60, 0.1475, -0.012383746693, 3.910698067953, 0.0025, 1.000639680988], ['max(V-1,1)', 58, 0.1425, -0.012383746693, 3.905698067953, -0.0025, 0.999360319012], ['N+1', 201, 0.144278606965, -0.012260831854, 3.907599589758, -0.000598478195, 0.999846865951], ['max(N-1,1)', 199, 0.145728643216, -0.012508519172, 3.90880193869, 0.000603870737, 1.000154513852], ['V1+1', 17, 0.145, -0.012383746693, 3.908198067953, 0.0, 1.0], ['max(V1-1,0)', 15, 0.145, -0.012383746693, 3.908198067953, 0.0, 1.0]], [3.920581814646, 3.978791107857, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295, 53.452376994984, 43.622881365092, 59.0], [0.012383746693, 0.070593039904, 0.066844511638, -0.416528783127, -1.382469423645, -0.132616253307, 1.003168658926, 1.018062810194, 1.017103665289, 0.893421782652, 0.64626423748, 0.966067161643, 18.333738728823, 17.190881585966, 21.599910062256, 59.474332290192, 25.457336735058, 10.190881585966, 10.190881585966, 25.110881585966, 27.160529827172, 17.549613408215, 14.321316368575, -38.862246796604, -45.637188405033, -49.514118414034, 3.64325858095, -6.186237048942, 9.190881585966, 1.368079968339, 1.345135230924, 1.433653731486, 2.194045070138, 1.511097918326, 1.204598714261, 1.204598714261, 1.504142261207, 1.545292321807, 1.352337362455, 1.287523988068, 0.219776457926, 0.083758358747, 0.005922610345, 1.073144410039, 0.875801113412, 1.184522069023], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.0, 0.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.0, 0.0], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.0, 0.0], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.0, 0.0], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.0, 0.0], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.0, 0.0], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.0, 0.0], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.0, 0.0], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.0, 0.0], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['__file__', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['append', 9, 0.045, 0.139549175515, 0.036960972471, 3.911970522363, 0.00377245441, 1.000965266945, 3.897616047784, -0.010582020169, 0.997292353155], ['args', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['argv', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['check', 5, 0.025, 0.092221986353, 0.024425900664, 3.908751999729, 0.000553931776, 1.00014173585, 3.88602523648, -0.022172831473, 0.994326584506], ['cols', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['contract', 6, 0.03, 0.10519673692, 0.027862391039, 3.909770813922, 0.001572745969, 1.000402422278, 3.887655060465, -0.020543007488, 0.994743611472], ['errors', 15, 0.075, 0.194270037408, 0.051454331265, 3.914660080761, 0.006462012808, 1.001653450694, 3.934423298791, 0.026225230838, 1.006710312625], ['freeze', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['get', 16, 0.08, 0.202058291545, 0.053517127019, 3.914995586995, 0.006797519042, 1.001739297478, 3.942342303272, 0.034144235319, 1.008736567268], ['good', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['i', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['isinstance', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['items', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['json', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['key', 8, 0.04, 0.128755032995, 0.034102037597, 3.911339073818, 0.003141005865, 1.000803696694, 3.893548010789, -0.014650057164, 0.996251454786], ['limits', 7, 0.035, 0.117334252612, 0.031077131518, 3.910616244201, 0.002418176248, 1.000618744548, 3.890200195115, -0.017997872838, 0.995394841171], ['missing', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['parent', 6, 0.03, 0.10519673692, 0.027862391039, 3.909770813922, 0.001572745969, 1.000402422278, 3.887655060465, -0.020543007488, 0.994743611472], ['path', 8, 0.04, 0.128755032995, 0.034102037597, 3.911339073818, 0.003141005865, 1.000803696694, 3.893548010789, -0.014650057164, 0.996251454786], ['print', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['resolve', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['suction', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['sys', 3, 0.015, 0.062995576168, 0.016684998302, 3.905725910105, -0.002472157848, 0.999367443051, 3.88624820219, -0.021949865763, 0.994383635276], ['v', 7, 0.035, 0.117334252612, 0.031077131518, 3.910616244201, 0.002418176248, 1.000618744548, 3.890200195115, -0.017997872838, 0.995394841171], ['walk', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226], ['want', 6, 0.03, 0.10519673692, 0.027862391039, 3.909770813922, 0.001572745969, 1.000402422278, 3.887655060465, -0.020543007488, 0.994743611472], ['x', 4, 0.02, 0.078240460109, 0.020722755843, 3.907468334819, -0.000729733134, 0.999813281435, 3.885472616181, -0.022725451772, 0.994185184226]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.017289245716, -0.021949865763, -0.022725451772, 0.034144235319], [0.99557615929, 0.994383635276, 0.994185184226, 1.008736567268], [0.000158810391, -0.000729733134, -0.002472157848, 0.006797519042]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 0.034144235319, 0.006797519042], ['errors', 15, 0.026225230838, 0.006462012808], ['append', 9, -0.010582020169, 0.00377245441], ['key', 8, -0.014650057164, 0.003141005865], ['path', 8, -0.014650057164, 0.003141005865], ['limits', 7, -0.017997872838, 0.002418176248], ['v', 7, -0.017997872838, 0.002418176248], ['contract', 6, -0.020543007488, 0.001572745969], ['parent', 6, -0.020543007488, 0.001572745969], ['want', 6, -0.020543007488, 0.001572745969]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.021949865763, -0.002472157848], ['cols', 3, -0.021949865763, -0.002472157848], ['freeze', 3, -0.021949865763, -0.002472157848], ['isinstance', 3, -0.021949865763, -0.002472157848], ['items', 3, -0.021949865763, -0.002472157848], ['json', 3, -0.021949865763, -0.002472157848], ['missing', 3, -0.021949865763, -0.002472157848], ['resolve', 3, -0.021949865763, -0.002472157848], ['sys', 3, -0.021949865763, -0.002472157848], ['Path', 4, -0.022725451772, -0.000729733134]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-panzeri-treves" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

