"""Identifier-miller-madow parity for hw_interface_check.py (Issue #5929, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Miller-Madow: H=-sum p_i ln p_i, B=(V-1)/(2N), primary H_mm=H+B.
Indices [core,variants,scaled,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,B,H_mm,H_mm/ln2,H_mm/ln10,exp(H_mm),
evenness H_mm/lnV,redundancy 1-evenness,gap lnV-H_mm,B/H_mm,B/H,
lnV,exp(H),B/ln2].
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
[S,H+(S-1)/(2N),exp,evenness,diff vs H_mm,ratio].
scaled c=0.5/2/4: [c,H+cB,exp,evenness,diff,ratio].
sens [label,new value,B',H+B',delta,ratio] for V+1, max(V-1,1),
N+1, max(N-1,1), V_1+1, max(V_1-1,0); only named quantity changed
in H_mm formula, H held fixed (V_1 does not enter B, delta 0).
comparators [Chao-Shen H_cs=sum -q_i ln q_i/(1-(1-q_i)^N)
q_i=C p_i, jackknife entropy N*H-(N-1)*mean delete-one-occurrence H,
Simpson D=sum p_i^2, Gini-Simpson 1-D, Renyi-2 -ln D,
Berger-Parker max p_i, richness Chao1,Chao1_bc,Zelterman,
Chao-Bunge,Chao-Lee,Efron-Thisted,Good-Toulmin,jack1,jack2,
bootstrap,Good-Turing V/C,Margalef (V-1)/lnN,Menhinick V/sqrtN,
TTR,exp(H_cs),exp(H),V].
pairs_vs: entropy comparators [H_cs,H_jack,Renyi-2,Renyi-inf
-ln(BP),H] diffs then ratios vs H_mm; richness comparators (same
list as above) diffs then ratios vs exp(H_mm).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,entropy term share
V_k*(k/N)*(-ln(k/N))/H (f_i>10 summed per type),cumulative];
f_i>10 cumulative full totals.
Eligible f_i>=3: per-id [id,f_i,p_i,-p_i ln p_i,share of H,
loo H_mm,delta,ratio,lot H_mm,delta,ratio] loo=remove one
occurrence (N,V,spectrum rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta,loo delta.
Zero identifier-miller-madow anchors in repo Markdown (code search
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
    def hmm(fr):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V<=0: return 0.0
        return entropy(fr)+(V-1)/(2*N)
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    H=entropy(freq)
    B=div(n-1,2*total) if total>0 else 0.0
    Hmm=H+B
    lnV=math.log(n) if n>1 else 0.0
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(B),r(Hmm),
          r(div(Hmm,math.log(2))),r(div(Hmm,math.log(10))),r(math.exp(Hmm)),
          r(div(Hmm,lnV)),r(1-div(Hmm,lnV)) if lnV>0 else 0.0,r(lnV-Hmm),
          r(div(B,Hmm)),r(div(B,H)),r(lnV),r(math.exp(H)),r(div(B,math.log(2)))]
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
        Hv=H+div(S-1,2*total)
        variants.append([r(S),r(Hv),r(math.exp(Hv)),r(div(Hv,lnV)),r(Hv-Hmm),r(div(Hv,Hmm))])
    scaled=[]
    for c in [0.5,2.0,4.0]:
        Hc=H+c*B
        scaled.append([r(c),r(Hc),r(math.exp(Hc)),r(div(Hc,lnV)),r(Hc-Hmm),r(div(Hc,Hmm))])
    sens=[]
    for label,Vp,Np in [("V+1",n+1,total),("max(V-1,1)",max(n-1,1),total),
                        ("N+1",n,total+1),("max(N-1,1)",n,max(total-1,1)),
                        ("V1+1",n,total),("max(V1-1,0)",n,total)]:
        Bp=div(Vp-1,2*Np); Hp=H+Bp
        newval={"V+1":n+1,"max(V-1,1)":max(n-1,1),"N+1":total+1,
                "max(N-1,1)":max(total-1,1),"V1+1":V1+1,"max(V1-1,0)":max(V1-1,0)}[label]
        sens.append([label,newval,r(Bp),r(Hp),r(Hp-Hmm),r(div(Hp,Hmm))])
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
    ent_comp=[Hcs,Hjack,renyi2,renyi_inf,H]
    rich=[Sc,Sbc,Sz,Scb,Scl,S10,S10,jack1,jack2,boot,GT,marg,menh,div(n,total),math.exp(Hcs),math.exp(H),float(n)]
    comparators=[r(Hcs),r(Hjack),r(D),r(1-D),r(renyi2),r(BP)]+[r(x) for x in rich]
    eff=math.exp(Hmm)
    pairs_vs=([r(x-Hmm) for x in ent_comp]+[r(div(x,Hmm)) for x in ent_comp]
              +[r(x-eff) for x in rich]+[r(div(x,eff)) for x in rich])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,scaled,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0;cum_term=0.0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        term=v*div(k,total)*(-math.log(div(k,total))) if total>0 and k<total else 0.0
        cum_term+=term
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),
                         r(div(cum_tok,total)),r(div(term,H)),r(div(cum_term,H))])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum_term+term_gt,H))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); term=-p*math.log(p) if p>0 else 0.0
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=hmm(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=hmm(lot_fr)
        per_id.append([v,f,r(p),r(term),r(div(term,H)),r(loo),r(loo-Hmm),r(div(loo,Hmm)),
                       r(lot),r(lot-Hmm),r(div(lot,Hmm))])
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


class TestHwInterfaceCheckIdentMillerMadow(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 0.145, 3.920581814646, 5.65620394139, 1.702687047951, 50.429777027154, 0.961507250045, 0.038492749955, 0.156955629259, 0.03698430663, 0.038404676979, 4.077537443906, 43.622881365092, 0.209190780929], [[68.142857142857, 3.943438957503, 51.595732083332, 0.967112874315, 0.022857142857, 1.005830038484], [67.0, 3.940581814646, 51.448526100353, 0.966412171281, 0.02, 1.005101283673], [74.92, 3.960381814646, 52.477358748615, 0.971268043305, 0.0398, 1.010151554509], [76.969648241206, 3.965505935249, 52.746949180837, 0.972524713703, 0.044924120603, 1.011458534148], [67.358731822249, 3.941478644202, 51.494687355448, 0.966632115198, 0.020896829556, 1.005330032772], [64.130434782609, 3.933407901603, 51.080759587643, 0.96465279736, 0.012826086957, 1.003271475399], [71.40902847629, 3.951604385837, 52.018758079798, 0.969115413457, 0.031022571191, 1.007912746796], [109.283450704225, 4.046290441407, 57.184932245745, 0.992336795694, 0.125708626761, 1.032063768263], [75.266455149091, 3.961247952519, 52.522831066293, 0.971480460208, 0.040666137873, 1.010372475259], [60.0, 3.923081814646, 50.556009194185, 0.9621203652, 0.0025, 1.000637660459], [60.0, 3.923081814646, 50.556009194185, 0.9621203652, 0.0025, 1.000637660459]], [[0.5, 3.848081814646, 46.903008224671, 0.943726910564, -0.0725, 0.981507846685], [2.0, 4.065581814646, 58.298817763183, 0.997067929008, 0.145, 1.03698430663], [4.0, 4.355581814646, 77.912142578105, 1.068189286933, 0.435, 1.110952919889]], [['V+1', 60, 0.1475, 3.923081814646, 0.0025, 1.000637660459], ['max(V-1,1)', 58, 0.1425, 3.918081814646, -0.0025, 0.999362339541], ['N+1', 201, 0.144278606965, 3.919860421611, -0.000721393035, 0.999815998474], ['max(N-1,1)', 199, 0.145728643216, 3.921310457862, 0.000728643216, 1.000185850787], ['V1+1', 17, 0.145, 3.920581814646, 0.0, 1.0], ['max(V1-1,0)', 15, 0.145, 3.920581814646, 0.0, 1.0]], [3.978791107857, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295, 53.452376994984, 43.622881365092, 59.0], [0.058209293211, 0.054460764945, -0.42891252982, -1.394853170338, -0.145, 1.014847105854, 1.013890990552, 0.890599775723, 0.644222914791, 0.96301569337, 17.713080115703, 16.570222972846, 20.979251449136, 58.853673677072, 24.836678121938, 9.570222972846, 9.570222972846, 24.490222972846, 26.539871214052, 16.928954795095, 13.700657755455, -39.482905409724, -46.257847018153, -50.134777027154, 3.02259996783, -6.806895662062, 8.570222972846, 1.351242483308, 1.32858013558, 1.416009204995, 2.16704211572, 1.492500256516, 1.189773255743, 1.189773255743, 1.485630205338, 1.526273816356, 1.335693627715, 1.271677936392, 0.217071584741, 0.082727512492, 0.005849718507, 1.059936810076, 0.865022293111, 1.169943701481], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['__file__', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['append', 9, 0.045, 0.139549175515, 0.036960972471, 3.924422304535, 0.003840489888, 1.000979571418, 3.910534741218, -0.010047073429, 0.997437351418], ['args', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['argv', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['check', 5, 0.025, 0.092221986353, 0.024425900664, 3.921218903807, 0.00063708916, 1.000162498627, 3.898640990265, -0.021940824381, 0.994403681541], ['cols', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['contract', 6, 0.03, 0.10519673692, 0.027862391039, 3.922230738658, 0.001648924012, 1.000420581457, 3.900350150996, -0.02023166365, 0.994839627227], ['errors', 15, 0.075, 0.194270037408, 0.051454331265, 3.927108040913, 0.006526226267, 1.001664606575, 3.947780920409, 0.027199105763, 1.006937517707], ['freeze', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['get', 16, 0.08, 0.202058291545, 0.053517127019, 3.927443297885, 0.006861483239, 1.001750118621, 3.955774394432, 0.035192579786, 1.008976366634], ['good', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['i', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['isinstance', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['items', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['json', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['key', 8, 0.04, 0.128755032995, 0.034102037597, 3.923792517738, 0.003210703092, 1.000818935363, 3.906393403033, -0.014188411613, 0.996381044375], ['limits', 7, 0.035, 0.117334252612, 0.031077131518, 3.923072180743, 0.002490366097, 1.000635203195, 3.902971332237, -0.01761048241, 0.99550819668], ['missing', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['parent', 6, 0.03, 0.10519673692, 0.027862391039, 3.922230738658, 0.001648924012, 1.000420581457, 3.900350150996, -0.02023166365, 0.994839627227], ['path', 8, 0.04, 0.128755032995, 0.034102037597, 3.923792517738, 0.003210703092, 1.000818935363, 3.906393403033, -0.014188411613, 0.996381044375], ['print', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['resolve', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['suction', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['sys', 3, 0.015, 0.062995576168, 0.016684998302, 3.918241669571, -0.002340145075, 0.999403112807, 3.898679497701, -0.021902316946, 0.994413503408], ['v', 7, 0.035, 0.117334252612, 0.031077131518, 3.923072180743, 0.002490366097, 1.000635203195, 3.902971332237, -0.01761048241, 0.99550819668], ['walk', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965], ['want', 6, 0.03, 0.10519673692, 0.027862391039, 3.922230738658, 0.001648924012, 1.000420581457, 3.900350150996, -0.02023166365, 0.994839627227], ['x', 4, 0.02, 0.078240460109, 0.020722755843, 3.919949197579, -0.000632617067, 0.999838642044, 3.898002756496, -0.02257905815, 0.994240890965]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.017042116108, -0.021902316946, -0.02257905815, 0.035192579786], [0.995653166567, 0.994413503408, 0.994240890965, 1.008976366634], [0.00025721861, -0.000632617067, -0.002340145075, 0.006861483239]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], ['errors', 'get'], []])
        self.assertEqual(self.band_counts, [0, 27, 0, 0, 2, 0])
        self.assertEqual(self.top_elig, [['get', 16, 0.035192579786, 0.006861483239], ['errors', 15, 0.027199105763, 0.006526226267], ['append', 9, -0.010047073429, 0.003840489888], ['key', 8, -0.014188411613, 0.003210703092], ['path', 8, -0.014188411613, 0.003210703092], ['limits', 7, -0.01761048241, 0.002490366097], ['v', 7, -0.01761048241, 0.002490366097], ['contract', 6, -0.02023166365, 0.001648924012], ['parent', 6, -0.02023166365, 0.001648924012], ['want', 6, -0.02023166365, 0.001648924012]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.021902316946, -0.002340145075], ['cols', 3, -0.021902316946, -0.002340145075], ['freeze', 3, -0.021902316946, -0.002340145075], ['isinstance', 3, -0.021902316946, -0.002340145075], ['items', 3, -0.021902316946, -0.002340145075], ['json', 3, -0.021902316946, -0.002340145075], ['missing', 3, -0.021902316946, -0.002340145075], ['resolve', 3, -0.021902316946, -0.002340145075], ['sys', 3, -0.021902316946, -0.002340145075], ['Path', 4, -0.02257905815, -0.000632617067]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-miller-madow" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

