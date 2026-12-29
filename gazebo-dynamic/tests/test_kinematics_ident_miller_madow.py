"""Identifier-miller-madow parity for kinematics.py (Issue #5930, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "kinematics.py"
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


class TestKinematicsIdentMillerMadow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 201)
        self.assertEqual(len(self.freq), 58)
        self.assertEqual(max(self.freq.values()), 26)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==26), ['np'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.ttr, 0.28855721393)
        self.assertEqual(self.mean, 3.465517241379)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 3.792985891595)
        self.assertEqual(self.top_shares, [0.129353233831, 0.323383084577, 0.452736318408])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('np', 26), ('p', 15), ('array', 9), ('phi', 8), ('u', 7), ('qs', 6), ('ValueError', 5), ('du', 5), ('dz', 5), ('h2', 5)])
        self.assertEqual(bottom[:10], [('__name__', 1), ('abs', 1), ('arctan2', 1), ('asarray', 1), ('deg2rad', 1), ('enumerate', 1), ('float', 1), ('key', 1), ('linalg', 1), ('norm', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 12, 2: 16, 3: 15, 4: 4, 5: 5, 6: 1, 7: 1, 8: 1, 9: 1, 15: 1, 26: 1})
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])

    def test_indices(self):
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 0.141791044776, 3.852316526218, 5.557717948309, 1.673039809881, 47.102050081327, 0.948742912094, 0.051257087906, 0.208126484328, 0.036806696389, 0.038213197965, 4.060443010546, 40.875280085633, 0.204561237141], [[62.5, 3.863510556069, 47.632273970301, 0.951499761488, 0.011194029851, 1.00290579182], [61.882352941176, 3.861974120599, 47.559146247469, 0.951121370394, 0.009657594381, 1.002506957649], [69.940298507463, 3.882018761311, 48.522070743643, 0.95605793536, 0.029702235093, 1.007710227052], [66.059303482587, 3.872364544831, 48.0558821324, 0.953680308965, 0.020048018613, 1.005204146253], [65.382883441714, 3.870681907914, 47.975089522393, 0.953265911591, 0.018365381696, 1.004767360514], [61.68253968254, 3.861477072692, 47.535512947293, 0.950998958159, 0.009160546474, 1.00237793193], [62.33097098189, 3.863090085874, 47.612250228797, 0.9513962087, 0.010773559656, 1.002796644456], [112.468085106383, 3.987809275239, 53.936599596204, 0.982111869291, 0.135492749021, 1.035171759148], [74.964373897707, 3.894516461287, 49.132290253553, 0.959135850736, 0.042199935069, 1.010954430868], [70.0, 3.882167272487, 48.529277348523, 0.956094510477, 0.029850746269, 1.007748778187], [70.0, 3.882167272487, 48.529277348523, 0.956094510477, 0.029850746269, 1.007748778187]], [[0.5, 3.78142100383, 43.878348757465, 0.931282865936, -0.070895522388, 0.981596651805], [2.0, 3.994107570994, 54.277380294787, 0.983663004411, 0.141791044776, 1.036806696389], [4.0, 4.277689660546, 72.073732717991, 1.053503189045, 0.425373134328, 1.110420089168]], [['V+1', 59, 0.144278606965, 3.854804088407, 0.002487562189, 1.000645731516], ['max(V-1,1)', 57, 0.139303482587, 3.849828964029, -0.002487562189, 0.999354268484], ['N+1', 202, 0.141089108911, 3.851614590353, -0.000701935865, 0.999817788632], ['max(N-1,1)', 200, 0.1425, 3.853025481442, 0.000708955224, 1.000184033482], ['V1+1', 13, 0.141791044776, 3.852316526218, 0.0, 1.0], ['max(V1-1,0)', 11, 0.141791044776, 3.852316526218, 0.0, 1.0]], [3.930553880262, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393, 50.935181849482, 40.875280085633, 58.0], [0.078237354044, 0.046365304748, -0.579383105757, -1.80710815618, -0.141791044776, 1.020309170732, 1.012035694479, 0.84960137574, 0.530903511204, 0.963193303611, 15.397949918673, 14.78030285985, 15.228920900563, 65.366035025056, 27.862323816381, 22.897949918673, 22.897949918673, 22.838248426136, 18.95725340126, 18.280833360387, 14.580489601213, -36.354035213582, -43.011045509347, -46.813492867396, 3.833131768155, -6.226769995694, 10.897949918673, 1.326906151475, 1.313793196566, 1.323317581173, 2.387753503557, 1.591531021862, 1.486134889652, 1.486134889652, 1.484867397209, 1.402471938451, 1.38811120384, 1.309551061494, 0.228185712706, 0.086854066116, 0.006126213475, 1.081379297961, 0.867802569422, 1.231368908569], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.85132074569, -0.000995780528, 0.999741511238, 3.828363691654, -0.023952834564, 0.993782225733], ['L1', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.85132074569, -0.000995780528, 0.999741511238, 3.828363691654, -0.023952834564, 0.993782225733], ['L2', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['PHIS', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['Rp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['S', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['ValueError', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.852584103386, 0.000267577168, 1.00006945877, 3.828617336843, -0.023699189375, 0.993848067984], ['a', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['array', 9, 0.044776119403, 0.139078223764, 0.037482082918, 3.855771487111, 0.003454960893, 1.000896852808, 3.838882645184, -0.013433881034, 0.996512778495], ['b', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['base', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['c', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['cos', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['d', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.85132074569, -0.000995780528, 0.999741511238, 3.828363691654, -0.023952834564, 0.993782225733], ['dt', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['du', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.852584103386, 0.000267577168, 1.00006945877, 3.828617336843, -0.023699189375, 0.993848067984], ['dz', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.852584103386, 0.000267577168, 1.00006945877, 3.828617336843, -0.023699189375, 0.993848067984], ['e', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.85132074569, -0.000995780528, 0.999741511238, 3.828363691654, -0.023952834564, 0.993782225733], ['elbows', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['h2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.852584103386, 0.000267577168, 1.00006945877, 3.828617336843, -0.023699189375, 0.993848067984], ['i', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['max', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['np', 26, 0.129353233831, 0.264554316522, 0.071298342471, 3.861267114632, 0.008950588414, 1.002323430163, 3.979425089572, 0.127108563354, 1.032995358115], ['p', 15, 0.074626865672, 0.1936757244, 0.052196306256, 3.858443794807, 0.006127268589, 1.001590541314, 3.873446072995, 0.021129546777, 1.005484893734], ['perp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['phi', 8, 0.039800995025, 0.128312969806, 0.034580808149, 3.855144849248, 0.00282832303, 1.000734187601, 3.835161005399, -0.017155520819, 0.995546700095], ['qs', 6, 0.029850746269, 0.104822251905, 0.028249974951, 3.853590879064, 0.001274352846, 1.000330801697, 3.829932338386, -0.022384187832, 0.994189421435], ['r2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.852584103386, 0.000267577168, 1.00006945877, 3.828617336843, -0.023699189375, 0.993848067984], ['sin', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.849621755322, -0.002694770896, 0.999300480405, 3.829414364613, -0.022902161605, 0.994054963696], ['u', 7, 0.034825870647, 0.116924195587, 0.031511492421, 3.854428113938, 0.00211158772, 1.000548134533, 3.832150459544, -0.020166066674, 0.994765210352]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016091375181, -0.022902161605, -0.023952834564, 0.127108563354], [0.995822935351, 0.994054963696, 0.993782225733, 1.032995358115], [-0.000610657274, -0.001845275712, -0.002694770896, 0.008950588414]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.127108563354, 0.008950588414], ['p', 15, 0.021129546777, 0.006127268589], ['array', 9, -0.013433881034, 0.003454960893], ['phi', 8, -0.017155520819, 0.00282832303], ['u', 7, -0.020166066674, 0.00211158772], ['qs', 6, -0.022384187832, 0.001274352846], ['ValueError', 5, -0.023699189375, 0.000267577168], ['du', 5, -0.023699189375, 0.000267577168], ['dz', 5, -0.023699189375, 0.000267577168], ['h2', 5, -0.023699189375, 0.000267577168]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022902161605, -0.002694770896], ['PHIS', 3, -0.022902161605, -0.002694770896], ['Rp', 3, -0.022902161605, -0.002694770896], ['S', 3, -0.022902161605, -0.002694770896], ['a', 3, -0.022902161605, -0.002694770896], ['b', 3, -0.022902161605, -0.002694770896], ['base', 3, -0.022902161605, -0.002694770896], ['c', 3, -0.022902161605, -0.002694770896], ['cos', 3, -0.022902161605, -0.002694770896], ['dt', 3, -0.022902161605, -0.002694770896]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-miller-madow" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

