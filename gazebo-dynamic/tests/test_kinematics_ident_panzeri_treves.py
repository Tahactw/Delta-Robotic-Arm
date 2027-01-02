"""Identifier-panzeri-treves parity for kinematics.py (Issue #5960, static, no sim).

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


class TestKinematicsIdentPanzeriTreves(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.710525481442, 5.353156711168, 1.611460741552, 0.141791044776, -0.011461769486, 0.13032927529, 3.840854756731, 5.541182110311, 1.66806202664, 46.565259403062, 0.945920124173, 0.054079875827, 0.219588253815, 0.036916533885, -0.002984171548, 0.033932362337, -0.080835637431, 4.060443010546, 40.875280085633, 5557.803388278388], [[62.5, 3.852048786582, 47.089440683689, 0.948676973566, 0.011194029851, 1.002914463201], [61.882352941176, 3.850512351113, 47.017146348785, 0.948298582473, 0.009657594381, 1.00251443884], [69.940298507463, 3.870556991825, 47.969097036123, 0.953235147439, 0.029702235093, 1.007733235692], [66.059303482587, 3.860902775345, 47.508221265837, 0.950857521043, 0.020048018613, 1.005219676318], [65.382883441714, 3.859220138427, 47.428349395369, 0.95044312367, 0.018365381696, 1.004781587136], [61.68253968254, 3.850015303205, 46.993782381583, 0.948176170237, 0.009160546474, 1.002385028087], [62.33097098189, 3.851628316388, 47.069645139425, 0.948573420778, 0.010773559656, 1.002804990123], [112.468085106383, 3.976347505752, 53.32192011133, 0.97928908137, 0.135492749021, 1.035276717711], [74.964373897707, 3.8830546918, 48.572362280899, 0.956313062815, 0.042199935069, 1.010987120769], [70.0, 3.870705503, 47.976221512128, 0.953271722555, 0.029850746269, 1.007771901871], [70.0, 3.870705503, 47.976221512128, 0.953271722555, 0.029850746269, 1.007771901871]], [['0.5', 3.775690119087, 43.627606172701, 0.929871471975, -0.065164637645, 0.983033818831], ['2.0', 3.971184032021, 53.047303375827, 0.978017428568, 0.13032927529, 1.033932362337], ['4.0', 4.2318425826, 68.84396607318, 1.042212037359, 0.390987825869, 1.101797087011], ['first-only', 3.852316526218, 47.102050081327, 0.948742912094, 0.011461769486, 1.002984171548], ['second-only', 3.699063711955, 40.409451755793, 0.911000031856, -0.141791044776, 0.963083466115]], [['V+1', 59, 0.144278606965, -0.011461769486, 3.843342318921, 0.002487562189, 1.000647658489], ['max(V-1,1)', 57, 0.139303482587, -0.011461769486, 3.838367194542, -0.002487562189, 0.999352341511], ['N+1', 202, 0.141089108911, -0.011348567518, 3.840266022834, -0.000588733897, 0.999846718], ['max(N-1,1)', 200, 0.1425, -0.011576673726, 3.841448807716, 0.000594050985, 1.00015466635], ['V1+1', 13, 0.141791044776, -0.011461769486, 3.840854756731, 0.0, 1.0], ['max(V1-1,0)', 11, 0.141791044776, -0.011461769486, 3.840854756731, 0.0, 1.0]], [3.852316526218, 3.930553880262, 3.898681830966, 0.037895101606, 0.962104898394, 3.27293342046, 0.129353233831, 62.5, 61.882352941176, 62.33097098189, 112.468085106383, 74.964373897707, 70.0, 70.0, 69.940298507463, 66.059303482587, 65.382883441714, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393, 50.935181849482, 40.875280085633, 58.0], [0.011461769486, 0.089699123531, 0.057827074234, -0.567921336271, -1.795646386694, -0.13032927529, 1.002984171548, 1.02335394833, 1.015055782605, 0.852136731993, 0.532487818357, 0.966067637663, 15.934740596938, 15.317093538115, 15.765711578828, 65.902825703321, 28.399114494645, 23.434740596938, 23.434740596938, 23.375039104401, 19.494044079525, 18.817624038652, 15.117280279478, -35.817244535318, -42.474254831082, -46.276702189132, 4.36992244642, -5.689979317429, 11.434740596938, 1.342202337133, 1.328938219919, 1.338572398843, 2.415278826923, 1.609877725556, 1.503266617589, 1.503266617589, 1.501984513864, 1.418639224379, 1.404112943424, 1.324647182755, 0.2308161708, 0.087855294364, 0.006196834671, 1.093845121931, 0.877806343391, 1.24556376886], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537, 0.085328943293, 0.085328943293, 0.0, 0.0], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637, 0.197803643386, 0.283132586678, 0.0, 0.0], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652, 0.253696975968, 0.536829562646, 0.0, 0.0], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701, 0.084031718996, 0.620861281642, 0.0, 0.0], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154, 0.123819711193, 0.744680992834, 0.0, 0.0], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423, 0.028249974951, 0.772930967785, 0.0, 0.0], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607, 0.031511492421, 0.804442460206, 0.0, 0.0], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095, 0.034580808149, 0.839023268356, 0.0, 0.0], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498, 0.037482082918, 0.876505351273, 0.0, 0.0], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498, 0.0, 0.876505351273, 0.0, 0.0], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0, 0.123494648727, 1.0, 0.0, 0.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.839766955499, -0.001087801233, 0.999716781471, 3.816774991576, -0.024079765155, 0.993730623343], ['L1', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.839766955499, -0.001087801233, 0.999716781471, 3.816774991576, -0.024079765155, 0.993730623343], ['L2', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['PHIS', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['Rp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['S', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['ValueError', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.841044202084, 0.000189445352, 1.000049323748, 3.816948263253, -0.023906493479, 0.993775736134], ['a', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['array', 9, 0.044776119403, 0.139078223764, 0.037482082918, 3.844246632105, 0.003391875373, 1.000883104306, 3.82693193178, -0.013922824951, 0.996375071219], ['b', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['base', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['c', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['cos', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['d', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.839766955499, -0.001087801233, 0.999716781471, 3.816774991576, -0.024079765155, 0.993730623343], ['dt', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['du', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.841044202084, 0.000189445352, 1.000049323748, 3.816948263253, -0.023906493479, 0.993775736134], ['dz', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.841044202084, 0.000189445352, 1.000049323748, 3.816948263253, -0.023906493479, 0.993775736134], ['e', 4, 0.019900497512, 0.077950458646, 0.021007929749, 3.839766955499, -0.001087801233, 0.999716781471, 3.816774991576, -0.024079765155, 0.993730623343], ['elbows', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['h2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.841044202084, 0.000189445352, 1.000049323748, 3.816948263253, -0.023906493479, 0.993775736134], ['i', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['max', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['np', 26, 0.129353233831, 0.264554316522, 0.071298342471, 3.849747405637, 0.008892648906, 1.002315278621, 3.966279095619, 0.125424338887, 1.03265531941], ['p', 15, 0.074626865672, 0.1936757244, 0.052196306256, 3.846922742711, 0.00606798598, 1.001579853018, 3.861090015596, 0.020235258865, 1.005268425948], ['perp', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['phi', 8, 0.039800995025, 0.128312969806, 0.034580808149, 3.843618340803, 0.002763584071, 1.000719523191, 3.823278198068, -0.017576558663, 0.995423789813], ['qs', 6, 0.029850746269, 0.104822251905, 0.028249974951, 3.842057922206, 0.001203165474, 1.000313254614, 3.818189189559, -0.022665567172, 0.994098822109], ['r2', 5, 0.024875621891, 0.091887238697, 0.024763942239, 3.841044202084, 0.000189445352, 1.000049323748, 3.816948263253, -0.023906493479, 0.993775736134], ['sin', 3, 0.014925373134, 0.06275660626, 0.016913131731, 3.838033242909, -0.002821513823, 0.999265394293, 3.817919255486, -0.022935501246, 0.994028542421], ['u', 7, 0.034825870647, 0.116924195587, 0.031511492421, 3.842899125334, 0.002044368602, 1.000532269178, 3.820336562919, -0.020518193812, 0.994657909473]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.016296919785, -0.022935501246, -0.024079765155, 0.125424338887], [0.995756954944, 0.994028542421, 0.993730623343, 1.03265531941], [-0.000712101904, -0.001954657528, -0.002821513823, 0.008892648906]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], ['p'], ['np']])
        self.assertEqual(self.band_counts, [0, 28, 0, 0, 1, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.125424338887, 0.008892648906], ['p', 15, 0.020235258865, 0.00606798598], ['array', 9, -0.013922824951, 0.003391875373], ['phi', 8, -0.017576558663, 0.002763584071], ['u', 7, -0.020518193812, 0.002044368602], ['qs', 6, -0.022665567172, 0.001203165474], ['ValueError', 5, -0.023906493479, 0.000189445352], ['du', 5, -0.023906493479, 0.000189445352], ['dz', 5, -0.023906493479, 0.000189445352], ['h2', 5, -0.023906493479, 0.000189445352]])
        self.assertEqual(self.bot_elig, [['L2', 3, -0.022935501246, -0.002821513823], ['PHIS', 3, -0.022935501246, -0.002821513823], ['Rp', 3, -0.022935501246, -0.002821513823], ['S', 3, -0.022935501246, -0.002821513823], ['a', 3, -0.022935501246, -0.002821513823], ['b', 3, -0.022935501246, -0.002821513823], ['base', 3, -0.022935501246, -0.002821513823], ['c', 3, -0.022935501246, -0.002821513823], ['cos', 3, -0.022935501246, -0.002821513823], ['dt', 3, -0.022935501246, -0.002821513823]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-panzeri-treves" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

