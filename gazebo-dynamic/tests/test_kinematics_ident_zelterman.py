"""Identifier-zelterman parity for kinematics.py (Issue #5720, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [core,fit,sensitivity,comparators,pairs_vs,shares]:
core [V_1,V_2,V_2/V_1,V_1/V,V_2/V,2V_2/N,V_1/N,lambda_z=2V_2/V_1
(0 if V_1=0),q_z=1-exp(-lambda_z),S_z=V/q_z (V if q_z<=0),unseen,
completeness V/S_z,unseen share,unseen/observed,log S_z,log unseen
(0 if unseen<=0)]; fit [expected singletons S_z lambda exp(-lambda),
expected doubletons S_z lambda^2/2 exp(-lambda),residuals V_1-e1,
V_2-e2,ratios V_1/e1,V_2/e2,expected unseen S_z exp(-lambda),
unseen-expected,unseen/expected]; sensitivity [dS_z/dlambda=
-V exp(-lambda)/q_z^2 (0 if q_z<=0),elasticity, then for
(V_1+1,V_2),(max(V_1-1,0),V_2),(V_1,V_2+1),(V_1,max(V_2-1,0)):
S_z perturbed,delta,ratio (V unchanged)];
comparators [Chao1,Chao1_bc,jackknife-1,jackknife-2 (0 if N<2),
bootstrap,Good-Turing 1-V_1/N,GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N,Menhinick V/sqrt N,TTR]; pairs_vs diffs then
ratios S_z vs each comparator; shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_z,delta,ratio,lot S_z,
delta,ratio] loo=f_i-1 (N-1,V unchanged), lot=exclude type
(N-f_i,V-1), same Zelterman fallback; aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-zelterman anchors in repo Markdown (code search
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
    def vk(k,fr=None):
        fr=freq if fr is None else fr
        return sum(1 for f in fr.values() if f==k)
    V1,V2=vk(1),vk(2)
    mu=div(total,n)
    def sz_raw(V,v1,v2):
        lam=2*v2/v1 if v1>0 else 0.0
        qq=1-math.exp(-lam) if lam>0 else 0.0
        return lam,qq,(V/qq if qq>0 else float(V))
    lam,qz,Sz=sz_raw(n,V1,V2)
    unseen=Sz-n
    core=[V1,V2,r(div(V2,V1)),r(div(V1,n)),r(div(V2,n)),r(div(2*V2,total)),r(div(V1,total)),
        r(lam),r(qz),r(Sz),r(unseen),r(div(n,Sz)),r(div(unseen,Sz)),r(div(unseen,n)),
        r(math.log(Sz)) if Sz>0 else 0.0, r(math.log(unseen)) if unseen>0 else 0.0]
    e1=Sz*lam*math.exp(-lam) if lam>0 else 0.0
    e2=Sz*(lam*lam/2)*math.exp(-lam) if lam>0 else 0.0
    eu=Sz*math.exp(-lam) if lam>0 else 0.0
    fit=[r(e1),r(e2),r(V1-e1),r(V2-e2),r(div(V1,e1)),r(div(V2,e2)),r(eu),r(unseen-eu),r(div(unseen,eu))]
    deriv=-n*math.exp(-lam)/(qz*qz) if qz>0 else 0.0
    elast=div(lam,Sz)*deriv
    sens=[r(deriv),r(elast)]
    for v1p,v2p in [(V1+1,V2),(max(V1-1,0),V2),(V1,V2+1),(V1,max(V2-1,0))]:
        _,_,sp=sz_raw(n,v1p,v2p)
        sens += [r(sp),r(sp-Sz),r(div(sp,Sz))]
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    jack1=n + div(V1*(total-1),total) if total>0 else 0.0
    jack2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    boot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    gt=1-div(V1,total)
    gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(Sz-x) for x in comps]+[r(div(Sz,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,fit,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=vk(k);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1
        _,_,loo=sz_raw(n,sum(1 for x in loo_fr.values() if x==1),sum(1 for x in loo_fr.values() if x==2))
        lot_fr={k:x for k,x in freq.items() if k!=v}
        _,_,lot=sz_raw(n-1,sum(1 for x in lot_fr.values() if x==1),sum(1 for x in lot_fr.values() if x==2))
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-Sz),r(div(loo,Sz)),r(lot),r(lot-Sz),r(div(lot,Sz))])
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
        return (indices,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,
            eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
            agg,bands,[len(b) for b in bands],top_elig,bot_elig,
            ttr,r(mu),r(q(fs,0.5)),r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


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


class TestKinematicsIdentZelterman(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[12, 16, 1.333333333333, 0.206896551724, 0.275862068966, 0.1592039801, 0.059701492537, 2.666666666667, 0.930516548777, 62.33097098189, 4.33097098189, 0.930516548777, 0.069483451223, 0.074671913481, 4.132458428782, 1.465791762115], [11.549255951707, 15.399007935609, 0.450744048293, 0.600992064391, 1.0390279729, 1.0390279729, 4.33097098189, 0.0, 1.0], [-4.654372872338, -0.199125102616, 63.409018407239, 1.078047425349, 1.01729553396, 61.344844567571, -0.986126414319, 0.984179190557, 61.62453788499, -0.7064330969, 0.988666419185, 63.186678410363, 0.855707428473, 1.01372844695], [62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 0.940298507463, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [-0.16902901811, 0.448618040714, -7.609327525573, -3.728332500697, -3.051912459824, 61.390672474427, 0.64843129935, 51.582956114146, 58.23996640991, 62.04241376796, 0.99729553571, 1.007249531076, 0.891202530044, 0.943560826346, 0.953322455371, 66.288492948994, 1.010512396258, 5.79930077776, 15.236103965468, 216.009054609653], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['L1', 4, 0.019900497512, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['L2', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['PHIS', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['Rp', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['S', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['ValueError', 5, 0.024875621891, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['a', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['array', 9, 0.044776119403, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['b', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['base', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['c', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['cos', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['d', 4, 0.019900497512, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['dt', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['du', 5, 0.024875621891, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['dz', 5, 0.024875621891, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['e', 4, 0.019900497512, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['elbows', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['h2', 5, 0.024875621891, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['i', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['max', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['np', 26, 0.129353233831, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['p', 15, 0.074626865672, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['perp', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['phi', 8, 0.039800995025, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['qs', 6, 0.029850746269, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['r2', 5, 0.024875621891, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069], ['sin', 3, 0.014925373134, 61.62453788499, -0.7064330969, 0.988666419185, 61.256299068409, -1.074671913481, 0.98275862069], ['u', 7, 0.034825870647, 62.33097098189, 0.0, 1.0, 61.256299068409, -1.074671913481, 0.98275862069]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-1.074671913481, -1.074671913481, -1.074671913481, -1.074671913481], [0.98275862069, 0.98275862069, 0.98275862069, 0.98275862069], [-0.35321654845, -0.35321654845, -0.7064330969, 0.0]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], [], []])
        self.assertEqual(self.band_counts, [30, 0, 0, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, -1.074671913481, 0.98275862069, 0.0], ['p', 15, -1.074671913481, 0.98275862069, 0.0], ['array', 9, -1.074671913481, 0.98275862069, 0.0], ['phi', 8, -1.074671913481, 0.98275862069, 0.0], ['u', 7, -1.074671913481, 0.98275862069, 0.0], ['qs', 6, -1.074671913481, 0.98275862069, 0.0], ['ValueError', 5, -1.074671913481, 0.98275862069, 0.0], ['du', 5, -1.074671913481, 0.98275862069, 0.0], ['dz', 5, -1.074671913481, 0.98275862069, 0.0], ['h2', 5, -1.074671913481, 0.98275862069, 0.0]])
        self.assertEqual(self.bot_elig, [['L2', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['PHIS', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['Rp', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['S', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['a', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['b', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['base', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['c', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['cos', 3, -1.074671913481, 0.98275862069, -0.7064330969], ['dt', 3, -1.074671913481, 0.98275862069, -0.7064330969]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-zelterman" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

