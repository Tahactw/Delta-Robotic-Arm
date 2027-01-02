"""Identifier-brillouin parity for kinematics.py (Issue #5510, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [H_B=(lgamma(N+1)-sum lgamma(f_i+1))/N,H_B/ln2,H_B/ln10,
H_B_uniform=(lgamma(N+1)-V*lgamma(mu+1))/N,E_B=H_B/H_B_uniform,
Shannon H nats,H/ln2,H-H_B,H/H_B,H_B_uniform-H_B,Miller-Madow (V-1)/(2N),
H_MM,H_MM-H_B,H_MM/H_B,exp(H_B),exp(H),2**(H_B/ln2),exp(H_B)/exp(H),
exp(H_B)/2**(H_B/ln2),exp(H)/2**(H_B/ln2),V1/V,V2/V,(V-V1)/V,V1/N,2*V2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,H_occ leave-one-occurrence-out
Brillouin,delta_occ,ratio_occ,H_type leave-one-type-out Brillouin,
delta_type,ratio_type] per Issue lgamma formulas; aggregate count +
mean/median/min/max of rounded delta_type and ratio_type; delta_type
bands (-inf,-0.01),[-0.01,-0.001),[-0.001,0),[0,inf); top/bottom-10
eligible by delta_type.
Zero identifier-brillouin anchors in repo Markdown (code search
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
    V1=sum(1 for f in freq.values() if f==1)
    V2=sum(1 for f in freq.values() if f==2)
    mu=div(total,n)
    s_lgamma=sum(math.lgamma(f+1) for f in freq.values())
    hb=div(math.lgamma(total+1)-s_lgamma,total) if total>0 else 0.0
    hb_bits=hb/math.log(2); hb_log10=hb/math.log(10)
    hb_uniform=div(math.lgamma(total+1)-n*math.lgamma(mu+1),total) if total>0 else 0.0
    eb=div(hb,hb_uniform)
    h=-sum((f/total)*math.log(f/total) for f in freq.values()) if total>0 else 0.0
    h_bits=h/math.log(2)
    mm=div(n-1,2*total); h_mm=h+mm
    eff=[math.exp(hb),math.exp(h),2**hb_bits]
    indices=[r(hb),r(hb_bits),r(hb_log10),r(hb_uniform),r(eb),r(h),r(h_bits),
             r(h-hb),r(div(h,hb)),r(hb_uniform-hb),r(mm),r(h_mm),
             r(h_mm-hb),r(div(h_mm,hb)),r(eff[0]),r(eff[1]),r(eff[2]),
             r(div(eff[0],eff[1])),r(div(eff[0],eff[2])),r(div(eff[1],eff[2])),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
             r(div(2*V2,total))]
    spectrum=[]; cum_type=0; cum_tok=0
    for k in range(1,11):
        vk=sum(1 for f in freq.values() if f==k)
        cum_type+=vk; cum_tok+=k*vk
        spectrum.append([k,vk,r(div(vk,n)),r(div(k*vk,total)),
                         r(div(cum_type,n)),r(div(cum_tok,total))])
    vk_gt=sum(1 for f in freq.values() if f>10)
    tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",vk_gt,r(div(vk_gt,n)),r(div(tok_gt,total)),
                     r(div(cum_type+vk_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        h_occ=div(math.lgamma(total)-(s_lgamma-math.lgamma(f+1)+math.lgamma(f)),total-1) if total>1 else 0.0
        h_type=div(math.lgamma(total-f+1)-(s_lgamma-math.lgamma(f+1)),total-f) if total-f>0 else 0.0
        per_id.append([v,f,r(div(f,total)),r(h_occ),r(h_occ-hb),
                       r(div(h_occ,hb)),r(h_type),r(h_type-hb),
                       r(div(h_type,hb))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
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


class TestKinematicsIdentBrillouin(unittest.TestCase):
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
        self.assertEqual(self.indices, [3.314661965358, 4.782046379646, 1.43953940093, 3.626804535394, 0.913934548446, 3.710525481442, 5.353156711168, 0.395863516083, 1.119428020178, 0.312142570036, 0.141791044776, 3.852316526218, 0.53765456086, 1.162204944721, 27.513092034261, 40.875280085633, 27.513092034261, 0.673098556796, 1.0, 1.485666534126, 0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 3.31165022245, -0.003011742908, 0.999091387617, 3.290568095113, -0.024093870245, 0.992731122963], ['L1', 4, 0.019900497512, 3.31165022245, -0.003011742908, 0.999091387617, 3.290568095113, -0.024093870245, 0.992731122963], ['L2', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['PHIS', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['Rp', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['S', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['ValueError', 5, 0.024875621891, 3.312765940207, -0.001896025151, 0.999427988383, 3.288613004699, -0.026048960659, 0.992141291953], ['a', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['array', 9, 0.044776119403, 3.315704873532, 0.001042908173, 1.000314634851, 3.289066781732, -0.025595183626, 0.992278191896], ['b', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['base', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['c', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['cos', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['d', 4, 0.019900497512, 3.31165022245, -0.003011742908, 0.999091387617, 3.290568095113, -0.024093870245, 0.992731122963], ['dt', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['du', 5, 0.024875621891, 3.312765940207, -0.001896025151, 0.999427988383, 3.288613004699, -0.026048960659, 0.992141291953], ['dz', 5, 0.024875621891, 3.312765940207, -0.001896025151, 0.999427988383, 3.288613004699, -0.026048960659, 0.992141291953], ['e', 4, 0.019900497512, 3.31165022245, -0.003011742908, 0.999091387617, 3.290568095113, -0.024093870245, 0.992731122963], ['elbows', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['h2', 5, 0.024875621891, 3.312765940207, -0.001896025151, 0.999427988383, 3.288613004699, -0.026048960659, 0.992141291953], ['i', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['max', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['np', 26, 0.129353233831, 3.321009233335, 0.006347267977, 1.001914906571, 3.378930387682, 0.064268422323, 1.019389133189], ['p', 15, 0.074626865672, 3.31825900165, 0.003597036292, 1.001085189479, 3.307162234029, -0.00749973133, 0.997737406889], ['perp', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['phi', 8, 0.039800995025, 3.315115958353, 0.000453992995, 1.000136965096, 3.287908226446, -0.026753738912, 0.991928667481], ['qs', 6, 0.029850746269, 3.313677547991, -0.000984417367, 0.999703011234, 3.287598942211, -0.027063023148, 0.991835359554], ['r2', 5, 0.024875621891, 3.312765940207, -0.001896025151, 0.999427988383, 3.288613004699, -0.026048960659, 0.992141291953], ['sin', 3, 0.014925373134, 3.310211812088, -0.00445015327, 0.998657433754, 3.293655997005, -0.021005968354, 0.993662711742], ['u', 7, 0.034825870647, 3.31444830139, -0.000213663968, 0.999935539741, 3.287395383101, -0.027266582258, 0.991773947829]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.019720654885, -0.021005968354, -0.027266582258, 0.064268422323], [0.994050477819, 0.993662711742, 0.991773947829, 1.019389133189]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], ['p'], [], ['np']])
        self.assertEqual(self.band_counts, [28, 1, 0, 1])
        self.assertEqual(self.top_elig, [['np', 26, 0.064268422323, 1.019389133189], ['p', 15, -0.00749973133, 0.997737406889], ['L2', 3, -0.021005968354, 0.993662711742], ['PHIS', 3, -0.021005968354, 0.993662711742], ['Rp', 3, -0.021005968354, 0.993662711742], ['S', 3, -0.021005968354, 0.993662711742], ['a', 3, -0.021005968354, 0.993662711742], ['b', 3, -0.021005968354, 0.993662711742], ['base', 3, -0.021005968354, 0.993662711742], ['c', 3, -0.021005968354, 0.993662711742]])
        self.assertEqual(self.bot_elig, [['u', 7, -0.027266582258, 0.991773947829], ['qs', 6, -0.027063023148, 0.991835359554], ['phi', 8, -0.026753738912, 0.991928667481], ['ValueError', 5, -0.026048960659, 0.992141291953], ['du', 5, -0.026048960659, 0.992141291953], ['dz', 5, -0.026048960659, 0.992141291953], ['h2', 5, -0.026048960659, 0.992141291953], ['r2', 5, -0.026048960659, 0.992141291953], ['array', 9, -0.025595183626, 0.992278191896], ['A', 4, -0.024093870245, 0.992731122963]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-brillouin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

