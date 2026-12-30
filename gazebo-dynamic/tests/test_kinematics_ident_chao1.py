"""Identifier-chao1 parity for kinematics.py (Issue #5630, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V1..V4 counts at f_i==1..4,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [core,pairs,variance,sensitivity,shares]: core
[V1,V2,V3,V4,S_c,S_bc,S_c-V,S_bc-V,V/S_c,V/S_bc,(S_c-V)/S_c,
(S_bc-V)/S_bc,S_c/S_bc,S_c-S_bc,1-V1/N,V1/N,S_j1,S_j2,S_boot,
Margalef,Menhinick,TTR] with S_c=V+V1^2/(2V2) if V2>0 else
V+V1(V1-1)/2, S_bc=V+V1(V1-1)/(2(V2+1)), S_j1=V+V1(N-1)/N,
S_j2=V+V1(2N-3)/N-V2(N-2)^2/(N(N-1)) (0.0 if N<2),
S_boot=V+sum(1-p_i)^N, Margalef (V-1)/ln N, Menhinick V/sqrt N;
pairs pairwise diffs then ratios among (S_c,S_bc,S_j1,S_j2,S_boot,V);
variance [r=V1/V2,var_c,sqrt(var_c),sqrt(var_c)/S_c,T=S_c-V,K,
V+T/K,V+T*K] var_c=V2(0.5r^2+r^3+0.25r^4) if V2>0 else 0.0,
K=exp(1.96 sqrt(ln(1+var_c/T^2))) if T>0,var_c>0 else 1.0;
sensitivity [[S_c values,S_c deltas],[S_bc values,S_bc deltas]] at
(V1+1,V2),(V1-1,V2),(V1,V2+1),(V1,V2-1) (0.0 invalid);
shares [V1/V,V2/V,(V-V1)/V,V1/N,2V2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_c,delta,ratio,loo S_bc,
delta,ratio,lot S_c,delta,ratio,lot S_bc,delta,ratio] loo=
leave-one-occurrence-out (f_i-1,N-1,V), lot=leave-one-type-out
(excluded,N-f_i,V-1); aggregate count + mean/median/min/max of rounded
lot S_bc delta, lot S_bc ratio, loo S_bc delta; lot S_bc delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf); top/bottom-10 eligible
by f_i incl lot S_bc delta/ratio, loo S_bc delta.
Zero identifier-chao1 anchors in repo Markdown (code search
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
    V1,V2,V3,V4=vk(1),vk(2),vk(3),vk(4)
    mu=div(total,n)
    def sc_of(V,a,b):
        return V + (a*a/(2*b) if b>0 else a*(a-1)/2)
    def sbc_of(V,a,b):
        return V + a*(a-1)/(2*(b+1))
    Sc=sc_of(n,V1,V2); Sbc=sbc_of(n,V1,V2)
    Sj1=n + div(V1*(total-1),total)
    Sj2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    Sboot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    core=[V1,V2,V3,V4,r(Sc),r(Sbc),r(Sc-n),r(Sbc-n),r(div(n,Sc)),r(div(n,Sbc)),
          r(div(Sc-n,Sc)),r(div(Sbc-n,Sbc)),r(div(Sc,Sbc)),r(Sc-Sbc),
          r(1-div(V1,total)),r(div(V1,total)),r(Sj1),r(Sj2),r(Sboot),
          r(marg),r(menh),r(div(n,total))]
    vals=[Sc,Sbc,Sj1,Sj2,Sboot,float(n)]
    pairs=[r(vals[i]-vals[j]) for i in range(6) for j in range(i+1,6)]+[r(div(vals[i],vals[j])) for i in range(6) for j in range(i+1,6)]
    ratio_r=div(V1,V2)
    var_c=V2*(0.5*ratio_r**2+ratio_r**3+0.25*ratio_r**4) if V2>0 else 0.0
    sd=math.sqrt(var_c); T=Sc-n
    K=math.exp(1.96*math.sqrt(math.log(1+var_c/(T*T)))) if T>0 and var_c>0 else 1.0
    variance=[r(ratio_r),r(var_c),r(sd),r(div(sd,Sc)),r(T),r(K),r(n+div(T,K)),r(n+T*K)]
    perts=[(V1+1,V2),(V1-1,V2),(V1,V2+1),(V1,V2-1)]
    def sens(fn,base):
        out_v=[];out_d=[]
        for a,b in perts:
            if a<0 or b<0:
                out_v.append(0.0);out_d.append(0.0)
            else:
                v=fn(n,a,b);out_v.append(r(v));out_d.append(r(v-base))
        return [out_v,out_d]
    sensitivity=[sens(sc_of,Sc),sens(sbc_of,Sbc)]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,pairs,variance,sensitivity,shares]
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
        loo=dict(freq);loo[v]=f-1
        loo_sc=sc_of(n,vk(1,loo),vk(2,loo));loo_sbc=sbc_of(n,vk(1,loo),vk(2,loo))
        lot={k2:f2 for k2,f2 in freq.items() if k2!=v}
        lot_sc=sc_of(n-1,vk(1,lot),vk(2,lot));lot_sbc=sbc_of(n-1,vk(1,lot),vk(2,lot))
        per_id.append([v,f,r(div(f,total)),
            r(loo_sc),r(loo_sc-Sc),r(div(loo_sc,Sc)),
            r(loo_sbc),r(loo_sbc-Sbc),r(div(loo_sbc,Sbc)),
            r(lot_sc),r(lot_sc-Sc),r(div(lot_sc,Sc)),
            r(lot_sbc),r(lot_sbc-Sbc),r(div(lot_sbc,Sbc))])
    agg=[len(per_id),agg4([p[13] for p in per_id]),agg4([p[14] for p in per_id]),agg4([p[7] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[13]<-1),
           sorted(p[0] for p in per_id if -1<=p[13]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[13]<0),
           sorted(p[0] for p in per_id if 0<=p[13]<0.1),
           sorted(p[0] for p in per_id if p[13]>=0.1)]
    top_elig=[[p[0],p[1],p[13],p[14],p[7]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[13],p[14],p[7]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestKinematicsIdentChao1(unittest.TestCase):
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
        self.assertEqual(self.indices, [[12, 16, 15, 4, 62.5, 61.882352941176, 4.5, 3.882352941176, 0.928, 0.937262357414, 0.072, 0.062737642586, 1.009980988593, 0.617647058824, 0.940298507463, 0.059701492537, 69.940298507463, 66.059303482587, 65.382883441714, 10.748014867744, 4.09100457198, 0.28855721393], [0.617647058824, -7.440298507463, -3.559303482587, -2.882883441714, 4.5, -8.057945566286, -4.176950541411, -3.500530500537, 3.882352941176, 3.880995024876, 4.557415065749, 11.940298507463, 0.676420040873, 8.059303482587, 7.382883441714, 1.009980988593, 0.893619291507, 0.946119572945, 0.955907673538, 1.077586206897, 0.884788230273, 0.936769685401, 0.946461056529, 1.066937119675, 1.058750165689, 1.069703488526, 1.205867215646, 1.010345521722, 1.13895350832, 1.127291093823], [0.75, 12.515625, 3.537742924521, 0.056603886792, 4.5, 3.894867726926, 59.155366578662, 75.526904771167], [[[63.28125, 61.78125, 62.235294117647, 62.8], [0.78125, -0.71875, -0.264705882353, 0.3]], [[62.588235294118, 61.235294117647, 61.666666666667, 62.125], [0.705882352941, -0.647058823529, -0.21568627451, 0.242647058824]]], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['L1', 4, 0.019900497512, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['L2', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['PHIS', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['Rp', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['S', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['ValueError', 5, 0.024875621891, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['a', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['array', 9, 0.044776119403, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['b', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['base', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['c', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['cos', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['d', 4, 0.019900497512, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['dt', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['du', 5, 0.024875621891, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['dz', 5, 0.024875621891, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['e', 4, 0.019900497512, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['elbows', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['h2', 5, 0.024875621891, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['i', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['max', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['np', 26, 0.129353233831, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['p', 15, 0.074626865672, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['perp', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['phi', 8, 0.039800995025, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['qs', 6, 0.029850746269, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['r2', 5, 0.024875621891, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['sin', 3, 0.014925373134, 62.235294117647, -0.264705882353, 0.995764705882, 61.666666666667, -0.21568627451, 0.996514575412, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183], ['u', 7, 0.034825870647, 62.5, 0.0, 1.0, 61.882352941176, 0.0, 1.0, 61.5, -1.0, 0.984, 60.882352941176, -1.0, 0.983840304183]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-1.0, -1.0, -1.0, -1.0], [0.983840304183, 0.983840304183, 0.983840304183, 0.983840304183], [-0.107843137255, -0.107843137255, -0.21568627451, 0.0]])
        self.assertEqual(self.bands, [[], ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'], [], [], []])
        self.assertEqual(self.band_counts, [0, 30, 0, 0, 0])
        self.assertEqual(self.top_elig, [['np', 26, -1.0, 0.983840304183, 0.0], ['p', 15, -1.0, 0.983840304183, 0.0], ['array', 9, -1.0, 0.983840304183, 0.0], ['phi', 8, -1.0, 0.983840304183, 0.0], ['u', 7, -1.0, 0.983840304183, 0.0], ['qs', 6, -1.0, 0.983840304183, 0.0], ['ValueError', 5, -1.0, 0.983840304183, 0.0], ['du', 5, -1.0, 0.983840304183, 0.0], ['dz', 5, -1.0, 0.983840304183, 0.0], ['h2', 5, -1.0, 0.983840304183, 0.0]])
        self.assertEqual(self.bot_elig, [['L2', 3, -1.0, 0.983840304183, -0.21568627451], ['PHIS', 3, -1.0, 0.983840304183, -0.21568627451], ['Rp', 3, -1.0, 0.983840304183, -0.21568627451], ['S', 3, -1.0, 0.983840304183, -0.21568627451], ['a', 3, -1.0, 0.983840304183, -0.21568627451], ['b', 3, -1.0, 0.983840304183, -0.21568627451], ['base', 3, -1.0, 0.983840304183, -0.21568627451], ['c', 3, -1.0, 0.983840304183, -0.21568627451], ['cos', 3, -1.0, 0.983840304183, -0.21568627451], ['dt', 3, -1.0, 0.983840304183, -0.21568627451]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao1" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

