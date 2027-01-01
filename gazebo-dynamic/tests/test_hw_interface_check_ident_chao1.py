"""Identifier-chao1 parity for hw_interface_check.py (Issue #5629, static, no sim).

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

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "hw_interface_check.py"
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


class TestHwInterfaceCheckIdentChao1(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,
         cls.singletons,cls.exactly_two,cls.eligible_ids,cls.elig_counts,
         cls.agg,cls.bands,cls.band_counts,cls.top_elig,cls.bot_elig,
         cls.ttr,cls.mean,cls.median,cls.pop_std,cls.lists,cls.counts,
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
        self.assertEqual(self.indices, [[16, 14, 9, 9, 68.142857142857, 67.0, 9.142857142857, 8.0, 0.865828092243, 0.880597014925, 0.134171907757, 0.119402985075, 1.017057569296, 1.142857142857, 0.92, 0.08, 74.92, 76.969648241206, 67.358731822249, 10.94687161743, 4.171930009001, 0.295], [1.142857142857, -6.777142857143, -8.826791098349, 0.784125320608, 9.142857142857, -7.92, -9.969648241206, -0.358731822249, 8.0, -2.049648241206, 7.561268177751, 15.92, 9.610916418957, 17.969648241206, 8.358731822249, 1.017057569296, 0.909541606285, 0.885321145412, 1.011641034494, 1.154963680387, 0.894287239722, 0.87047299203, 0.994674308549, 1.135593220339, 0.973370694968, 1.11225371935, 1.269830508475, 1.142682561844, 1.304570309173, 1.141673420716], [1.142857142857, 36.01166180758, 6.000971738609, 0.08806457478, 9.142857142857, 3.232046828114, 61.828813327619, 88.550142428469], [[[69.321428571429, 67.035714285714, 67.533333333333, 68.846153846154], [1.178571428571, -1.107142857143, -0.609523809524, 0.703296703297]], [[68.066666666667, 66.0, 66.5, 67.571428571429], [1.066666666667, -1.0, -0.5, 0.571428571429]]], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['__file__', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['append', 9, 0.045, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['args', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['argv', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['check', 5, 0.025, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['cols', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['contract', 6, 0.03, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['errors', 15, 0.075, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['freeze', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['get', 16, 0.08, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['good', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['i', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['isinstance', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['items', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['json', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['key', 8, 0.04, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['limits', 7, 0.035, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['missing', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['parent', 6, 0.03, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['path', 8, 0.04, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['print', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['resolve', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['suction', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['sys', 3, 0.015, 67.533333333333, -0.609523809524, 0.99105520615, 66.5, -0.5, 0.992537313433, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['v', 7, 0.035, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['walk', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['want', 6, 0.03, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866], ['x', 4, 0.02, 68.142857142857, 0.0, 1.0, 67.0, 0.0, 1.0, 67.142857142857, -1.0, 0.985324947589, 66.0, -1.0, 0.985074626866]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-1.0, -1.0, -1.0, -1.0], [0.985074626866, 0.985074626866, 0.985074626866, 0.985074626866], [-0.155172413793, 0.0, -0.5, 0.0]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], []])
        self.assertEqual(self.band_counts, [0, 29, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -1.0, 0.985074626866, 0.0], ['errors', 15, -1.0, 0.985074626866, 0.0], ['append', 9, -1.0, 0.985074626866, 0.0], ['key', 8, -1.0, 0.985074626866, 0.0], ['path', 8, -1.0, 0.985074626866, 0.0], ['limits', 7, -1.0, 0.985074626866, 0.0], ['v', 7, -1.0, 0.985074626866, 0.0], ['contract', 6, -1.0, 0.985074626866, 0.0], ['parent', 6, -1.0, 0.985074626866, 0.0], ['want', 6, -1.0, 0.985074626866, 0.0]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -1.0, 0.985074626866, -0.5], ['cols', 3, -1.0, 0.985074626866, -0.5], ['freeze', 3, -1.0, 0.985074626866, -0.5], ['isinstance', 3, -1.0, 0.985074626866, -0.5], ['items', 3, -1.0, 0.985074626866, -0.5], ['json', 3, -1.0, 0.985074626866, -0.5], ['missing', 3, -1.0, 0.985074626866, -0.5], ['resolve', 3, -1.0, 0.985074626866, -0.5], ['sys', 3, -1.0, 0.985074626866, -0.5], ['Path', 4, -1.0, 0.985074626866, 0.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao1" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

