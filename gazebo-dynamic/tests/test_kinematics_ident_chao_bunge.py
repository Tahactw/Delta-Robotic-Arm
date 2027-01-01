"""Identifier-chao-bunge parity for kinematics.py (Issue #5750, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Indices [rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]:
rows for cutoff r=3,5,10,15,inf: [r,D_r=sum_{k<=r}V_k,A_r=sum kV_k,
B_r=sum k(k-1)V_k,unseen_r=A_r^2/B_r (0 if B_r<=0),S_cb(r)=V+unseen_r,
completeness V/S_cb,unseen share,unseen/observed,log S_cb,log unseen
(0 if unseen<=0),D_r/V,A_r/N,B_r/N]; primary S_cb(10).
pairs: diffs then ratios S_cb(r) vs S_cb(10) for r=3,5,15,inf.
succ: successive diff,ratio 3->5->10->15->inf.
gamma at r=10: [truncated mean m=A_10/D_10,second moment
sum k^2 V_k/D_10,variance, variance/mean,shape m^2/var,scale var/m
(0 if var<=0),CV sqrt(var)/m].
sens: S_cb(10) at (V_1+1),(max(V_1-1,0)),(V_2+1),(max(V_2-1,0))
adjusting V_k, V and N unchanged: [S,delta,ratio] each.
comparators [lambda_z=2V_2/V_1 (0 if V_1=0),q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0),Chao1,Chao1_bc,jackknife-1,jackknife-2
(0 if N<2),bootstrap,Good-Turing 1-V_1/N,GT richness V/(1-V_1/N)
(V if denom<=0),Margalef (V-1)/ln N,Menhinick V/sqrt N,TTR];
pairs_vs diffs then ratios S_cb(10) vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token shares].
Eligible f_i>=3: per-id [id,f_i,p_i,loo S_cb(10),delta,ratio,
lot S_cb(10),delta,ratio] loo=f_i-1 (N-1,V unchanged), lot=exclude
type (N-f_i,V-1), V_k rebuilt, same fallback; aggregate count +
mean/median/min/max of rounded lot delta, lot ratio, loo delta;
lot delta bands (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-bunge anchors in repo Markdown (code search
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
    def vk_of(fr):
        c=collections.Counter(fr.values())
        return c
    def cb(fr, V):
        # returns S_cb(10) raw
        c=vk_of(fr)
        A=sum(k*c.get(k,0) for k in range(1,11))
        B=sum(k*(k-1)*c.get(k,0) for k in range(1,11))
        unseen=A*A/B if B>0 else 0.0
        return V+unseen
    c0=vk_of(freq); V1,V2=c0.get(1,0),c0.get(2,0)
    mu=div(total,n)
    cutoffs=[3,5,10,15,None]
    rows=[]; S={}
    for rr in cutoffs:
        ks=range(1,rr+1) if rr is not None else sorted(c0)
        D=sum(c0.get(k,0) for k in ks)
        A=sum(k*c0.get(k,0) for k in ks)
        B=sum(k*(k-1)*c0.get(k,0) for k in ks)
        unseen=A*A/B if B>0 else 0.0
        s=n+unseen; S[rr]=s
        rows.append([rr if rr is not None else "inf",D,A,B,r(unseen),r(s),r(div(n,s)),r(div(unseen,s)),r(div(unseen,n)),
            r(math.log(s)) if s>0 else 0.0, r(math.log(unseen)) if unseen>0 else 0.0,
            r(div(D,n)),r(div(A,total)),r(div(B,total))])
    primary=S[10]
    pairs=[r(S[rr]-primary) for rr in [3,5,15,None]]+[r(div(S[rr],primary)) for rr in [3,5,15,None]]
    succ=[]
    order=[3,5,10,15,None]
    for a,b in zip(order,order[1:]):
        succ += [r(S[b]-S[a]),r(div(S[b],S[a]))]
    # gamma diagnostics r=10
    D10=sum(c0.get(k,0) for k in range(1,11))
    A10=sum(k*c0.get(k,0) for k in range(1,11))
    m=div(A10,D10)
    second=div(sum(k*k*c0.get(k,0) for k in range(1,11)),D10)
    var=second-m*m
    gamma=[r(m),r(second),r(var),r(div(var,m)),
        r(div(m*m,var)) if var>0 else 0.0,
        r(div(var,m)) if var>0 else 0.0,
        r(div(math.sqrt(var),m)) if var>0 and m>0 else 0.0]
    # sensitivity V1/V2 perturbations, V,N unchanged: adjust freq counter manually via cb on synthetic freq dict
    sens=[]
    for dv1,dv2 in [(1,0),(-1,0),(0,1),(0,-1)]:
        # build synthetic frequency multiset: adjust counts V1,V2 then cb needs fr values; construct list
        vals=[]
        for k,cnt in c0.items():
            cc=cnt
            if k==1: cc=max(cnt+dv1,0) if dv1<0 else cnt+dv1
            if k==2: cc=max(cnt+dv2,0) if dv2<0 else cnt+dv2
            vals += [k]*cc
        # cb from vals: A,B truncated
        A=sum(k for k in vals if k<=10); B=sum(k*(k-1) for k in vals if k<=10)
        unseen=A*A/B if B>0 else 0.0; sp=n+unseen
        sens += [r(sp),r(sp-primary),r(div(sp,primary))]
    lam=2*V2/V1 if V1>0 else 0.0
    qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    jack1=n + div(V1*(total-1),total) if total>0 else 0.0
    jack2=(n + V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1))) if total>=2 else 0.0
    boot=n + sum((1-div(f,total))**total for f in freq.values()) if total>0 else 0.0
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[lam,qz,Sz,Sc,Sbc,jack1,jack2,boot,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[rows,pairs,succ,gamma,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=c0.get(k,0);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        loo_fr=dict(freq); loo_fr[v]=f-1; loo=cb(loo_fr,n)
        lot_fr={k:x for k,x in freq.items() if k!=v}; lot=cb(lot_fr,n-1)
        per_id.append([v,f,r(div(f,total)),r(loo),r(loo-primary),r(div(loo,primary)),r(lot),r(lot-primary),r(div(lot,primary))])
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


class TestKinematicsIdentChaoBunge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,cls.exactly_two,
         cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,cls.band_counts,
         cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,cls.median,cls.pop_std,
         cls.lists,cls.counts,cls.top_shares)=_profile(cls.seq,cls.freq)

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
        self.assertEqual(self.indices, [[[3, 43, 89, 122, 64.926229508197, 122.926229508197, 0.471827698873, 0.528172301127, 1.119417750141, 4.811584415348, 4.173251694731, 0.741379310345, 0.442786069652, 0.606965174129], [5, 52, 130, 270, 62.592592592593, 120.592592592593, 0.480958230958, 0.519041769042, 1.079182630907, 4.792417861118, 4.136646941913, 0.896551724138, 0.646766169154, 1.34328358209], [10, 56, 160, 470, 54.468085106383, 112.468085106383, 0.515701853954, 0.484298146046, 0.939104915627, 4.722669493454, 3.997614935764, 0.965517241379, 0.796019900498, 2.338308457711], [15, 57, 175, 680, 45.036764705882, 103.036764705882, 0.562905873118, 0.437094126882, 0.776495943205, 4.635085863434, 3.807479149677, 0.98275862069, 0.870646766169, 3.383084577114], ['inf', 58, 201, 1330, 30.376691729323, 88.376691729323, 0.656281637897, 0.343718362103, 0.523736064299, 4.481608266657, 3.413675594902, 1.0, 1.0, 6.616915422886]], [10.458144401814, 8.12450748621, -9.431320400501, -24.09139337706, 1.092987663051, 1.072238337467, 0.916142251452, 0.785793513295], [-2.333636915604, 0.981015956278, -8.12450748621, 0.932628469863, -9.431320400501, 0.916142251452, -14.660072976559, 0.857719979675], [2.857142857143, 11.25, 3.086734693878, 1.080357142857, 2.644628099174, 1.080357142857, 0.614918693812], [113.151063829787, 0.682978723404, 1.006072644722, 111.789361702128, -0.678723404255, 0.993965191071, 113.601694915254, 1.133609808871, 1.010079391036, 111.34188034188, -1.126204764503, 0.989986450259], [2.666666666667, 0.930516548777, 62.33097098189, 62.5, 61.882352941176, 69.940298507463, 66.059303482587, 65.382883441714, 0.940298507463, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [109.801418439716, 111.537568557606, 50.137114124493, 49.968085106383, 50.585732165207, 42.52778659892, 46.408781623796, 47.085201664669, 111.52778659892, 50.785545423843, 101.720070238639, 108.377080534403, 112.179527892453, 42.175531914894, 120.866292226805, 1.804369213806, 1.799489361702, 1.817450044495, 1.608058408478, 1.702532106413, 1.720145689302, 119.608915906788, 1.823337457978, 10.464079784995, 27.491556933644, 389.760088041086], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 112.484913793103, 0.01682868672, 1.000149630775, 110.135371179039, -2.332713927344, 0.979258881085], ['L1', 4, 0.019900497512, 112.484913793103, 0.01682868672, 1.000149630775, 110.135371179039, -2.332713927344, 0.979258881085], ['L2', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['PHIS', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['Rp', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['S', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['ValueError', 5, 0.024875621891, 112.720779220779, 0.252694114396, 1.002246807298, 110.388888888889, -2.079196217494, 0.981513011309], ['a', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['array', 9, 0.044776119403, 113.685022026432, 1.216936920049, 1.010820286652, 114.288944723618, 1.820859617235, 1.016190011731], ['b', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['base', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['c', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['cos', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['d', 4, 0.019900497512, 112.484913793103, 0.01682868672, 1.000149630775, 110.135371179039, -2.332713927344, 0.979258881085], ['dt', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['du', 5, 0.024875621891, 112.720779220779, 0.252694114396, 1.002246807298, 110.388888888889, -2.079196217494, 0.981513011309], ['dz', 5, 0.024875621891, 112.720779220779, 0.252694114396, 1.002246807298, 110.388888888889, -2.079196217494, 0.981513011309], ['e', 4, 0.019900497512, 112.484913793103, 0.01682868672, 1.000149630775, 110.135371179039, -2.332713927344, 0.979258881085], ['elbows', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['h2', 5, 0.024875621891, 112.720779220779, 0.252694114396, 1.002246807298, 110.388888888889, -2.079196217494, 0.981513011309], ['i', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['max', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['np', 26, 0.129353233831, 112.468085106383, 0.0, 1.0, 111.468085106383, -1.0, 0.991108588725], ['p', 15, 0.074626865672, 112.468085106383, 0.0, 1.0, 111.468085106383, -1.0, 0.991108588725], ['perp', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['phi', 8, 0.039800995025, 113.440789473684, 0.972704367301, 1.008648714579, 112.806763285024, 0.338678178641, 1.003011326976], ['qs', 6, 0.029850746269, 112.958695652174, 0.490610545791, 1.004362220139, 110.9, -1.568085106383, 0.986057510405], ['r2', 5, 0.024875621891, 112.720779220779, 0.252694114396, 1.002246807298, 110.388888888889, -2.079196217494, 0.981513011309], ['sin', 3, 0.014925373134, 112.251072961373, -0.21701214501, 0.998070455767, 110.122844827586, -2.345240278797, 0.979147504142], ['u', 7, 0.034825870647, 113.198689956332, 0.730604849949, 1.0064961082, 111.693925233645, -0.774159872738, 0.993116626179]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-1.902938272068, -2.33897710307, -2.345240278797, 1.820859617235], [0.983080193192, 0.979203192614, 0.979147504142, 1.016190011731], [0.049548660893, -0.108506072505, -0.21701214501, 1.216936920049]])
        self.assertEqual(self.bands, [['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'perp', 'qs', 'r2', 'sin'], ['np', 'p', 'u'], [], [], ['array', 'phi']])
        self.assertEqual(self.band_counts, [25, 3, 0, 0, 2])
        self.assertEqual(self.top_elig, [['np', 26, -1.0, 0.991108588725, 0.0], ['p', 15, -1.0, 0.991108588725, 0.0], ['array', 9, 1.820859617235, 1.016190011731, 1.216936920049], ['phi', 8, 0.338678178641, 1.003011326976, 0.972704367301], ['u', 7, -0.774159872738, 0.993116626179, 0.730604849949], ['qs', 6, -1.568085106383, 0.986057510405, 0.490610545791], ['ValueError', 5, -2.079196217494, 0.981513011309, 0.252694114396], ['du', 5, -2.079196217494, 0.981513011309, 0.252694114396], ['dz', 5, -2.079196217494, 0.981513011309, 0.252694114396], ['h2', 5, -2.079196217494, 0.981513011309, 0.252694114396]])
        self.assertEqual(self.bot_elig, [['L2', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['PHIS', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['Rp', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['S', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['a', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['b', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['base', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['c', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['cos', 3, -2.345240278797, 0.979147504142, -0.21701214501], ['dt', 3, -2.345240278797, 0.979147504142, -0.21701214501]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-bunge" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

