"""Identifier-chao2 parity for kinematics.py (Issue #5780, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Incidence: m in 5,10,15,20,25 contiguous blocks
[floor(j*N/m),floor((j+1)*N/m)); y_i(m) blocks containing i,
Q_k(m) counts at y_i==k, Y(m)=sum y_i.
Indices [rows,pairs,succ,uncertainty,sens,comparators,pairs_vs,shares]:
rows per m: [m,Q_1,Q_2,Y,Y/V,Y/(mV),Q_1/V,Q_2/V,A=(m-1)/m,
Chao2 classic S_c2(m)=V+A Q_1^2/(2Q_2) if Q_2>0 else
V+A Q_1(Q_1-1)/2, bias-corrected V+A Q_1(Q_1-1)/(2(Q_2+1)),
unseen=S_c2-V,completeness V/S_c2,unseen share,unseen/V,
log S_c2,log unseen (0 if unseen<=0)]; primary S_c2(10).
pairs diffs then ratios vs S_c2(10) m=5,15,20,25;
succ successive diff,ratio 5->10->15->20->25.
uncertainty m=10: [r=Q_1/Q_2,var=Q_2(0.5(Ar)^2+A^2 r^3+0.25A^2 r^4)
(0 if Q_2=0),sd,CV=sd/S_c2,C=exp(1.96 sqrt(log(1+var/unseen^2)))
(1 if unseen<=0 or var<=0),lower=V+unseen/C,upper=V+unseen*C,
width,width/S_c2].
sens: S_c2(10) at (Q_1+1),(max(Q_1-1,0)),(Q_2+1),(max(Q_2-1,0))
V,m unchanged [S,delta,ratio] each, same fallback.
comparators [inc jack1 V+Q_1*9/10, inc jack2 V+Q_1*17/10-Q_2*64/90,
inc bootstrap V+sum(1-y_i(10)/10)^10, Chao1, Chao1_bc,
lambda_z=2V_2/V_1 (0 if V_1=0),q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10
A10=sum_{k<=10}kV_k B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Good-Turing 1-V_1/N, GT richness V/(1-V_1/N) (V if denom<=0),
Margalef (V-1)/ln N, Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios S_c2(10) vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N,Q_1(10)/V,Q_2(10)/V].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token]; incidence spectrum m=10 k=1..10:
[k,Q_k,type share,incidence share kQ_k/Y,cumulative type,incidence].
Eligible f_i>=3: per-id [id,f_i,p_i,y_i(10),loo S_c2(10),delta,ratio,
lot S_c2(10),delta,ratio] loo=remove LAST occurrence, blocks rebuilt
m=10; lot=exclude type entirely, blocks rebuilt; same fallback.
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl y_i,lot delta/ratio,loo delta.
Zero identifier-chao2 anchors in repo Markdown (code search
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
    def incidence(s,m):
        # y per distinct id, Q counter, Y
        N=len(s); blocks=[set() for _ in range(m)]
        for j in range(m):
            lo=(j*N)//m; hi=((j+1)*N)//m
            blocks[j]=set(s[lo:hi])
        y={}
        for v in set(s):
            y[v]=sum(1 for b in blocks if v in b)
        Q=collections.Counter(y.values())
        return y,Q,sum(y.values())
    def chao2(V,m,Q1,Q2):
        A=(m-1)/m if m>0 else 0.0
        if Q2>0: return V+A*Q1*Q1/(2*Q2)
        return V+A*Q1*(Q1-1)/2
    def chao2_bc(V,m,Q1,Q2):
        A=(m-1)/m if m>0 else 0.0
        return V+A*Q1*(Q1-1)/(2*(Q2+1))
    def s_of_seq(s):
        if not s: return 0.0
        y,Q,Y=incidence(s,10)
        return chao2(len(set(s)),10,Q.get(1,0),Q.get(2,0))
    c0=collections.Counter(freq.values()); V1,V2=c0.get(1,0),c0.get(2,0)
    mu=div(total,n)
    rows=[]; S={}
    inc={}
    for m in [5,10,15,20,25]:
        y,Q,Y=incidence(seq,m); inc[m]=(y,Q,Y)
        Q1,Q2=Q.get(1,0),Q.get(2,0); A=(m-1)/m
        s=chao2(n,m,Q1,Q2); S[m]=s; unseen=s-n
        rows.append([m,Q1,Q2,Y,r(div(Y,n)),r(div(Y,m*n)),r(div(Q1,n)),r(div(Q2,n)),r(A),r(s),r(chao2_bc(n,m,Q1,Q2)),r(unseen),r(div(n,s)),r(div(unseen,s)),r(div(unseen,n)),r(math.log(s)) if s>0 else 0.0,r(math.log(unseen)) if unseen>0 else 0.0])
    primary=S[10]
    pairs=[r(S[m]-primary) for m in [5,15,20,25]]+[r(div(S[m],primary)) for m in [5,15,20,25]]
    succ=[]
    for a,b in zip([5,10,15,20],[10,15,20,25]):
        succ+=[r(S[b]-S[a]),r(div(S[b],S[a]))]
    y10,Q10,Y10=inc[10]; Q1,Q2=Q10.get(1,0),Q10.get(2,0); A=0.9
    unseen=primary-n
    rr=div(Q1,Q2)
    var=Q2*(0.5*(A*rr)**2 + A*A*rr**3 + 0.25*A*A*rr**4) if Q2>0 else 0.0
    sd=math.sqrt(var)
    C=math.exp(1.96*math.sqrt(math.log(1+var/(unseen*unseen)))) if unseen>0 and var>0 else 1.0
    lower=n+unseen/C if C>0 else float(n); upper=n+unseen*C
    uncertainty=[r(rr),r(var),r(sd),r(div(sd,primary)),r(C),r(lower),r(upper),r(upper-lower),r(div(upper-lower,primary))]
    sens=[]
    for dq1,dq2 in [(1,0),(-1,0),(0,1),(0,-1)]:
        sp=chao2(n,10,max(Q1+dq1,0) if dq1<0 else Q1+dq1,max(Q2+dq2,0) if dq2<0 else Q2+dq2)
        sens+=[r(sp),r(sp-primary),r(div(sp,primary))]
    jack1=n+Q1*9/10
    jack2=n+Q1*17/10-Q2*64/90
    boot=n+sum((1-div(y10.get(v,0),10))**10 for v in freq)
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=2*V2/V1 if V1>0 else 0.0
    qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*c0.get(k,0) for k in range(1,11)); B10=sum(k*(k-1)*c0.get(k,0) for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    gt=1-div(V1,total); gt_rich=n/gt if gt>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[jack1,jack2,boot,Sc,Sbc,lam,qz,Sz,Scb,gt,gt_rich,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total)),r(div(Q1,n)),r(div(Q2,n))]
    indices=[rows,pairs,succ,uncertainty,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=c0.get(k,0);cum_type+=v;cum_tok+=k*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total))])
    inc_spectrum=[];cum_type=0;cum_inc=0
    for k in range(1,11):
        v=Q10.get(k,0);cum_type+=v;cum_inc+=k*v
        inc_spectrum.append([k,v,r(div(v,n)),r(div(k*v,Y10)),r(div(cum_type,n)),r(div(cum_inc,Y10))])
    # note y can be 0? no, distinct in seq so y>=1; k>10 none at m=10
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        # loo: remove LAST occurrence
        idx=len(seq)-1-seq[::-1].index(v)
        loo_seq=seq[:idx]+seq[idx+1:]
        loo=s_of_seq(loo_seq)
        lot_seq=[x for x in seq if x!=v]
        lot=s_of_seq(lot_seq)
        per_id.append([v,f,r(div(f,total)),y10.get(v,0),r(loo),r(loo-primary),r(div(loo,primary)),r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[8] for p in per_id]),agg4([p[9] for p in per_id]),agg4([p[5] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[8]<-1),
           sorted(p[0] for p in per_id if -1<=p[8]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[8]<0),
           sorted(p[0] for p in per_id if 0<=p[8]<0.1),
           sorted(p[0] for p in per_id if p[8]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[8],p[9],p[5]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[8],p[9],p[5]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
    ttr=r(div(n,total))
    if n==0 or total==0:
        return (indices,spectrum,inc_spectrum,per_id,singletons,exactly_two,eligible_ids,
                [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
                [len(b) for b in bands],top_elig,bot_elig,ttr,0.0,0.0,0.0,
                [[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,inc_spectrum,per_id,singletons,exactly_two,eligible_ids,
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


class TestKinematicsIdentChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.inc_spectrum,cls.per_id,cls.singletons,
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
        N=len(self.seq); blocks=[set(self.seq[(j*N)//10:((j+1)*N)//10]) for j in range(10)]
        y={v:sum(1 for b in blocks if v in b) for v in self.freq}
        self.assertEqual(dict(sorted(collections.Counter(y.values()).items())), {1: 17, 2: 22, 3: 12, 4: 3, 5: 1, 6: 1, 8: 1, 9: 1})
        self.assertEqual(self.lists, [['A', 'L1', 'ValueError', 'array', 'd', 'du', 'dz', 'e', 'h2', 'np', 'p', 'phi', 'qs', 'r2', 'u'], [], ['L2', 'L2e', 'PHIS', 'Rb', 'Rp', 'S', 'ZB', '__name__', 'a', 'abs', 'all', 'append', 'arctan2', 'asarray', 'b', 'base', 'c', 'cands', 'cos', 'deg2rad', 'dt', 'elbows', 'enumerate', 'float', 'h', 'i', 'ik', 'isfinite', 'key', 'linalg', 'max', 'negb', 'norm', 'perp', 'print', 'q', 'rad2deg', 'round', 'shape', 'sin', 'sqrt', 't', 'v']])
        self.assertEqual(self.counts, [15, 0, 43])

    def test_indices(self):
        self.assertEqual(self.indices, [[[5, 28, 17, 110, 1.896551724138, 0.379310344828, 0.48275862069, 0.293103448276, 0.8, 76.447058823529, 74.8, 18.447058823529, 0.758694983072, 0.241305016928, 0.318052738337, 4.336598459739, 2.91490494442], [10, 17, 22, 137, 2.362068965517, 0.236206896552, 0.293103448276, 0.379310344828, 0.9, 63.911363636364, 63.321739130435, 5.911363636364, 0.907506845418, 0.092493154582, 0.101920062696, 4.157497180258, 1.776876538536], [15, 16, 21, 149, 2.568965517241, 0.171264367816, 0.275862068966, 0.362068965517, 0.933333333333, 63.688888888889, 63.090909090909, 5.688888888889, 0.910676901605, 0.089323098395, 0.098084291188, 4.154010118618, 1.738514954709], [20, 14, 19, 166, 2.862068965517, 0.143103448276, 0.241379310345, 0.327586206897, 0.95, 62.9, 62.3225, 4.9, 0.922098569157, 0.077901430843, 0.084482758621, 4.141546163706, 1.589235205117], [25, 14, 18, 169, 2.913793103448, 0.116551724138, 0.241379310345, 0.310344827586, 0.96, 63.226666666667, 62.597894736842, 5.226666666667, 0.917334458035, 0.082665541965, 0.090114942529, 4.146726153089, 1.653773726254]], [12.535695187166, -0.222474747475, -1.011363636364, -0.684696969697, 1.196141882663, 0.996519011099, 0.984175527186, 0.989286772637], [-12.535695187166, 0.836021223313, -0.222474747475, 0.996519011099, -0.788888888889, 0.987613398465, 0.326666666667, 1.005193428723], [0.772727272727, 15.130770332457, 3.889829087821, 0.060862871116, 3.240157714439, 59.824406142337, 77.15375048922, 17.329344346883, 0.271146527955], [64.627272727273, 0.715909090909, 1.011201593115, 63.236363636364, -0.675, 0.98943849792, 63.654347826087, -0.257015810277, 0.995978558496, 64.192857142857, 0.281493506494, 1.004404435932], [73.3, 71.255555555556, 66.6479571687, 62.5, 61.882352941176, 2.666666666667, 0.930516548777, 62.33097098189, 112.468085106383, 0.940298507463, 61.68253968254, 10.748014867744, 4.09100457198, 0.28855721393], [-9.388636363636, -7.344191919192, -2.736593532336, 1.411363636364, 2.029010695187, 61.244696969697, 62.980847087586, 1.580392654474, -48.556721470019, 62.971065128901, 2.228823953824, 53.163348768619, 59.820359064384, 63.622806422433, 0.871914920005, 0.896931658705, 0.958939573716, 1.022581818182, 1.032788195645, 23.966761363636, 68.683747452262, 1.025354853768, 0.568262219241, 67.969227994228, 1.036133790296, 5.946341200938, 15.622413153509, 221.485932601881], [0.206896551724, 0.275862068966, 0.793103448276, 0.059701492537, 0.1592039801, 0.293103448276, 0.379310344828]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 12, 0.206896551724, 0.059701492537, 0.206896551724, 0.059701492537], [2, 16, 0.275862068966, 0.1592039801, 0.48275862069, 0.218905472637], [3, 15, 0.258620689655, 0.223880597015, 0.741379310345, 0.442786069652], [4, 4, 0.068965517241, 0.07960199005, 0.810344827586, 0.522388059701], [5, 5, 0.086206896552, 0.124378109453, 0.896551724138, 0.646766169154], [6, 1, 0.01724137931, 0.029850746269, 0.913793103448, 0.676616915423], [7, 1, 0.01724137931, 0.034825870647, 0.931034482759, 0.71144278607], [8, 1, 0.01724137931, 0.039800995025, 0.948275862069, 0.751243781095], [9, 1, 0.01724137931, 0.044776119403, 0.965517241379, 0.796019900498], [10, 0, 0.0, 0.0, 0.965517241379, 0.796019900498], ['>10', 2, 0.034482758621, 0.203980099502, 1.0, 1.0]])
        self.assertEqual(self.inc_spectrum, [[1, 17, 0.293103448276, 0.124087591241, 0.293103448276, 0.124087591241], [2, 22, 0.379310344828, 0.321167883212, 0.672413793103, 0.445255474453], [3, 12, 0.206896551724, 0.262773722628, 0.879310344828, 0.70802919708], [4, 3, 0.051724137931, 0.087591240876, 0.931034482759, 0.795620437956], [5, 1, 0.01724137931, 0.036496350365, 0.948275862069, 0.832116788321], [6, 1, 0.01724137931, 0.043795620438, 0.965517241379, 0.875912408759], [7, 0, 0.0, 0.0, 0.965517241379, 0.875912408759], [8, 1, 0.01724137931, 0.058394160584, 0.98275862069, 0.934306569343], [9, 1, 0.01724137931, 0.065693430657, 1.0, 1.0], [10, 0, 0.0, 0.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['A', 4, 0.019900497512, 2, 63.911363636364, 0.0, 1.0, 62.236363636364, -1.675, 0.973791828171], ['L1', 4, 0.019900497512, 4, 63.654347826087, -0.257015810277, 0.995978558496, 63.627272727273, -0.284090909091, 0.995554923367], ['L2', 3, 0.014925373134, 2, 64.942857142857, 1.031493506493, 1.016139438244, 64.29, 0.378636363636, 1.005924398137], ['PHIS', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.911363636364, -1.0, 0.984353330251], ['Rp', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.911363636364, -1.0, 0.984353330251], ['S', 3, 0.014925373134, 3, 63.41875, -0.492613636364, 0.992292237118, 62.654347826087, -1.257015810277, 0.980331888748], ['ValueError', 5, 0.024875621891, 4, 63.654347826087, -0.257015810277, 0.995978558496, 63.942857142857, 0.031493506494, 1.000492768495], ['a', 3, 0.014925373134, 2, 64.627272727273, 0.715909090909, 1.011201593115, 63.942857142857, 0.031493506494, 1.000492768495], ['array', 9, 0.044776119403, 6, 63.911363636364, 0.0, 1.0, 62.911363636364, -1.0, 0.984353330251], ['b', 3, 0.014925373134, 2, 64.627272727273, 0.715909090909, 1.011201593115, 63.942857142857, 0.031493506494, 1.000492768495], ['base', 3, 0.014925373134, 2, 64.942857142857, 1.031493506493, 1.016139438244, 64.29, 0.378636363636, 1.005924398137], ['c', 3, 0.014925373134, 3, 64.627272727273, 0.715909090909, 1.011201593115, 63.942857142857, 0.031493506494, 1.000492768495], ['cos', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.911363636364, -1.0, 0.984353330251], ['d', 4, 0.019900497512, 2, 66.1225, 2.211136363636, 1.034596920451, 65.55, 1.638636363636, 1.02563920202], ['dt', 3, 0.014925373134, 1, 64.942857142857, 1.031493506493, 1.016139438244, 63.192857142857, -0.718506493506, 0.988757766184], ['du', 5, 0.024875621891, 3, 64.942857142857, 1.031493506493, 1.016139438244, 65.1225, 1.211136363636, 1.018950250702], ['dz', 5, 0.024875621891, 3, 64.942857142857, 1.031493506493, 1.016139438244, 65.1225, 1.211136363636, 1.018950250702], ['e', 4, 0.019900497512, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.654347826087, -1.257015810277, 0.980331888748], ['elbows', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.008695652174, -1.90266798419, 0.97022958241], ['h2', 5, 0.024875621891, 2, 66.1225, 2.211136363636, 1.034596920451, 65.1225, 1.211136363636, 1.018950250702], ['i', 3, 0.014925373134, 2, 63.911363636364, 0.0, 1.0, 63.192857142857, -0.718506493506, 0.988757766184], ['max', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.911363636364, -1.0, 0.984353330251], ['np', 26, 0.129353233831, 9, 63.911363636364, 0.0, 1.0, 62.911363636364, -1.0, 0.984353330251], ['p', 15, 0.074626865672, 8, 63.911363636364, 0.0, 1.0, 65.1225, 1.211136363636, 1.018950250702], ['perp', 3, 0.014925373134, 2, 64.942857142857, 1.031493506493, 1.016139438244, 64.29, 0.378636363636, 1.005924398137], ['phi', 8, 0.039800995025, 4, 63.911363636364, 0.0, 1.0, 62.911363636364, -1.0, 0.984353330251], ['qs', 6, 0.029850746269, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.654347826087, -1.257015810277, 0.980331888748], ['r2', 5, 0.024875621891, 2, 64.942857142857, 1.031493506493, 1.016139438244, 65.1225, 1.211136363636, 1.018950250702], ['sin', 3, 0.014925373134, 3, 63.654347826087, -0.257015810277, 0.995978558496, 62.911363636364, -1.0, 0.984353330251], ['u', 7, 0.034825870647, 5, 63.911363636364, 0.0, 1.0, 62.008695652174, -1.90266798419, 0.97022958241]])
        self.assertEqual(self.singletons, ['__name__', 'abs', 'arctan2', 'asarray', 'deg2rad', 'enumerate', 'float', 'key', 'linalg', 'norm', 'rad2deg', 'shape'])
        self.assertEqual(self.exactly_two, ['L2e', 'Rb', 'ZB', 'all', 'append', 'cands', 'h', 'ik', 'isfinite', 'negb', 'print', 'q', 'round', 'sqrt', 't', 'v'])
        self.assertEqual(self.eligible_ids, ['A', 'L1', 'L2', 'PHIS', 'Rp', 'S', 'ValueError', 'a', 'array', 'b', 'base', 'c', 'cos', 'd', 'dt', 'du', 'dz', 'e', 'elbows', 'h2', 'i', 'max', 'np', 'p', 'perp', 'phi', 'qs', 'r2', 'sin', 'u'])
        self.assertEqual(self.elig_counts, [12, 16, 30])
        self.assertEqual(self.agg, [30, [-0.333876199887, -0.718506493506, -1.90266798419, 1.638636363636], [0.994775949363, 0.988757766184, 0.97022958241, 1.02563920202], [0.357589426877, 0.0, -0.492613636364, 2.211136363636]])
        self.assertEqual(self.bands, [['A', 'S', 'e', 'elbows', 'qs', 'u'], ['L1', 'PHIS', 'Rp', 'array', 'cos', 'dt', 'i', 'max', 'np', 'phi', 'sin'], [], ['ValueError', 'a', 'b', 'c'], ['L2', 'base', 'd', 'du', 'dz', 'h2', 'p', 'perp', 'r2']])
        self.assertEqual(self.band_counts, [6, 11, 0, 4, 9])
        self.assertEqual(self.top_elig, [['np', 26, 9, -1.0, 0.984353330251, 0.0], ['p', 15, 8, 1.211136363636, 1.018950250702, 0.0], ['array', 9, 6, -1.0, 0.984353330251, 0.0], ['phi', 8, 4, -1.0, 0.984353330251, 0.0], ['u', 7, 5, -1.90266798419, 0.97022958241, 0.0], ['qs', 6, 3, -1.257015810277, 0.980331888748, -0.257015810277], ['ValueError', 5, 4, 0.031493506494, 1.000492768495, -0.257015810277], ['du', 5, 3, 1.211136363636, 1.018950250702, 1.031493506493], ['dz', 5, 3, 1.211136363636, 1.018950250702, 1.031493506493], ['h2', 5, 2, 1.211136363636, 1.018950250702, 2.211136363636]])
        self.assertEqual(self.bot_elig, [['L2', 3, 2, 0.378636363636, 1.005924398137, 1.031493506493], ['PHIS', 3, 3, -1.0, 0.984353330251, -0.257015810277], ['Rp', 3, 3, -1.0, 0.984353330251, -0.257015810277], ['S', 3, 3, -1.257015810277, 0.980331888748, -0.492613636364], ['a', 3, 2, 0.031493506494, 1.000492768495, 0.715909090909], ['b', 3, 2, 0.031493506494, 1.000492768495, 0.715909090909], ['base', 3, 2, 0.378636363636, 1.005924398137, 1.031493506493], ['c', 3, 3, 0.031493506494, 1.000492768495, 0.715909090909], ['cos', 3, 3, -1.0, 0.984353330251, -0.257015810277], ['dt', 3, 1, -0.718506493506, 0.988757766184, 1.031493506493]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao2" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

