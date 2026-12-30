"""Identifier-chao2 parity for hw_interface_check.py (Issue #5779, static, no sim).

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


class TestHwInterfaceCheckIdentChao2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.inc_spectrum,cls.per_id,cls.singletons,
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
        N=len(self.seq); blocks=[set(self.seq[(j*N)//10:((j+1)*N)//10]) for j in range(10)]
        y={v:sum(1 for b in blocks if v in b) for v in self.freq}
        self.assertEqual(dict(sorted(collections.Counter(y.values()).items())), {1: 27, 2: 20, 3: 7, 4: 3, 6: 1, 7: 1})
        self.assertEqual(self.lists, [['Path', 'append', 'args', 'argv', 'check', 'contract', 'errors', 'get', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], [], ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', '__file__', '__name__', 'bad', 'cols', 'count', 'dict', 'dumps', 'e', 'ensure_ascii', 'enumerate', 'exists', 'exit', 'file', 'float', 'freeze', 'isfinite', 'isinstance', 'items', 'json', 'k', 'len', 'list', 'loads', 'main', 'math', 'missing', 'names', 'range', 'read_text', 'resolve', 's', 'self_test', 'sorted', 'stderr', 'sys', 'text']])
        self.assertEqual(self.counts, [20, 0, 39])

    def test_indices(self):
        self.assertEqual(self.indices, [[[5, 33, 21, 93, 1.576271186441, 0.315254237288, 0.559322033898, 0.35593220339, 0.8, 79.742857142857, 78.2, 20.742857142857, 0.739878179864, 0.260121820136, 0.351573849879, 4.378807172047, 3.032201953335], [10, 27, 20, 113, 1.915254237288, 0.191525423729, 0.457627118644, 0.338983050847, 0.9, 75.4025, 74.042857142857, 16.4025, 0.78246742482, 0.21753257518, 0.278008474576, 4.322840430963, 2.797433762237], [15, 22, 17, 140, 2.372881355932, 0.158192090395, 0.372881355932, 0.28813559322, 0.933333333333, 72.286274509804, 70.977777777778, 13.286274509804, 0.816199207942, 0.183800792058, 0.225191093387, 4.280634270338, 2.586731510614], [20, 20, 21, 146, 2.474576271186, 0.123728813559, 0.338983050847, 0.35593220339, 0.95, 68.047619047619, 67.204545454545, 9.047619047619, 0.867039888034, 0.132960111966, 0.153349475383, 4.220207740206, 2.202501634437], [25, 18, 18, 163, 2.762711864407, 0.110508474576, 0.305084745763, 0.305084745763, 0.96, 67.64, 66.730526315789, 8.64, 0.872264931993, 0.127735068007, 0.146440677966, 4.21419952403, 2.156402582816]], [4.340357142857, -3.116225490196, -7.354880952381, -7.7625, 1.057562509769, 0.958672119755, 0.902458393921, 0.897052484997], [-4.340357142857, 0.94557058402, -3.116225490196, 0.958672119755, -4.238655462185, 0.941362928289, -0.407619047619, 0.994009797061], [1.35, 68.0724253125, 8.250601512163, 0.109420795228, 2.536678067061, 65.466133883124, 100.607861994965, 35.141728111841, 0.466055211854], [76.64, 1.2375, 1.016411922682, 74.21, -1.1925, 0.984184874507, 74.621428571429, -0.781071428571, 0.989641305944, 76.265789473684, 0.863289473684, 1.011449082904], [83.3, 90.677777777778, 70.7777848203, 68.142857142857, 67.0, 1.75, 0.82622605655, 71.40902847629, 109.283450704225, 0.92, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [-7.8975, -15.275277777778, 4.6247151797, 7.259642857143, 8.4025, 73.6525, 74.57627394345, 3.99347152371, -33.880950704225, 74.4825, 11.272065217391, 64.45562838257, 71.230569990999, 75.1075, 0.905192076831, 0.83154331577, 1.065341338267, 1.106535639413, 1.125410447761, 43.087142857143, 91.261343553957, 1.055923902186, 0.689971807388, 81.959239130435, 1.17576779661, 6.888040952261, 18.073769175735, 255.601694915254], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14, 0.457627118644, 0.338983050847]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])
        self.assertEqual(self.inc_spectrum, [[1, 27, 0.457627118644, 0.238938053097, 0.457627118644, 0.238938053097], [2, 20, 0.338983050847, 0.353982300885, 0.796610169492, 0.592920353982], [3, 7, 0.118644067797, 0.185840707965, 0.915254237288, 0.778761061947], [4, 3, 0.050847457627, 0.106194690265, 0.966101694915, 0.884955752212], [5, 0, 0.0, 0.0, 0.966101694915, 0.884955752212], [6, 1, 0.016949152542, 0.053097345133, 0.983050847458, 0.938053097345], [7, 1, 0.016949152542, 0.061946902655, 1.0, 1.0], [8, 0, 0.0, 0.0, 1.0, 1.0], [9, 0, 0.0, 0.0, 1.0, 1.0], [10, 0, 0.0, 0.0, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 2, 75.4025, 0.0, 1.0, 72.485714285714, -2.916785714286, 0.961317121922], ['__file__', 3, 0.015, 2, 77.568421052632, 2.165921052632, 1.02872479099, 72.485714285714, -2.916785714286, 0.961317121922], ['append', 9, 0.045, 6, 73.485714285714, -1.916785714286, 0.974579281665, 72.485714285714, -2.916785714286, 0.961317121922], ['args', 4, 0.02, 1, 75.4025, 0.0, 1.0, 70.784090909091, -4.618409090909, 0.938749920879], ['argv', 4, 0.02, 2, 75.4025, 0.0, 1.0, 70.784090909091, -4.618409090909, 0.938749920879], ['check', 5, 0.025, 3, 74.621428571429, -0.781071428571, 0.989641305944, 71.827272727273, -3.575227272727, 0.952584764793], ['cols', 3, 0.015, 2, 73.485714285714, -1.916785714286, 0.974579281665, 72.485714285714, -2.916785714286, 0.961317121922], ['contract', 6, 0.03, 4, 73.485714285714, -1.916785714286, 0.974579281665, 74.4025, -1.0, 0.986737840257], ['errors', 15, 0.075, 7, 75.4025, 0.0, 1.0, 75.64, 0.2375, 1.003149762939], ['freeze', 3, 0.015, 2, 73.485714285714, -1.916785714286, 0.974579281665, 72.485714285714, -2.916785714286, 0.961317121922], ['get', 16, 0.08, 4, 73.485714285714, -1.916785714286, 0.974579281665, 70.342857142857, -5.059642857143, 0.932898208187], ['good', 4, 0.02, 2, 73.485714285714, -1.916785714286, 0.974579281665, 70.784090909091, -4.618409090909, 0.938749920879], ['i', 4, 0.02, 3, 72.827272727273, -2.575227272727, 0.965846924535, 73.21, -2.1925, 0.970922714764], ['isinstance', 3, 0.015, 2, 73.485714285714, -1.916785714286, 0.974579281665, 72.485714285714, -2.916785714286, 0.961317121922], ['items', 3, 0.015, 3, 72.827272727273, -2.575227272727, 0.965846924535, 73.621428571429, -1.781071428571, 0.976379146201], ['json', 3, 0.015, 2, 77.568421052632, 2.165921052632, 1.02872479099, 73.21, -2.1925, 0.970922714764], ['key', 8, 0.04, 2, 73.485714285714, -1.916785714286, 0.974579281665, 69.269565217391, -6.132934782609, 0.918664039221], ['limits', 7, 0.035, 3, 72.827272727273, -2.575227272727, 0.965846924535, 71.827272727273, -3.575227272727, 0.952584764793], ['missing', 3, 0.015, 1, 75.4025, 0.0, 1.0, 73.621428571429, -1.781071428571, 0.976379146201], ['parent', 6, 0.03, 3, 75.4025, 0.0, 1.0, 74.010526315789, -1.391973684211, 0.981539422642], ['path', 8, 0.04, 4, 75.4025, 0.0, 1.0, 72.911363636364, -2.491136363636, 0.966962151605], ['print', 4, 0.02, 3, 75.4025, 0.0, 1.0, 72.485714285714, -2.916785714286, 0.961317121922], ['resolve', 3, 0.015, 2, 77.568421052632, 2.165921052632, 1.02872479099, 72.485714285714, -2.916785714286, 0.961317121922], ['suction', 4, 0.02, 1, 73.485714285714, -1.916785714286, 0.974579281665, 73.21, -2.1925, 0.970922714764], ['sys', 3, 0.015, 2, 75.4025, 0.0, 1.0, 71.827272727273, -3.575227272727, 0.952584764793], ['v', 7, 0.035, 2, 73.485714285714, -1.916785714286, 0.974579281665, 71.392857142857, -4.009642857143, 0.946823475917], ['walk', 4, 0.02, 3, 72.827272727273, -2.575227272727, 0.965846924535, 73.21, -2.1925, 0.970922714764], ['want', 6, 0.03, 2, 73.485714285714, -1.916785714286, 0.974579281665, 70.784090909091, -4.618409090909, 0.938749920879], ['x', 4, 0.02, 1, 73.485714285714, -1.916785714286, 0.974579281665, 71.392857142857, -4.009642857143, 0.946823475917]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-3.05942138466, -2.916785714286, -6.132934782609, 0.2375], [0.959425464876, 0.961317121922, 0.918664039221, 1.003149762939], [-0.951229170104, -1.916785714286, -2.575227272727, 2.165921052632]])
        self.assertEqual(self.bands, [['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['contract'], [], [], ['errors']])
        self.assertEqual(self.band_counts, [27, 1, 0, 0, 1])
        self.assertEqual(self.top_elig, [['get', 16, 4, -5.059642857143, 0.932898208187, -1.916785714286], ['errors', 15, 7, 0.2375, 1.003149762939, 0.0], ['append', 9, 6, -2.916785714286, 0.961317121922, -1.916785714286], ['key', 8, 2, -6.132934782609, 0.918664039221, -1.916785714286], ['path', 8, 4, -2.491136363636, 0.966962151605, 0.0], ['limits', 7, 3, -3.575227272727, 0.952584764793, -2.575227272727], ['v', 7, 2, -4.009642857143, 0.946823475917, -1.916785714286], ['contract', 6, 4, -1.0, 0.986737840257, -1.916785714286], ['parent', 6, 3, -1.391973684211, 0.981539422642, 0.0], ['want', 6, 2, -4.618409090909, 0.938749920879, -1.916785714286]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 2, -2.916785714286, 0.961317121922, 2.165921052632], ['cols', 3, 2, -2.916785714286, 0.961317121922, -1.916785714286], ['freeze', 3, 2, -2.916785714286, 0.961317121922, -1.916785714286], ['isinstance', 3, 2, -2.916785714286, 0.961317121922, -1.916785714286], ['items', 3, 3, -1.781071428571, 0.976379146201, -2.575227272727], ['json', 3, 2, -2.1925, 0.970922714764, 2.165921052632], ['missing', 3, 1, -1.781071428571, 0.976379146201, 0.0], ['resolve', 3, 2, -2.916785714286, 0.961317121922, 2.165921052632], ['sys', 3, 2, -3.575227272727, 0.952584764793, 0.0], ['Path', 4, 2, -2.916785714286, 0.961317121922, 0.0]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao2" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

