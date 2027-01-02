"""Identifier-chao-lee parity for hw_interface_check.py (Issue #5839, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Chao-Lee: coverage C=1-V_1/N (0 if N=0), uncovered 1-C,
coverage-only V/C (fallback V if C<=0), pair sum P=sum f_i(f_i-1),
gamma2_raw=(V/C)P/(N(N-1))-1 (0 if N<=1 or C<=0),
gamma2=max(gamma2_raw,0), gamma=sqrt(gamma2),
H=N(1-C)/C*gamma2 (0 if C<=0), primary S_cl=V/C+H (fallback V if C<=0),
unseen U_cl=S_cl-V.
Indices [core,variants,successive,sens,comparators,pairs_vs,shares]:
core [C,1-C,V/C,P,gamma2_raw,gamma2,gamma,H,S_cl,U_cl,U_cl/S_cl,
V/S_cl,log S_cl (0 if S_cl<=0),H/S_cl,H/U_cl,(V/C)/S_cl].
variants raw/halved/doubled gamma2: [label,S,S-V,V/S,S-S_cl,S/S_cl]
(raw uses gamma2_raw untruncated; halved/doubled use gamma2/2,2*gamma2;
S=V/C+N(1-C)/C*g, fallback V if C<=0).
successive diff,ratio across coverage-only->halved->primary->doubled.
sens: primary recomputed at (V_1+1),(max(V_1-1,0)),(V_2+1),
(max(V_2-1,0)),(V_3+1),(max(V_3-1,0)), V,N unchanged,
P adjusted by actual delta*k*(k-1), C recomputed from changed V_1,
[k,delta,C_new,gamma2_new,S_new,delta vs primary,ratio] each.
comparators [Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), lambda_z=2V_2/V_1 (0 if V_1=0),
q_z=1-exp(-lambda_z), S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Efron-Thisted S_10(1.0)=V+sum (-1)^(k+1)V_k k<=10,
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (=coverage-only),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios primary vs each comparator;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,pair contribution k(k-1)V_k
(aggregated sum f_i(f_i-1) for f_i>10),pair share of P].
Eligible f_i>=3: per-id [id,f_i,p_i,pair f_i(f_i-1),pair/P,
loo primary,delta,ratio,lot primary,delta,ratio]
loo=remove one occurrence (N,V,spectrum,P rebuilt),
lot=exclude type entirely (N,V,spectrum,P rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),[0.1,inf);
top/bottom-10 eligible by f_i incl lot delta/ratio,loo delta.
Zero identifier-chao-lee anchors in repo Markdown (code search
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
    c0=collections.Counter(freq.values())
    Vk={k:c0.get(k,0) for k in range(1,11)}
    V1,V2,V3=Vk[1],Vk[2],Vk[3]
    mu=div(total,n)
    def cl(V,N,v1,P):
        # returns C,cov_only,gamma2_raw,gamma2,H,primary
        C=1-div(v1,N) if N>0 else 0.0
        if C<=0:
            return C,float(V),0.0,0.0,0.0,float(V)
        cov=V/C
        g2raw=(V/C)*P/(N*(N-1))-1 if N>1 else 0.0
        g2=max(g2raw,0.0)
        H=N*(1-C)/C*g2
        return C,cov,g2raw,g2,H,cov+H
    P=sum(f*(f-1) for f in freq.values())
    C,cov,g2raw,g2,H,primary=cl(n,total,V1,P)
    unseen=primary-n
    core=[r(C),r(1-C),r(cov),r(P),r(g2raw),r(g2),r(math.sqrt(g2)),r(H),r(primary),
          r(unseen),r(div(unseen,primary)),r(div(n,primary)),
          r(math.log(primary)) if primary>0 else 0.0,r(div(H,primary)),
          r(div(H,unseen)),r(div(cov,primary))]
    def variant(g):
        if C<=0: s=float(n)
        else: s=cov+total*(1-C)/C*g
        return s
    var_vals=[("raw",variant(g2raw)),("halved",variant(g2/2)),("doubled",variant(g2*2))]
    variants=[[lab,r(s),r(s-n),r(div(n,s)),r(s-primary),r(div(s,primary))] for lab,s in var_vals]
    chain=[cov,var_vals[1][1],primary,var_vals[2][1]]
    successive=[]
    for a,b in zip(chain,chain[1:]):
        successive+=[r(b-a),r(div(b,a))]
    sens=[]
    for k in [1,2,3]:
        for delta in [1,-1]:
            vk=dict(Vk); vk[k]=Vk[k]+delta if delta>0 else max(Vk[k]-1,0)
            actual=vk[k]-Vk[k]
            Pp=P+actual*k*(k-1)
            Cp,covp,g2rawp,g2p,Hp,sp=cl(n,total,vk[1],Pp)
            sens.append([k,delta,r(Cp),r(g2p),r(sp),r(sp-primary),r(div(sp,primary))])
    Sc=n + (V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n + V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0
    Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    Set_=n+sum(((-1)**(k+1))*Vk[k] for k in range(1,11))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total - V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    comps=[Sc,Sbc,lam,qz,Sz,Scb,float(Set_),jack1,jack2,boot,cov,marg,menh,div(n,total)]
    comparators=[r(x) for x in comps]
    pairs_vs=[r(primary-x) for x in comps]+[r(div(primary,x)) for x in comps]
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,successive,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v; pair=k*(k-1)*v
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),
                         r(pair),r(div(pair,P))])
    v_gt=sum(1 for f in freq.values() if f>10); tok_gt=sum(f for f in freq.values() if f>10)
    pair_gt=sum(f*(f-1) for f in freq.values() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),r(pair_gt),r(div(pair_gt,P))])
    def primary_of_freq(fr):
        vv=len(fr); NN=sum(fr.values()); cc=collections.Counter(fr.values())
        PP=sum(f*(f-1) for f in fr.values())
        return cl(vv,NN,cc.get(1,0),PP)[5]
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; pair=f*(f-1)
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        loo=primary_of_freq(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=primary_of_freq(lot_fr)
        per_id.append([v,f,r(div(f,total)),r(pair),r(div(pair,P)),r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[9] for p in per_id]),agg4([p[10] for p in per_id]),agg4([p[6] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[9]<-1),
           sorted(p[0] for p in per_id if -1<=p[9]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[9]<0),
           sorted(p[0] for p in per_id if 0<=p[9]<0.1),
           sorted(p[0] for p in per_id if p[9]>=0.1)]
    top_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[9],p[10],p[6]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestHwInterfaceCheckIdentChaoLee(unittest.TestCase):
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
        self.assertEqual(self.indices, [[0.92, 0.08, 64.130434782609, 1018, 0.640321171073, 0.640321171073, 0.800200706743, 11.136020366483, 75.266455149091, 16.266455149091, 0.216118257687, 0.783881742313, 4.321034552801, 0.147954627921, 0.684600317919, 0.852045372079], [['raw', 75.266455149091, 16.266455149091, 0.783881742313, 0.0, 1.0], ['halved', 69.69844496585, 10.69844496585, 0.846503821268, -5.568010183241, 0.92602268604], ['doubled', 86.402475515574, 27.402475515574, 0.682850805465, 11.136020366483, 1.147954627921]], [5.568010183241, 1.086823209637, 5.568010183241, 1.079887150796, 11.136020366483, 1.147954627921], [[1, 1, 0.915, 0.64928467474, 76.54408685309, 1.277631703998, 1.016974782477], [1, -1, 0.925, 0.631454570148, 74.023587624022, -1.242867525069, 0.983487098966], [2, 1, 0.92, 0.643543805986, 75.322500973677, 0.056045824586, 1.00074463218], [2, -1, 0.92, 0.637098536159, 75.210409324505, -0.056045824586, 0.99925536782], [3, 1, 0.92, 0.649989075814, 75.43459262285, 0.168137473758, 1.00223389654], [3, -1, 0.92, 0.630653266332, 75.098317675333, -0.168137473758, 0.99776610346]], [68.142857142857, 67.0, 1.75, 0.82622605655, 71.40902847629, 109.283450704225, 60.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [7.123598006234, 8.266455149091, 73.516455149091, 74.440229092542, 3.857426672801, -34.016995555134, 15.266455149091, 0.346455149091, -1.703193092115, 7.907723326842, 11.136020366483, 64.319583531662, 71.094525140091, 74.971455149091, 1.104539174096, 1.123379927598, 43.009402942338, 91.096685407642, 1.054018753022, 0.688726926759, 1.254440919152, 1.004624334611, 0.977871886763, 1.117397152721, 1.173646419274, 6.875613214396, 18.041159603999, 255.140525929123], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.0, 0.0], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 28, 0.027504911591], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 54, 0.05304518664], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 108, 0.106090373281], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 20, 0.019646365422], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 90, 0.088408644401], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 84, 0.082514734774], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 112, 0.110019646365], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 72, 0.070726915521], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 450, 0.442043222004]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['__file__', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['append', 9, 0.045, 72, 0.070726915521, 75.146950106638, -0.119505042453, 0.998412240324, 74.656602878625, -0.609852270466, 0.991897422706], ['args', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['argv', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['check', 5, 0.025, 20, 0.019646365422, 75.373595913146, 0.107140764055, 1.001423486251, 74.808150124663, -0.458305024428, 0.993910899304], ['cols', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['contract', 6, 0.03, 30, 0.029469548134, 75.316934461519, 0.050479312428, 1.000670674769, 74.862977864966, -0.403477284126, 0.994639347857], ['errors', 15, 0.075, 210, 0.206286836935, 74.806981396877, -0.459473752215, 0.993895371433, 72.372435504176, -2.894019644915, 0.961549675228], ['freeze', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['get', 16, 0.08, 240, 0.235756385069, 74.75031994525, -0.516135203842, 0.993142559952, 71.720283013023, -3.546172136068, 0.952885091651], ['good', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['i', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['isinstance', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['items', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['json', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['key', 8, 0.04, 56, 0.055009823183, 75.203611558265, -0.062843590826, 0.999165051806, 74.789321102505, -0.477134046586, 0.993660734445], ['limits', 7, 0.035, 42, 0.041257367387, 75.260273009892, -0.006182139199, 0.999917863287, 74.857395171673, -0.409059977419, 0.994565175461], ['missing', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['parent', 6, 0.03, 30, 0.029469548134, 75.316934461519, 0.050479312428, 1.000670674769, 74.862977864966, -0.403477284126, 0.994639347857], ['path', 8, 0.04, 56, 0.055009823183, 75.203611558265, -0.062843590826, 0.999165051806, 74.789321102505, -0.477134046586, 0.993660734445], ['print', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['resolve', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['suction', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['sys', 3, 0.015, 6, 0.005893909627, 75.4869188164, 0.220463667309, 1.002929109214, 74.525243741158, -0.741211407933, 0.990152167968], ['v', 7, 0.035, 42, 0.041257367387, 75.260273009892, -0.006182139199, 0.999917863287, 74.857395171673, -0.409059977419, 0.994565175461], ['walk', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301], ['want', 6, 0.03, 30, 0.029469548134, 75.316934461519, 0.050479312428, 1.000670674769, 74.862977864966, -0.403477284126, 0.994639347857], ['x', 4, 0.02, 12, 0.011787819253, 75.430257364773, 0.163802215682, 1.002176297733, 74.694923710035, -0.571531439057, 0.992406558301]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.769167399972, -0.571531439057, -3.546172136068, -0.403477284126], [0.989780740989, 0.992406558301, 0.952885091651, 0.994639347857], [0.0856484893, 0.163802215682, -0.516135203842, 0.220463667309]])
        self.assertEqual(self.bands, [['errors', 'get'], ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], [], [], []])
        self.assertEqual(self.band_counts, [2, 27, 0, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -3.546172136068, 0.952885091651, -0.516135203842], ['errors', 15, -2.894019644915, 0.961549675228, -0.459473752215], ['append', 9, -0.609852270466, 0.991897422706, -0.119505042453], ['key', 8, -0.477134046586, 0.993660734445, -0.062843590826], ['path', 8, -0.477134046586, 0.993660734445, -0.062843590826], ['limits', 7, -0.409059977419, 0.994565175461, -0.006182139199], ['v', 7, -0.409059977419, 0.994565175461, -0.006182139199], ['contract', 6, -0.403477284126, 0.994639347857, 0.050479312428], ['parent', 6, -0.403477284126, 0.994639347857, 0.050479312428], ['want', 6, -0.403477284126, 0.994639347857, 0.050479312428]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['cols', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['freeze', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['isinstance', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['items', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['json', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['missing', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['resolve', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['sys', 3, -0.741211407933, 0.990152167968, 0.220463667309], ['Path', 4, -0.571531439057, 0.992406558301, 0.163802215682]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-lee" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

