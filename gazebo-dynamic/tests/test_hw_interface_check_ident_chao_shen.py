"""Identifier-chao-shen parity for hw_interface_check.py (Issue #5869, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Chao-Shen: coverage C=1-V_1/N (0 if N=0), uncovered 1-C,
q_i=C*p_i, d_i=1-(1-q_i)^N, t_i=-q_i*ln(q_i)/d_i
(0 if q_i<=0 or d_i<=0), primary H_cs=sum t_i nats.
Indices [core,variants,successive,extra,sens,comparators,pairs_vs,shares]:
core [C,1-C,H_cs,bits H/ln2,log10 H/ln10,exp(H),exp(H)/V,
evenness H/lnV (0 if V<=1),redundancy 1-evenness,lnV (0 if V<=1),
gap lnV-H,sum q_i,sum t_i/H_cs].
variants C scaled 0.5/0.75/0.9/1.0 (cap scaled C at 1.0,
q/d/t/H recomputed): [scale,C_scaled,H,exp(H),evenness,
H-H_cs,H/H_cs]; successive diff,ratio across scaled chain.
extra [label,H,exp(H),evenness,diff,ratio vs primary] for
no_detection -sum q_i ln q_i and no_coverage_shannon -sum p_i ln p_i.
sens: V_1+1 and max(V_1-1,0), N/V/frequencies unchanged,
C recomputed: [delta,C_new,H_new,delta vs primary,ratio].
comparators entropy then richness:
[Shannon H, Miller-Madow H+(V-1)/(2N) (H if N=0),
jackknife entropy N*H-(N-1)*occurrence-weighted mean
leave-one-occurrence Shannon H (rebuilt; H if N<=1),
Simpson sum p_i^2, Gini-Simpson 1-sum p_i^2,
inverse Simpson 1/sum p_i^2, Renyi H_2=-ln(sum p_i^2),
Berger-Parker max p_i,
Chao1 V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2,
Chao1_bc V+V_1(V_1-1)/(2(V_2+1)),
Zelterman lambda_z=2V_2/V_1 (0 if V_1=0), q_z=1-exp(-lambda_z),
S_z=V/q_z (V if q_z<=0),
Chao-Bunge S_cb(10)=V+A10^2/B10 A10=sum kV_k k<=10
B10=sum k(k-1)V_k (unseen 0 if B10<=0),
Chao-Lee S_cl=V/C+N(1-C)/C*max(gamma2_raw,0),
gamma2_raw=(V/C)P/(N(N-1))-1 P=sum f_i(f_i-1)
(fallback V if C<=0),
Efron-Thisted S_10(1.0)=V+sum (-1)^(k+1)V_k k<=10,
abundance jack1 V+V_1(N-1)/N (V if N=0),
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (V if N<=1),
bootstrap V+sum(1-p_i)^N, Good-Turing V/C (V if C<=0),
Margalef (V-1)/ln N (0 if N<=1), Menhinick V/sqrt N, TTR];
pairs_vs diffs then ratios H_cs vs entropy comparators,
then diffs then ratios exp(H_cs) vs richness comparators;
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,
cumulative type,token,summed t_i for f_i==k (aggregated f_i>10),
that sum / H_cs].
Eligible f_i>=3: per-id [id,f_i,p_i,q_i,d_i,t_i,t_i/H_cs,
loo H_cs,delta,ratio,lot H_cs,delta,ratio]
loo=remove one occurrence (N,V,spectrum,C rebuilt),
lot=exclude type entirely (rebuilt).
Aggregate count + mean/median/min/max of rounded lot delta,
lot ratio, loo delta; lot delta bands
(-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,inf);
top/bottom-10 eligible by f_i incl t_i,lot delta,loo delta.
Zero identifier-chao-shen anchors in repo Markdown (code search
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
    V1,V2=Vk[1],Vk[2]
    mu=div(total,n)
    def cs(fr,C=None):
        NN=sum(fr.values()); VV=len(fr); cc=collections.Counter(fr.values())
        if C is None: C=1-div(cc.get(1,0),NN) if NN>0 else 0.0
        terms={}
        for v,f in fr.items():
            qq=C*div(f,NN); d=1-(1-qq)**NN if NN>0 else 0.0
            t=-qq*math.log(qq)/d if qq>0 and d>0 else 0.0
            terms[v]=(qq,d,t)
        return C,sum(t for _,_,t in terms.values()),terms
    C,primary,terms=cs(freq)
    lnV=math.log(n) if n>1 else 0.0
    even=div(primary,lnV) if n>1 else 0.0
    core=[r(C),r(1-C),r(primary),r(primary/math.log(2)),r(primary/math.log(10)),
          r(math.exp(primary)),r(div(math.exp(primary),n)),r(even),r(1-even),
          r(lnV),r(lnV-primary),r(sum(qq for qq,_,_ in terms.values())),
          r(sum(div(t,primary) for _,_,t in terms.values()))]
    variants=[]; chain=[]
    for scale in [0.5,0.75,0.9,1.0]:
        Cs=min(C*scale,1.0); _,H,_=cs(freq,Cs); chain.append(H)
        ev=div(H,lnV) if n>1 else 0.0
        variants.append([r(scale),r(Cs),r(H),r(math.exp(H)),r(ev),r(H-primary),r(div(H,primary))])
    successive=[]
    for a,b in zip(chain,chain[1:]): successive+=[r(b-a),r(div(b,a))]
    # no-detection: -sum q ln q ; no-coverage Shannon
    Hnodet=-sum(qq*math.log(qq) for qq,_,_ in terms.values() if qq>0)
    Hsh=-sum(div(f,total)*math.log(div(f,total)) for f in freq.values()) if total>0 else 0.0
    extra=[]
    for lab,H in [("no_detection",Hnodet),("no_coverage_shannon",Hsh)]:
        ev=div(H,lnV) if n>1 else 0.0
        extra.append([lab,r(H),r(math.exp(H)),r(ev),r(H-primary),r(div(H,primary))])
    sens=[]
    for delta in [1,-1]:
        v1p=V1+delta if delta>0 else max(V1-1,0)
        Cp=1-div(v1p,total) if total>0 else 0.0
        _,Hp,_=cs(freq,Cp)
        sens.append([delta,r(Cp),r(Hp),r(Hp-primary),r(div(Hp,primary))])
    # comparators
    MM=Hsh+div(n-1,2*total) if total>0 else Hsh
    # jackknife entropy weighted by occurrence
    loo_H={}
    for v,f in freq.items():
        fr=dict(freq); fr[v]=f-1
        if fr[v]==0: del fr[v]
        loo_H[v]=cs(fr)[1] if fr else 0.0
        # note: loo entropy for jackknife uses Shannon of rebuilt, recompute below
    def shannon(fr):
        NN=sum(fr.values())
        return -sum(div(f,NN)*math.log(div(f,NN)) for f in fr.values()) if NN>0 else 0.0
    loo_sh={}
    for v,f in freq.items():
        fr=dict(freq); fr[v]=f-1
        if fr[v]==0: del fr[v]
        loo_sh[v]=shannon(fr)
    jackH=total*Hsh-(total-1)*(sum(freq[v]*loo_sh[v] for v in freq)/total) if total>1 else Hsh
    simp=sum(div(f,total)**2 for f in freq.values()) if total>0 else 0.0
    bp=div(max(freq.values()),total) if freq and total>0 else 0.0
    Sc=n+(V1*V1/(2*V2) if V2>0 else V1*(V1-1)/2)
    Sbc=n+V1*(V1-1)/(2*(V2+1))
    lam=div(2*V2,V1); qz=1-math.exp(-lam) if lam>0 else 0.0; Sz=n/qz if qz>0 else float(n)
    A10=sum(k*Vk[k] for k in range(1,11)); B10=sum(k*(k-1)*Vk[k] for k in range(1,11))
    Scb=n+(A10*A10/B10 if B10>0 else 0.0)
    # Chao-Lee
    P=sum(f*(f-1) for f in freq.values())
    if C<=0: Scl=float(n)
    else:
        g2raw=(n/C)*P/(total*(total-1))-1 if total>1 else 0.0
        Scl=n/C+total*(1-C)/C*max(g2raw,0.0)
    Set_=n+sum(((-1)**(k+1))*Vk[k] for k in range(1,11))
    jack1=n+V1*(total-1)/total if total>0 else float(n)
    jack2=n+V1*(2*total-3)/total-V2*(total-2)**2/(total*(total-1)) if total>1 else float(n)
    boot=n+sum((1-div(f,total))**total for f in freq.values()) if total>0 else float(n)
    GT=div(n,C) if C>0 else float(n)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    ent=[Hsh,MM,jackH,simp,1-simp,div(1,simp),-math.log(simp) if simp>0 else 0.0,bp]
    rich=[Sc,Sbc,lam,qz,Sz,Scb,Scl,float(Set_),jack1,jack2,boot,GT,marg,menh,div(n,total)]
    comparators=[r(x) for x in ent+rich]
    eff=math.exp(primary)
    pairs_vs=([r(primary-x) for x in ent]+[r(div(primary,x)) for x in ent]
              +[r(eff-x) for x in rich]+[r(div(eff,x)) for x in rich])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,variants,successive,extra,sens,comparators,pairs_vs,shares]
    spectrum=[];cum_type=0;cum_tok=0
    for k in range(1,11):
        v=Vk[k];cum_type+=v;cum_tok+=k*v
        tsum=sum(terms[x][2] for x,f in freq.items() if f==k)
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum_type,n)),r(div(cum_tok,total)),r(tsum),r(div(tsum,primary))])
    v_gt=sum(1 for f in freq.values() if f>10);tok_gt=sum(f for f in freq.values() if f>10)
    t_gt=sum(terms[x][2] for x,f in freq.items() if f>10)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),r(div(cum_type+v_gt,n)),r(div(cum_tok+tok_gt,total)),r(t_gt),r(div(t_gt,primary))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; qq,d,t=terms[v]
        loo=loo_H[v]
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        lot=cs(lot_fr)[1] if lot_fr else 0.0
        per_id.append([v,f,r(div(f,total)),r(qq),r(d),r(t),r(div(t,primary)),
                       r(loo),r(loo-primary),r(div(loo,primary)),
                       r(lot),r(lot-primary),r(div(lot,primary))])
    agg=[len(per_id),agg4([p[11] for p in per_id]),agg4([p[12] for p in per_id]),agg4([p[8] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[11]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[11]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[11]<0),
           sorted(p[0] for p in per_id if 0<=p[11]<0.01),
           sorted(p[0] for p in per_id if p[11]>=0.01)]
    top_elig=[[p[0],p[1],p[5],p[11],p[8]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[5],p[11],p[8]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestHwInterfaceCheckIdentChaoShen(unittest.TestCase):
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
        self.assertEqual(self.indices, [[0.92, 0.08, 3.978791107857, 5.740182200038, 1.727967022788, 53.452376994984, 0.90597249144, 0.975782849966, 0.024217150034, 4.077537443906, 0.098746336049, 0.92, 1.0], [[0.5, 0.46, 2.90861613521, 18.331412809102, 0.713326652477, -1.070174972647, 0.731030118537], [0.75, 0.69, 3.440121825441, 31.190757764682, 0.843676329835, -0.538669282416, 0.864614837066], [0.9, 0.828, 3.763943038222, 43.118107574632, 0.923092207, -0.214848069635, 0.946001671409], [1.0, 0.92, 3.978791107857, 53.452376994984, 0.975782849966, 0.0, 1.0]], [0.531505690231, 1.182734903997, 0.323821212781, 1.094130739902, 0.214848069635, 1.057080584763], [['no_detection', 3.550246349698, 34.821894794333, 0.870683935718, -0.428544758159, 0.892292722452], ['no_coverage_shannon', 3.775581814646, 43.622881365092, 0.925946571083, -0.203209293211, 0.948926875601]], [[1, 0.915, 3.967153851006, -0.011637256851, 0.997075177727], [-1, 0.925, 3.990423159286, 0.011632051429, 1.00292351398]], [3.775581814646, 3.920581814646, 3.975042579591, 0.03045, 0.96955, 32.840722495895, 3.491669284826, 0.08, 68.142857142857, 67.0, 1.75, 0.82622605655, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 10.94687161743, 4.171930009001, 0.295], [0.203209293211, 0.058209293211, 0.003748528266, 3.948341107857, 3.009241107857, -28.861931388038, 0.487121823031, 3.898791107857, 1.053821981137, 1.014847105854, 1.000943015877, 130.666374642268, 4.103750304633, 0.121154189234, 1.139509725376, 49.734888848213, -14.690480147873, -13.547623005016, 51.702376994984, 52.626150938434, -17.956651481306, -55.831073709241, -21.814078154107, -6.547623005016, -21.467623005016, -23.517271246222, -13.906354827265, -10.678057787625, 42.505505377554, 49.280446985983, 53.157376994984, 0.784416433889, 0.797796671567, 30.544215425705, 64.694615440003, 0.748538078945, 0.489116848439, 0.710175295078, 0.890872949916, 0.713459383275, 0.69446045573, 0.793547852653, 0.833494692125, 4.882890643376, 12.81238584532, 181.194498288081], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.657605839929, 0.165277799739], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.71675302643, 0.180143417184], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.567173375844, 0.142549171462], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.67816802989, 0.170445748848], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.087596452419, 0.022015846031], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.298352902433, 0.074985817135], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.221582970941, 0.055691028992], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.24318080262, 0.061119268649], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.131865269584, 0.033142043905], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.0], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.376512437768, 0.094629858055]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['__file__', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['append', 9, 0.045, 0.0414, 0.999787438341, 0.131865269584, 0.033142043905, 3.982461404987, 0.00367029713, 1.0009224654, 3.972885479765, -0.005905628092, 0.998515723009], ['args', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['argv', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['check', 5, 0.025, 0.023, 0.990473952477, 0.087596452419, 0.022015846031, 3.980482910466, 0.001691802609, 1.000425205185, 3.960653604094, -0.018137503763, 0.99544145363], ['cols', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['contract', 6, 0.03, 0.0276, 0.996293277841, 0.099450967478, 0.024995272378, 3.980874660183, 0.002083552326, 1.000523664668, 3.962822189779, -0.015968918078, 0.995986489955], ['errors', 15, 0.075, 0.069, 0.999999383496, 0.184481879166, 0.046366314332, 3.984891859893, 0.006100752036, 1.001533318003, 4.007713924612, 0.028922816755, 1.00726924736], ['freeze', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['get', 16, 0.08, 0.0736, 0.999999771067, 0.192030558601, 0.048263543724, 3.985200052515, 0.006408944658, 1.001610776863, 4.015129457352, 0.036338349495, 1.009133012644], ['good', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['i', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['isinstance', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['items', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['json', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['key', 8, 0.04, 0.0368, 0.99944627417, 0.12159040131, 0.030559634325, 3.981934992085, 0.003143884228, 1.000790160665, 3.968924451981, -0.009866655876, 0.997520187512], ['limits', 7, 0.035, 0.0322, 0.998564102119, 0.11079148547, 0.027845514496, 3.981390961416, 0.002599853559, 1.000653428011, 3.965566877988, -0.013224229869, 0.996676319638], ['missing', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['parent', 6, 0.03, 0.0276, 0.996293277841, 0.099450967478, 0.024995272378, 3.980874660183, 0.002083552326, 1.000523664668, 3.962822189779, -0.015968918078, 0.995986489955], ['path', 8, 0.04, 0.0368, 0.99944627417, 0.12159040131, 0.030559634325, 3.981934992085, 0.003143884228, 1.000790160665, 3.968924451981, -0.009866655876, 0.997520187512], ['print', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['resolve', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['suction', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['sys', 3, 0.015, 0.0138, 0.937913148182, 0.063019263983, 0.015838796829, 3.980905476689, 0.002114368832, 1.000531409862, 3.957331274731, -0.021459833127, 0.994606443881], ['v', 7, 0.035, 0.0322, 0.998564102119, 0.11079148547, 0.027845514496, 3.981390961416, 0.002599853559, 1.000653428011, 3.965566877988, -0.013224229869, 0.996676319638], ['walk', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241], ['want', 6, 0.03, 0.0276, 0.996293277841, 0.099450967478, 0.024995272378, 3.980874660183, 0.002083552326, 1.000523664668, 3.962822189779, -0.015968918078, 0.995986489955], ['x', 4, 0.02, 0.0184, 0.975626946388, 0.075352003321, 0.018938416539, 3.980393914205, 0.001602806348, 1.000402837521, 3.958927081745, -0.019864026112, 0.995007522241]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.014647766361, -0.019864026112, -0.021459833127, 0.036338349495], [0.99631853848, 0.995007522241, 0.994606443881, 1.009133012644], [0.002381534676, 0.002114368832, 0.001602806348, 0.006408944658]])
        self.assertEqual(self.bands, [[], ['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'limits', 'missing', 'parent', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['append', 'key', 'path'], [], ['errors', 'get']])
        self.assertEqual(self.band_counts, [0, 24, 3, 0, 2])
        self.assertEqual(self.top_elig, [['get', 16, 0.192030558601, 0.036338349495, 0.006408944658], ['errors', 15, 0.184481879166, 0.028922816755, 0.006100752036], ['append', 9, 0.131865269584, -0.005905628092, 0.00367029713], ['key', 8, 0.12159040131, -0.009866655876, 0.003143884228], ['path', 8, 0.12159040131, -0.009866655876, 0.003143884228], ['limits', 7, 0.11079148547, -0.013224229869, 0.002599853559], ['v', 7, 0.11079148547, -0.013224229869, 0.002599853559], ['contract', 6, 0.099450967478, -0.015968918078, 0.002083552326], ['parent', 6, 0.099450967478, -0.015968918078, 0.002083552326], ['want', 6, 0.099450967478, -0.015968918078, 0.002083552326]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['cols', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['freeze', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['isinstance', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['items', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['json', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['missing', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['resolve', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['sys', 3, 0.063019263983, -0.021459833127, 0.002114368832], ['Path', 4, 0.075352003321, -0.019864026112, 0.001602806348]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-chao-shen" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

