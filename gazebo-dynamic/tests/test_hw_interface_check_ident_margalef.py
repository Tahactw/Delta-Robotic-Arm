"""Identifier-margalef parity for hw_interface_check.py (Issue #5479, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, V1/V2 counts at f_i==1/2, mu=N/V
(0.0 if V==0), median type-7 Q(0.5), population std, floats 12dp
(0.0 on zero/non-positive denominator).
Indices [D_Mg=(V-1)/ln(N),(V-1)/log10(N),(V-1)/log2(N),Gleason V/ln(N),
Menhinick V/sqrt(N),TTR V/N,ln(N),log10(N),log2(N),sqrt(N),V1/V,V2/V,
(V-V1)/V,V1/N,2*V2/N]. Pairs: differences then ratios for ordered pairs
(D_Mg,D_Mn),(D_Mg,Gleason),(D_Mg,TTR),(D_Mn,Gleason),(D_Mn,TTR),
(Gleason,TTR).
Sensitivity [dD_Mg/dV=1/ln(N),dD_Mg/dN=-(V-1)/(N*ln(N)**2),
elasticity V/(V-1),elasticity -1/ln(N),one-token FD D_Mg(N+1,V)-D_Mg,
one-type FD D_Mg(N,V+1)-D_Mg,FD_token/FD_type,FD_token-FD_type].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type share,cumulative token share].
Eligible f_i>=3: per-id [id,f_i,f_i/N,D_occ=(V-1)/ln(N-1),delta_occ,
ratio_occ,D_type=(V-2)/ln(N-f_i),delta_type,ratio_type]; aggregate
count + mean/median/min/max of rounded delta_type and ratio_type;
delta_type bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,inf);
top/bottom-10 eligible by delta_type.
Zero identifier-margalef anchors in repo Markdown (code search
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
    def div(a,b): return a/b if b else 0.0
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
    lnN=math.log(total) if total>0 else 0.0
    log10N=math.log10(total) if total>0 else 0.0
    log2N=math.log2(total) if total>0 else 0.0
    sqrtN=math.sqrt(total) if total>0 else 0.0
    d_mg=div(n-1,lnN) if lnN>0 else 0.0
    d_mg10=div(n-1,log10N) if log10N>0 else 0.0
    d_mg2=div(n-1,log2N) if log2N>0 else 0.0
    gleason=div(n,lnN) if lnN>0 else 0.0
    d_mn=div(n,sqrtN)
    ttr_v=div(n,total)
    indices=[r(d_mg),r(d_mg10),r(d_mg2),r(gleason),r(d_mn),r(ttr_v),
             r(lnN),r(log10N),r(log2N),r(sqrtN),
             r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),
             r(div(V1,total)),r(div(2*V2,total))]
    vals=[d_mg,d_mn,gleason,ttr_v]
    pairs=[r(vals[i]-vals[j]) for i in range(4) for j in range(i+1,4)]
    pairs+=[r(div(vals[i],vals[j])) for i in range(4) for j in range(i+1,4)]
    d_dv=div(1,lnN) if lnN>0 else 0.0
    d_dn=-(n-1)/(total*lnN**2) if total>0 and lnN>0 else 0.0
    elast_v=div(n,n-1) if n>1 else 0.0
    elast_n=div(-1,lnN) if lnN>0 else 0.0
    def mg(nn,vv):
        return (vv-1)/math.log(nn) if nn>1 else 0.0
    fd_token=mg(total+1,n)-d_mg if total>0 else 0.0
    fd_type=mg(total,n+1)-d_mg if total>1 else 0.0
    sensitivity=[r(d_dv),r(d_dn),r(elast_v),r(elast_n),r(fd_token),r(fd_type),
                 r(div(fd_token,fd_type)),r(fd_token-fd_type)]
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
    d_occ=mg(total-1,n) if total>2 else 0.0
    per_id=[]
    for v in eligible_ids:
        f=freq[v]
        d_type=mg(total-f,n-1) if total-f>1 else 0.0
        per_id.append([v,f,r(div(f,total)),r(d_occ),r(d_occ-d_mg),
                       r(div(d_occ,d_mg)),r(d_type),r(d_type-d_mg),
                       r(div(d_type,d_mg))])
    deltas=[p[7] for p in per_id]; ratios=[p[8] for p in per_id]
    agg=[len(per_id),agg4(deltas),agg4(ratios)]
    bands=[sorted(p[0] for p in per_id if p[7]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[7]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[7]<0),
           sorted(p[0] for p in per_id if p[7]>=0)]
    top_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(-p[7],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[7],p[8]] for p in sorted(per_id,key=lambda p:(p[7],p[0]))[:10]]
    ttr=r(ttr_v)
    if n==0 or total==0:
        return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
                eligible_ids,[len(singletons),len(exactly_two),len(eligible_ids)],
                agg,bands,[len(b) for b in bands],top_elig,bot_elig,
                ttr,0.0,0.0,0.0,[[],[],[]],[0,0,0],[0.0,0.0,0.0])
    mu=total/n; fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,pairs,sensitivity,spectrum,per_id,singletons,exactly_two,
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


class TestHwInterfaceCheckIdentMargalef(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.pairs,cls.sensitivity,cls.spectrum,cls.per_id,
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

    def test_indices_pairs_sensitivity(self):
        self.assertEqual(self.indices, [10.94687161743, 25.206103401213, 7.587793197573, 11.135610783248, 4.171930009001, 0.295, 5.298317366548, 2.301029995664, 7.643856189775, 14.142135623731, 0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14])
        self.assertEqual(self.pairs, [6.774941608429, -0.188739165818, 10.65187161743, -6.963680774247, 3.876930009001, 10.840610783248, 2.623934628293, 0.983050847458, 37.108039381118, 0.374647613876, 14.142135623731, 37.747833163551])
        self.assertEqual(self.sensitivity, [0.188739165818, -0.010330517087, 1.01724137931, -0.188739165818, -0.010295085339, 0.188739165818, -0.054546629442, -0.199034251157])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845], [10, 0, 0.0, 0.0, 0.966101694915, 0.845], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['__file__', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['append', 9, 0.045, 10.957237854334, 0.010366236904, 1.000946958845, 10.852443381113, -0.094428236317, 0.991373952338], ['args', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['argv', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['check', 5, 0.025, 10.957237854334, 0.010366236904, 1.000946958845, 10.809786605695, -0.137085011734, 0.987477243132], ['cols', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['contract', 6, 0.03, 10.957237854334, 0.010366236904, 1.000946958845, 10.820336895733, -0.126534721697, 0.988441015286], ['errors', 15, 0.075, 10.957237854334, 0.010366236904, 1.000946958845, 10.918795942256, -0.028075675173, 0.997435278666], ['freeze', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['get', 16, 0.08, 10.957237854334, 0.010366236904, 1.000946958845, 10.930144233672, -0.016727383758, 0.998471948485], ['good', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['i', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['isinstance', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['items', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['json', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['key', 8, 0.04, 10.957237854334, 0.010366236904, 1.000946958845, 10.841664322382, -0.105207295048, 0.990389282096], ['limits', 7, 0.035, 10.957237854334, 0.010366236904, 1.000946958845, 10.830962483821, -0.115909133609, 0.989411665939], ['missing', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['parent', 6, 0.03, 10.957237854334, 0.010366236904, 1.000946958845, 10.820336895733, -0.126534721697, 0.988441015286], ['path', 8, 0.04, 10.957237854334, 0.010366236904, 1.000946958845, 10.841664322382, -0.105207295048, 0.990389282096], ['print', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['resolve', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['suction', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['sys', 3, 0.015, 10.957237854334, 0.010366236904, 1.000946958845, 10.788908194085, -0.157963423345, 0.98556999398], ['v', 7, 0.035, 10.957237854334, 0.010366236904, 1.000946958845, 10.830962483821, -0.115909133609, 0.989411665939], ['walk', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015], ['want', 6, 0.03, 10.957237854334, 0.010366236904, 1.000946958845, 10.820336895733, -0.126534721697, 0.988441015286], ['x', 4, 0.02, 10.957237854334, 0.010366236904, 1.000946958845, 10.799310678164, -0.147560939266, 0.986520264015]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [-0.132685261824, -0.147560939266, -0.157963423345, -0.016727383758], [0.987879161604, 0.986520264015, 0.98556999398, 0.998471948485]])
        self.assertEqual(self.bands, [['Path', '__file__', 'args', 'argv', 'check', 'cols', 'contract', 'freeze', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'], ['append', 'errors', 'get'], [], []])
        self.assertEqual(self.band_counts, [26, 3, 0, 0])
        self.assertEqual(self.top_elig, [['get', 16, -0.016727383758, 0.998471948485], ['errors', 15, -0.028075675173, 0.997435278666], ['append', 9, -0.094428236317, 0.991373952338], ['key', 8, -0.105207295048, 0.990389282096], ['path', 8, -0.105207295048, 0.990389282096], ['limits', 7, -0.115909133609, 0.989411665939], ['v', 7, -0.115909133609, 0.989411665939], ['contract', 6, -0.126534721697, 0.988441015286], ['parent', 6, -0.126534721697, 0.988441015286], ['want', 6, -0.126534721697, 0.988441015286]])
        self.assertEqual(self.bot_elig, [['__file__', 3, -0.157963423345, 0.98556999398], ['cols', 3, -0.157963423345, 0.98556999398], ['freeze', 3, -0.157963423345, 0.98556999398], ['isinstance', 3, -0.157963423345, 0.98556999398], ['items', 3, -0.157963423345, 0.98556999398], ['json', 3, -0.157963423345, 0.98556999398], ['missing', 3, -0.157963423345, 0.98556999398], ['resolve', 3, -0.157963423345, 0.98556999398], ['sys', 3, -0.157963423345, 0.98556999398], ['Path', 4, -0.147560939266, 0.986520264015]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-margalef" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

