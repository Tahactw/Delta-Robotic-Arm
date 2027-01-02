"""Identifier-basharin parity for hw_interface_check.py (Issue #6019, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers: Name.id, arg.arg, FunctionDef/AsyncFunctionDef/ClassDef.name,
Attribute.attr, keyword.arg (skip None), ordered by (lineno, col_offset)
of owning node, collection order tie-break, distinct case-sensitively.
N=total, V=distinct, f_i freq, p_i=f_i/N, V_k counts at f_i==k,
mu=N/V (0.0 if V==0), median type-7 Q(0.5), population std,
floats 12dp (0.0 on zero/non-positive denominator unless fallback stated).
Plugin H=-sum p_i ln p_i (nats); M2=sum p_i (ln p_i)^2; A=M2-H^2;
T1=A/N; T2=(V-1)/(2N^2); primary Basharin Var_b=T1+T2, sd_b=sqrt(Var_b).
Indices [core,intervals,variants,sens,comparators,pairs_vs,shares]:
core [H,H/ln2,H/ln10,M2,A,T1,T2,Var_b,sd_b,CV sd_b/H,T1/Var_b,
T2/Var_b,T2/T1,exp(H),evenness H/lnV,redundancy 1-evenness,gap lnV-H,
gap/sd_b,H_mm=H+(V-1)/(2N),exp(H_mm),H_mm/lnV,lnV-H_mm,(H_mm-H)/sd_b,lnV].
intervals rows [centre label,centre,z,lower,upper,width,width/H,
exp(lower),exp(upper),diffs of lower/upper/width/exp(lower)/exp(upper)
vs 95% H interval,ratios vs same] centres H,H_mm and
z=1.6448536269514722,1.959963984540054,2.5758293035489004.
variants/sens rows [label,Var,sd,Var-Var_b,Var/Var_b,sd-sd_b,sd/sd_b]:
T1-only,T2-only,no-(V-1) T2 with V,half/double/quadruple N and
N+1,max(N-1,1) in A/N'+(V-1)/(2N'^2) (A,V fixed),richness-substituted
T1+(S-1)/(2N^2) for S in Chao1 classic V+V_1^2/(2V_2) if V_2>0 else
V+V_1(V_1-1)/2, Chao1_bc V+V_1(V_1-1)/(2(V_2+1)), jack1 V+V_1(N-1)/N,
jack2 V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)), bootstrap V+sum(1-p_i)^N,
Good-Turing V/C C=1-V_1/N (V if C<=0), Zelterman V/q_z
q_z=1-exp(-2V_2/V_1) (V if q_z<=0), Chao-Bunge S_cb(10)=V+A10^2/B10
A10=sum k<=10 kV_k B10=sum k<=10 k(k-1)V_k (unseen 0 if B10<=0),
Chao-Lee V/C+N(1-C)/C*max(gamma2_raw,0) gamma2_raw=(V/C)P/(N(N-1))-1
P=sum f_i(f_i-1) (V if C<=0), Efron-Thisted/Good-Toulmin
S_10(1.0)=V+sum k<=10 (-1)^(k+1)V_k. sens: V+1, max(V-1,1) in T2,
and V_1+1 only via Chao1/Chao1_bc/Good-Turing T2 variants.
comparators [Grassberger H_g=lnN-(1/N)sum f_i G(f_i) with digamma psi
recurrence to x>=20 then lnx-1/(2x)-1/(12x^2)+1/(120x^4)-1/(252x^6),
G(k)=psi(k)+0.5(-1)^k(psi((k+1)/2)-psi(k/2)), Panzeri-Treves
H+(V-1)/(2N)+(1/(12N^2))(1-sum 1/p_i), Chao-Shen
sum -q_i ln q_i/(1-(1-q_i)^N) q_i=C p_i, jackknife entropy
N*H-(N-1)*mean delete-one-occurrence H, Simpson D=sum p_i^2,
Gini-Simpson 1-D, Renyi-2 -lnD, Berger-Parker max p_i, richness list
above then Margalef (V-1)/lnN, Menhinick V/sqrtN, TTR].
pairs_vs: entropy comparators [H_g,H_pt,H_cs,H_jack,Renyi-2] diffs
then ratios vs H, diffs then ratios vs H_mm, (comp-H)/sd_b; richness
comparators diffs then ratios vs exp(H). shares
[V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10 and f_i>10: [k,V_k,type share,token share,cumulative
type,token,entropy term share V_k(k/N)(-ln(k/N))/H (f_i>10 per type),
cumulative,second-moment term share V_k(k/N)(ln(k/N))^2/M2,cumulative,
A-contribution share (m2term-H*entropyterm)/A (0.0 if A==0),cumulative],
cumulative full totals at f_i>10.
Eligible f_i>=3: per-id [id,f_i,p_i,-p_i ln p_i,share of H,
p_i(ln p_i)^2,share of M2,A-contribution,share of A,loo H,delta,ratio,
loo Var_b,delta,ratio,loo sd_b,delta,ratio,lot H,delta,ratio,
lot Var_b,delta,ratio,lot sd_b,delta,ratio] loo=remove one occurrence
(N,V,spectrum rebuilt), lot=exclude type (rebuilt).
Aggregate count + mean/median/min/max of rounded lot Var_b delta,
lot sd_b delta, lot H delta, loo Var_b delta; lot Var_b delta bands
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),[0,0.0001),[0.0001,0.001),
[0.001,inf); top/bottom-10 eligible by f_i incl lot/loo Var_b delta.
Zero identifier-basharin anchors in repo Markdown (code search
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
        v=round(float(x),12); return 0.0 if v==0 else v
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
        c=collections.Counter(fr.values()); return {k:c.get(k,0) for k in range(1,11)}
    def psi(x):
        if x<=0: return 0.0
        acc=0.0
        while x<20:
            acc-=1.0/x; x+=1.0
        inv=1.0/x; inv2=inv*inv
        return acc+math.log(x)-0.5*inv-inv2/12.0+inv2*inv2/120.0-inv2*inv2*inv2/252.0
    def G(k):
        return psi(k)+0.5*((-1)**k)*(psi((k+1)/2)-psi(k/2))
    def entropy(fr):
        N=sum(fr.values())
        if N<=0: return 0.0
        return -sum((f/N)*math.log(f/N) for f in fr.values() if f>0)
    def bash(fr):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return (0.0,0.0,0.0,0.0,0.0)
        H=entropy(fr)
        M2=sum((f/N)*(math.log(f/N)**2) for f in fr.values())
        A=M2-H*H; Var=A/N+(V-1)/(2*N*N)
        return (H,M2,A,Var,math.sqrt(Var) if Var>0 else 0.0)
    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H,M2,A,Var,sd=bash(freq)
    T1=div(A,total); T2=(n-1)/(2*total*total) if total>0 else 0.0
    lnV=math.log(n) if n>1 else 0.0
    Hmm=H+div(n-1,2*total)
    core=[r(H),r(div(H,math.log(2))),r(div(H,math.log(10))),r(M2),r(A),
          r(T1),r(T2),r(Var),r(sd),r(div(sd,H)),r(div(T1,Var)),r(div(T2,Var)),
          r(div(T2,T1)),r(math.exp(H)),r(div(H,lnV)),
          r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),r(div(lnV-H,sd)),
          r(Hmm),r(math.exp(Hmm)),r(div(Hmm,lnV)),r(lnV-Hmm),
          r(div(Hmm-H,sd)),r(lnV)]
    zs=[1.6448536269514722,1.959963984540054,2.5758293035489004]
    ref=[H-zs[1]*sd,H+zs[1]*sd,2*zs[1]*sd,math.exp(H-zs[1]*sd),math.exp(H+zs[1]*sd)]
    intervals=[]
    for label,centre in [("H",H),("H_mm",Hmm)]:
        for z in zs:
            lo,hi,w=centre-z*sd,centre+z*sd,2*z*sd
            vals=[lo,hi,w,math.exp(lo),math.exp(hi)]
            intervals.append([label,r(centre),r(z),r(lo),r(hi),r(w),r(div(w,H)),
                              r(math.exp(lo)),r(math.exp(hi))]
                             +[r(v-ref[i]) for i,v in enumerate(vals)]
                             +[r(div(v,ref[i])) for i,v in enumerate(vals)])
    # richness estimators (shared definitions, see docstring)
    def richness(V,V1x,V2x,fr,N):
        C=1-div(V1x,N) if N>0 else 0.0
        Sc=V+(V1x*V1x/(2*V2x) if V2x>0 else V1x*(V1x-1)/2)
        Sbc=V+V1x*(V1x-1)/(2*(V2x+1))
        jack1=V+V1x*(N-1)/N if N>0 else float(V)
        jack2=V+V1x*(2*N-3)/N-V2x*(N-2)**2/(N*(N-1)) if N>1 else float(V)
        boot=V+sum((1-div(f,N))**N for f in fr.values()) if N>0 else float(V)
        GT=div(V,C) if C>0 else float(V)
        lam=div(2*V2x,V1x); qz=1-math.exp(-lam) if lam>0 else 0.0
        Sz=V/qz if qz>0 else float(V)
        Vkx=vk_of(fr)
        A10=sum(k*Vkx[k] for k in range(1,11)); B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
        Scb=V+(A10*A10/B10 if B10>0 else 0.0)
        P=sum(f*(f-1) for f in fr.values())
        if C<=0: Scl=float(V)
        else:
            g2raw=(V/C)*P/(N*(N-1))-1 if N>1 else 0.0
            Scl=V/C+N*(1-C)/C*max(g2raw,0.0)
        U10=sum(((-1)**(k+1))*Vkx[k] for k in range(1,11)); S10=V+U10
        return [Sc,Sbc,jack1,jack2,boot,GT,Sz,Scb,Scl,S10,S10]
    rich=richness(n,V1,V2,freq,total)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    def vrow(label,var):
        s=math.sqrt(var) if var>0 else 0.0
        return [label,r(var),r(s),r(var-Var),r(div(var,Var)),r(s-sd),r(div(s,sd))]
    variants=[vrow("T1-only",T1),vrow("T2-only",T2),
              vrow("no-(V-1)",T1+div(n,2*total*total))]
    for label,Np in [("half-N",total/2),("double-N",2*total),("quadruple-N",4*total),
                     ("N+1",total+1),("max(N-1,1)",max(total-1,1))]:
        variants.append(vrow(label,div(A,Np)+(n-1)/(2*Np*Np) if Np>0 else 0.0))
    rich_labels=["Chao1","Chao1_bc","jack1","jack2","bootstrap","GoodTuring",
                 "Zelterman","ChaoBunge","ChaoLee","EfronThisted","GoodToulmin"]
    for label,S in zip(rich_labels,rich):
        variants.append(vrow("rich-"+label,T1+div(S-1,2*total*total)))
    sens=[vrow("V+1",T1+div(n,2*total*total)),
          vrow("max(V-1,1)",T1+div(max(n-1,1)-1,2*total*total))]
    rich_p=richness(n,V1+1,V2,freq,total)
    for label,S in [("V1+1-Chao1",rich_p[0]),("V1+1-Chao1_bc",rich_p[1]),
                    ("V1+1-GoodTuring",rich_p[5])]:
        sens.append(vrow(label,T1+div(S-1,2*total*total)))
    # entropy comparators
    Hg=(math.log(total)-sum(f*G(f) for f in freq.values())/total) if total>0 else 0.0
    B1=div(n-1,2*total)
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    C=1-div(V1,total) if total>0 else 0.0
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    D=sum(div(f,total)**2 for f in freq.values())
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(D) if D>0 else 0.0
    ent_comp=[Hg,Hpt,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=[r(Hg),r(Hpt),r(Hcs),r(Hjack),r(D),r(1-D),r(renyi2),r(BP)]+[r(x) for x in rich_all]
    eff=math.exp(H)
    pairs_vs=([r(x-H) for x in ent_comp]+[r(div(x,H)) for x in ent_comp]
              +[r(x-Hmm) for x in ent_comp]+[r(div(x,Hmm)) for x in ent_comp]
              +[r(div(x-H,sd)) for x in ent_comp]
              +[r(x-eff) for x in rich_all]+[r(div(x,eff)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),r(div(2*V2,total))]
    indices=[core,intervals,variants,sens,comparators,pairs_vs,shares]
    spectrum=[];cum=[0,0,0.0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        m2t=v*p*(math.log(p)**2) if p>0 else 0.0
        ac=m2t-H*term
        cum[0]+=v;cum[1]+=k*v;cum[2]+=term;cum[3]+=m2t;cum[4]+=ac
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(m2t,M2)),r(div(cum[3],M2)),
                         r(div(ac,A)) if A!=0 else 0.0,
                         r(div(cum[4],A)) if A!=0 else 0.0])
    gt=[f for f in freq.values() if f>10]
    v_gt=len(gt);tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    m2_gt=sum(div(f,total)*(math.log(div(f,total))**2) for f in gt)
    ac_gt=m2_gt-H*term_gt
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(m2_gt,M2)),r(div(cum[3]+m2_gt,M2)),
                     r(div(ac_gt,A)) if A!=0 else 0.0,
                     r(div(cum[4]+ac_gt,A)) if A!=0 else 0.0])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total); term=-p*math.log(p) if p>0 else 0.0
        m2t=p*(math.log(p)**2) if p>0 else 0.0
        ac=m2t-H*term
        loo_fr=dict(freq); loo_fr[v]=f-1
        if loo_fr[v]==0: del loo_fr[v]
        lH,_,_,lVar,lsd=bash(loo_fr)
        lot_fr={x:fx for x,fx in freq.items() if x!=v}
        tH,_,_,tVar,tsd=bash(lot_fr)
        per_id.append([v,f,r(p),r(term),r(div(term,H)),r(m2t),r(div(m2t,M2)),
                       r(ac),r(div(ac,A)) if A!=0 else 0.0,
                       r(lH),r(lH-H),r(div(lH,H)),r(lVar),r(lVar-Var),r(div(lVar,Var)),
                       r(lsd),r(lsd-sd),r(div(lsd,sd)),
                       r(tH),r(tH-H),r(div(tH,H)),r(tVar),r(tVar-Var),r(div(tVar,Var)),
                       r(tsd),r(tsd-sd),r(div(tsd,sd))])
    agg=[len(per_id),agg4([p[22] for p in per_id]),agg4([p[25] for p in per_id]),
         agg4([p[19] for p in per_id]),agg4([p[13] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[22]<-0.001),
           sorted(p[0] for p in per_id if -0.001<=p[22]<-0.0001),
           sorted(p[0] for p in per_id if -0.0001<=p[22]<0),
           sorted(p[0] for p in per_id if 0<=p[22]<0.0001),
           sorted(p[0] for p in per_id if 0.0001<=p[22]<0.001),
           sorted(p[0] for p in per_id if p[22]>=0.001)]
    top_elig=[[p[0],p[1],p[22],p[13]] for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[22],p[13]] for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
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


class TestHwInterfaceCheckIdentBasharin(unittest.TestCase):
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
        self.assertEqual(self.indices, [[3.775581814646, 5.447013160461, 1.639714348075, 14.859347293425, 0.604329254338, 0.003021646272, 0.000725, 0.003746646272, 0.061209854367, 0.01621203231, 0.80649360857, 0.19350639143, 0.239935430826, 43.622881365092, 0.925946571083, 0.074053428917, 0.301955629259, 4.933121184159, 3.920581814646, 50.429777027154, 0.961507250045, 0.156955629259, 2.368899607725, 4.077537443906], [['H', 3.775581814646, 1.644853626951, 3.674900563685, 3.876263065608, 0.201362501923, 0.05333284029, 39.44473442314, 48.243594650152, 0.019287859098, -0.019287859098, -0.038575718195, 0.753514280911, -0.939547457996, 1.005276231553, 0.99504874677, 0.839226455142, 1.019475071557, 0.980896961485], ['H', 3.775581814646, 1.95996398454, 3.655612704587, 3.895550924705, 0.239938220118, 0.063549998887, 38.691220142229, 49.183142108148, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0], ['H', 3.775581814646, 2.575829303549, 3.617915678101, 3.933247951192, 0.315332273091, 0.083518855788, 37.259825360073, 51.072589852556, -0.037697026487, 0.037697026487, 0.075394052973, -1.431394782156, 1.889447744408, 0.989687904728, 1.009676943574, 1.314222773412, 0.963004661603, 1.038416572497], ['H_mm', 3.920581814646, 1.644853626951, 3.819900563685, 4.021263065608, 0.201362501923, 0.05333284029, 45.599673831863, 55.771504427547, 0.164287859098, 0.125712140902, -0.038575718195, 6.908453689634, 6.588362319399, 1.044941264946, 1.032270696323, 0.839226455142, 1.178553523622, 1.133955701832], ['H_mm', 3.920581814646, 1.95996398454, 3.800612704587, 4.040550924705, 0.239938220118, 0.063549998887, 44.728581506368, 56.857658467135, 0.145, 0.145, 0.0, 6.037361364139, 7.674516358986, 1.039665033393, 1.037221949553, 1.0, 1.156039570268, 1.156039570268], ['H_mm', 3.920581814646, 2.575829303549, 3.762915678101, 4.078247951192, 0.315332273091, 0.083518855788, 43.073832497521, 59.041934825624, 0.107302973513, 0.182697026487, 0.075394052973, 4.382612355292, 9.858792717476, 1.029352938121, 1.046898893126, 1.314222773412, 1.113271495166, 1.200450648228]], [['T1-only', 0.003021646272, 0.054969503106, -0.000725, 0.80649360857, -0.006240351262, 0.898049892027], ['T2-only', 0.000725, 0.026925824036, -0.003021646272, 0.19350639143, -0.034284030332, 0.439893613764], ['no-(V-1)', 0.003759146272, 0.061311877085, 1.25e-05, 1.003336317094, 0.000102022718, 1.001666769487], ['half-N', 0.008943292543, 0.094568982988, 0.005196646272, 2.387012782861, 0.03335912862, 1.544996046228], ['double-N', 0.001692073136, 0.041134816589, -0.002054573136, 0.451623402142, -0.020075037778, 0.672029316431], ['quadruple-N', 0.000800724068, 0.028297068186, -0.002945922204, 0.213717551607, -0.032912786181, 0.462295956728], ['N+1', 0.00372441722, 0.061028003576, -2.2229051e-05, 0.9940669469, -0.000181850792, 0.997029060208], ['max(N-1,1)', 0.003769135164, 0.061393282724, 2.2488892e-05, 1.006002405957, 0.000183428356, 1.002996712834], ['rich-Chao1', 0.003860931986, 0.062136398238, 0.000114285714, 1.03050347057, 0.00092654387, 1.015137168352], ['rich-Chao1_bc', 0.003846646272, 0.062021337229, 0.0001, 1.026690536749, 0.000811482862, 1.01325738919], ['rich-jack1', 0.003945646272, 0.062814379498, 0.000199, 1.053114168131, 0.00160452513, 1.026213510012], ['rich-jack2', 0.003971266875, 0.063017988501, 0.000224620603, 1.059952444594, 0.001808134133, 1.029539918893], ['rich-bootstrap', 0.003851130419, 0.062057476741, 0.000104484148, 1.02788737986, 0.000847622374, 1.013847809022], ['rich-GoodTuring', 0.003810776706, 0.061731488776, 6.4130435e-05, 1.017116757263, 0.000521634408, 1.008522065828], ['rich-Zelterman', 0.003901759128, 0.062464062689, 0.000155112856, 1.041400453821, 0.001254208322, 1.020490300699], ['rich-ChaoBunge', 0.004375189405, 0.066145214532, 0.000628543134, 1.167761536111, 0.004935360165, 1.080630156951], ['rich-ChaoLee', 0.003949976961, 0.062848842162, 0.000203330689, 1.054270052367, 0.001638987794, 1.026776534776], ['rich-EfronThisted', 0.003759146272, 0.061311877085, 1.25e-05, 1.003336317094, 0.000102022718, 1.001666769487], ['rich-GoodToulmin', 0.003759146272, 0.061311877085, 1.25e-05, 1.003336317094, 0.000102022718, 1.001666769487]], [['V+1', 0.003759146272, 0.061311877085, 1.25e-05, 1.003336317094, 0.000102022718, 1.001666769487], ['max(V-1,1)', 0.003734146272, 0.061107661317, -1.25e-05, 0.996663682906, -0.00010219305, 0.998330447751], ['V1+1-Chao1', 0.003875664129, 0.062254832173, 0.000129017857, 1.034435558573, 0.001044977805, 1.01707205181], ['V1+1-Chao1_bc', 0.003859979605, 0.062128734133, 0.000113333333, 1.030249274982, 0.000918879766, 1.015011958049], ['V1+1-GoodTuring', 0.003815157201, 0.06176695881, 6.8510929e-05, 1.018285934672, 0.000557104443, 1.009101548246]], [3.945541128871, 3.908198067953, 3.978791107857, 3.975042579591, 0.03045, 0.96955, 3.491669284826, 0.08, 68.142857142857, 67.0, 74.92, 76.969648241206, 67.358731822249, 64.130434782609, 71.40902847629, 109.283450704225, 75.266455149091, 60.0, 60.0, 10.94687161743, 4.171930009001, 0.295], [0.169959314224, 0.132616253307, 0.203209293211, 0.199460764945, -0.28391252982, 1.045015396982, 1.035124719796, 1.053821981137, 1.052829146536, 0.924802972427, 0.024959314224, -0.012383746693, 0.058209293211, 0.054460764945, -0.42891252982, 1.006366227107, 0.996841349759, 1.014847105854, 1.013890990552, 0.890599775723, 2.776665881346, 2.166583382321, 3.319878723952, 3.258638123001, -4.638346762198, 24.519975777765, 23.377118634908, 31.297118634908, 33.346766876114, 23.735850457157, 20.507553417517, 27.786147111198, 65.660569339133, 31.643573783999, 16.377118634908, 16.377118634908, -32.676009747662, -39.450951356091, -43.327881365092, 1.562089779732, 1.535891209002, 1.717447304156, 1.764432926771, 1.544114687393, 1.470110015106, 1.636962672838, 2.50518643621, 1.725389355168, 1.375424963286, 1.375424963286, 0.250943341542, 0.095636277991, 0.006762506069], [0.271186440678, 0.237288135593, 0.728813559322, 0.08, 0.14]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 16, 0.271186440678, 0.08, 0.271186440678, 0.08, 0.112264919722, 0.112264919722, 0.151135397066, 0.151135397066, 1.068018622153, 1.068018622153], [2, 14, 0.237288135593, 0.14, 0.508474576271, 0.22, 0.170761450205, 0.283026369927, 0.199811127854, 0.35094652492, 0.885039711332, 1.953058333485], [3, 9, 0.152542372881, 0.135, 0.661016949153, 0.355, 0.150164984722, 0.433191354649, 0.160240253023, 0.511186777943, 0.397897342016, 2.350955675501], [4, 9, 0.152542372881, 0.18, 0.813559322034, 0.535, 0.186504802583, 0.619696157232, 0.185385418666, 0.696572196609, 0.158981206373, 2.509936881874], [5, 1, 0.016949152542, 0.025, 0.830508474576, 0.56, 0.024425900664, 0.644122057896, 0.022894396635, 0.719466593244, -0.013230972773, 2.496705909101], [6, 3, 0.050847457627, 0.09, 0.881355932203, 0.65, 0.083587173117, 0.727709231013, 0.074474021234, 0.793940614478, -0.140488507149, 2.356217401953], [7, 2, 0.033898305085, 0.07, 0.915254237288, 0.72, 0.062154263037, 0.78986349405, 0.052943401557, 0.846884016035, -0.164323916888, 2.191893485064], [8, 2, 0.033898305085, 0.08, 0.949152542373, 0.8, 0.068204075195, 0.858067569245, 0.055782593253, 0.902666609288, -0.237217369729, 1.954676115335], [9, 1, 0.016949152542, 0.045, 0.966101694915, 0.845, 0.036960972471, 0.895028541716, 0.029123415274, 0.931790024562, -0.155750175451, 1.798925939884], [10, 0, 0.0, 0.0, 0.966101694915, 0.845, 0.0, 0.895028541716, 0.0, 0.931790024562, 0.0, 1.798925939884], ['>10', 2, 0.033898305085, 0.155, 1.0, 1.0, 0.104971458284, 1.0, 0.068209975438, 1.0, -0.798925939884, 1.0]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['Path', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['__file__', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['append', 9, 0.045, 0.139549175515, 0.036960972471, 0.432754941929, 0.029123415274, -0.094124387393, -0.155750175451, 3.778693661319, 0.003111846672, 1.000824203216, 0.003743280958, -3.365314e-06, 0.999101779587, 0.061182358221, -2.7496146e-05, 0.999550788898, 3.761320081532, -0.014261733114, 0.996222639632, 0.003976823583, 0.000230177311, 1.06143555978, 0.063062061358, 0.00185220699, 1.030259947673], ['args', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['argv', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['check', 5, 0.025, 0.092221986353, 0.024425900664, 0.340195790675, 0.022894396635, -0.00799586391, -0.013230972773, 3.77549026059, -9.1554056e-05, 0.999975751007, 0.003785205176, 3.8558904e-05, 1.010291578406, 0.061524021126, 0.000314166759, 1.005132617323, 3.752487144112, -0.023094670535, 0.993883149229, 0.003927082199, 0.000180435927, 1.048159317471, 0.062666435984, 0.001456581617, 1.023796521517], ['cols', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['contract', 6, 0.03, 0.10519673692, 0.027862391039, 0.368878448618, 0.024824673745, -0.028300438256, -0.046829502383, 3.776502095442, 0.000920280796, 1.000243745426, 0.003774202411, 2.7556139e-05, 1.007354881484, 0.061434537607, 0.000224683239, 1.003670703709, 3.753442934502, -0.022138880145, 0.99413629972, 0.003956801399, 0.000210155127, 1.056091531513, 0.062903111204, 0.001693256836, 1.027663141069], ['errors', 15, 0.075, 0.194270037408, 0.051454331265, 0.503211299129, 0.033864966556, -0.230271121241, -0.38103586677, 3.781379397697, 0.005797583051, 1.001535546926, 0.003692191461, -5.445481e-05, 0.985465718841, 0.06076340561, -0.000446448757, 0.9927062601, 3.793726866355, 0.018145051709, 1.004805895515, 0.003698540257, -4.8106014e-05, 0.987160246595, 0.06081562511, -0.000394229258, 0.993559382521], ['freeze', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['get', 16, 0.08, 0.202058291545, 0.053517127019, 0.510344414774, 0.034345008882, -0.25254319628, -0.417890073114, 3.781714654669, 0.006132840023, 1.001624343035, 0.003684794987, -6.1851285e-05, 0.983491560166, 0.060702512198, -0.00050734217, 0.991711429886, 3.800883090084, 0.025301275438, 1.006701291796, 0.003609354955, -0.000137291317, 0.963356210595, 0.060077907376, -0.001131946991, 0.981507111841], ['good', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['i', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['isinstance', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['items', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['json', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['key', 8, 0.04, 0.128755032995, 0.034102037597, 0.414446463037, 0.027891296626, -0.071678698082, -0.118608684865, 3.778063874522, 0.002482059876, 1.000657397985, 0.003753158706, 6.512435e-06, 1.001738203772, 0.06126302887, 5.3174503e-05, 1.000868724545, 3.757955903033, -0.017625911613, 0.995331603849, 0.003981748351, 0.000235102079, 1.062750006858, 0.063101096274, 0.001891241906, 1.030897670411], ['limits', 7, 0.035, 0.117334252612, 0.031077131518, 0.393352195316, 0.026471700779, -0.049652875081, -0.082161958444, 3.777343537527, 0.001761722881, 1.000466609642, 0.003763476292, 1.6830021e-05, 1.004492022871, 0.061347178358, 0.00013732399, 1.002243494801, 3.755302938454, -0.020278876192, 0.994628940071, 0.003975055669, 0.000228409397, 1.060963694101, 0.063048042546, 0.001838188179, 1.030030919002], ['missing', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['parent', 6, 0.03, 0.10519673692, 0.027862391039, 0.368878448618, 0.024824673745, -0.028300438256, -0.046829502383, 3.776502095442, 0.000920280796, 1.000243745426, 0.003774202411, 2.7556139e-05, 1.007354881484, 0.061434537607, 0.000224683239, 1.003670703709, 3.753442934502, -0.022138880145, 0.99413629972, 0.003956801399, 0.000210155127, 1.056091531513, 0.062903111204, 0.001693256836, 1.027663141069], ['path', 8, 0.04, 0.128755032995, 0.034102037597, 0.414446463037, 0.027891296626, -0.071678698082, -0.118608684865, 3.778063874522, 0.002482059876, 1.000657397985, 0.003753158706, 6.512435e-06, 1.001738203772, 0.06126302887, 5.3174503e-05, 1.000868724545, 3.757955903033, -0.017625911613, 0.995331603849, 0.003981748351, 0.000235102079, 1.062750006858, 0.063101096274, 0.001891241906, 1.030897670411], ['print', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['resolve', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['suction', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['sys', 3, 0.015, 0.062995576168, 0.016684998302, 0.264562841118, 0.017804472558, 0.026717889334, 0.04421081578, 3.772513026355, -0.003068788291, 0.99918720122, 0.003805507212, 5.8860941e-05, 1.015710300987, 0.061688793247, 0.00047893888, 1.00782453879, 3.754009446939, -0.021572367707, 0.994286346114, 0.003834625766, 8.7979494e-05, 1.023482199225, 0.061924355191, 0.000714500824, 1.011672970492], ['v', 7, 0.035, 0.117334252612, 0.031077131518, 0.393352195316, 0.026471700779, -0.049652875081, -0.082161958444, 3.777343537527, 0.001761722881, 1.000466609642, 0.003763476292, 1.6830021e-05, 1.004492022871, 0.061347178358, 0.00013732399, 1.002243494801, 3.755302938454, -0.020278876192, 0.994628940071, 0.003975055669, 0.000228409397, 1.060963694101, 0.063048042546, 0.001838188179, 1.030030919002], ['walk', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982], ['want', 6, 0.03, 0.10519673692, 0.027862391039, 0.368878448618, 0.024824673745, -0.028300438256, -0.046829502383, 3.776502095442, 0.000920280796, 1.000243745426, 0.003774202411, 2.7556139e-05, 1.007354881484, 0.061434537607, 0.000224683239, 1.003670703709, 3.753442934502, -0.022138880145, 0.99413629972, 0.003956801399, 0.000210155127, 1.056091531513, 0.062903111204, 0.001693256836, 1.027663141069], ['x', 4, 0.02, 0.078240460109, 0.020722755843, 0.3060784799, 0.020598379852, 0.010675221545, 0.017664578486, 3.774220554363, -0.001361260283, 0.999639456818, 0.003796075217, 4.9428945e-05, 1.013192850764, 0.06161229761, 0.000402443243, 1.00657481131, 3.752594593231, -0.022987221415, 0.993911608186, 0.003886137713, 0.000139491441, 1.037231014413, 0.062338894063, 0.001129039696, 1.018445390982]])
        self.assertEqual(self.singletons, ['__name__', 'count', 'dict', 'dumps', 'ensure_ascii', 'enumerate', 'exit', 'file', 'float', 'isfinite', 'len', 'list', 'math', 'range', 'sorted', 'stderr'])
        self.assertEqual(self.exactly_two, ['EXPECTED', 'PID', 'REQUIRED_SIGNALS', 'bad', 'e', 'exists', 'k', 'loads', 'main', 'names', 'read_text', 's', 'self_test', 'text'])
        self.assertEqual(self.eligible_ids, ['Path', '__file__', 'append', 'args', 'argv', 'check', 'cols', 'contract', 'errors', 'freeze', 'get', 'good', 'i', 'isinstance', 'items', 'json', 'key', 'limits', 'missing', 'parent', 'path', 'print', 'resolve', 'suction', 'sys', 'v', 'walk', 'want', 'x'])
        self.assertEqual(self.elig_counts, [16, 14, 29])
        self.assertEqual(self.agg, [29, [0.000132066988, 0.000139491441, -0.000137291317, 0.000235102079], [0.001065969232, 0.001129039696, -0.001131946991, 0.001891241906], [-0.018523192919, -0.021572367707, -0.023094670535, 0.025301275438], [3.5270683e-05, 4.9428945e-05, -6.1851285e-05, 5.8860941e-05]])
        self.assertEqual(self.bands, [[], ['get'], ['errors'], ['__file__', 'cols', 'freeze', 'isinstance', 'items', 'json', 'missing', 'resolve', 'sys'], ['Path', 'append', 'args', 'argv', 'check', 'contract', 'good', 'i', 'key', 'limits', 'parent', 'path', 'print', 'suction', 'v', 'walk', 'want', 'x'], []])
        self.assertEqual(self.band_counts, [0, 1, 1, 9, 18, 0])
        self.assertEqual(self.top_elig, [['get', 16, -0.000137291317, -6.1851285e-05], ['errors', 15, -4.8106014e-05, -5.445481e-05], ['append', 9, 0.000230177311, -3.365314e-06], ['key', 8, 0.000235102079, 6.512435e-06], ['path', 8, 0.000235102079, 6.512435e-06], ['limits', 7, 0.000228409397, 1.6830021e-05], ['v', 7, 0.000228409397, 1.6830021e-05], ['contract', 6, 0.000210155127, 2.7556139e-05], ['parent', 6, 0.000210155127, 2.7556139e-05], ['want', 6, 0.000210155127, 2.7556139e-05]])
        self.assertEqual(self.bot_elig, [['__file__', 3, 8.7979494e-05, 5.8860941e-05], ['cols', 3, 8.7979494e-05, 5.8860941e-05], ['freeze', 3, 8.7979494e-05, 5.8860941e-05], ['isinstance', 3, 8.7979494e-05, 5.8860941e-05], ['items', 3, 8.7979494e-05, 5.8860941e-05], ['json', 3, 8.7979494e-05, 5.8860941e-05], ['missing', 3, 8.7979494e-05, 5.8860941e-05], ['resolve', 3, 8.7979494e-05, 5.8860941e-05], ['sys', 3, 8.7979494e-05, 5.8860941e-05], ['Path', 4, 0.000139491441, 4.9428945e-05]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-basharin" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

