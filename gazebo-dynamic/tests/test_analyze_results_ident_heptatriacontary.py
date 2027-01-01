"""Static parity contract (#9644): scripts/analyze_results.py identifier-heptatriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_heptatriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_heptatriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEPTATRIACONTARY,
    EXPECTED_PRIMARY,
    EXPECTED_VARIANTS,
    EXPECTED_ENTROPY_COMP,
    EXPECTED_RICHNESS_COMP,
    EXPECTED_SHARES,
    EXPECTED_SPECTRUM,
    EXPECTED_ELIGIBLE,
    EXPECTED_SUMMARY,
    EXPECTED_BANDS,
    EXPECTED_BAND_COUNTS,
    EXPECTED_TOP_SHARES,
    EXPECTED_TOP10,
    EXPECTED_BOTTOM10,
    EXPECTED_FOF,
    EXPECTED_FIRST10,
    EXPECTED_LAST10,
    EXPECTED_SHA256,
    EXPECTED_DOC_ANCHORS,
    EXPECTED_DOC_OCCURRENCES,
    bC,
    bk,
    au,
    aL,
    at,
    aO,
    aj,
    an,
    al,
    af,
    ac,
    ad,
    aI,
    aw,
    ak,
    av,
    aJ,
    aK,
    ba,
    aG,
    aT,
    aH,
    aS,
    aM,
    aN,
    a1,
    aZ,
    a5,
    bh,
    a4,
    a0,
    bj,
    bb,
    aU,
    bc,
    a9,
    bg,
    bl,
    by,
    bv,
    ae,
    aa,
    ap,
    aC,
    ao,
    aF,
    ag,
    am,
    ai,
    ab,
    az,
    ar,
    ah,
    aq,
    aA,
    aB,
    a6,
    ax,
    aQ,
    ay,
    aP,
    aD,
    aE,
    aY,
    aV,
    a3,
    be,
    a2,
    aX,
    bf,
    a7,
    aR,
    a8,
    bA,
    bp,
    bw,
    bo,
    bS,
    bn,
    bz,
    bm,
)
ROOT=Path(__file__).resolve().parents[1]
REPO=Path(__file__).resolve().parents[2]
SCRIPT=ROOT/"scripts"/"analyze_results.py"
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
pass
def r12(x):
 return round(float(x),12)or 0.0
def ratio(a,b):
 return a/b if b>0 else 0.0
def dB():
 tree=ast.parse(SCRIPT.read_text());found=[]
 def walk(node):
  ident=None
  if isinstance(node,ast.Name):
   ident=node.id
  elif isinstance(node,ast.arg):
   ident=node.arg
  elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef
   )):
   ident=node.name
  elif isinstance(node,ast.Attribute):
   ident=node.attr
  elif isinstance(node,ast.keyword)and node.arg is not None:
   ident=node.arg
  if ident is not None:
   found.append((node.lineno,node.col_offset,len(found),ident))
  for child in ast.iter_child_nodes(node):
   walk(child)
 walk(tree);found.sort(key=lambda item:item[:3])
 return[item[3]for item in found]
def j9(ids):
 return Counter(ids)
def hQ(ids,target):
 return sorted(x for x,f in j9(ids).items()if f==target)
def oU(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tg(vals):
 return sum(vals)/len(vals)if vals else 0.0
def ts(vals):
 if not vals:
  return 0.0
 mu=tg(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tg(vals)),r12(oU(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eh(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sJ(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def r8(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tl(freqs,n=None,v=None,js=None,oG=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oG is None:
  oG=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oG):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sJ(big_a+1)-sum(((f+a)/big_a)*sJ(f+a+1)for f in freqs)
   hq= -sum(((f+a)/big_a)*math.log((f+a)/big_a)for f in freqs)
   log_w=(math.lgamma(v*a)-math.lgamma(big_a)+sum(math.lgamma(f+a)-math.
    lgamma(a)for f in freqs)+lp)
  else:
   e_val=hq=0.0;log_w=float("-inf")
  rows.append({"j":j,"a":a,"log_w":log_w,"e":e_val,"hq":hq})
 finite=[r["log_w"]for r in rows if math.isfinite(r["log_w"])]
 top=max(finite)if finite else 0.0
 denom=sum(math.exp(r["log_w"]-top)for r in rows if math.isfinite(r[
  "log_w"]))
 cum=0.0
 for r in rows:
  r["w"]=(math.exp(r["log_w"]-top)/denom if denom>0 and math.isfinite(r[
   "log_w"])else 0.0)
  cum+=r["w"];r["cum"]=cum
  r["log_rel"]=(r["log_w"]-top if math.isfinite(r["log_w"])else 0.0)
 primary=sum(r["w"]*r["e"]for r in rows);tc=rows[0]if rows else None
 for r in rows:
  if tc is None or r["w"]>tc["w"]:
   tc=r
 return{"rows":rows,"primary":primary,"map":tc,"n":n,"v":v}
i6=0.5772156649015328606
def d6(k):
 qS=sum(1/j for j in range(1,k));psi_k= -i6+qS
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qX=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qX
def ea(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return 0.0
 s2=sum((f/n)**2 for f in freq.values())
 raw=((1-s2)/((n-1)*(s2-1/v))if n>1 and s2>1/v else 0.0);lam=min(max(raw,0.0),1.0)
 total=0.0
 for f in freq.values():
  q=lam/v+(1-lam)*(f/n)
  if q>0:
   total-=q*math.log(q)
 return total
def eP(ids):
 freq=j9(ids);n,v=len(ids),len(freq)
 lW=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kC=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lW],[(label,0.0)for label in
   kC],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eh(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tp=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+d6(f))for f in freq.
  values())
 qw=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qw*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  q9=0.0
  for ident,f in freq.items():
   tA=dict(freq);tA[ident]-=1;q9+=(f/n)*eh(tA)
  ox=n*h-(n-1)*q9
 else:
  ox=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sR=[("miller_madow",h+corr),("panzeri_treves",tp),(
  "grassberger",grassberger),("hausser_strimmer",ea(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",ox)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tH=sum(1 for f in freq.values()if f>10)
 sG=sum(1 for f in freq.values()if 2<=f<=10)
 lE=(tH+sG/theta if theta>0 else float(v))
 if qw>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qw*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qw+v1/qw*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kc=(v/qw if qw>0 else float(v))
 rR=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lE),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kc),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sR,rR,sd_b
def ij(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sJ(big_a+1)-sum(((f+beta)/big_a)*sJ(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hf(freqs,tB):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tB>=1:
  return 0.0
 return-sum((1-tB)*(f/n)*math.log((1-tB)*(f/n))for f in freqs)
def t0(freqs,tB,split):
 base=hf(freqs,tB)
 if tB>0 and split>0:
  return base+tB*math.log(split/tB)
 return base
def nq(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tB=v1/(n+v1)if n+v1>0 else 0.0
 return(hf(freqs,tB),t0(freqs,tB,v1),tB)
def lX(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jT(ps,qs):
 l1=sum(abs(q-p)for q,p in zip(qs,ps))
 l2=math.sqrt(sum((q-p)**2 for q,p in zip(qs,ps)))
 kl_qp=sum(q*math.log(q/p)for q,p in zip(qs,ps)if q>0 and p>0)
 kl_pq=sum(p*math.log(p/q)for q,p in zip(qs,ps)if q>0 and p>0);js_div=0.0
 for q,p in zip(qs,ps):
  m=0.5*(p+q)
  if p>0 and m>0:
   js_div+=0.5*p*math.log(p/m)
  if q>0 and m>0:
   js_div+=0.5*q*math.log(q/m)
 return l1,l2,kl_qp,kl_pq,js_div
def kn_qs(freqs,qD=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qD*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qD,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gW(freq):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 v1,v2=vk.get(1,0),vk.get(2,0);v3,v4=vk.get(3,0),vk.get(4,0)
 y_val=(v1/(v1+2*v2)if v1+2*v2>0 else 0.0);d1=1-2*y_val*v2/v1 if v1 else 0.0
 d2=2-3*y_val*v3/v2 if v2 else 0.0;d3=3-4*y_val*v4/v3 if v3 else 0.0
 clip=lambda d,cap:min(max(d,0.0),cap)
 return(y_val,d1,d2,d3,clip(d1,1.0),clip(d2,2.0),clip(d3,3.0))
def mkn_qs(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 _,_,_,_,c1,c2,c3=gW(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mw(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lX(qs),lX(qms),lam
def iy(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 v1=sum(1 for f in freq.values()if f==1)
 return ratio(v1,n+v1)
def jm_qs(freqs,lam=0.1,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[]
 if lower is None:
  lower=[1/v]*v
 return[(1-lam)*(f/n)+lam*u for f,u in zip(freqs,lower)]
def mv(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lX(jm_qs(freqs)),iy(freq))
def qZ(freq,pw=5,qD=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pw for f in freqs];sH=n if n_q is None else n_q
 qs=[(f-qD)/sH if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tB=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tM=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tB/tM if tM else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lX(qs),"alpha":alpha,"r":tB,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def ix(freq):
 raw=qZ(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pw=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pw for f in freqs];sH=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sH if s and sH else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lX(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def m8(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def f3(freq,kmax=10,sf=False,use_z=True,kN=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rv=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rv):
  q=rv[idx-1]if idx else 0;t=(rv[idx+1]if idx+1<len(rv)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rv if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kN is not None:
  b=kN;a=tg([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sf else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tg(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pk(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tK(freq,kmax=10,sf=False,use_z=True,kN=None,
 tB=None,qD="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=f3(freq,kmax=kmax,sf=
  sf,use_z=use_z,kN=kN)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tB is None else tB
 def qP(k):
  if qD=="none":
   return float(k)
  if qD=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pk(k,b)
 fstars=[qP(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lX(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kK(freq):
 raw=tK(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def ed(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iv(t1):
 items=sorted(t1.items())
 if not items:
  return{},{},[]
 if len(items)==1:
  ident=items[0][0]
  return{ident:1},{ident:"0"},[]
 heap=[(w,0,ident,seq,("leaf",ident))for seq,(ident,w)in enumerate(items)
  ]
 heapq.heapify(heap);seq=len(items);merges=[]
 while len(heap)>1:
  w1,h1,m1,_,left=heapq.heappop(heap);w2,h2,m2,_,right=heapq.heappop(heap)
  merges.append(w1+w2);node=("node",left,right)
  heapq.heappush(heap,(w1+w2,1+max(h1,h2),min(m1,m2),seq,node));seq+=1
 lengths,codewords={},{}
 def walk(node,prefix):
  if node[0]=="leaf":
   lengths[node[1]]=len(prefix);codewords[node[1]]=prefix
   return
  walk(node[1],prefix+"0");walk(node[2],prefix+"1")
 walk(heap[0][4],"")
 return lengths,codewords,merges
def cA(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def iW(freq):
 items=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 if not items:
  return{},{}
 if len(items)==1:
  return{items[0][0]:1},{items[0][0]:"0"}
 lengths,codewords={},{}
 def split(group,prefix):
  if len(group)==1:
   lengths[group[0][0]]=len(prefix);codewords[group[0][0]]=prefix
   return
  total=sum(f for _,f in group);best_i,best_d,run=1,None,0
  for i in range(1,len(group)):
   run+=group[i-1][1];diff=abs(total-2*run)
   if best_d is None or diff<best_d:
    best_i,best_d=i,diff
  split(group[:best_i],prefix+"0");split(group[best_i:],prefix+"1")
 split(items,"")
 return lengths,codewords
def e1(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iv(freq);h_bits=eh(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gw(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nP(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mE(seq):
 dictionary={()};phrases=[];prefixes=[];bounds=[];i,n=0,len(seq);incomplete=None
 while i<n:
  j=i
  while j<n and tuple(seq[i:j+1])in dictionary:
   j+=1
  if j>=n:
   incomplete=tuple(seq[i:n]);prefixes.append(incomplete);phrases.append(incomplete)
   break
  phrase=tuple(seq[i:j+1]);prefixes.append(tuple(seq[i:j]))
  bounds.append(len(dictionary));dictionary.add(phrase);phrases.append(phrase);i=j+1
 complete=len(bounds)
 return{"phrases":phrases,"prefixes":prefixes,"bounds":bounds,"complete":
  complete,"incomplete":incomplete,"dict_size":len(dictionary)}
def s8(seq,np=None):
 parse=mE(seq);v=(len(set(seq))if np is None else np)
 literal=nP(max(v,1))
 bits=sum(nP(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nP(max(parse["dict_size"],1))
 return parse,float(bits)
def s9(seq):
 n=len(seq);freq=j9(seq)
 h_bits=(eh(freq)/math.log(2)if n else 0.0);parse,bits=s8(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nf(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kI(seq):
 sent="__sentinel__";tu=set(seq)
 while sent in tu:
  sent+="_"
 return sent
def i1(ranks):
 n=len(ranks)
 if n==0:
  return[]
 sa=list(range(n));rank=list(ranks);tmp=[0]*n;k=1
 while True:
  sa.sort(key=lambda i:(rank[i],rank[i+k]if i+k<n else-1));tmp[sa[0]]=0
  for pos in range(1,n):
   prev,cur=sa[pos-1],sa[pos]
   tmp[cur]=tmp[prev]+((rank[prev],rank[prev+k]if prev+k<n else-1)<(rank[
    cur],rank[cur+k]if cur+k<n else-1))
  rank=tmp[:]
  if rank[sa[-1]]==n-1:
   return sa
  k*=2
def cT(ranks):
 n=len(ranks)
 if n==0:
  return[]
 order=list(range(n));rank=list(ranks);tmp=[0]*n;k=1
 while k<n:
  order.sort(key=lambda i:(rank[i],rank[(i+k)%n]));tmp[order[0]]=0
  for pos in range(1,n):
   prev,cur=order[pos-1],order[pos]
   tmp[cur]=tmp[prev]+((rank[prev],rank[(prev+k)%n])<(rank[cur],rank[(cur
    +k)%n]))
  rank=tmp[:]
  if rank[order[-1]]==n-1:
   break
  k*=2
 order.sort(key=lambda i:(rank[i],i))
 return order
def mU(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tG(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cC(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qn(seq,g4="first",ro=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nf)
 if g4=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cT([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kI(seq);ext=seq+[sent]
  if g4=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=i1([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tG(last)
 if ro is not None:
  iI=list(ro)
 elif sent is not None:
  iI=[sent]+alphabet
 else:
  iI=alphabet
 mtf=mU(last,iI)
 h_mtf_bits=cC(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cC(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nV=[];idx=primary_index
 for _ in range(m):
  nV.append(last[idx]);idx=lf[idx]
 tz=nV[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tz==ext,}
def rF(seq,oT=2,method="C",nm=True,rm=None):
 seq=list(seq);n=len(seq);tW=len(set(seq))
 tX=(tW if rm is None else rm)
 contexts={o:{}for o in range(oT+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;ku=None
  for order in range(oT,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sD=contexts[order].get(ctx)
   if not sD:
    escape_counts[order]+=1
    continue
   total=sum(sD.values());distinct=len(sD);c=sD.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;ku=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if ku is None:
   ku= -1;prob*=(1/tX if tX>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(ku)
  if nm or ku<0:
   top=oT
  else:
   top=ku
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sD=contexts[order].setdefault(ctx,Counter());sD[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oH(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qz(seq,oS=2,alpha=0.5,prior=0.5,ly=None):
 seq=list(seq);n=len(seq);tW=len(set(seq))
 tV=(tW if ly is None else ly);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tk(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(oS,t)+1)]
  for ctx in path:
   tk(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tV)if tV>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kD=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tV>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tV))
  nS=None;nR=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==oS:
    new_pw=node["log_pe"]
   else:
    if nS is not None:
     node["sum_child"]+=(nR-nS)
    new_pw=oH(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nS,nR=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kD;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rr(node,depth,oS=2,prior=0.5):
 if depth==oS:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kA(seq,tie="min_repr",lO="overlap",pw=2,cap=
 None):
 seq=list(seq);s=[("T",x)for x in seq];rules={};rounds=[]
 while len(s)>1:
  if cap is not None and len(rounds)>=cap:
   break
  overlap=Counter();first_pos={}
  for i in range(len(s)-1):
   pair=(s[i],s[i+1]);overlap[pair]+=1
   if pair not in first_pos:
    first_pos[pair]=i
  if lO=="nonoverlap":
   counts={}
   for pair in overlap:
    c=0;i=0
    while i<len(s)-1:
     if(s[i],s[i+1])==pair:
      c+=1;i+=2
     else:
      i+=1
    counts[pair]=c
  else:
   counts=dict(overlap)
  best=max(counts.values())
  if best<pw:
   break
  cands=[p for p,c in counts.items()if c==best]
  if tie=="max_repr":
   pair=max(cands,key=repr)
  elif tie=="earliest":
   pair=min(cands,key=lambda p:(first_pos[p],repr(p)))
  else:
   pair=min(cands,key=repr)
  k=len(rules)+1;new=("R",k);before=len(s);out=[];repl=0;i=0
  while i<len(s):
   if i<len(s)-1 and(s[i],s[i+1])==pair:
    out.append(new);repl+=1;i+=2
   else:
    out.append(s[i]);i+=1
  rules[k]=pair;s=out
  rounds.append({"round":k,"pair":pair,"overlap":overlap[pair],
   "count_used":counts[pair],"replacements":repl,"before":before,"after":
   len(s)})
 yields={}
 depths={}
 for k in sorted(rules):
  a,b=rules[k]
  yields[k]=sum(1 if sym[0]=="T"else yields[sym[1]]for sym in(a,b))
  depths[k]=1+max(0 if sym[0]=="T"else depths[sym[1]]for sym in(a,b))
 for rd in rounds:
  rd["yield"]=yields[rd["round"]]
 return{"final":s,"rules":rules,"rounds":rounds,"yields":yields,"depths":
  depths}
def gE(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gE(a,rules)+gE(b,rules)
def f0(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kA(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nP(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qF(seq,alpha0=0.5,pw=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oX(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oX(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
 cloned_after=[];states_after=[];clones_after=[]
 for x in seq:
  st=states[current];coded_at.append(current)
  if st["C"]<=0:
   p=ratio(1,v);bits.append(-math.log2(p)if p>0 else 0.0);probs.append(p)
   st["visits"]+=1;st["e"][x]=1;st["C"]=1
  else:
   c=st["e"].get(x,st["b"]);p=c/st["C"];bits.append(-math.log2(p)if p>0 else 0.0)
   probs.append(p);st["visits"]+=1;st["e"][x]=c+1;st["C"]+=1
  st["tc"][x]=st["tc"].get(x,0)+1;dest=st["next"].get(x,st["default"])
  cU=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pw and(not guard or cU>st["tc"][
   x]):
   ds=states[dest]
   clone={"b":beta*ds["b"],"e":{a:beta*val for a,val in ds["e"].items()},
    "C":beta*ds["C"],"next":dict(ds["next"]),"default":(len(states)if ds[
    "default"]==dest else ds["default"]),"tc":{},"visits":0}
   if beta==0:
    clone["e"]={};clone["C"]=0.0
   states.append(clone);st["next"][x]=len(states)-1
   if reset:
    st["tc"][x]=0
   current=len(states)-1;clones+=1;cloned=True
  else:
   current=dest
  cloned_after.append(cloned);states_after.append(len(states))
  clones_after.append(clones)
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"states":states,
  "clones":clones,"current":current,"coded_at":coded_at,"cloned_after":
  cloned_after,"states_after":states_after,"clones_after":clones_after}
def o7(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hD(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pY(freq,m,alloc="primary"):
 n=sum(freq.values());v=len(freq)
 if not v or not n:
  return{}
 if alloc=="pure":
  raw={x:m*f/n for x,f in freq.items()};q={x:math.floor(raw[x])for x in freq}
  rem=m-sum(q.values())
  order=sorted(freq,key=lambda x:(-(raw[x]-q[x]),-freq[x],repr(x)))
  for x in order[:rem]:
   q[x]+=1
  q={x:max(1,q[x])for x in freq}
  while sum(q.values())>m:
   cand=[x for x in freq if q[x]>1]
   if not cand:
    break
   x=max(cand,key=lambda y:(q[y],repr(y)));q[x]-=1
  while sum(q.values())<m:
   order=sorted(freq,key=lambda x:(-(raw[x]-math.floor(raw[x])),-freq[x],
    repr(x)))
   for x in order:
    if sum(q.values())>=m:
     break
    q[x]+=1
  return q
 q={x:1 for x in freq};rest=m-v
 if rest<=0:
  return q
 raw={x:rest*f/n for x,f in freq.items()};base={x:math.floor(raw[x])for x in freq}
 for x in freq:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(freq,key=lambda x:(-(raw[x]-base[x]),-freq[x],repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def o9(seq,m=None,alloc="primary",fK="asc",sV=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=j9(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fK=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hD(freq)
 q=pY(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oZ=(list(range(n))if sV else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oZ:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sL=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sL+math.log2(x_final)
 else:
  total_bits=float(8*(sL+flush))
 stack=list(emitted);dstate=x_final;decoded=[];r0=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   r0[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=r0[slot]
  if x is None:
   ok=False
   break
  decoded.append(x);dstate=q[x]*(dstate>>mbits)+(slot-cum[x])
  while dstate<lower:
   if not stack:
    ok=False
    break
   dstate=(dstate<<8)|stack.pop()
  if not ok:
   break
 qL=list(reversed(seq))if sV else list(seq)
 decode_ok=bool(ok and decoded==qL)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sL,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sL-len
  (stack),"decoded":decoded}
def hE(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pu(seq,table_l=None,alloc="primary",fK="asc",
 sV=False,end_state=None,iZ=None,spread=2654435761):
 seq=list(seq);freq=j9(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fK=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hD(freq)
 q=pY(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hE(slot,table_l,r_bits,spread);slot_rank.append(rank)
  if not v:
   slot_symbol.append(None)
   continue
  lo,hi=0,len(ends)-1
  while lo<hi:
   mid=(lo+hi)//2
   if rank<ends[mid]:
    hi=mid
   else:
    lo=mid+1
  slot_symbol.append(alphabet[lo])
 slots_of={x:[]for x in alphabet};slot_j=[0]*table_l;slot_t=[0]*table_l
 slot_nb=[0]*table_l
 for slot,x in enumerate(slot_symbol):
  if x is None:
   continue
  j=len(slots_of[x]);slots_of[x].append(slot);t=q[x]+j;slot_j[slot]=j;slot_t[slot]=t
  slot_nb[slot]=r_bits-(t.bit_length()-1)
 if end_state is None:
  end_state=table_l
 oZ=(list(range(n))if sV else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oZ:
  x=seq[pos];before=cur;found=None
  for nb in range(r_bits+1):
   t=cur>>nb
   if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
    found=(t-q[x],nb,t)
    break
  if found is None:
   raise ValueError("tANS encode state")
  j,nb,t=found;value=cur-(t<<nb);slot=slots_of[x][j];emitted.append(value)
  nb_by_pos[pos]=nb;cur=table_l+slot
  rows.append((pos+1,x,q[x],j,slot,nb,value,before,cur))
 initial=cur;sL=sum(nb_by_pos)
 if iZ is None:
  iZ=r_bits
 total_bits=float(iZ+sL)if n else 0.0;stack=list(emitted)
 dstate=initial;decoded=[];visits=[initial];ok=True
 for _ in range(n):
  slot=dstate-table_l
  if not 0<=slot<table_l:
   ok=False
   break
  x=slot_symbol[slot]
  if x is None:
   ok=False
   break
  decoded.append(x);t=slot_t[slot];nb=slot_nb[slot];value=stack.pop()if stack else 0
  dstate=(t<<nb)+value;visits.append(dstate)
 qL=list(reversed(seq))if sV else list(seq)
 decode_ok=bool(ok and decoded==qL and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sL,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sL if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gN(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gM(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gN(m)
 return q+1+(b-1 if rem<cutoff else b)
def eZ(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gN(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def g1(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hD(freq)
 if mode=="freq_asc":
  return sorted(freq,key=lambda x:(freq[x],repr(x)))
 if mode=="first":
  seen=[]
  for x in ids:
   if x not in seen:
    seen.append(x)
  return seen
 if mode=="last":
  last={}
  for i,x in enumerate(ids):
   last[x]=i
  return sorted(freq,key=lambda x:last[x])
 return sorted(freq,key=lambda x:(-freq[x],repr(x)))
def kb(ids,o8="freq_desc",sU=None,unary="zeros_one"):
 ids=list(ids);freq=j9(ids);order=g1(ids,freq,o8)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sU is not None:
  m_star=sU
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gM(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gM(r,m_star)for r in occ_ranks]
 codewords={x:eZ(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gN(m_star);ok=True
 for _ in ids:
  q=0
  if unary=="ones_zero":
   while pos<len(bits)and bits[pos]=="1":
    q+=1;pos+=1
   if pos>=len(bits)or bits[pos]!="0":
    ok=False
    break
   pos+=1
  else:
   while pos<len(bits)and bits[pos]=="0":
    q+=1;pos+=1
   if pos>=len(bits)or bits[pos]!="1":
    ok=False
    break
   pos+=1
  if m_star==1:
   rem=0
  elif b==1:
   if pos>=len(bits):
    ok=False
    break
   rem=int(bits[pos],2)-cutoff;pos+=1
  else:
   if pos+b-1>len(bits):
    ok=False
    break
   head=int(bits[pos:pos+b-1],2)if b>1 else 0
   if head<cutoff:
    rem=head;pos+=b-1
   else:
    if pos+b>len(bits):
     ok=False
     break
    rem=int(bits[pos:pos+b],2)-cutoff;pos+=b
  decoded.append(q*m_star+rem)
 ok=bool(ok and decoded==occ_ranks and pos==len(bits))
 return{"freq":freq,"order":order,"ranks":ranks,"occ_ranks":occ_ranks,"m"
  :m_star,"lengths":lengths,"total":sum(lengths),"codewords":codewords,
  "decode_ok":ok,"decoded":decoded,"consumed":pos,"trailing":len(bits)-
  pos}
def eW(v):
 return 2*(v.bit_length()-1)+1
def eV(v):
 fl=v.bit_length()-1
 return eW(fl+1)+fl
def eX(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gI(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fT(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fP(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fT(fl+1)+suffix
def fX(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cX(v):
 fibs=[1,2]
 while fibs[-1]<=v:
  fibs.append(fibs[-1]+fibs[-2])
 fibs=fibs[:-1];bits=[];rest=v
 for f in reversed(fibs):
  if f<=rest:
   bits.append("1");rest-=f
  else:
   bits.append("0")
 return"".join(reversed(bits))+"1"
def f6(v):
 return"0"*(v-1)+"1"
i5=(("delta",fP,eV),("gamma",
 fT,eW),("omega",fX,eX)
 ,("fibonacci",cX,gI),("unary",f6,
 lambda v:v))
def gh(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gg(bits,pos):
 head,pos=gh(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gi(bits,pos):
 value=1
 while True:
  if pos>=len(bits):
   return None,pos
  bit=bits[pos];pos+=1
  if bit=="0":
   return value,pos
  if pos+value>len(bits):
   return None,pos
  group="1"+bits[pos:pos+value];pos+=value;value=int(group,2)
e9={"delta":gg,"gamma":gh,"omega":
 gi}
def lU(ids,o8="freq_desc",offset=0):
 ids=list(ids);freq=j9(ids);order=g1(ids,freq,o8)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in i5:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=e9[label](bits,pos)
   if value is None or value not in inv:
    ok=False
    break
   decoded.append(inv[value])
  ok=bool(ok and decoded==ids and pos==len(bits)==totals[label])
  decode[label]=(ok,pos,len(bits)-pos)
 return{"freq":freq,"order":order,"ranks":ranks,"coded":coded,"totals":
  totals,"codewords":codewords,"lengths":lengths,"occ_lengths":
  occ_lengths,"total":totals["delta"],"decode":decode,"decode_ok":decode[
  "delta"][0]}
def m3(freq,limit=10,oy=False,r4=False,
 fU=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nP(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hD(freq);rank={x:i for i,x in enumerate(asc)}
 def tN(x):
  return-rank[x]if r4 else rank[x]
 tO=[(freq[x],0,tN(x),x)for x in asc]
 tO.sort(key=lambda t:(t[0],t[1],t[2]))
 if fU:
  queue=sorted(tO,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tO)
 for _level in range(used,1,-1):
  rA=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rA.append((a[0]+b[0],1,len(rA),(a,b)))
  merged=tO+rA
  merged.sort(key=lambda t:(t[0],-t[1]if oy else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tr(ids,limit=10,**kw):
 ids=list(ids);freq=j9(ids)
 lengths,feasible,used=m3(freq,limit,**kw);codewords={}
 if lengths:
  code,prev=0,0
  for x,ln in sorted(lengths.items(),key=lambda kv:(kv[1],repr(kv[0]))):
   code<<=(ln-prev);codewords[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 if len(freq)==1:
  codewords={next(iter(freq)):"0"}
 occ_lengths=[lengths[x]for x in ids];total=sum(occ_lengths)
 bits="".join(codewords[x]for x in ids);rev={c:x for x,c in codewords.items()}
 decoded,pos,ok=[],0,True;max_len=max(lengths.values())if lengths else 0
 while pos<len(bits):
  hit=None
  for end in range(pos+1,min(len(bits),pos+max_len)+1):
   if bits[pos:end]in rev:
    hit=bits[pos:end]
    break
  if hit is None:
   ok=False
   break
  decoded.append(rev[hit]);pos+=len(hit)
 ok=bool(ok and decoded==ids and pos==len(bits)==total)
 kraft=sum(2.0** -l for l in lengths.values())
 return{"freq":freq,"lengths":lengths,"codewords":codewords,"occ_lengths"
  :occ_lengths,"total":total,"feasible":feasible,"limit_used":used,
  "kraft":kraft,"decode_ok":ok,"decoded":decoded,"consumed":pos,
  "trailing":len(bits)-pos}
pO="\uffffNYT"
def pX(counts,distinct,mW,kg,gR):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gR is not None:
   weight=counts.get(x,0)+(gR or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kg:
  heap.append((mW,0,pO,len(distinct),("leaf",pO)))
 if not heap:
  return None,{},{}
 heapq.heapify(heap);seq=len(distinct)+1
 while len(heap)>1:
  w1,h1,m1,_s1,left=heapq.heappop(heap);w2,h2,m2,_s2,right=heapq.heappop(heap)
  heapq.heappush(heap,(w1+w2,1+max(h1,h2),m1 if m1<m2 else m2,seq,("node"
   ,left,right)))
  seq+=1
 root=heap[0][4];paths,depths={},{};stack=[(root,"")]
 while stack:
  node,prefix=stack.pop()
  if node[0]=="leaf":
   paths[node[1]]=prefix;depths[node[1]]=len(prefix)
  else:
   stack.append((node[1],prefix+"0"));stack.append((node[2],prefix+"1"))
 return root,paths,depths
def k4(seq,bitstring,distinct,width,ms,mW,
 m7,gR):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  s0=(m7 or gR is not None or len(counts)<v)
  root,_paths,sp=pX(counts,distinct,mW,s0,
   gR)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pO:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(ms):
    return False,pos,len(bitstring)-pos
   symbol=ms[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sr(seq,mW=1.0,m7=False,kh="id_asc",
 kT=False,he=False,gR=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kT:
  width=nP(v+1)
 else:
  width=nP(v)
 if kh=="first":
  ms=[]
  for x in seq:
   if x not in ms:
    ms.append(x)
 else:
  ms=list(distinct)
 qW={x:i for i,x in enumerate(ms)};counts={};rows=[];nL=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kE=x in counts;ic=counts.get(x,0)
  if he:
   counts[x]=ic+1
  s0=(m7 or gR is not None or len(counts)<v)
  _root,paths,sp=pX(counts,distinct,mW,s0,
   gR)
  if kE:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gR is not None or kE or he:
   code=paths[x]
   if kE:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   ru=paths[pO];fixed=format(qW[x],"b").zfill(width)if width else""
   code=ru+fixed;split[0]+=len(ru);split[1]+=width
  if not kE:
   first_bits[x]=len(code)
  cum+=len(code);nL.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kE,ic,code,len(code),cum))
  if not he:
   counts[x]=ic+1
 bitstring="".join(nL)
 gQ=(m7 or gR is not None or len(counts)<v)
 _root,final_paths,final_depths=pX(counts,distinct,mW,
  gQ,gR)
 if he:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=k4(seq,bitstring,distinct,width,
   ms,mW,m7,gR)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gx(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nP(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sY=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pO,v,nyt))
  sY(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qt=c1 or c2
   if qt:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qt))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lj(seq,i,window,max_len,overlap,kQ):
 n=len(seq);ql,best_d=0,0;te=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=te if overlap else min(te,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>ql or(kQ and ell==ql and ell>0):
   ql,best_d=ell,d
   if ql==te and not kQ:
    break
 return ql,best_d
def oO(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kQ=False,iz=True,mR=True,gU=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nP(v)if v>1 else 0;mC=(1 if iz else 0)+width
 n1=nP(window)if window>1 else 0
 q1=nP(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,so=lj(seq,i+1,window,max_len,overlap,kQ
    )
   if qI>=ell+1:
    il=True
  if il:
   charge=mC;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mR else 0)+n1+q1);cum+=charge
   covered=tuple(seq[i:i+ell]);tokens.append((i+1,"match",d,ell,charge,cum,covered))
   for j,x in enumerate(covered):
    allocated[i+j]+=charge/ell;covered_counts[x]+=1
   i+=ell
 decoded=[]
 for _start,kind,arg,ell,_c,_cum,_cov in tokens:
  if kind=="literal":
   decoded.append(arg)
  else:
   for _ in range(ell):
    decoded.append(decoded[-arg])
 ok=decoded==seq
 return{"total":cum,"tokens":tokens,"allocated":allocated,"lit_counts":
  lit_counts,"covered_counts":covered_counts,"decode_ok":ok,"covered":len
  (decoded),"trailing":0}
def hx(seq,order):
 freq=j9(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hD(freq)
def mK(codes,initial,offset=0,cap=None,qp=None,mS=
 None):
 dictionary={offset+i:(x,)for i,x in enumerate(initial)}
 next_code=offset+len(initial);out=[];prev=None;kwkwk=0;ok=True
 for code in codes:
  if prev is None:
   if code not in dictionary:
    ok=False
    break
   cur=dictionary[code];out.extend(cur);prev=cur
   continue
  if code in dictionary:
   cur=dictionary[code]
  elif code==next_code:
   cur=prev+(prev[0],);kwkwk+=1
  else:
   ok=False
   break
  out.extend(cur);skip=(mS is not None and len(prev)>=mS)
  if not skip:
   if cap is not None and qp=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qp=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def ri(seq,order="sorted",offset=0,cap=None,qp=None,
 mS=None,nr="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hx(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mS is not None and len(w)>=mS:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qp=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qp=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sq,tj in raw:
  if nr=="fixed_final":
   width=nP(max(2,final_size))
  elif nr=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nP(vv))
  elif nr=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nP(tj+1))
  else:
   width=max(1,nP(tj))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tj),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tj))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mK([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qp=qp,mS=mS)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def ct(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nn=limit if feasible else nP(m)
 order={x:i for i,x in enumerate(alphabet)}
 tO=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tO)
 for _level in range(nn,1,-1):
  rA=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rA.append((a[0]+b[0],1,len(rA),(a,b)))
  queue=sorted(tO+rA,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def k7(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def ii(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kQ=False,header_mode="primary",jW=4,rk=15,
 qO=False,md=False,qr=False,iB=False,
 dt=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 len_syms=[("len",ell)for ell in range(min_match,max_len+1)]
 ll_alphabet=distinct+len_syms+[("eob",)];dist_alphabet=list(range(1,window+1))
 ll_freq=Counter();dist_freq=Counter()
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   ll_freq[arg]+=1
  else:
   ll_freq[("len",ell)]+=1;dist_freq[arg]+=1
 ll_freq[("eob",)]+=1
 if qr:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=ct(freq,alphabet,rk)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=k7(lengths,alphabet)
  q7={x:codes[x]for x in ll_alphabet if x in codes}
  lT={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qO:
   w_ll=nP(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=ct(ll_freq,ll_alphabet,rk)
  if md:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=ct(dist_freq,dist_alphabet,rk)
  q7=k7(ll_lengths,ll_alphabet)
  lT=k7(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qr:
  header=3+jW*len(alphabet)
 else:
  mD=(len(ll_alphabet)if dt is None else
   dt)
  header=(3+jW*mD+jW*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lz=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lz.append(q7[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lz.append(q7[("len",ell)])
   lz.append(lT[arg])
   for x in set(seq[start-1:start-1+ell]):
    covering_counts[x]+=1
   for x in seq[start-1:start-1+ell]:
    covered_counts[x]+=1
  payload+=charge;tokens.append((idx,start,kind,shown,ll_len,d_len,charge,payload))
  for j in range(ell):
   allocated[start-1+j]+=charge/ell
 eob_len=ll_lengths[("eob",)];payload+=eob_len
 if n:
  share=(header+eob_len)/n;allocated=[x+share for x in allocated]
 lz.append(q7[("eob",)]);bits="".join(lz)
 rev_ll={c:x for x,c in q7.items()}
 rP={c:x for x,c in lT.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rP),default=0);decoded=[];pos=0;ok=True;trailing=0
 while True:
  hit=None
  for end in range(pos+1,min(len(bits),pos+max_ll)+1):
   if bits[pos:end]in rev_ll:
    hit=bits[pos:end]
    break
  if hit is None:
   ok=False
   break
  pos+=len(hit);sym=rev_ll[hit]
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  if isinstance(sym,tuple)and sym[0]=="len":
   ell=sym[1];hit_d=None
   for end in range(pos+1,min(len(bits),pos+max_d)+1):
    if bits[pos:end]in rP:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rP[hit_d]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
  else:
   decoded.append(sym)
 ok=bool(ok and decoded==seq and pos==payload==len(bits)and trailing==0)
 return{"total":header+payload,"header":header,"payload":payload,"tokens"
  :tokens,"raw":raw,"allocated":allocated,"lit_counts":lit_counts,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "ll_alphabet":ll_alphabet,"dist_alphabet":dist_alphabet,"ll_freq":
  ll_freq,"dist_freq":dist_freq,"ll_lengths":ll_lengths,"dist_lengths":
  dist_lengths,"eob_len":eob_len,"decode_ok":ok,"covered":len(decoded),
  "consumed":pos,"trailing":trailing}
def er(seq,pos,gJ,mode):
 if mode=="single":
  return 0
 if gJ:
  base=0
 else:
  prev=seq[pos-1]if pos>0 else""
  if isinstance(prev,str)and prev.startswith("_"):
   base=1
  elif isinstance(prev,str)and prev[:1].isupper():
   base=2
  else:
   base=3
 if mode=="primary":
  return base
 if mode=="two":
  if gJ:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cJ(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jM(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kQ=False,ib="primary",pe=4,jW=4
 ,header_mode="primary",rk=15,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ia=[];tq=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tq.append((start,arg))
  else:
   pn=tq[0][0]if tq else start
   ia.append((pn,list(tq),ell,arg));tq=[]
 if tq:
  ia.append((tq[0][0],list(tq),0,0))
 n_ctx=cJ(ib);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gJ=True
 for _start,lits,_ell,_d in ia:
  for pos1,sym in lits:
   ctx=er(seq,pos1-1,gJ,ib);gJ=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[ct(lit_freq[c],distinct,64 if rk is
  None else rk)for c in range(n_ctx)]
 oC=[k7(lit_lengths[c],distinct)for c in range(n_ctx)]
 nU=sorted({(len(lits),ell)for _s,lits,ell,_d in ia})
 cmd_alphabet=nU+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in ia:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=ct(cmd_freq,cmd_alphabet,64 if rk is
  None else rk)
 nT=k7(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pe)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pe;explicit=0;h8=[]
 for _s,_lits,ell,d in ia:
  if not ell:
   h8.append(None)
   continue
  if pe and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;h8.append(sym)
  if pe:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pe]
 dist_lengths=ct(dist_freq,dist_alphabet,64 if rk
  is None else rk)
 lT=k7(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jW*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lz=[]
 for idx,(start,lits,ell,d)in enumerate(ia,1):
  pair=(len(lits),ell);sB=cmd_lengths[pair];lz.append(nT[pair])
  q5=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   q5.append(ln);lz.append(oC[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qE=0
  if ell:
   sym_d=h8[idx-1];qE=dist_lengths[sym_d]
   lz.append(lT[sym_d]);lN=start+len(lits)
   for j in range(ell):
    allocated[lN-1+j]+=(sB+qE)/ell
    covered_counts[seq[lN-1+j]]+=1
  charge=sB+sum(q5)+qE;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sB,
   qE,tuple(q5),sum(q5),charge,payload))
  ie=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ie+=seq[cs-1:cs-1+ell]
  for x in set(ie):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lz.append(nT[("eob",)]);bits="".join(lz)
 tC={c:x for x,c in nT.items()}
 tD=[{c:x for x,c in codes.items()}for codes in oC]
 rP={c:x for x,c in lT.items()}
 td=max((len(c)for c in tC),default=0)
 tf=[max((len(c)for c in rev),default=0)for rev in tD]
 rl=max((len(c)for c in rP),default=0)
 def rK(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qC=[];dl=True
 while True:
  sym,pos2=rK(tC,pos,td)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if ib=="single":
    ctx=0
   elif dl:
    base=0;ctx=(2*base+(len(decoded)%2)if ib=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if ib=="primary":
     ctx=base
    elif ib=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dl=False;lit,pos2=rK(tD[ctx],pos,tf[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rK(rP,pos,rl)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qC):
     ok=False
     break
    d=qC[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pe:
    qC=[d]+[x for x in qC if x!=d];qC=qC[:pe]
 ok=bool(ok and decoded==seq and pos==payload==len(bits)and trailing==0)
 return{"total":header+payload,"header":header,"payload":payload,
  "commands":commands,"raw":raw,"allocated":allocated,"lit_counts":
  lit_counts,"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"lit_freq":lit_freq,"lit_lengths":
  lit_lengths,"cmd_alphabet":cmd_alphabet,"cmd_freq":cmd_freq,
  "cmd_lengths":cmd_lengths,"dist_alphabet":dist_alphabet,"dist_freq":
  dist_freq,"dist_lengths":dist_lengths,"lit_contexts":lit_contexts,
  "ring_final":tuple(ring),"ring_hits":tuple(ring_hits),"explicit":
  explicit,"eob_len":eob_len,"decode_ok":ok,"covered":len(decoded),
  "consumed":pos,"trailing":trailing}
def k9(t1,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tR=sum(t1.get(x,0)for x in alphabet)
 if rest<=0 or tR<=0:
  return q
 raw={x:rest*t1.get(x,0)/tR for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-t1.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pN(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kQ=False,pe=3,fse_l=4096,iA="fse",
 jW=4,header_mode="primary",rk=15,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rX=[];tq=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tq.append((start,arg))
  else:
   pp=tq[0][0]if tq else start
   rX.append((pp,list(tq),ell,arg));tq=[]
 if tq:
  rX.append((tq[0][0],list(tq),0,0))
 gS=[];kl=[]
 for _s,lits,_ell,_d in rX:
  for pos1,sym in lits:
   gS.append(pos1);kl.append(sym)
 lit_n=len(kl);lit_freq=Counter(kl);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=k9(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,64 if rk is
   None else rk)
  for pos1,sym in zip(gS,kl):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  ka=list(kl);fse_ok=True
 else:
  lit_lengths={x:0 for x in distinct};ends=[cum[x]+q[x]for x in distinct]
  slot_symbol=[]
  for slot in range(table_l):
   rank=(slot*2654435761)%table_l;lo,hi=0,len(ends)-1
   while lo<hi:
    mid=(lo+hi)//2
    if rank<ends[mid]:
     hi=mid
    else:
     lo=mid+1
   slot_symbol.append(distinct[lo]if distinct else None)
  slots_of={x:[]for x in distinct};slot_j=[0]*table_l;slot_t=[0]*table_l
  slot_nb=[0]*table_l
  for slot,x in enumerate(slot_symbol):
   if x is None:
    continue
   j=len(slots_of[x]);slots_of[x].append(slot);t=q[x]+j;slot_j[slot]=j;slot_t[slot]=t
   slot_nb[slot]=r_bits-(t.bit_length()-1)
  cur=table_l;emitted=[]
  for idx in range(lit_n-1,-1,-1):
   x=kl[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gS[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;ka=[]
  fse_ok=True
  for _ in range(lit_n):
   slot=dstate-table_l
   if not 0<=slot<table_l:
    fse_ok=False
    break
   x=slot_symbol[slot]
   if x is None:
    fse_ok=False
    break
   ka.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and ka==kl and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rX})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rX);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rX if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rX if ell);ring=[]
 ring_hits=[0]*pe;explicit=0;repeat_n=0;na=[]
 for _s,_lits,ell,d in rX:
  if not ell:
   na.append(None)
   continue
  if pe and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  na.append(sym)
  if pe:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pe]
 mZ={s for s in na if s}
 of_alphabet=([("R",k+1)for k in range(pe)if("R",k+1)in mZ
  ]+sorted((s for s in mZ if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in na if s)
 limit=64 if rk is None else rk
 ll_lengths=ct(ll_freq,ll_alphabet,limit)
 ml_lengths=ct(ml_freq,ml_alphabet,limit)
 of_lengths=ct(of_freq,of_alphabet,limit)
 q7=k7(ll_lengths,ll_alphabet)
 rn=k7(ml_lengths,ml_alphabet)
 rx=k7(of_lengths,of_alphabet)
 dp=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jW*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dp)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rV=0;lQ=0;lz=[];j2=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rX,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=na[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+j2
  if ell:
   lN=start+ll
   for j in range(ell):
    allocated[lN-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lN-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lQ+=charge
  rV+=ll_len+ml_len+of_len;lz.append(q7[ll])
  if ell:
   lz.append(rn[ell]);lz.append(rx[of_sym])
  lL=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lL,lit_nb,ll_len,ml_len,
   of_len,charge,lQ))
  ie=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ie+=seq[cs-1:cs-1+ell]
  for x in set(ie):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rV+=eob_len;lz.append(q7[("eob",)])
 bits="".join(lz);payload=lit_bits+rV
 rev_ll={c:x for x,c in q7.items()};rev_ml={c:x for x,c in rn.items()}
 rev_of={c:x for x,c in rx.items()}
 def rK(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oE=list(ka);pos=0;ok=fse_ok;qC=[]
 while ok:
  sym,pos2=rK(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oE):
   ok=False
   break
  decoded.extend(oE[:ll]);oE=oE[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rK(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rK(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qC):
    ok=False
    break
   d=qC[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pe:
   qC=[d]+[x for x in qC if x!=d];qC=qC[:pe]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oE and pos==rV==len(
  bits)and trailing==0 and consumed==payload)
 return{"total":header+payload,"header":header,"payload":payload,
  "sequences":sequences,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"q":q,"cum":cum,"ideal":ideal,
  "table_l":table_l,"lit_bits":lit_bits,"renorm_bits":renorm_bits,
  "final_bits":final_bits,"lit_lengths":lit_lengths,"ll_alphabet":
  ll_alphabet,"ll_values":ll_values,"ll_freq":ll_freq,"ll_lengths":
  ll_lengths,"ml_alphabet":ml_alphabet,"ml_freq":ml_freq,"ml_lengths":
  ml_lengths,"of_alphabet":of_alphabet,"of_freq":of_freq,"of_lengths":
  of_lengths,"ring_final":tuple(ring),"ring_hits":tuple(ring_hits),
  "explicit":explicit,"repeat_n":repeat_n,"eob_len":eob_len,"decode_ok":
  ok,"covered":len(decoded),"consumed":consumed,"trailing":trailing}
def ra(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kQ=False,iK=16,iA="fixed",ni=
 8,header_mode="primary",iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rX=[];tq=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tq.append((start,arg))
  else:
   pp=tq[0][0]if tq else start
   rX.append((pp,list(tq),ell,arg));tq=[]
 if tq:
  rX.append((tq[0][0],list(tq),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rX for _p,sym in lits)
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def og(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lQ=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rX,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*og(ll);ml_ext=8*og(ell-4)if ell else 0
  ry=iK if ell else 0
  charge=(ni+ll_ext+ml_ext+ry+lit_bits);lQ+=charge
  split["token"]+=ni;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=ry;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lN=start+ll;per=(ni+ll_ext+ml_ext+ry)/ell
   for j in range(ell):
    allocated[lN-1+j]+=per;covered_counts[seq[lN-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,ni,lit_bits,ll_ext,ml_ext,
   ry,charge,lQ))
  ie=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ie+=seq[cs-1:cs-1+ell]
  for x in set(ie):
   covering_counts[x]+=1
 payload=lQ;decoded=[]
 oE=[sym for _s,lits,_e,_d in rX for _p,sym in lits];ok=True
 for _start,lits,ell,d in rX:
  ll=len(lits)
  if ll>len(oE):
   ok=False
   break
  decoded.extend(oE[:ll]);oE=oE[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oE)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kO(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kQ=False,nW="cheapest",iA="fixed",
 gY="primary",r5="primary",iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 n8=[];tq=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tq.append((start,arg))
  else:
   if tq:
    n8.append((tq[0][0],list(tq),0,0));tq=[]
   n8.append((start,[],ell,arg))
 if tq:
  n8.append((tq[0][0],list(tq),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in n8 for _p,sym in lits)
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pt(ll):
  if r5=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jR(ell,d):
  if nW=="copy2":
   return 24,"copy_2"
  if nW=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gY!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lQ=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(n8,1):
  if lits:
   ll=len(lits);tag=8*pt(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lQ+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lQ))
   ie=[sym for _p,sym in lits]
  else:
   charge,label=jR(ell,d);lQ+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lQ))
   ie=seq[start-1:start-1+ell]
  for x in set(ie):
   covering_counts[x]+=1
 payload=lQ;decoded=[]
 oE=[sym for _s,lits,_e,_d in n8 for _p,sym in lits];ok=True
 for _start,lits,ell,d in n8:
  ll=len(lits)
  if ll>len(oE):
   ok=False
   break
  decoded.extend(oE[:ll]);oE=oE[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oE)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rh(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kQ=False,nW="cheapest",iA="fixed",
 header_mode="primary",r5="primary",iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 n8=[];tq=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tq.append((start,arg))
  else:
   if tq:
    n8.append((tq[0][0],list(tq),0,0));tq=[]
   n8.append((start,[],ell,arg))
 if tq:
  n8.append((tq[0][0],list(tq),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in n8 for _p,sym in lits)
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pt(ll):
  if r5=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jR(ell,d):
  if nW=="medium":
   return 24,"medium_copy"
  if nW=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mm=0
 if header_mode!="excluded":
  mm=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lQ=0
 split={"header":mm//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mm//2}
 for idx,(start,lits,ell,d)in enumerate(n8,1):
  if lits:
   ll=len(lits);tag=8*pt(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lQ+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lQ))
   ie=[sym for _p,sym in lits]
  else:
   charge,label=jR(ell,d);lQ+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lQ))
   ie=seq[start-1:start-1+ell]
  for x in set(ie):
   covering_counts[x]+=1
 payload=lQ;decoded=[]
 oE=[sym for _s,lits,_e,_d in n8 for _p,sym in lits];ok=True
 for _start,lits,ell,d in n8:
  ll=len(lits)
  if ll>len(oE):
   ok=False
   break
  decoded.extend(oE[:ll]);oE=oE[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mm+payload;ok=bool(ok and decoded==seq and not oE)
 return{"total":total,"header":mm,"preamble":mm,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oL(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kQ=False,rL=4,iA="fixed",header_mode=
 "primary",iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mk=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lQ=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pd= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ie=[arg]
  else:
   d=arg;q2=nP(ell)
   if rL>0 and d in ring:
    pd=ring.index(d);charge=4+q2;split["rep_match"]+=charge
   else:
    pd= -1;charge=20+q2;split["explicit_match"]+=charge
   if rL>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rL:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ie=seq[start-1:start-1+ell]
  lQ+=charge
  elements.append((idx,kind,start,ell,d,pd,charge,lQ))
  for x in set(ie):
   covering_counts[x]+=1
 payload=lQ;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mk+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mk,"preamble":mk,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rf(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kQ=False,tE=32,iA="fixed",header_mode=
 "primary",pw=8,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tE):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lQ=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iP=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iP;split["control"]+=8;split["literal_payload"]+=iP
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ie=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lQ+charge))
  else:
   _k,start,d,ell=item
   if ell<=pw:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ie=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lQ+charge))
  lQ+=charge
  for x in set(ie):
   covering_counts[x]+=1
 payload=lQ;decoded=[];ok=True
 for item in grouped:
  if item[0]=="literal":
   decoded.extend(seq[item[1]:item[1]+item[2]])
  else:
   _k,_s,d,ell=item
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":grouped,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oK(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kQ=False,block=8,iA="fixed",header_mode=
 "primary",match_charge=16,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;s1=len(raw)
 blocks=(s1+block-1)//block if s1 else 0;full_blocks=s1//block
 partial_items=s1%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lQ=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jK=block if idx<=full_blocks*block else partial_items
  mQ=8.0/jK if jK else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mQ
   allocated[start]+=charge;ie=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mQ;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ie=seq[start:start+ell]
  lQ+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lQ if lQ!=int(lQ)else int(
   lQ)))
  for x in set(ie):
   covering_counts[x]+=1
 payload=split["control_mask"]+split["literal"]+split["match"];decoded=[];ok=True
 for kind,start,ell,d in raw:
  if kind=="literal":
   decoded.append(seq[start])
  else:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "blocks":blocks,"full_blocks":full_blocks,"partial_blocks":1 if
  partial_items else 0,"partial_items":partial_items,"block_size":block,
  "match_charge":match_charge,"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oN(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kQ=False,block=8,iA="fixed",header_mode=
 "primary",match_charge=16,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iB:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lj(seq,i,window,max_len,overlap,kQ)
  il=ell<min_match
  if lazy and not il and i+1<n:
   qI,_dn=lj(seq,i+1,window,max_len,overlap,kQ)
   if qI>=ell+1:
    il=True
  if il:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;s1=len(raw)
 blocks=(s1+block-1)//block if s1 else 0;full_blocks=s1//block
 partial_items=s1%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lQ=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jK=block if idx<=full_blocks*block else partial_items
  mQ=8.0/jK if jK else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mQ
   allocated[start]+=charge;ie=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mQ;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ie=seq[start:start+ell]
  lQ+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lQ if lQ!=int(lQ)else int(
   lQ)))
  for x in set(ie):
   covering_counts[x]+=1
 payload=split["control_mask"]+split["literal"]+split["match"];decoded=[];ok=True
 for kind,start,ell,d in raw:
  if kind=="literal":
   decoded.append(seq[start])
  else:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "blocks":blocks,"full_blocks":full_blocks,"partial_blocks":1 if
  partial_items else 0,"partial_items":partial_items,"block_size":block,
  "match_charge":match_charge,"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def hw(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mH(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kQ=False,block=8,iA="fixed",header_mode=
 "primary",match_charge=16,iB=False,dq=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 width_v=max(1,nP(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iB:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dq if dq else hw(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lj(chunk,i,eff_w,cap,overlap,kQ);il=ell<min_match
   if lazy and not il and i+1<len(chunk):
    lb2=dq if dq else hw(i+1)
    qI,_dn=lj(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kQ)
    if qI>=ell+1:
     il=True
   if il:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iA=="huffman":
  lit_lengths=ct(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 e4=[0]*len(chunks)
 for item in raw:
  e4[item[0]]+=1
 blocks=sum((c+block-1)//block for c in e4)
 full_blocks=sum(c//block for c in e4)
 partial_blocks=sum(1 for c in e4 if c%block)
 partial_items=e4[-1]%block if e4 else 0;qv=Counter()
 jL=[];mt=[]
 for item in raw:
  ci=item[0];iQ=qv[ci];qv[ci]+=1;bi=iQ//block
  mt.append((ci,bi))
 jJ=Counter(mt);block_starts=[];kF=set()
 for item,key in zip(raw,mt):
  if key not in kF:
   kF.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lQ=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fZ=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mQ=8.0/jJ[mt[idx-1]]
  iu=(16.0/e4[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mQ+iu;allocated[start]+=charge
   ie=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mQ+iu
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ie=seq[start:start+ell]
  fZ[ci]+=base;lQ+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lQ if lQ!=int(lQ)else
   int(lQ)))
  for x in set(ie):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sv=(e4[ci]+block-1)//block
  fZ[ci]+=8*sv+(16 if header else 0)
 payload=split["flag_mask"]+split["literal"]+split["match"];decoded=[];ok=True
 for ci,chunk in enumerate(chunks):
  out=[]
  for _ci,kind,start,_pos,ell,d,_lb in[r for r in raw if r[0]==ci]:
   if kind=="literal":
    out.append(seq[start])
   else:
    if not d or d>len(out):
     ok=False
     break
    for _ in range(ell):
     out.append(out[-d])
  if out!=chunk:
   ok=False
  decoded.extend(out)
 total=header+payload;ok=bool(ok and decoded==seq)
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),e4[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fZ[ci])for ci in range(len(
  chunks)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "blocks":blocks,"full_blocks":full_blocks,"partial_blocks":
  partial_blocks,"partial_items":partial_items,"block_size":block,
  "match_charge":match_charge,"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "chunks":len(chunks),"chunk_size":chunk_size,"per_chunk":per_chunk,
  "block_starts":block_starts}
def nC(of,ring,kB):
 if kB and of in ring:
  slot=ring.index(of)
  if slot==1:
   ring[0],ring[1]=ring[1],ring[0]
  elif slot==2:
   ring[:]=[ring[2],ring[0],ring[1]]
  return slot,0,0
 if of==1:
  slot,extra,value=3,0,0
 else:
  extra=of.bit_length()-1;slot=3+extra;value=of-(1<<extra)
 if kB:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rj(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kQ=False,kB=True,iA=
 "huffman",header_mode="primary",l5=0,iB=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 qW={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nP(v))if v>1 else 1
 lB=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lB):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iB:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qW[block[i]],None
     ))
    i+=1
    continue
   ell,d=lj(block,i,window,max_len,overlap,kQ)
   il=ell<min_match
   if lazy and not il and i+1<len(block):
    qI,_dn=lj(block,i+1,window,max_len,overlap,kQ)
    if qI>=ell+1:
     il=True
   if il:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qW[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nC(d,ring,kB);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 e3=[0]*len(lB)
 for item in raw:
  e3[item[0]]+=1
 iF=[];fV=[];block_headers=[]
 for bi in range(len(lB)):
  items=[r for r in raw if r[0]==bi];oR=Counter(r[9]for r in items)
  q3=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iv(oR);ll,_,_=iv(q3)
  iF.append(ml);fV.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oR)+4*len(q3))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lQ=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fY=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iA=="fixed":
   oQ=width_v
  else:
   oQ=iF[bi][sym]
  ki=fV[bi][ls]if ls is not None else 0
  l4=extra+(l5 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oQ;split["length_tree"]+=ki
  split["extra_offset"]+=l4;jF=oQ+ki+l4
  element_bases.append(jF)
  iu=(block_headers[bi]/e3[bi]if e3[
   bi]else 0.0)
  charge=jF+iu
  if kind=="literal":
   allocated[start]+=charge;ie=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ie=seq[start:start+ell]
  fY[bi]+=jF;lQ+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lQ if lQ!=int(
   lQ)else int(lQ)))
  for x in set(ie):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lB):
  out=[];ring=[1,1,1]
  for r in[x for x in raw if x[0]==bi]:
   if r[1]=="literal":
    out.append(seq[r[2]])
   else:
    slot,value=r[5],r[8]
    if slot<=2:
     of=ring[slot]
     if slot==1:
      ring[0],ring[1]=ring[1],ring[0]
     elif slot==2:
      ring[:]=[ring[2],ring[0],ring[1]]
    elif slot==3:
     of=1
     if kB:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kB:
      ring[:]=[of,ring[0],ring[1]]
    if of!=r[4]or not of or of>len(out):
     ok=False
     break
    for _ in range(r[3]):
     out.append(out[-of])
  if out!=block:
   ok=False
  decoded.extend(out)
 total=header+payload;ok=bool(ok and decoded==seq)
 per_block=tuple((bi,min(block_size,n-bi*block_size),e3[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fY[bi])for bi in range(len(
  lB)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lB),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iF),"length_distinct":sum(
  len(x)for x in fV),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cK(tF):
 bits=bin(tF+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lC(seq,block_size=4096,tS=True,tT=True,tU=True
 ,f1=False,group_size=50,header_mode="primary",j5=
 False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq))
 lB=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];th=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];it=0;lQ=0.0;decoded=[];ok=True
 for bi,block in enumerate(lB):
  base=bi*block_size;fM=hD(set(block));sent=kI(block)
  if f1:
   alphabet=[sent]+fM
  else:
   alphabet=fM+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tS:
   ext=block+[sent];order=cT([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jS=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jS=[base+j for j in range(len(block))]
  if tT:
   mtf=mU(last,alphabet)
  else:
   mtf=[]
  th.extend(mtf)
  eO=([ln for val,ln in tG(mtf)if val==0]if tT
   else[])
  zero_runs.extend(eO);coded=[]
  if tT:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tU:
     tF=1
     while j+tF<len(mtf)and mtf[j+tF]==0:
      tF+=1
     cover=tuple(range(j,j+tF))
     for sym in cK(tF):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tF
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jP=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jP=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if j5:
   width=max(1,nP(jP))if jP>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jP)}
   ng=0
  else:
   lengths=ct(freq,list(range(jP)),20);ng=5
   rG=lengths[0]
   for sym in range(jP):
    ng+=1+2*abs(lengths[sym]-rG);rG=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jP))
  groups= -(-len(coded)//group_size);it+=groups;g3=3+15+groups
  kd=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lM=sum(lengths[sym]for sym,_k,_c in coded)
  rz=(kd+g3+ng);block_headers.append(kd)
  block_overheads.append(rz);split["block_header"]+=kd
  split["selector"]+=g3;split["table_header"]+=ng
  split["coded"]+=lM
  per_block.append((bi,len(block),a_size,primary_index,len(
   eO),len(coded),groups,rz+lM))
  spread=(rz+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rz/len(coded);lQ+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lQ if lQ!=int(lQ)else
    int(lQ)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pg=set()
   for j in cover:
    pos=jS[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pg.add(seq[pos])
   for x in pg:
    covering_counts[x]+=1
  if tT:
   for j,v in enumerate(mtf):
    if v==0 and jS[j]is not None:
     covered_counts[seq[jS[j]]]+=1
  tO=[sym for sym,_k,_c in coded]
  if j5:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tO)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=k7(lengths,list(range(jP)))
   bitstr="".join(codes[sym]for sym in tO)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tO or consumed!=lM:
   ok=False
  if tT:
   ti=[];tq=[]
   for sym in got:
    if sym==eob:
     break
    if tU and sym in(0,1):
     tq.append(sym)
     continue
    if tq:
     tF=sum((d+1)*(1<<k)for k,d in enumerate(tq))
     ti.extend([0]*tF);tq=[]
    ti.append(0 if sym==0 else sym-1)
   if tq:
    tF=sum((d+1)*(1<<k)for k,d in enumerate(tq))
    ti.extend([0]*tF)
   lst=list(alphabet);q0=[]
   for idx in ti:
    x=lst[idx];q0.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   q0=[alphabet[sym]for sym in got if sym!=eob]
  if tS:
   starts={}
   for pos,x in enumerate(sorted(q0,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in q0:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nV=[];idx=primary_index
   for _ in range(len(q0)):
    nV.append(q0[idx]);idx=lf[idx]
   tz=nV[::-1];nM=tz[:-1]
   if tz!=ext:
    ok=False
  else:
   nM=q0
  if nM!=block:
   ok=False
  decoded.extend(nM)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lB),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":th,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":it,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eM(value):
 return 8*(-(-max(1,value.bit_length())//7))
def t2(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kQ=False,rL=4,d4=
 False,dF=True,lH="choice",container_mode=
 "primary",gT=2):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 wlit=max(1,nP(v))if v else 0
 lJ=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lQ=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lJ):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lj(chunk,i,window,max_len,overlap,kQ)
   il=ell<min_match
   if lazy and not il and i+1<m:
    qI,_dn=lj(chunk,i+1,window,max_len,overlap,kQ)
    if qI>=ell+1:
     il=True
   if il:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];ni=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gT+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    q2=nP(ell)
    if rL>0 and arg in ring:
     slot=ring.index(arg);charge=4+q2;tkind="rep_match"
    else:
     slot= -1;charge=20+q2;tkind="explicit_match"
    if rL>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rL:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   ni+=charge
  props=8 if(dF or ci==0)else 0;kn=40+props
  iE=ni+32;hc=24;f8=m*wlit
  if lH=="uncompressed":
   choice="uncompressed"
  elif lH=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kn+iE<=hc+
    f8 else"uncompressed")
  if d4 or ci==0:
   reset="dict+state+props"
  elif dF:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kd=kn;iP=iE
  else:
   kd=hc;iP=f8;reset="uncompressed"
  chunk_headers+=kd;chunk_payloads+=iP
  tI=(hc+f8-kd-iP)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kd,iP,tI))
  counts[choice+"_chunk"]+=1;spread=kd/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lV=32/m
   for t in range(m):
    allocated[base+t]+=lV
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lQ+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lQ))
    element_bases.append(charge);ie=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ie):
     covering_counts[x]+=1
    if tkind=="literal":
     lit_freq[arg]+=1
    else:
     ml_vals.append(ell);of_vals.append(arg)
     if slot>=0:
      rep_slots.append(slot)
     for t in range(ell):
      covered_counts[chunk[start+t]]+=1
   out=[]
   for tkind,start,ell,arg,slot,charge in tokens:
    if tkind=="literal":
     out.append(arg)
    elif not arg or arg>len(out):
     ok=False
     break
    else:
     for _ in range(ell):
      out.append(out[-arg])
  else:
   lQ+=iP
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iP,lQ))
   element_bases.append(iP)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lF=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lF)//8
  )
 varints=(eM(1),eM(unpadded),eM(n)
  )
 ow=8+sum(varints);mr=ow+(-ow)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lF,"index":mr,
  "stream_footer":96}
 if container_mode=="no_container":
  for key in("stream_header","block_header","block_padding","check",
   "index","stream_footer"):
   split[key]=0
 elif container_mode=="no_index_footer_check":
  for key in("check","index","stream_footer"):
   split[key]=0
 elif container_mode=="no_header":
  split["stream_header"]=0;split["block_header"]=0
 total=sum(split.values());payload=chunk_payloads;header=total-payload
 fixed=total-chunk_headers-chunk_payloads
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lJ),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fe=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eo=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
en=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dI=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dP(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fe)-1):
  if fe[idx]<=ml<fe[idx+1]:
   return(257+idx,fe[idx],eo[idx])
 return 285,258,0
def c7(of):
 of=min(max(of,1),32768)
 for idx in range(len(en)-1):
  if en[idx]<=of<en[idx+1]:
   return(idx,en[idx],dI[idx])
 return(29,en[29],dI[29])
def nA(lengths):
 out=[];i=0;total=len(lengths)
 while i<total:
  val=lengths[i];run=1
  while i+run<total and lengths[i+run]==val:
   run+=1
  if val==0 and run>=11:
   take=min(run,138);out.append((18,take,7))
  elif val==0 and run>=3:
   take=min(run,10);out.append((17,take,3))
  elif val!=0 and i>0 and lengths[i-1]==val and run>=3:
   take=min(run,6);out.append((16,take,2))
  else:
   take=1;out.append((val,1,0))
  i+=take
 return out
def oo(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kQ=False,lA="dynamic",container_mode="primary",
 kp=None,dr=0):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 wlit=max(1,nP(v))if v else 0
 if kp:
  chunks=[seq[i:i+kp]for i in range(0,n,kp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lQ=0;decoded=[];ok=True;qN=tuple(0 for _ in range(286))
 ma=tuple(0 for _ in range(30));qM=tuple(0 for _ in range(19))
 oi=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kp if kp else 0);m=len(chunk)
  fO=hD(set(chunk))
  sym_of={x:i for i,x in enumerate(fO)};raw=[]
  if lA=="stored":
   raw=[]
  elif lA=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lj(chunk,i,window,max_len,overlap,kQ);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qI,_dn=lj(chunk,i+1,window,max_len,overlap,kQ
      )
     if qI>=ell+1:
      emit=True
    if emit:
     raw.append((i,"literal",chunk[i],1));i+=1
    else:
     raw.append((i,"match",d,ell));i+=ell
  ll_freq=Counter();dist_freq=Counter()
  for _st,kind,arg,ell in raw:
   if kind=="literal":
    ll_freq[sym_of[arg]]+=1
   else:
    ll_freq[dP(ell)[0]]+=1;dist_freq[c7(arg)[0]]+=1
  if lA!="stored":
   ll_freq[256]+=1
  if lA in("dynamic","static"):
   iC=ct(ll_freq,list(range(286)),15)
   fQ=ct(dist_freq,list(range(30)),15)
  elif lA=="fixed":
   iC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fQ={x:5 for x in range(30)}
  else:
   iC={x:0 for x in range(286)};fQ={x:0 for x in range(30)}
  s7=[iC[x]for x in range(286)]
  n2=[fQ[x]for x in range(30)]
  if lA in("dynamic","static"):
   rle=nA(s7+n2);sA=Counter(sym for sym,_t,_e in rle)
   h7=ct(sA,list(range(19)),7)
   table=sum(h7[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lA=="fixed":
   rle=[];h7={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h7={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qN=tuple(s7);ma=tuple(n2)
   qM=tuple(h7[x]for x in range(19));oi=list(rle)
  ni=0;mT=0;iG=0
  if lA=="stored":
   ni=m*wlit;lQ+=ni
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ni,
    lQ))
   element_bases.append(ni)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iC[sym_of[arg]];mT+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dP(ell);dsym,_db,dextra=c7(arg)
     charge=(iC[lsym]+lextra+fQ[dsym]+dextra);iG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ie=chunk[start:start+ell]
     for x in set(ie):
      covering_counts[x]+=1
     for x in ie:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ni+=charge;lQ+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lQ))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qK=(0 if lA=="stored"else iC[256])
  if lA!="stored":
   lQ+=qK
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qK,
    lQ))
   element_bases.append(qK);counts["eob"]+=1
  if lA=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ni+qK))%8
  gzip_header=80+dr;trailer=64;g7=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   g7=0
  iH=(gzip_header+block_header+g7+ni+
   qK+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=g7;split["tokens"]+=ni;split["eob"]+=qK
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mT+iG,mT,iG
   ,gzip_header,block_header,g7,ni,qK,padding,
   trailer,iH))
  if out!=chunk:
   ok=False
  decoded.extend(out)
 total=sum(split.values());payload=split["tokens"]+split["eob"];header=total-payload
 if n:
  per=(total-split["tokens"])/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"members":len(chunks),
  "per_member":tuple(per_member),"counts":counts,"ml_vals":ml_vals,
  "of_vals":of_vals,"len_syms":len_syms,"dist_syms":dist_syms,
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qN
  ,"dist_lengths":ma,"cl_lengths":qM,"rle":oi,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pL(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kQ=False,lA="dynamic",container_mode="primary",
 kp=None,dr=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 wlit=max(1,nP(v))if v else 0
 if kp:
  chunks=[seq[i:i+kp]for i in range(0,n,kp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lQ=0;decoded=[];ok=True;qN=tuple(0 for _ in range(286))
 ma=tuple(0 for _ in range(30));qM=tuple(0 for _ in range(19))
 oi=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kp if kp else 0);m=len(chunk)
  fO=hD(set(chunk))
  sym_of={x:i for i,x in enumerate(fO)};raw=[]
  if lA=="stored":
   raw=[]
  elif lA=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lj(chunk,i,window,max_len,overlap,kQ);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qI,_dn=lj(chunk,i+1,window,max_len,overlap,kQ
      )
     if qI>=ell+1:
      emit=True
    if emit:
     raw.append((i,"literal",chunk[i],1));i+=1
    else:
     raw.append((i,"match",d,ell));i+=ell
  ll_freq=Counter();dist_freq=Counter()
  for _st,kind,arg,ell in raw:
   if kind=="literal":
    ll_freq[sym_of[arg]]+=1
   else:
    ll_freq[dP(ell)[0]]+=1;dist_freq[c7(arg)[0]]+=1
  if lA!="stored":
   ll_freq[256]+=1
  if lA in("dynamic","static"):
   iC=ct(ll_freq,list(range(286)),15)
   fQ=ct(dist_freq,list(range(30)),15)
  elif lA=="fixed":
   iC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fQ={x:5 for x in range(30)}
  else:
   iC={x:0 for x in range(286)};fQ={x:0 for x in range(30)}
  s7=[iC[x]for x in range(286)]
  n2=[fQ[x]for x in range(30)]
  if lA in("dynamic","static"):
   rle=nA(s7+n2);sA=Counter(sym for sym,_t,_e in rle)
   h7=ct(sA,list(range(19)),7)
   table=sum(h7[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lA=="fixed":
   rle=[];h7={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h7={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qN=tuple(s7);ma=tuple(n2)
   qM=tuple(h7[x]for x in range(19));oi=list(rle)
  ni=0;mT=0;iG=0
  if lA=="stored":
   ni=m*wlit;lQ+=ni
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ni,
    lQ))
   element_bases.append(ni)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iC[sym_of[arg]];mT+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dP(ell);dsym,_db,dextra=c7(arg)
     charge=(iC[lsym]+lextra+fQ[dsym]+dextra);iG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ie=chunk[start:start+ell]
     for x in set(ie):
      covering_counts[x]+=1
     for x in ie:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ni+=charge;lQ+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lQ))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qK=(0 if lA=="stored"else iC[256])
  if lA!="stored":
   lQ+=qK
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qK,
    lQ))
   element_bases.append(qK);counts["eob"]+=1
  if lA=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ni+qK))%8
  zlib_header=16+dr;trailer=32;g7=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   g7=0
  iH=(zlib_header+block_header+g7+ni+
   qK+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=g7;split["tokens"]+=ni;split["eob"]+=qK
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mT+iG,mT,iG
   ,zlib_header,block_header,g7,ni,qK,padding,
   trailer,iH))
  if out!=chunk:
   ok=False
  decoded.extend(out)
 total=sum(split.values());payload=split["tokens"]+split["eob"];header=total-payload
 if n:
  per=(total-split["tokens"])/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"members":len(chunks),
  "per_member":tuple(per_member),"counts":counts,"ml_vals":ml_vals,
  "of_vals":of_vals,"len_syms":len_syms,"dist_syms":dist_syms,
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qN
  ,"dist_lengths":ma,"cl_lengths":qM,"rle":oi,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sj(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kQ=False,lA="dynamic",container_mode="primary",
 kp=None,dr=0):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 wlit=max(1,nP(v))if v else 0
 if kp:
  chunks=[seq[i:i+kp]for i in range(0,n,kp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lQ=0;decoded=[];ok=True;qN=tuple(0 for _ in range(286))
 ma=tuple(0 for _ in range(30));qM=tuple(0 for _ in range(19))
 oi=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kp if kp else 0);m=len(chunk)
  fO=hD(set(chunk))
  sym_of={x:i for i,x in enumerate(fO)};raw=[]
  if lA=="stored":
   raw=[]
  elif lA=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lj(chunk,i,window,max_len,overlap,kQ);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qI,_dn=lj(chunk,i+1,window,max_len,overlap,kQ
      )
     if qI>=ell+1:
      emit=True
    if emit:
     raw.append((i,"literal",chunk[i],1));i+=1
    else:
     raw.append((i,"match",d,ell));i+=ell
  ll_freq=Counter();dist_freq=Counter()
  for _st,kind,arg,ell in raw:
   if kind=="literal":
    ll_freq[sym_of[arg]]+=1
   else:
    ll_freq[dP(ell)[0]]+=1;dist_freq[c7(arg)[0]]+=1
  if lA!="stored":
   ll_freq[256]+=1
  if lA in("dynamic","static"):
   iC=ct(ll_freq,list(range(286)),15)
   fQ=ct(dist_freq,list(range(30)),15)
  elif lA=="fixed":
   iC={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fQ={x:5 for x in range(30)}
  else:
   iC={x:0 for x in range(286)};fQ={x:0 for x in range(30)}
  s7=[iC[x]for x in range(286)]
  n2=[fQ[x]for x in range(30)]
  if lA in("dynamic","static"):
   rle=nA(s7+n2);sA=Counter(sym for sym,_t,_e in rle)
   h7=ct(sA,list(range(19)),7)
   table=sum(h7[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lA=="fixed":
   rle=[];h7={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h7={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qN=tuple(s7);ma=tuple(n2)
   qM=tuple(h7[x]for x in range(19));oi=list(rle)
  ni=0;mT=0;iG=0
  if lA=="stored":
   ni=m*wlit;lQ+=ni
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ni,
    lQ))
   element_bases.append(ni)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iC[sym_of[arg]];mT+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dP(ell);dsym,_db,dextra=c7(arg)
     charge=(iC[lsym]+lextra+fQ[dsym]+dextra);iG+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ie=chunk[start:start+ell]
     for x in set(ie):
      covering_counts[x]+=1
     for x in ie:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ni+=charge;lQ+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lQ))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qK=(0 if lA=="stored"else iC[256])
  if lA!="stored":
   lQ+=qK
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qK,
    lQ))
   element_bases.append(qK);counts["eob"]+=1
  if lA=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ni+qK))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dr if mi==0 else 0;g7=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   g7=0
  iH=(local_header+central_directory+eocd+extra+block_header+
   g7+ni+qK+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=g7;split["tokens"]+=ni;split["eob"]+=qK
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mT+iG,mT,iG
   ,local_header,block_header,g7,ni,qK,padding,
   central_directory,eocd,extra,iH))
  if out!=chunk:
   ok=False
  decoded.extend(out)
 total=sum(split.values());payload=split["tokens"]+split["eob"];header=total-payload
 if n:
  per=(total-split["tokens"])/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"members":len(chunks),
  "per_member":tuple(per_member),"counts":counts,"ml_vals":ml_vals,
  "of_vals":of_vals,"len_syms":len_syms,"dist_syms":dist_syms,
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qN
  ,"dist_lengths":ma,"cl_lengths":qM,"rle":oi,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lA=="stored"else 8)}
jd=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jp(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jd,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gu(header):
 return sum(header)
def r6(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lZ=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if lZ:
  chunks=[seq[i:i+lZ]for i in range(0,n,lZ)]or[[]]
 else:
  chunks=[seq]
 name=b"identifiers"
 if fmt=="short":
  name=b"x"
 elif fmt=="longname":
  name=b"a"*101
 prefix=b""
 if fmt=="prefix":
  prefix=b"identifiers-prefix"
 gG=0;jZ=0
 if fmt in("pax","longname"):
  gG=1;jZ=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 eR=0;gz=0;fN=0;kd=0;eS=0
 lQ=0;decoded=[];ok=True;ip=None;mb=0;rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   r3=m*wlit;data_bytes=dict_bytes+(r3+7)//8;data_bits=r3
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  h4=((data_bytes+511)//512)*512 if data_bytes else 0
  nN=h4-data_bytes
  hdr=jp(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   ip=hdr;mb=data_bytes
  kd+=4096;eS+=8*h4;eR+=data_bits
  gz+=byte_pad;fN+=nN;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=h4//512
  o3.append((ei,m,fmt,data_mode,m,4096,8*h4,8*nN+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lQ+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 qJ=8*512*end_blocks
 subtotal_bytes=512*gG+(512 if gG else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in o3)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 ky=8*record_bytes;l4=8*jZ;od=len(chunks)
 split={"header_name":800*od,"header_rest":3296*od,
  "extra_entry":l4,"data_bits":eR,"dictionary":8*
  dict_bytes*od if data_mode=="dictionary"else 0,"byte_padding":
  gz,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in o3)),"end_blocks":qJ,"record_padding":
  ky}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eR
 if container_mode=="data_only":
  total=payload;split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=split["header_name"]+split["header_rest"]+split["extra_entry"]
  split["header_name"]=0;split["header_rest"]=0;split["extra_entry"]=0
 elif container_mode=="no_end_record":
  total-=split["end_blocks"]+split["record_padding"];split["end_blocks"]=0
  split["record_padding"]=0
 header=total-payload;fixed=header
 if n:
  per=(wlit if data_mode in("wlit","dictionary")else 8)+fixed/n
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+fixed/n
   else:
    allocated[t]=per
 ok=bool(ok and decoded==seq)
 checksum=gu(ip)if ip else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":od,
  "chunk_size":lZ or 0,"window":blocking,"per_chunk":tuple(
  o3),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eS,"packed_bytes":
  eS//8,"metadata":{"bytes":total_bytes,"pack":od,
  "unpack":end_blocks,"files":od+gG,"name_bytes":len(
  name)},"lit_bits":eR,"rep_bits":gz,"exp_bits":
  split["block_padding"],"uncomp_bits":ky,"files":od+
  gG,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mb,
  "data_blocks_bytes":((mb+511)//512)*512 if mb else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hk=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def ho(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
 ):
 namesize=len(name)+1
 if fmt in("newc","newc_crc"):
  magic=b"070702"if fmt=="newc_crc"else b"070701"
  vals=(ino,mode,0,0,nlink,0,size,0,0,0,0,namesize,check)
  hdr=magic+b"".join(("%08x"%x).encode()for x in vals);assert len(hdr)==110
  return hdr,vals
 if fmt=="odc":
  vals=(0,ino,mode,0,0,nlink,0,0,namesize,size);widths=(6,6,6,6,6,6,6,11,6,11)
  hdr=b"070707"+b"".join(("%0*o"%(w,x)).encode()for w,x in zip(widths,
   vals))
  assert len(hdr)==76
  return hdr,vals
 vals=(0o070707,0,ino,mode,0,0,nlink,0,0,0,namesize,(size>>16)&0xffff,
  size&0xffff)
 hdr=b"".join(x.to_bytes(2,"big")for x in vals);assert len(hdr)==26
 return hdr,vals
def ny(fmt,mn,rp):
 total=mn+rp+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fy(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nY(seq,fmt="newc",trailer=True,archive_block=512,oW=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lZ=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if lZ:
  chunks=[seq[i:i+lZ]for i in range(0,n,lZ)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  name=b"x"
 elif oW=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 eR=0;gz=0;lQ=0;decoded=[];ok=True;rE=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mc=();mb=0;j3=0;fS=0;subtotal_bytes=0
 def jZ(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nF(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jZ(kind)
  hdr,_vals=ho(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=ny(fmt,len(hdr),len(ename));dpad=fy(fmt,len(edata))
  tQ=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tQ
  subtotal_bytes+=tQ;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nF(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  check=sum(payload)%(1<<32)if fmt=="newc_crc"else 0
  hdr,vals=ho(name,data_bytes,fmt=fmt,check=check)
  npad=ny(fmt,len(hdr),len(name));dpad=fy(fmt,data_bytes)
  if ei==0:
   mc=vals;mb=data_bytes;j3=check;fS=dpad
  tb=6 if fmt!="binary"else 2;split["header_magic"]+=8*tb
  split["header_fields"]+=8*(len(hdr)-tb);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jV=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jV
  eR+=data_bits;gz+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o3.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 if extra_entry=="hardlink":
  nF("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=ho(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=ny(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jt=(-subtotal_bytes)%archive_block
 else:
  jt=0
 split["archive_padding"]=8*jt;total=sum(split.values())
 iP=eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  drop=split["header_magic"]+split["header_fields"]+split["name"]+split[
   "name_padding"]+split["extra_entry"]
  total-=drop
  for k in("header_magic","header_fields","name","name_padding",
   "extra_entry"):
   split[k]=0
 elif container_mode=="no_trailer_padding":
  drop=split["trailer_header"]+split["trailer_name"]+split[
   "trailer_padding"]+split["archive_padding"]
  total-=drop
  for k in("trailer_header","trailer_name","trailer_padding",
   "archive_padding"):
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);od=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  od,"chunk_size":lZ or 0,"window":archive_block,
  "per_chunk":tuple(o3),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mb+fS),
  "packed_bytes":mb+fS,"metadata":{"bytes":
  total_bytes,"pack":od,"unpack":1 if trailer else 0,"files":
  od+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eR,"rep_bits":gz,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  od+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":j3,"check_hex":"%08x"%j3,
  "data_bytes":mb,"data_padded_bytes":mb+fS,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jt,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mc,
  "header_hex":tuple("%08x"%x for x in mc),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":o3[0][5]//8 if o3 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kV=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nw=b"!<arch>\n"
fa=b"!<thin>\n"
def k5(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hm(data_bytes):
 return data_bytes%2
def ss(seq,fmt="primary",oW="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lZ=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if lZ:
  chunks=[seq[i:i+lZ]for i in range(0,n,lZ)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x/"
 elif oW=="no_slash":
  member_name="identifiers"
 elif oW=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 eR=0;gz=0;lQ=0;decoded=[];ok=True;rE=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mc=();gK=();mb=0;fS=0;l6=()
 gH=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nG(kP):
  nonlocal l6,gH
  hdr,vals,renders=k5("//",len(kP),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hm(len(kP));tQ=60+len(kP)+dpad
  split["extra_member"]+=8*tQ;counts["extra_member"]+=1;l6=vals
  gH=renders
 if fmt=="gnu"or oW=="long":
  nG((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=k5("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;l6=vals
  gH=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  if fmt=="bsd":
   name_field="#1/11";nd=data_bytes+11;split["extra_member"]+=88
   dpad=hm(nd)
  elif fmt=="gnu"or oW=="long":
   name_field="/0";nd=data_bytes;dpad=hm(data_bytes)
  else:
   name_field=member_name;nd=data_bytes;dpad=hm(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=k5(name_field,nd,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mc=vals;gK=renders;mb=data_bytes;fS=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eR+=data_bits
  gz+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  o3.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 total=sum(split.values());iP=0 if fmt=="thin"else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_global":
  total-=split["global_magic"];split["global_magic"]=0
 elif container_mode=="no_header":
  drop=sum(split[k]for k in("header_name","header_mtime","header_uid",
   "header_gid","header_mode","header_size","header_end_magic",
   "extra_member"))
  total-=drop
  for k in("header_name","header_mtime","header_uid","header_gid",
   "header_mode","header_size","header_end_magic","extra_member"):
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);od=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  od,"chunk_size":lZ or 0,"window":68,"per_chunk":tuple(
  o3),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mb)+
  fS),"packed_bytes":(0 if fmt=="thin"else mb)+
  fS,"metadata":{"bytes":total_bytes,"pack":od,
  "unpack":extra_n,"files":od+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eR,"rep_bits":gz,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":od+
  extra_n,"extra_n":extra_n,"archive_blocks":od+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mb,"check_hex":str(
  mb).ljust(10),"data_bytes":mb,"data_padded_bytes":
  mb+fS,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fS,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mc,
  "header_hex":gK,"trailer_vals":l6,"trailer_hex":
  gH,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fi=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
ep=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nE(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hC(value):
 return len(nE(value))
def lr(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lq(fields):
 size=len(fields);body=nE(size)+fields;crc=lr(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eG(solid=False):
 fields=(nE(1)+nE(0)+nE(1 if solid else 0))
 return lq(fields)
def fE():
 fields=(nE(5)+nE(0)+nE(0))
 return lq(fields)
def eF(name,data_bytes,sc=None):
 if sc is None:
  sc=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sc,32,0,2,len(name_b))
 fields=b"".join(nE(x)for x in vals)+name_b;block,crc,size=lq(fields)
 renders=tuple(tuple(nE(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hC(size)),("type",1),(
  "header_flags",1),("data_size",hC(data_bytes)),("file_flags",
  1),("unpacked_size",hC(sc)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hC(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rI(seq,rar4=False,solid=False,extra_block=None,oW=
 "primary",container_mode="primary",data_mode="wlit",lZ=None,
 g6=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if lZ or g6:
  size=lZ or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long":
  member_name="a"*101
 elif oW=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 eR=0;gz=0;lQ=0;decoded=[];ok=True;rE=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 j1={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*j1[extra_block];counts["extra_member"]+=1
 first={};tZ=len(chunks)if g6 else 1;pm=7 if rar4 else 8
 mN=13 if rar4 else 8;split["signature"]+=8*pm*tZ
 split["main_header"]+=8*mN*tZ;split["end_header"]+=64*tZ
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  directory=oW=="directory";stored=0 if directory else data_bytes
  sc=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eF(member_name,stored,
   sc)
  if ei==0:
   first={"crc":crc,"hsize":hsize,"vals":vals,"renders":renders,"widths":
    widths,"data_bytes":data_bytes,"stored":stored,"block_bytes":len(
    block),"byte_pad":byte_pad}
  split["file_crc"]+=32;split["file_header_size"]+=8*widths[1][1]
  split["file_type"]+=8;split["file_header_flags"]+=8
  split["file_data_size"]+=8*widths[4][1];split["file_flags"]+=8
  split["file_unpacked"]+=8*widths[6][1];split["file_attributes"]+=8
  split["file_compression"]+=8;split["file_host"]+=8
  split["file_name_length"]+=8*widths[10][1];split["file_name"]+=8*len(member_name)
  if directory:
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 total=sum(split.values())
 iP=0 if oW=="directory"else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  n5=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in n5)
  for k in n5:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);od=len(chunks);total_bytes=total//8
 main_block,main_crc,mP=eG(solid)
 ob,sP,oc=fE()
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  od,"chunk_size":(lZ or 4096)if(lZ or
  g6)else 0,"window":51,"per_chunk":tuple(o3),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":od,"unpack":extra_n,
  "files":od+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eR,"rep_bits":gz,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":od+extra_n,"extra_n"
  :extra_n,"archive_blocks":od+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nE(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+od+extra_n+(2*(tZ-1)if g6 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mP,sP,oc),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oc,sP),
  "trailer_hex":tuple(tuple(nE(x))for x in(5,0,0)),"magic":
  ep if rar4 else fi,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fb=tuple(b"MSCF")
def p5(value):
 return int(value).to_bytes(2,"little")
def p6(value):
 return int(value).to_bytes(4,"little")
def qo(seq,ha=0,reserved_area=False,o5=False,
 set_id=0,ov=0,oW="primary",container_mode="primary",
 data_mode="wlit",lZ=None,j6=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ or j6
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long":
  member_name="a"*101
 elif oW=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=oW=="directory";files=len(chunks)
 folders=files if j6 else 1
 jZ=12 if reserved_area else 24 if o5 else 0
 extra_n=1 if reserved_area else 2 if o5 else 0
 flags=0x0004 if reserved_area else 0x0003 if o5 else 0
 coff_files=36+jZ+8*folders;h6=16+len(member_name)+1
 data_start=coff_files+h6*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o3=[];lI=[];eR=0
 gz=0;lQ=0;decoded=[];ok=True;rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=0 if directory else data_bytes
  blocks=max(1,(stored+block_size-1)//block_size)
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"cab",data_mode,m,8*h6,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 total_blocks=sum(r["blocks"]for r in lI)
 i0=sum(r["stored"]for r in lI)
 total_bytes=data_start+i0+8*total_blocks;folder_starts=[]
 cursor=data_start
 if j6:
  for row in lI:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cD=[r["blocks"]for r in lI]if j6 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if o5 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eR,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gz}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iP=0 if directory else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_cfheader":
  drop=tuple(k for k in split if k.startswith("cfheader_"))+(
   "reserved_area","prev_next_strings")
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_cffolder":
  drop=("cffolder_coff_cab_start","cffolder_c_cf_data",
   "cffolder_type_compress")
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_cffile":
  drop=tuple(k for k in split if k.startswith("cffile_"))
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_cfdata_headers":
  total-=split["cfdata_headers"];split["cfdata_headers"]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0]
 j4=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,ov,folder_starts[0],total_blocks,ha,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(p6(total_bytes)),tuple(p6(
  coff_files)),tuple(p6(folder_starts[0])),tuple(p5(
  total_blocks)),tuple(p5(ha)),tuple(p6(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(o3)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(p6(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i0,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,j4,j4,first["blocks"]),
  "trailer_hex":(tuple(p6(0)),tuple(p5(j4)),tuple(
  p5(j4))),"magic":fb,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":h6,
  "trailer_padded":8,"member_name":member_name,"end_magic":(ha
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cD),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sm=(0x60,0xEA)
def p3(value):
 return int(value).to_bytes(2,"little")
def p4(value):
 return int(value).to_bytes(4,"little")
def p2(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qi(seq,method=0,oj=None,extended=False,eN=0
 ,file_comment=0,oW="primary",container_mode="primary",data_mode=
 "wlit",lZ=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long":
  member_name="a"*101
 elif oW=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hP="identifiers.arj";directory=oW=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mO={"volume":0x04,"chapter":0x08}.get(oj,0)
 file_flags=0x01 if oj=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eN else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hP)+1+eN+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o3=[];lI=[];eR=0
 gz=0;lQ=0;decoded=[];ok=True;rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=0 if directory else data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI)
 total_bytes=main_block+files*file_block+i0+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hP),"main_name_nul":8
  ,"main_comment":8*eN,"main_comment_nul":8,"main_crc":32,
  "main_extended_size":16,"main_extended_data":128 if extended else 0,
  "file_header_id":16*files,"file_basic_size":16*files,"file_first_size":
  8*files,"file_archiver_version":8*files,"file_min_version":8*files,
  "file_host_os":8*files,"file_arj_flags":8*files,"file_method":8*files,
  "file_file_type":8*files,"file_reserved":8*files,"file_time_modified":
  32*files,"file_compressed_size":32*files,"file_original_size":32*files,
  "file_original_crc":32*files,"file_filespec_pos":16*files,
  "file_access_mode":16*files,"file_host_data":16*files,"file_name":8*len
  (member_name)*files,"file_name_nul":8*files,"file_comment":8*
  file_comment*files,"file_comment_nul":8*files,"file_crc":32*files,
  "file_extended_size":16*files,"extra_entry":0,"data_bits":0 if
  directory else eR,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gz,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iP=0 if directory else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_main":
  drop=tuple(k for k in split if k.startswith("main_"))
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_file":
  drop=tuple(k for k in split if k.startswith("file_"))
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_end":
  drop=("end_marker_id","end_marker_size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_crc":
  drop=("main_crc","file_crc","file_original_crc");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+2
 mM=(p3(0xEA60)+p3(30)+bytes([30,11,1,2,mO,0,
  2,0])+p4(0)+p4(0)+p4(total_bytes)+p4(0)+
  p3(0)+p3(0)+bytes([0,0]))
 assert len(mM)==34
 main_crc=p2(mM+hP.encode()+b"\x00"+b"c"*
  eN+b"\x00")
 l8=(p3(0xEA60)+p3(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+p4(0)+p4(first["stored"])+
  p4(first["stored"])+p4(p2(first["payload"]))+p3
  (0)+p3(0x20)+p3(0))
 assert len(l8)==34
 file_crc=p2(l8+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mO,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  p2(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mM),tuple(hP.encode()),(0,),tuple(
  p4(main_crc)),tuple(l8),tuple(member_name.encode()),(0,),
  tuple(p4(file_crc)),tuple(p3(0xEA60)+p3(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(p4(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i0,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mO,file_flags),"trailer_hex":(
  tuple(p3(0xEA60)),tuple(p3(0)),tuple(p4(main_crc))),
  "magic":sm,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mO,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jc="-lh0-"
def qa(value):
 return int(value).to_bytes(2,"little")
def qb(value):
 return int(value).to_bytes(4,"little")
def li(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def gl(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def q4(seq,method="-lh0-",level=1,gF=None,oW=
 "primary",container_mode="primary",data_mode="wlit",lZ=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long":
  member_name="a"*101
 elif oW=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=oW=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gl(gF)
 extra_n=1 if gF else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 du=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 lI=[];eR=0;gz=0;lQ=0;decoded=[];ok=True
 rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=0 if directory else data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI)
 total_bytes=files*header_block+i0+1;sX=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sX*files,"os_id":8*sX*files,"extended_size":16*sX*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eR,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gz,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iP=0 if directory else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  drop=tuple(k for k in split if k not in("data_bits","dictionary",
   "byte_padding","end_marker"))
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_marker"];split["end_marker"]=0
 elif container_mode=="no_crc":
  drop=("header_checksum","crc16");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 crc16=li(first["payload"])
 body=(method.encode()+qb(first["stored"])+qb(first["stored"]
  )+qb(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qa(crc16)+b"U"+qa(len(extended_data)))
 assert len(body)==du;checksum=sum(body)%256
 nd=(qa(du)if level==2 else bytes([
  du]))
 header_bytes=(nd+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(du,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nd),(checksum,),tuple(method.encode()),tuple(
  qb(first["stored"])),tuple(member_name.encode()),tuple(qa(
  crc16)),(0x55,)if level else(),tuple(qa(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qa(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
i8=2
i7=0x1A
def pZ(value):
 return int(value).to_bytes(2,"little")
def p1(value):
 return int(value).to_bytes(4,"little")
def k6(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qh(seq,method=2,oW="primary",container_mode="primary",
 data_mode="wlit",lZ=None):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long13":
  member_name="a"*13
 elif oW=="truncated":
  member_name=("a"*101)[:13]
 elif oW=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 l7=member_name[:13];tm=13-len(l7)
 directory=oW=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o3=[];lI=[];eR=0
 gz=0;lQ=0;decoded=[];ok=True;rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=0 if directory else data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI)
 total_bytes=files*header_block+i0+2
 split={"marker":8*files,"method":8*files,"filename":8*len(l7)*
  files,"nul_padding":8*tm*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eR,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gz,
  "end_marker":16}
 total=sum(split.values());iP=0 if directory else eR
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  drop=tuple(k for k in split if k not in("data_bits","dictionary",
   "byte_padding","end_marker"))
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_marker"];split["end_marker"]=0
 elif container_mode=="no_crc":
  total-=split["crc16"];split["crc16"]=0
 elif container_mode=="no_datetime":
  drop=("dos_date","dos_time");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 crc16=k6(first["payload"]);field=l7.encode()+bytes(tm)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+p1(first["stored"])+
  pZ(0x0021)+pZ(0)+pZ(crc16)+p1(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,l7,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(l7),tm,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(p1(first["stored"
  ])),tuple(pZ(0x0021)),tuple(pZ(crc16)),tuple(p1(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tm,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pZ(crc16))),"magic":(
  0x1A,method),"namesize":len(l7),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(l7),tm),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
je=0
pW=0xFDC4A7DC
def qe(value):
 return int(value).to_bytes(2,"little")
def qf(value):
 return int(value).to_bytes(4,"little")
def lv(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lw(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sk(seq,method=0,oW="primary",container_mode="primary",
 data_mode="wlit",lZ=None,eN=0,gD=0,
 tY=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long13":
  member_name="a"*13
 elif oW=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 l7=member_name[:13];tm=13-len(l7);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eN else 0)+(1 if gD else 0)+(1 if
  tY else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o3=[];lI=[];eR=0
 gz=0;lQ=0;decoded=[];ok=True;rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=0 if directory else data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eR+=data_bits;gz+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o3.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI)
 jZ=eN+files*(gD+tY)
 total_bytes=archive_block_bytes+eN+files*header_block+jZ\
  -eN+i0
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(l7)*files,
  "nul_padding":8*tm*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jZ,"data_bits":0 if directory else eR,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gz}
 total=sum(split.values());iP=0 if directory else eR
 hO=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lY=tuple(k for k in split if k not in hO and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hO)
  for k in hO:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lY)
  for k in lY:
   split[k]=0
 elif container_mode=="no_crc":
  drop=("crc16","crc32");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_datetime":
  drop=("dos_date","dos_time");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_reserved":
  total-=split["reserved"];split["reserved"]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 crc16=lv(first["payload"]);field=l7.encode()+bytes(tm)
 assert len(field)==13;first_offset=archive_block_bytes+eN;offsets=[]
 pos=first_offset
 for r in lI:
  offsets.append(pos);pos+=header_block+tY+gD+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lv(first["payload"])
 crc32=lw(first["payload"])
 cz=archive_block_bytes if eN else 0
 do=(offsets[0]+header_block+tY if gD else
  0)
 next_offset=offsets[1]if files>1 else 0
 gy=(qf(pW)+qf(first_offset)+qf(0)+
  bytes([2,10])+qf(cz)+qe(eN)+
  bytes(12)+bytes(2))
 assert len(gy)==34
 jV=(qf(pW)+qf(next_offset)+qf(offsets[0
  ])+qe(0x0021)+qe(0)+qe(crc16)+qf(first["stored"
  ])+qf(first["stored"])+bytes([2,10,deleted,0])+qf(
  do)+qe(gD)+field+bytes([tY,0])+
  qf(crc32)+bytes(1))
 assert len(jV)==header_block;header_bytes=gy+jV
 checksum=crc16
 header_vals=(pW,first_offset,0,2,10,cz,
  eN,12,pW,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,do,
  gD,l7,tY,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(l7),tm,13,method)
 header_hex=(tuple(qf(pW)),tuple(qf(first_offset)),
  tuple(qf(0)),(2,),(10,),tuple(qf(cz)),
  tuple(qe(eN)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qf(pW)),tuple(qf(next_offset)),tuple(qf(
  offsets[0])),tuple(qe(0x0021)),tuple(qe(0)),tuple(qe(
  crc16)),tuple(qf(first["stored"])),tuple(qf(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qf(do)),tuple(
  qe(gD)),tuple(field),(tY,),(0,),tuple(qf(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tm,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qe(crc16))),"magic":(
  pW,),"namesize":len(l7),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(l7),tm),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
k0=b"PACK"
def qc(value):
 return int(value).to_bytes(4,"little")
def rC(seq,oW="primary",container_mode="primary",data_mode=
 "wlit",lZ=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="x"
 elif oW=="long56":
  member_name="a"*56
 elif oW=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 l7=member_name[:56];tm=56-len(l7);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 lI=[];eR=0;gz=0;lQ=0;decoded=[];ok=True
 rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eR+=data_bits;gz+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o3.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI);jZ=0
 total_bytes=archive_block_bytes+i0+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(l7)*files,"nul_padding":8*tm*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eR,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gz}
 total=sum(split.values());iP=eR
 hO=("magic","directory_offset","directory_length")
 lY=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hO)
  for k in hO:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lY)
  for k in lY:
   split[k]=0
 elif container_mode=="no_filename":
  drop=("filename","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_offset_length":
  drop=("directory_offset","directory_length","file_offset","file_length"
   )
  total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 field=l7.encode()+bytes(tm);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gy=(k0+qc(dir_offset)+qc(dir_length))
 assert len(gy)==12
 jV=(field+qc(offsets[0])+qc(first["stored"]))
 assert len(jV)==header_block;header_bytes=gy+jV
 header_vals=("PACK",dir_offset,dir_length,l7,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l7),tm,56,0,layout,data_mode)
 header_hex=(tuple(k0),tuple(qc(dir_offset)),tuple(qc
  (dir_length)),tuple(field),tuple(qc(offsets[0])),tuple(qc(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tm,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  l7),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(l7),tm),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
k2=b"PWAD"
def qd(value):
 return int(value).to_bytes(4,"little")
def se(seq,oW="primary",mL="primary",container_mode=
 "primary",data_mode="wlit",lZ=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="X"
 elif oW=="lower":
  member_name="identifi"
 elif oW=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 l7=member_name[:8];tm=8-len(l7)
 magic=b"IWAD"if mL=="iwad"else k2;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 lI=[];eR=0;gz=0;lQ=0;decoded=[];ok=True
 rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eR+=data_bits;gz+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o3.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI);jZ=0
 total_bytes=archive_block_bytes+i0+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(l7)*files,"nul_padding":8*
  tm*files,"extra_entry":0,"data_bits":eR,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gz}
 total=sum(split.values());iP=eR
 hO=("magic","numlumps","infotableofs")
 lY=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hO)
  for k in hO:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lY)
  for k in lY:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 field=l7.encode()+bytes(tm);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gy=(magic+qd(files)+qd(dir_offset))
 assert len(gy)==12
 jV=(qd(offsets[0])+qd(first["stored"])+field)
 assert len(jV)==header_block;header_bytes=gy+jV
 header_vals=(magic.decode(),files,dir_offset,l7,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l7),tm,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qd(files)),tuple(qd(
  dir_offset)),tuple(qd(offsets[0])),tuple(qd(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tm,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(l7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l7),tm),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fd=b"KenSilverman"
def p7(value):
 return int(value).to_bytes(4,"little")
def qR(seq,oW="primary",rZ="primary",container_mode=
 "primary",data_mode="wlit",lZ=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifi.dat"
 elif oW=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 l7=member_name[:12];tm=12-len(l7)
 signature=b"kensilverman"if rZ=="lower_sig"else fd;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 lI=[];eR=0;gz=0;lQ=0;decoded=[];ok=True
 rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eR+=data_bits;gz+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o3.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI);jZ=0
 total_bytes=archive_block_bytes+i0+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(l7)*files
  ,"nul_padding":8*tm*files,"size":32*files,"extra_entry":0,
  "data_bits":eR,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gz}
 total=sum(split.values());iP=eR
 hO=("signature","numfiles");lY=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hO)
  for k in hO:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lY)
  for k in lY:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 field=l7.encode()+bytes(tm);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gy=(signature+p7(files));assert len(gy)==16
 jV=(field+p7(first["stored"]));assert len(jV)==header_block
 header_bytes=gy+jV
 header_vals=(signature.decode(),files,dir_offset,l7,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l7),tm,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(p7(files)),tuple(p7(
  dir_offset)),tuple(field),tuple(p7(first["stored"])),tuple(
  p7(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tm,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(l7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l7),tm),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ff=b"DHF"
def p8(value):
 return int(value).to_bytes(4,"little")
def qU(seq,oW="primary",rZ="primary",container_mode=
 "primary",data_mode="wlit",lZ=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 size=lZ
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifiers.d"
 elif oW=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 l7=member_name[:13];tm=13-len(l7)
 signature=b"dhf"if rZ=="lower_sig"else ff;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o3=[]
 lI=[];eR=0;gz=0;lQ=0;decoded=[];ok=True
 rE=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
   payload=bytes(data_bytes)
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
   if wlit and m:
    packed=0
    for x in chunk:
     packed=(packed<<wlit)|index[x]
    payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
   else:
    payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits-(8*dict_bytes if data_mode==
   "dictionary"else 0)
  stored=data_bytes
  lI.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eR+=data_bits;gz+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o3.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
   elements.append((len(elements)+1,ei,"literal",rE+t+1,1,(x,index[
    x]),charge,lQ))
   element_bases.append(charge);covering_counts[x]+=1
  if data_mode in("wlit","dictionary")and wlit:
   packed=0
   for x in chunk:
    packed=(packed<<wlit)|index[x]
   out=[]
   for t in range(m):
    shift=wlit*(m-1-t);out.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   if out!=chunk:
    ok=False
   decoded.extend(out)
  else:
   decoded.extend(chunk)
  rE+=m
 i0=sum(r["stored"]for r in lI);jZ=0
 total_bytes=archive_block_bytes+i0+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(l7)*files
  ,"nul_padding":8*tm*files,"size":32*files,"extra_entry":0,
  "data_bits":eR,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gz}
 total=sum(split.values());iP=eR
 hO=("signature","numfiles");lY=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iP
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hO)
  for k in hO:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lY)
  for k in lY:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iP
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lI[0];archive_blocks=files+1
 field=l7.encode()+bytes(tm);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lI:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gy=(signature+p8(files));assert len(gy)==7
 jV=(field+p8(first["stored"]));assert len(jV)==header_block
 header_bytes=gy+jV
 header_vals=(signature.decode(),files,dir_offset,l7,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l7),tm,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(p8(files)),tuple(p8(
  dir_offset)),tuple(field),tuple(p8(first["stored"])),tuple(
  p8(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iP,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(o3),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i0,"packed_bytes":i0,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eR,"rep_bits":
  gz,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i0,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tm,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(l7),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l7),tm),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jb=b"(This file must be converted with BinHex 4.0)"
gc=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gc)==64
assert len(jb)==45
def lc(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def ex(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hu(data):
 out=bytearray();escaped=0;i=0
 while i<len(data):
  j=i
  while j<len(data)and data[j]==data[i]:
   j+=1
  run=j-i;byte=data[i]
  while run>=4:
   take=min(run,256);out.append(byte)
   if byte==0x90:
    out.append(0);escaped+=1
   out.append(0x90);out.append(take-1);run-=take
  for _ in range(run):
   out.append(byte)
   if byte==0x90:
    out.append(0);escaped+=1
  i=j
 return bytes(out),escaped
def ld(data,rU):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rU and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qV(seq,jv="primary",line_mode="lf",wrap=64,oW=
 "primary",py="primary",g2="empty",rT="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 px="BINA"if py=="bina_muse"else"TEXT"
 sE="MUSE"if py=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 rN=payload if g2=="copy"else b"";name_bytes=member_name.encode()
 mo=(bytes([len(name_bytes)])+name_bytes+bytes([0])+px.
  encode()+sE.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rN).to_bytes(4,"big"))
 mj=lc(mo);qB=lc(payload)
 iT=lc(rN);header=mo+mj.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qB.to_bytes(2,"big")+rN+iT.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mo+payload+rN
 else:
  binary=(header+payload+qB.to_bytes(2,"big")+rN+iT
   .to_bytes(2,"big"))
 hZ=len(binary)
 if rT=="run":
  rle,escaped=hu(binary)
 else:
  rle,escaped=ex(binary)
 pf=len(rle);encoded_chars=(8*pf+5)//6
 rB=encoded_chars*6-8*pf
 acc=int.from_bytes(rle,"big")<<rB if pf else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gc[(acc>>shift)&63])
 sO="".join(chars).encode();assert len(sO)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sO[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mz=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jb
 if jv in("no_banner","banner_excluded"):
  jw=b"";ju=0;fL=0
 elif jv=="banner_no_lf":
  jw=banner;ju=8*len(banner);fL=0
 else:
  jw=banner+eol;ju=8*len(banner);fL=8*len(eol)
 if jv=="colons_lfs_excluded":
  text=banner+sO
  split={"banner":ju,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jw+b":"+body+b":"+eol)
  split={"banner":ju,"banner_lf":fL,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mz,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jv not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jv=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jv=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jv!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sO:
   ok=False
  rev={c:i for i,c in enumerate(gc)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rB and value&((1<<rB)-1):
   ok=False
  rS=(value>>rB).to_bytes(pf,"big")if pf else b""
  if rS!=rle:
   ok=False
  jG=ld(rS,rT=="run")
  if jG!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jG[:data_bytes]if jG else b""
   rest=jG[data_bytes:]if jG else b""
   if len(rest)!=4+len(rN):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qB:
    ok=False
   elif rest[2:2+len(rN)]!=rN:
    ok=False
   elif int.from_bytes(rest[2+len(rN):],"big")!=iT:
    ok=False
  elif container_mode=="no_crcs":
   fork=jG[len(mo):len(mo)+data_bytes]if jG else b""
   if jG[:len(mo)]!=mo:
    ok=False
  else:
   if jG[:len(header)]!=header:
    ok=False
   fork=jG[len(header):len(header)+data_bytes]if jG else b""
   tail=jG[len(header)+data_bytes:]if jG else b""
   if len(tail)!=4+len(rN):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qB:
    ok=False
   elif tail[2:2+len(rN)]!=rN:
    ok=False
   elif int.from_bytes(tail[2+len(rN):],"big")!=iT:
    ok=False
   if lc(mo)!=mj:
    ok=False
  if fork!=payload:
   ok=False
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jb.decode(),member_name,0,px,sE,0,
  data_bytes,len(rN),mj,qB,iT,hZ,
  pf,escaped,encoded_chars,mz,rB,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(px.encode()),tuple(sE.
  encode()),tuple(mj.to_bytes(2,"big")),tuple(qB.to_bytes(2
  ,"big")),tuple(iT.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rN)),("encoded_chars",encoded_chars),("lines"
  ,mz))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":o3,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pf,"packed_bytes":pf,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kd,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hZ,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hZ,"archive_pad_bytes":rB,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mj,qB,
  iT,escaped),"trailer_hex":(tuple(mj.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jb.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mz,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sO}
def di(data,pJ):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pJ=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dh(chars,pJ):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pJ=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sd(seq,o4="644",oW="primary",line_mode="lf",
 pJ="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o4;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="lfs_excluded":
  eol=b""
 kf=f"begin {perm} {member_name}";ke=kf.encode()+eol
 pI=b"`"if pJ=="backtick"else b" ";zero_line=pI+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mV=len(chunks);gC=[];om=0;space_count=0;lS=[]
 for chunk in chunks:
  enc,pad,spaces=di(chunk,pJ);om+=pad
  space_count+=spaces;gC.append(enc)
  if container_mode=="length_excluded":
   lS.append(enc)
  else:
   lS.append(bytes([32+len(chunk)])+enc)
 sO=b"".join(gC);encoded_chars=len(sO)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rq=container_mode in("no_header_end","header_end_excluded")
 me=b""if rq else ke;mf=b""if rq else end_line
 body=b"".join(line+eol for line in lS)
 text=me+body+zero_line+mf
 split={"header":0 if rq else 8*len(kf),"header_lf":0 if
  rq else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mV,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mV,"zero_line":8*len(zero_line),
  "end_line":0 if rq else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iO=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pI:
    length=raw[0]-32;sN=4*((length+2)//3)
    lG=dh(raw[1:1+sN],pJ)
    if lG is None or length<1:
     ok=False
     break
    parts.append(lG[:length]);raw=raw[1+sN:]
   if raw!=pI:
    ok=False
   iO=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pI:
    ok=False;eQ=lines
   else:
    eQ=lines[:-1]
   if len(eQ)!=mV:
    ok=False
   parts=[]
   for line in eQ:
    if container_mode=="length_excluded":
     lG=dh(line,pJ)
     if lG is None:
      ok=False;lG=b""
     parts.append(lG)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lG=dh(line[1:],pJ)
     if lG is None:
      ok=False;lG=b""
     parts.append(lG[:length])
   iO=b"".join(parts)
   if container_mode=="length_excluded":
    iO=iO[:data_bytes]
  if iO!=payload:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"uue",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,int(perm),pJ,chunk_size,
  data_bytes,mV,len(ke),encoded_chars,om,byte_pad
  ,len(text),mV,mV,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kf.encode()),tuple(pI),tuple(b"end"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("chunks",
  mV),("encoded_chars",encoded_chars),("length_chars",mV)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":o3,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*om,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+om,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+om,"archive_pad_bytes":om,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mV,encoded_chars,om,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"crc32":0,
  "archive_block_bytes":len(ke)+len(zero_line)+len(end_line),
  "dir_offset":len(ke),"dir_length":mV,"offsets":(len(
  ke),),"header_bytes":ke,"uue_text":text,"uue_data":
  payload,"uue_encoded":sO}
hg=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dk(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kU=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kU+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hg[group])
 return bytes(out),pad,kU
def dj(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hg:
    group=hg.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sg(seq,o4="644",oW="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o4;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="lfs_excluded":
  eol=b""
 kf=f"begin {perm} {member_name}";ke=kf.encode()+eol
 pI=b" "if alphabet_mode=="uue"else b"+";zero_line=pI+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mV=len(chunks);gC=[];om=0;zero_count=0;lS=[]
 for chunk in chunks:
  enc,pad,zeros=dk(chunk,alphabet_mode);om+=pad
  zero_count+=zeros;gC.append(enc)
  if container_mode=="length_excluded":
   lS.append(enc)
  else:
   if alphabet_mode=="uue":
    kj=bytes([32+len(chunk)])
   else:
    kj=hg[len(chunk):len(chunk)+1]
   lS.append(kj+enc)
 sO=b"".join(gC);encoded_chars=len(sO)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rq=container_mode in("no_header_end","header_end_excluded")
 me=b""if rq else ke;mf=b""if rq else end_line
 body=b"".join(line+eol for line in lS)
 text=me+body+zero_line+mf
 split={"header":0 if rq else 8*len(kf),"header_lf":0 if
  rq else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mV,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mV,"zero_line":8*len(zero_line),
  "end_line":0 if rq else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iO=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pI:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hg:
     length=hg.index(raw[0])
    else:
     length= -1
    sN=4*((length+2)//3)
    lG=dj(raw[1:1+sN],alphabet_mode)
    if lG is None or length<1:
     ok=False
     break
    parts.append(lG[:length]);raw=raw[1+sN:]
   if raw!=pI:
    ok=False
   iO=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pI:
    ok=False;eQ=lines
   else:
    eQ=lines[:-1]
   if len(eQ)!=mV:
    ok=False
   parts=[]
   for line in eQ:
    if container_mode=="length_excluded":
     lG=dj(line,alphabet_mode)
     if lG is None:
      ok=False;lG=b""
     parts.append(lG)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hg:
      length=hg.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lG=dj(line[1:],alphabet_mode)
     if lG is None:
      ok=False;lG=b""
     parts.append(lG[:length])
   iO=b"".join(parts)
   if container_mode=="length_excluded":
    iO=iO[:data_bytes]
  if iO!=payload:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"xxe",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mV,len(ke),encoded_chars,om,byte_pad
  ,len(text),mV,mV,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kf.encode()),tuple(pI),tuple(b"end"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("chunks",
  mV),("encoded_chars",encoded_chars),("length_chars",mV)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":o3,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*om,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+om,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+om,"archive_pad_bytes":om,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mV,encoded_chars,om,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"crc32":0,
  "archive_block_bytes":len(ke)+len(zero_line)+len(end_line),
  "dir_offset":len(ke),"dir_length":mV,"offsets":(len(
  ke),),"header_bytes":ke,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sO,"xxe_alphabet":hg}
def hN(payload,line_size,jX,container_mode):
 qx={0,10,13,61}
 if jX=="tab":
  qx=qx|{9}
 emitted=bytearray();pA=0;sS=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qj=len(emitted)%line_size==0
  mA=(qj and c in(32,46)and jX!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pA+=1
  elif c in qx or mA:
   emitted.append(61);emitted.append((c+64)%256);sS+=1
   if mA and c not in qx:
    line_start_escapes+=1
  else:
   emitted.append(c);pA+=1
 return(bytes(emitted),pA,sS,line_start_escapes)
def cj(emitted,container_mode):
 out=bytearray();i=0
 while i<len(emitted):
  byte=emitted[i]
  if byte==61 and container_mode!="escapes_excluded":
   if i+1>=len(emitted):
    return None
   c=(emitted[i+1]-64)%256;i+=2
  else:
   c=byte;i+=1
  out.append((c-42)%256)
 return bytes(out)
def pG(seq,line_size=128,oW="primary",line_mode="crlf",
 jX="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hD(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nP(v))if v else 0
 if oW=="short":
  member_name="X.DAT"
 elif oW=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 crc32=binascii.crc32(payload)&0xFFFFFFFF;eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if header_mode=="part":
  kf=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kf=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 j8=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  j8+=f" pcrc32={crc32:08x}"
 ke=kf.encode()+eol;j7=j8.encode()+eol
 emitted,pA,sS,line_start_escapes=hN(payload,
  line_size,jX,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"unescaped_bytes":8*pA,
  "escape_introducers":8*(sS-line_start_escapes),"escaped_bytes":8*(
  sS-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oY,"footer":0 if rq else 8
  *len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   if f"size={data_bytes}"not in kf:
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   if f"crc32={crc32:08x}"not in j8:
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pb=len(emitted)
   while pb>0:
    take=min(line_size,pb);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pb-=take
   if pos!=len(raw):
    ok=False
   im=b"".join(parts)
  elif not eol:
   im=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   im=b"".join(rows)
  if im!=emitted:
   ok=False
  iO=cj(im,container_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if binascii.crc32(iO)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"yenc",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,jX,line_size,
  data_bytes,oY,len(ke),len(emitted),sS,byte_pad,len
  (text),pA,oY,len(emitted),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"=yend"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("emitted_bytes",len(emitted)),("escape_count",sS),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sS,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sS,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sS,"archive_pad_bytes":sS,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(emitted),sS,
  line_start_escapes),"trailer_hex":(tuple(j7),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(ke),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(ke),
  "main_block":len(ke),"file_block":len(ke),"crc32":
  crc32,"archive_block_bytes":len(ke)+len(j7),
  "dir_offset":len(ke),"dir_length":oY,"offsets":(len(
  ke),),"header_bytes":ke,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pT=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pU=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fq(payload,alphabet_mode,iN,container_mode):
 alphabet=pU if alphabet_mode=="urlsafe"else pT;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lR=len(chars);m0=(-lR)%4
 if iN=="none"or container_mode=="padding_excluded":
  o0=0
 else:
  o0=m0
 sO=("".join(chars)+"="*o0).encode()
 return sO,lR,o0
def bP(sO,alphabet_mode):
 alphabet=pU if alphabet_mode=="urlsafe"else pT
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 r1=text.rstrip("=");o0=len(text)-len(r1)
 if o0>2 or"="in r1:
  return None
 if o0 and len(text)%4:
  return None
 if len(r1)%4==1:
  return None
 if any(c not in alphabet for c in r1):
  return None
 padded=r1+"="*((-len(r1))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jC(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fq(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bP(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base64",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base64_text":text,"base64_data":payload,"base64_encoded":
  sO}
pR=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pP=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nx={0:0,1:2,2:4,3:5,4:7,5:8}
pQ={0:0,2:6,4:4,5:3,7:1}
def fm(payload,alphabet_mode,iN,container_mode):
 alphabet=pP if alphabet_mode=="hex"else pR;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nx[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lR=len(chars);m0=(-lR)%8
 if iN=="none"or container_mode=="padding_excluded":
  o0=0
 else:
  o0=m0
 sO=("".join(chars)+"="*o0).encode()
 return sO,lR,o0
def bL(sO,alphabet_mode):
 alphabet=pP if alphabet_mode=="hex"else pR
 try:
  text=sO.decode("ascii").upper()
 except Exception:
  return None
 r1=text.rstrip("=");o0=len(text)-len(r1)
 if"="in r1:
  return None
 rem=len(r1)%8
 if rem not in pQ:
  return None
 if o0 and(len(text)%8 or o0!=pQ[rem]):
  return None
 if any(c not in alphabet for c in r1):
  return None
 padded=r1+"="*((-len(r1))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jy(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fm(payload,alphabet_mode,
  iN,container_mode)
 if label_mode=="lower_encoded":
  sO=sO.lower()
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bL(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base32",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base32_text":text,"base32_data":payload,"base32_encoded":
  sO}
_B16="0123456789ABCDEF"
kW="0123456789abcdef"
def fk(payload,alphabet_mode,iN,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sO="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sO=" ".join(pairs)
 elif alphabet_mode=="colon":
  sO=":".join(pairs)
 elif alphabet_mode=="0x":
  sO="".join("0x"+p for p in pairs)
 else:
  sO="".join(pairs)
 raw=sO.encode()
 return raw,len(raw),0
def bK(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode in("space","colon"):
  sep=" "if alphabet_mode=="space"else":";parts=text.split(sep)if text else[]
  if any(len(p)!=2 for p in parts):
   return None
  text="".join(parts)
 elif alphabet_mode=="0x":
  if len(text)%4:
   return None
  parts=[text[i:i+4]for i in range(0,len(text),4)]
  if any(not p.startswith("0x")for p in parts):
   return None
  text="".join(p[2:]for p in parts)
 alphabet=kW if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jx(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fk(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bK(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base16",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base16_text":text,"base16_data":payload,"base16_encoded":
  sO}
def ft(payload,alphabet_mode):
 groups=[]
 for i in range(0,len(payload),4):
  group=payload[i:i+4]
  if alphabet_mode=="z"and group==b"\x00\x00\x00\x00":
   groups.append(b"z")
   continue
  value=int.from_bytes(group.ljust(4,b"\x00"),"big");digits=[]
  for _ in range(5):
   digits.append(value%85);value//=85
  chars=bytes(33+d for d in reversed(digits))
  take=5 if len(group)==4 else len(group)+1;groups.append(chars[:take])
 return groups
def fr(payload,alphabet_mode,iN,container_mode):
 groups=ft(payload,alphabet_mode)
 if alphabet_mode=="space":
  sO=b" ".join(groups)
 else:
  sO=b"".join(groups)
 return sO,len(sO),0
def bQ(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  parts=text.split(" ")if text else[]
  if any(not p for p in parts):
   return None
  if any(len(p)!=5 for p in parts[:-1]):
   return None
  if parts and not 2<=len(parts[-1])<=5:
   return None
  text="".join(parts)
 out=bytearray();i=0
 while i<len(text):
  if alphabet_mode=="z"and text[i]=="z":
   out+=b"\x00\x00\x00\x00";i+=1
   continue
  rem=len(text)-i
  if rem==1:
   return None
  if rem<5:
   group=text[i:];r=rem-1
   if any(not"!"<=c<="u"for c in group):
    return None
   digits=[ord(c)-33 for c in group];digits+=[84]*(5-rem);value=0
   for d in digits:
    value=value*85+d
   if value>=256**4:
    return None
   raw=value.to_bytes(4,"big")[:r]
   if ft(raw,"primary")[0].decode()!=group:
    return None
   out+=raw;i=len(text)
  else:
   group=text[i:i+5]
   if any(not"!"<=c<="u"for c in group):
    return None
   value=0
   for c in group:
    value=value*85+ord(c)-33
   if value>=256**4:
    return None
   out+=value.to_bytes(4,"big");i+=5
 return bytes(out)
def jD(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kf="<~";j8="~>"
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fr(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bQ(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base85",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base85_text":text,"base85_data":payload,"base85_encoded":
  sO}
pS=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
i9=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
ja=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dK(alphabet_mode):
 if alphabet_mode=="flickr":
  return i9
 if alphabet_mode=="ripple":
  return ja
 return pS
def fo(payload,alphabet_mode,iN,container_mode):
 alpha=dK(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kM="".join(reversed(digits));sO=alpha[0]*zeros+kM
 if alphabet_mode=="space":
  groups=[sO[i:i+8]for i in range(0,len(sO),8)];sO=" ".join(groups)
 raw=sO.encode()
 return raw,len(raw)-zeros,zeros
def bN(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  parts=text.split(" ")if text else[]
  if any(not p for p in parts):
   return None
  if any(len(p)!=8 for p in parts[:-1]):
   return None
  if parts and not 1<=len(parts[-1])<=8:
   return None
  text="".join(parts)
 alpha=dK(alphabet_mode)
 if any(c not in alpha for c in text):
  return None
 zeros=len(text)-len(text.lstrip(alpha[0]));value=0
 for c in text:
  value=value*58+alpha.index(c)
 if value:
  body=value.to_bytes((value.bit_length()+7)//8,"big")
 else:
  body=b""
 raw=b"\x00"*zeros+body
 if alphabet_mode=="check":
  if len(raw)<4:
   return None
  payload,check=raw[:-4],raw[-4:]
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  if check!=digest[:4]:
   return None
  return payload
 return raw
def jA(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fo(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bN(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base58",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base58_text":text,"base58_data":payload,"base58_encoded":
  sO}
hj=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kZ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kY=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dL(alphabet_mode):
 if alphabet_mode=="upper":
  return kZ
 if alphabet_mode=="lower":
  return kY
 return hj
def fp(payload,alphabet_mode,iN,container_mode):
 alpha=dL(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kM="".join(reversed(digits));sO=alpha[0]*zeros+kM
 if alphabet_mode=="space":
  groups=[sO[i:i+8]for i in range(0,len(sO),8)];sO=" ".join(groups)
 raw=sO.encode()
 return raw,len(raw)-zeros,zeros
def bO(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  parts=text.split(" ")if text else[]
  if any(not p for p in parts):
   return None
  if any(len(p)!=8 for p in parts[:-1]):
   return None
  if parts and not 1<=len(parts[-1])<=8:
   return None
  text="".join(parts)
 alpha=dL(alphabet_mode)
 if any(c not in alpha for c in text):
  return None
 zeros=len(text)-len(text.lstrip(alpha[0]));value=0
 for c in text:
  value=value*62+alpha.index(c)
 if value:
  body=value.to_bytes((value.bit_length()+7)//8,"big")
 else:
  body=b""
 raw=b"\x00"*zeros+body
 if alphabet_mode=="check":
  if len(raw)<4:
   return None
  payload,check=raw[:-4],raw[-4:]
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  if check!=digest[:4]:
   return None
  return payload
 return raw
def jB(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fp(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_data_chars":8*lR,
  "padding_chars":8*o0,"encoded_line_crlfs":8*len(eol)*oY,
  "footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bO(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base62",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,len(sO),len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("padding_count",o0),(
  "text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base62_text":text,"base62_data":payload,"base62_encoded":
  sO}
kX=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fn(payload,alphabet_mode,iN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kX[d]for d in digits);i+=2
 mg=len(chars);iX=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kX[d]for d in digits);iX=2
 sO="".join(chars)
 if alphabet_mode=="space":
  groups=[sO[j:j+8]for j in range(0,len(sO),8)];sO=" ".join(groups)
  if groups:
   mg+=len(groups)-1
 raw=sO.encode()
 return raw,mg,iX
def bM(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  out=[];pos=0
  while pos<len(text):
   group=text[pos:pos+8]
   if not group:
    return None
   out.append(group);pos+=len(group)
   if pos<len(text):
    if text[pos]!=" ":
     return None
    pos+=1
    if pos>=len(text):
     return None
  if any(len(g)!=8 for g in out[:-1]):
   return None
  text="".join(out)
 if any(c not in kX for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kX.index(c)for c in text];raw=bytearray()
 qQ=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qQ,3):
  c0,c1,c2=idx[j:j+3]
  if alphabet_mode=="msf":
   value=c0*2025+c1*45+c2
  else:
   value=c0+45*c1+2025*c2
  if value>65535:
   return None
  raw.append(value//256);raw.append(value%256)
 if len(idx)%3==2:
  c0,c1=idx[-2],idx[-1]
  if alphabet_mode=="msf":
   value=c0*45+c1
  else:
   value=c0+45*c1
  if value>255:
   return None
  raw.append(value)
 raw=bytes(raw)
 if alphabet_mode=="check":
  if len(raw)<4:
   return None
  payload,check=raw[:-4],raw[-4:]
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  if check!=digest[:4]:
   return None
  return payload
 return raw
def jz(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=fn(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"full_pair_chars":8*lR,
  "final_single_byte_chars":8*o0,"encoded_line_crlfs":8*len(eol)*
  oY,"footer":0 if rq else 8*len(j8),"footer_crlf":
  0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bM(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base45",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,sO.count(b" "),len(j7),len
  (j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("final_single_byte_chars",
  o0),("space_chars",sO.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base45_text":text,"space_chars":sO.count(b" "),
  "base45_data":payload,"base45_encoded":sO}
k3=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jq(payload,alphabet_mode,iN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 o0=(-len(data))%4;padded=data+bytes(o0);chars=[]
 for i in range(0,len(padded),4):
  group=padded[i:i+4]
  if alphabet_mode=="little":
   value=int.from_bytes(group,"little")
  else:
   value=int.from_bytes(group,"big")
  digits=[]
  for power in(85**4,85**3,85**2,85,1):
   digits.append(value//power);value%=power
  if alphabet_mode=="rev":
   digits.reverse()
  chars.extend(k3[d]for d in digits)
 sO="".join(chars)
 if alphabet_mode=="space":
  groups=[sO[j:j+8]for j in range(0,len(sO),8)];sO=" ".join(groups)
 raw=sO.encode()
 return raw,len(raw),o0
def cy(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  out=[];pos=0
  while pos<len(text):
   group=text[pos:pos+8]
   if not group:
    return None
   out.append(group);pos+=len(group)
   if pos<len(text):
    if text[pos]!=" ":
     return None
    pos+=1
    if pos>=len(text):
     return None
  if any(len(g)!=8 for g in out[:-1]):
   return None
  text="".join(out)
 if any(c not in k3 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[k3.index(c)for c in text];raw=bytearray()
 for j in range(0,len(idx),5):
  ds=idx[j:j+5]
  if alphabet_mode=="rev":
   ds=list(reversed(ds))
  value=(ds[0]*85**4+ds[1]*85**3+ds[2]*85**2+ds[3]*85+ds[4])
  if value>4294967295:
   return None
  order=("little"if alphabet_mode=="little"else"big")
  raw.extend(value.to_bytes(4,order))
 return bytes(raw)
def si(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,o0=jq(payload,alphabet_mode,
  iN,container_mode)
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_chars":8*lR,
  "encoded_line_crlfs":8*len(eol)*oY,"footer":0 if rq else 8
  *len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=cy(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)<l0:
   ok=False
  if any(iO[l0:]):
   ok=False
  iO=iO[:l0]
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"z85",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,sO.count(b" "),len(j7),len
  (j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("zero_pad_bytes",o0),
  ("space_chars",sO.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"z85_text":text,"space_chars":sO.count(b" "),
  "z85_data":payload,"z85_encoded":sO}
ga=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gd(mode):
 if mode=="rev_alpha":
  return ga[::-1]
 return ga
def cH(data,mode):
 alpha=gd(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
 for byte in data:
  b|=byte<<n;n+=8
  if n>13:
   v=b&8191
   if v>88:
    b>>=13;n-=13;c13+=1
   else:
    v=b&16383;b>>=14;n-=14;c14+=1
   pairs+=1;pair=[alpha[v%91],alpha[v//91]]
   if mode=="swap":
    pair.reverse()
   chars.extend(pair)
 final_n=n;final_b=b;flush=0
 if n>0:
  flush=1;tail=[alpha[b%91]]
  if n>7 or b>90:
   flush=2;tail.append(alpha[b//91])
   if mode=="swap":
    tail.reverse()
  chars.extend(tail)
 stats=(c13,c14,pairs,final_n,final_b,flush)
 return"".join(chars),stats
def fu(payload,alphabet_mode,iN,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sO,stats=cH(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sO[j:j+8]for j in range(0,len(sO),8)];sO=" ".join(groups)
 raw=sO.encode()
 return raw,len(raw),stats
def bR(sO,alphabet_mode):
 try:
  text=sO.decode("ascii")
 except Exception:
  return None
 if alphabet_mode=="space":
  out=[];pos=0
  while pos<len(text):
   group=text[pos:pos+8]
   if not group:
    return None
   out.append(group);pos+=len(group)
   if pos<len(text):
    if text[pos]!=" ":
     return None
    pos+=1
    if pos>=len(text):
     return None
  if any(len(g)!=8 for g in out[:-1]):
   return None
  text="".join(out)
 alpha=gd(alphabet_mode)
 if any(c not in alpha for c in text):
  return None
 idx=[alpha.index(c)for c in text];raw=bytearray();b=0;n=0;i=0
 while i+1<len(idx):
  c0,c1=idx[i],idx[i+1]
  if alphabet_mode=="swap":
   v=c1+91*c0
  else:
   v=c0+91*c1
  b|=v<<n;n+=13 if(v&8191)>88 else 14
  while n>7:
   raw.append(b&255);b>>=8;n-=8
  i+=2
 if i<len(idx):
  b|=idx[i]<<n
  if n>0:
   raw.append(b&255)
 back=bytes(raw);again,_stats=cH(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jE(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats=fu(payload,alphabet_mode,
  iN,container_mode)
 (sx,sy,pair_count,final_n,final_b,o0)=stats
 if line_size:
  lines=[sO[i:i+line_size]for i in range(0,len(sO),line_size)]
 else:
  lines=[sO]if sO else[]
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=b"".join(line+eol for line in lines)
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"encoded_chars":8*lR,
  "encoded_line_crlfs":8*len(eol)*oY,"footer":0 if rq else 8
  *len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  if not eol:
   io=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oY:
    ok=False
   io=b"".join(rows)
  if io!=sO:
   ok=False
  iO=bR(io,alphabet_mode)
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"base91",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),len(sO),o0,byte_pad,
  len(text),lR,oY,sO.count(b" "),len(j7),len
  (j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",len(sO)),("final_flush_chars",
  o0),("space_chars",sO.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sx),("chunk14_count",sy),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,len(sO),o0,lR)
  ,"trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"base91_text":text,"space_chars":sO.count(b" "),
  "base91_data":payload,"base91_encoded":sO}
def jm(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jm(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nD(data,i,cur,limit,mode):
 b=data[i];ln=jm(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fD(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nD(data,i,len(cur),limit,mode)
   if line_size and cur and len(cur)+len(tok)>limit:
    lines.append(bytes(cur));cur=bytearray()
    continue
   break
  cur+=tok;counts[kind]+=1
 if cur:
  lines.append(bytes(cur))
 soft=len(lines)-1 if lines else 0;body=b"".join(row+b"="+eol for row in lines[:-1])
 if lines:
  body+=lines[-1]
 encoded_chars=sum(len(r)for r in lines)
 phys=[len(r)+(1 if j<soft else 0)for j,r in enumerate(lines)]
 stats=(counts["literal"],counts["escaped"],counts["litws"],counts[
  "escws"],soft,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len
  (phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def lm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fD(data,alphabet_mode,line_size,eol)
def eB(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oB):
   return None
  qu=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sC=row[:-1]
   else:
    sC=row
   if sC[-1:]in(b" ",b"\t"):
    return None
   qu.append(sC)
 else:
  qu=[];pos=0
  for j,ln in enumerate(oB):
   sC=body[pos:pos+ln]
   if len(sC)!=ln:
    return None
   pos+=ln
   if j<len(oB)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sC[-1:]in(b" ",b"\t"):
    return None
   qu.append(sC)
  if pos!=len(body):
   return None
 if[len(c)for c in qu]!=oB:
  return None
 text=b"".join(qu)
 hexd=b"0123456789abcdef"if mode=="lower_hex"else b"0123456789ABCDEF";out=bytearray()
 i=0
 while i<len(text):
  c=text[i]
  if c==61:
   if i+2>=len(text):
    return None
   h=text[i+1:i+3]
   if any(x not in hexd for x in h):
    return None
   out.append(int(h,16));i+=3
  elif c in(32,9)or 33<=c<=60 or 62<=c<=126:
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=fD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tw(seq,line_size=76,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=lm(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"literal_chars":8*oD,"escaped_triplets"
  :24*oe,"literal_space_tab":8*km,"escaped_space_tab":24*
  jY,"soft_breaks":8*o0,"soft_break_crlfs":8*len(eol)*
  o0,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rq
  else 8*len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=eB(io,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"qp",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("soft_breaks",o0),(
  "literal_space_tab",km),("text_bytes",len(text)),(
  "literal_count",oD),("escaped_count",oe),(
  "escaped_space_tab",jY),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"qp_text":text,"space_chars":km,"qp_data":payload,
  "qp_encoded":sO}
k1=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pV=set(b"!$&'()*+,;=")
def hy(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in k1:
  return True
 if mode=="subdelims"and byte in pV:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lk(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hy(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eA(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lk(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 o0=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],o0,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eA(data,alphabet_mode,line_size,eol)
def dS(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oB):
   return None
  qu=rows
 else:
  qu=[];pos=0
  for ln in oB:
   sC=body[pos:pos+ln]
   if len(sC)!=ln:
    return None
   pos+=ln;qu.append(sC)
  if pos!=len(body):
   return None
 if[len(c)for c in qu]!=oB:
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 hexd=b"0123456789abcdef"if mode=="lower_hex"else b"0123456789ABCDEF";out=bytearray()
 i=0
 while i<len(text):
  c=text[i]
  if c==37:
   if i+2>=len(text):
    return None
   h=text[i+1:i+3]
   if any(x not in hexd for x in h):
    return None
   out.append(int(h,16));i+=3
  elif mode=="form_plus"and c==43:
   out.append(32);i+=1
  elif hy(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rD(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=jl(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"literal_chars":8*oD,"percent_triplets"
  :24*oe,"line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rq else 8*len(j8),
  "footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=dS(io,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1)
     decoded.append(distinct[(packed>>shift)&((1<<wlit)-1)])
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"pct",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "space_count",km),("text_bytes",len(text)),("literal_count",
  oD),("escaped_count",oe),("plus_count",jY),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"pct_text":text,"space_chars":km,"pct_data":
  payload,"pct_encoded":sO}
def hB(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hA(data,mode):
 offset=hB(mode)
 return"".join(chr(offset+byte)for byte in data)
def fC(data,mode):
 mapped=hA(data,mode)
 if mode=="idna":
  try:
   return mapped.encode("idna")
  except UnicodeError:
   return b"ERROR:UnicodeError"
 raw=mapped.encode("punycode")
 if mode=="xn":
  raw=b"xn--"+raw
 elif mode=="upper":
  raw=raw.upper()
 return raw
def dT(data,mode,line_size,eol):
 raw=fC(data,mode);mapped=hA(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rt=len(mapped)-basic
 sZ=raw.count(b"-");iq=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rt,sZ,iq,o0,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dT(data,alphabet_mode,line_size,eol)
def da(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 if mode=="idna"and text.startswith(b"ERROR:"):
  return None
 work=text
 if mode=="upper":
  if work!=work.upper():
   return None
  work=work.lower()
 elif mode!="basic"and any(65<=c<=90 for c in work):
  return None
 if mode in("xn","idna"):
  if not work.startswith(b"xn--"):
   return None
  work=work[4:]
 try:
  decoded=work.decode("punycode")
 except(UnicodeError,ValueError):
  return None
 offset=hB(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o6(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=hz(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"punycode_body_chars":8*(lR-
  km),"delimiter_hyphens":8*km,"line_crlfs":8*len(eol)*
  o0,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rq
  else 8*len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=da(io,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"puny",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "delimiter_hyphens",km),("text_bytes",len(text)),(
  "basic_count",oD),("nonbasic_count",oe),(
  "first_hyphen_pos",jY),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"puny_text":text,"hyphen_chars":km,"puny_data":
  payload,"puny_encoded":sO}
def hM(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hL(data,mode):
 offset=hM(mode)
 return"".join(chr(offset+byte)for byte in data)
sn=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hI(ch,mode):
 if mode=="optional":
  return ch in sn
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hK(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sn:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sn and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fI(data,mode):
 mapped=hL(data,mode)
 if mode=="optional":
  return hK(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lu(raw,mode):
 alpha=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
  b"0123456789+")
 alpha.add(44 if mode=="imap"else 47);starts,terms=[],[];i=0
 while i<len(raw):
  if raw[i]==43:
   starts.append(i)
   if raw[i+1:i+2]==b"-":
    terms.append(i+1);i+=2
    continue
   j=i+1
   while j<len(raw)and raw[j]in alpha and raw[j]!=43:
    j+=1
   if raw[j:j+1]==b"-":
    terms.append(j);j+=1
   i=j
  else:
   i+=1
 return starts,terms
def d0(data,mode,line_size,eol):
 raw=fI(data,mode);mapped=hL(data,mode)
 direct=sum(1 for ch in mapped if hI(ch,mode));tL=len(mapped)-direct
 starts,terms=lu(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tL,len(starts),starts[0]if starts else-1,o0,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d0(data,alphabet_mode,line_size,eol)
def dg(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 work=text
 if mode=="imap":
  if b"/"in work:
   return None
  work=work.replace(b",",b"/")
 try:
  decoded=work.decode("utf-7")
 except(UnicodeError,ValueError):
  return None
 offset=hM(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=d0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pB(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=hJ(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"utf7_body_chars":8*(lR-km-
  nh),"shift_starts":8*km,"shift_terminators":8*
  nh,"line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rq else 8*len(j8),
  "footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=dg(io,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"utf7",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "shift_starts",km),("text_bytes",len(text)),("direct_count",
  oD),("shifted_count",oe),("first_shift_pos",jY),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nh),("shift_start_positions",po),(
  "shift_terminator_positions",r7))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"utf7_text":text,"shift_chars":km,"utf7_data":
  payload,"utf7_encoded":sO}
def hH(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hG(byte,mode):
 if mode=="lower":
  return"\\u%04x"%(0x100+byte)
 if mode=="bigU":
  return"\\U%08X"%(0x100+byte)
 if mode=="xesc":
  return"\\x%02X"%byte
 if mode=="html":
  return"&#x%03X;"%(0x100+byte)
 if mode=="offset0200":
  return"\\u%04X"%(0x200+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=0x5C:
   return chr(byte)
  return"\\u%04X"%byte
 return"\\u%04X"%(0x100+byte)
def fH(data,mode):
 return"".join(hG(byte,mode)for byte in data).encode("ascii")
def lt(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oq=0;i=0
 if mode=="html":
  pat=re.compile(rb"&#x([0-9A-F]{3});")
 elif mode=="bigU":
  pat=re.compile(rb"\\U([0-9A-F]{8})")
 elif mode=="xesc":
  pat=re.compile(rb"\\x([0-9A-F]{2})")
 elif mode=="lower":
  pat=re.compile(rb"\\u([0-9a-f]{4})")
 else:
  pat=re.compile(rb"\\u([0-9A-F]{4})")
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   esc+=1
   for c in m.group(1):
    oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nJ=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nJ-u_count-oq
 return(nJ,u_count,esc,first,oq,tuple(dist),other)
def dZ(data,mode,line_size,eol):
 raw=fH(data,mode)
 (nJ,u_count,esc,first,oq,dist,other)=lt(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nJ,u_count,esc,first,o0,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,
  dist,other)
 return body,encoded_chars,stats,lines
def hF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dZ(data,alphabet_mode,line_size,eol)
def df(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0
 if mode=="html":
  pat=re.compile(rb"&#x([0-9A-F]{3});");offset=0x100
 elif mode=="bigU":
  pat=re.compile(rb"\\U([0-9A-F]{8})");offset=0x100
 elif mode=="xesc":
  pat=re.compile(rb"\\x([0-9A-F]{2})");offset=0
 elif mode=="lower":
  pat=re.compile(rb"\\u([0-9a-f]{4})");offset=0x100
 elif mode=="offset0200":
  pat=re.compile(rb"\\u([0-9A-F]{4})");offset=0x200
 elif mode=="chrprint":
  pat=re.compile(rb"\\u([0-9A-F]{4})");offset=0
 else:
  pat=re.compile(rb"\\u([0-9A-F]{4})");offset=0x100
 while i<len(text):
  m=pat.match(text,i)
  if m:
   value=int(m.group(1),16)-offset
   if value<0 or value>255:
    return None
   if mode=="chrprint"and 0x20<=value<=0x7E and value!=0x5C:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==0x5C:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pz(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=hF(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"backslash_chars":8*oD,"u_chars":8*
  oe,"hex_digit_chars":8*nh,"other_body_chars":8*r7,
  "line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=df(io,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"uesc",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("backslash_count"
  ,oD),("u_count",oe),("first_escape_pos",jY),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nh),("hex_digit_distribution",po),(
  "other_body_chars",r7))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"uesc_text":text,"escape_chars":km,"uesc_data":
  payload,"uesc_encoded":sO}
def hs(byte,mode):
 if mode=="lower":
  return"&#x%03x;"%(0x100+byte)
 if mode=="decimal":
  return"&#%d;"%(0x100+byte)
 if mode=="hex4":
  return"&#x%04X;"%(0x100+byte)
 if mode=="minimal":
  return"&#x%X;"%(0x100+byte)
 if mode=="named":
  from html.entities import codepoint2name;name=codepoint2name.get(0x100+byte)
  if name:
   return"&%s;"%name
  return"&#x%03X;"%(0x100+byte)
 if mode=="uesc":
  return"\\u%04X"%(0x100+byte)
 if mode=="css":
  return"\\%03X "%(0x100+byte)
 if mode=="xesc":
  return"\\x%02X"%byte
 if mode=="offset0200":
  return"&#x%03X;"%(0x200+byte)
 if mode=="chrprint":
  named={38:"&amp;",60:"&lt;",62:"&gt;",34:"&quot;",39:"&apos;"}
  if byte in named:
   return named[byte]
  if 0x20<=byte<=0x7E:
   return chr(byte)
  return"&#x%03X;"%(0x100+byte)
 return"&#x%03X;"%(0x100+byte)
def fz(data,mode):
 return"".join(hs(byte,mode)for byte in data).encode("ascii")
def gj(mode):
 if mode=="lower":
  return re.compile(rb"&#x([0-9a-f]{3});")
 if mode=="decimal":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="hex4":
  return re.compile(rb"&#x([0-9A-F]{4});")
 if mode=="named":
  return re.compile(rb"&(?:#x([0-9A-F]{3})"rb"|([A-Za-z][A-Za-z0-9]+));")
 if mode=="uesc":
  return re.compile(rb"\\u([0-9A-F]{4})")
 if mode=="css":
  return re.compile(rb"\\([0-9A-F]{3}) ")
 if mode=="xesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="chrprint":
  return re.compile(rb"&(?:(amp|lt|gt|quot|apos)"rb"|#x([0-9A-F]{3}));")
 return re.compile(rb"&#x([0-9A-F]{3});")
def la(raw,mode):
 dist=[0]*16;ent=0;first= -1;oq=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);amp+=token.count(38);hash_count+=token.count(35)
   semi+=token.count(59);digits=None
   for group in m.groups():
    if group is not None and group not in(b"amp",b"lt",b"gt",b"quot",
     b"apos")and all(c in b"0123456789"b"ABCDEFabcdef"for c in group):
     digits=group
   if digits is not None:
    if mode not in("uesc","css","xesc"):
     x_count+=1
    for c in digits:
     oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oq-semi
 return(amp,hash_count,ent,first,oq,tuple(dist),other,x_count,semi
  )
def dQ(data,mode,line_size,eol):
 raw=fz(data,mode)
 (amp,hash_count,ent,first,oq,dist,other,x_count,semi)=la(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,o0,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dQ(data,alphabet_mode,line_size,eol)
def c8(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gj(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode=="named"and m.group(2)is not None:
    from html.entities import name2codepoint
    cp=name2codepoint.get(m.group(2).decode("ascii"))
    if cp is None:
     return None
    value=cp-0x100
   elif mode=="chrprint"and m.group(1)is not None:
    value={b"amp":38,b"lt":60,b"gt":62,b"quot":34,b"apos":39}[m.group(1)]
   elif mode=="decimal":
    value=int(m.group(1),10)-0x100
   elif mode=="offset0200":
    value=int(m.group(1),16)-0x200
   elif mode=="xesc":
    value=int(m.group(1),16)
   elif mode=="chrprint":
    value=int(m.group(2),16)-0x100
   else:
    value=int(m.group(1),16)-0x100
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c in(38,60,62,34,39):
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def op(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=hr(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,x_count,
  m9)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"ampersand_chars":8*oD,"hash_chars":8*
  oe,"x_chars":8*x_count,"hex_digit_chars":8*nh,
  "semicolon_chars":8*m9,"other_body_chars":8*r7,
  "line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=c8(io,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"hent",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "entity_count",km),("text_bytes",len(text)),("ampersand_count"
  ,oD),("hash_count",oe),("first_entity_pos",jY),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nh),("hex_digit_distribution",po),(
  "other_body_chars",r7),("x_count",x_count),("semicolon_count",
  m9),("body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"hent_text":text,"entity_chars":km,"hent_data":
  payload,"hent_encoded":sO}
def jg(byte,mode):
 if mode=="lower":
  return"\\%06x"%(0x100+byte)
 if mode=="minimal":
  return"\\%X "%(0x100+byte)
 if mode=="hex4":
  return"\\%04X "%(0x100+byte)
 if mode=="hex5":
  return"\\%05X "%(0x100+byte)
 if mode=="hex6space":
  return"\\%06X "%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="uesc":
  return"\\u%04X"%(0x100+byte)
 if mode=="xesc":
  return"\\x%02X"%byte
 if mode=="offset0200":
  return"\\%06X"%(0x200+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\%06X"%(0x100+byte)
 return"\\%06X"%(0x100+byte)
def ge(data,mode):
 return"".join(jg(byte,mode)for byte in data).encode("ascii")
def hp(mode):
 if mode=="lower":
  return re.compile(rb"\\([0-9a-f]{6})")
 if mode=="minimal":
  return re.compile(rb"\\([0-9A-F]{3}) ")
 if mode=="hex4":
  return re.compile(rb"\\([0-9A-F]{4}) ")
 if mode=="hex5":
  return re.compile(rb"\\([0-9A-F]{5}) ")
 if mode=="hex6space":
  return re.compile(rb"\\([0-9A-F]{6}) ")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 if mode=="uesc":
  return re.compile(rb"\\u([0-9A-F]{4})")
 if mode=="xesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 return re.compile(rb"\\([0-9A-F]{6})")
def nz(raw,mode):
 dist=[0]*16;ent=0;first= -1;oq=0;nJ=0;s5=0;space=0
 pat=hp(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nJ+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));s5+=lead
   for c in digits:
    oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nJ-oq-space
 return(nJ,s5,ent,first,oq,tuple(dist),other,space,
  oq-s5)
def es(data,mode,line_size,eol):
 raw=ge(data,mode)
 (nJ,s5,ent,first,oq,dist,other,space,rO)=nz(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nJ,s5,ent,first,o0,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,
  dist,other,space,rO)
 return body,encoded_chars,stats,lines
def jf(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return es(data,alphabet_mode,line_size,eol)
def dN(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hp(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode=="offset0200":
    value=int(m.group(1),16)-0x200
   elif mode=="xesc":
    value=int(m.group(1),16)
   else:
    value=int(m.group(1),16)-0x100
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=es(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qy(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=jf(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,x_count,
  m9)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"backslash_chars":8*oD,
  "leading_zero_hex_digit_chars":8*oe,"other_hex_digit_chars":8*
  m9,"space_chars":8*x_count,"other_body_chars":8*r7,
  "line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=dN(io,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"css",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("backslash_count"
  ,oD),("leading_zero_hex_digit_count",oe),(
  "first_escape_pos",jY),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nh),(
  "hex_digit_distribution",po),("other_body_chars",r7),(
  "space_count",x_count),("other_hex_digit_count",m9),(
  "body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"css_text":text,"escape_chars":km,"css_data":
  payload,"css_encoded":sO}
def lg(byte,mode):
 if mode=="lower":
  return"\\u{%03x}"%(0x100+byte)
 if mode=="leadingzero":
  return"\\u{0%03X}"%(0x100+byte)
 if mode=="uesc":
  return"\\u%04X"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="xesc":
  return"\\x%02X"%byte
 if mode=="octal":
  return"\\%03o"%byte
 if mode=="offset0200":
  return"\\u{%03X}"%(0x200+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\u{%03X}"%(0x100+byte)
 return"\\u{%03X}"%(0x100+byte)
def hv(data,mode):
 return"".join(lg(byte,mode)for byte in data).encode("ascii")
def jj(mode):
 if mode=="lower":
  return re.compile(rb"\\u\{([0-9a-f]{3})\}")
 if mode=="leadingzero":
  return re.compile(rb"\\u\{(0[0-9A-F]{3})\}")
 if mode=="uesc":
  return re.compile(rb"\\u([0-9A-F]{4})")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 if mode=="xesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octal":
  return re.compile(rb"\\([0-7]{3})")
 return re.compile(rb"\\u\{([0-9A-F]{3})\}")
def p9(raw,mode):
 dist=[0]*16;ent=0;first= -1;oq=0;nJ=0;u_count=0;brace=0;oh=0
 pat=jj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nJ+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oh+=1
   for c in digits:
    oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nJ-u_count-brace-oq
 return(nJ,u_count,ent,first,oq,tuple(dist),other,brace,
  oh)
def fA(data,mode,line_size,eol):
 raw=hv(data,mode)
 (nJ,u_count,ent,first,oq,dist,other,brace,oh)=p9(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nJ,u_count,ent,first,o0,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,
  dist,other,brace,oh)
 return body,encoded_chars,stats,lines
def le(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fA(data,alphabet_mode,line_size,eol)
def ey(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jj(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode=="offset0200":
    value=int(m.group(1),16)-0x200
   elif mode=="xesc":
    value=int(m.group(1),16)
   elif mode=="octal":
    value=int(m.group(1),8)
   else:
    value=int(m.group(1),16)-0x100
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=fA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def s3(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=le(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,x_count,
  m9)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"backslash_chars":8*oD,"u_chars":8*
  oe,"brace_chars":8*x_count,"hex_digit_chars":8*nh,
  "other_body_chars":8*r7,"line_crlfs":8*len(eol)*o0,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rq else 8*
  len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=ey(io,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"js",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("backslash_count"
  ,oD),("u_count",oe),("first_escape_pos",jY),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nh),("hex_digit_distribution",po),(
  "other_body_chars",r7),("brace_count",x_count),(
  "first_hex_digit_one_count",m9),("body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"js_text":text,"escape_chars":km,"js_data":payload
  ,"js_encoded":sO}
def gq(byte,mode):
 if mode=="lower":
  return"\\x{%03x}"%(0x100+byte)
 if mode=="leadingzero":
  return"\\x{0%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="uesc":
  return"\\u%04X"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="xesc":
  return"\\x%02X"%byte
 if mode=="octal":
  return"\\%03o"%byte
 if mode=="offset0200":
  return"\\x{%03X}"%(0x200+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\x{%03X}"%(0x100+byte)
 return"\\x{%03X}"%(0x100+byte)
def eH(data,mode):
 return"".join(gq(byte,mode)for byte in data).encode("ascii")
def fF(mode):
 if mode=="lower":
  return re.compile(rb"\\x\{([0-9a-f]{3})\}")
 if mode=="leadingzero":
  return re.compile(rb"\\x\{(0[0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="uesc":
  return re.compile(rb"\\u([0-9A-F]{4})")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 if mode=="xesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octal":
  return re.compile(rb"\\([0-7]{3})")
 return re.compile(rb"\\x\{([0-9A-F]{3})\}")
def jn(raw,mode):
 dist=[0]*16;ent=0;first= -1;oq=0;nJ=0;x_count=0;brace=0;oh=0
 pat=fF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nJ+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oh+=1
   for c in digits:
    oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nJ-x_count-brace-oq
 return(nJ,x_count,ent,first,oq,tuple(dist),other,brace,
  oh)
def dc(data,mode,line_size,eol):
 raw=eH(data,mode)
 (nJ,x_count,ent,first,oq,dist,other,brace,oh)=jn(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nJ,x_count,ent,first,o0,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,
  dist,other,brace,oh)
 return body,encoded_chars,stats,lines
def gp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dc(data,alphabet_mode,line_size,eol)
def cQ(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode=="offset0200":
    value=int(m.group(1),16)-0x200
   elif mode=="xesc":
    value=int(m.group(1),16)
   elif mode=="octal":
    value=int(m.group(1),8)
   else:
    value=int(m.group(1),16)-0x100
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dc(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m6(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=gp(payload,alphabet_mode,
  line_size,eol)
 (oD,oe,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,x_count,
  m9)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"backslash_chars":8*oD,"x_chars":8*
  oe,"brace_chars":8*x_count,"hex_digit_chars":8*nh,
  "other_body_chars":8*r7,"line_crlfs":8*len(eol)*o0,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rq else 8*
  len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cQ(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"regex",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("backslash_count"
  ,oD),("x_count",oe),("first_escape_pos",jY),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nh),("hex_digit_distribution",po),(
  "other_body_chars",r7),("brace_count",x_count),(
  "first_hex_digit_one_count",m9),("body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"regex_text":text,"escape_chars":km,"regex_data":
  payload,"regex_encoded":sO}
fg={}
def sl(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hh(packed_bytes,n,coder="lzma2",oW="identifiers",bcj
 =False,j0=False,files=1,folders=None,gL=None,
 ir=None):
 if folders is None:
  folders=1;gL=[packed_bytes];ir=[n]
 pack=(1+sl(0)+sl(folders)+1+sum(sl(x)for x in
  gL)+1+1+4*folders+1)
 if coder=="lzma1":
  h9=1+3+sl(5)+5
 elif coder=="copy":
  h9=1+1
 else:
  h9=1+1+sl(1)+1
 if bcj:
  h9+=1+4
 unpack=(1+1+sl(folders)+1+folders*(sl(2 if bcj else 1)+
  h9)+1+sum(sl(x)for x in ir)+(sl(n)if bcj
  else 0)+1+1+4*folders+1)
 if oW=="none":
  name_prop=0;name_bytes=0
 elif oW=="x":
  name_bytes=4;name_prop=1+sl(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sl(1+24*files)+1+24*files
 l9=(1+sl(files)+name_prop+(32 if j0 else 0)+1)
 total=1+1+pack+unpack+1+l9+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":l9,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kJ(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kQ=False,rL=4,coder="lzma2",
 container_mode="primary",oW="identifiers",solid=None,bcj=False,
 j0=False):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 wlit=max(1,nP(v))if v else 0
 n7=chunk_size if coder=="lzma2"else max(1,n)
 lJ=[seq[i:i+n7]for i in range(0,n,n7)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;el=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eY=0;iM=0
 packed_bits=0;lQ=0;decoded=[];ok=True;gL=[]
 for ci,chunk in enumerate(lJ):
  base=ci*n7;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kd=0;counts["uncompressed_chunk"]+=1
   lQ+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lQ))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iM+=pad;packed_bits+=payload+pad
   gL.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kd,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lj(chunk,i,window,max_len,overlap,kQ)
   il=ell<min_match
   if lazy and not il and i+1<m:
    qI,_dn=lj(chunk,i+1,window,max_len,overlap,kQ)
    if qI>=ell+1:
     il=True
   if il:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rL>0 else[];tokens=[];ni=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    q2=nP(ell)
    if rL>0 and arg in ring:
     slot=ring.index(arg);charge=4+q2;tkind="rep_match"
    else:
     slot= -1;charge=20+q2;tkind="explicit_match"
    if rL>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rL:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   ni+=charge
  if coder=="lzma1":
   choice="lzma";kd=0;payload=ni+32;pad=(-payload)%8;tI=0
   reset="lzma1"
  else:
   iE=ni+32;rg=(-iE)%8;f8=m*wlit
   nl=(-f8)%8
   if 48+iE+rg<=24+f8+nl:
    choice="lzma"
   else:
    choice="uncompressed"
   tI=(24+f8+nl-(48+iE+rg))
   if choice=="lzma":
    kd=48;payload=iE;pad=rg;reset="dict+state+props"
   else:
    kd=24;payload=f8;pad=nl;reset="uncompressed"
    tI= -tI
  chunk_headers+=kd;iM+=pad;packed_bits+=kd+payload+pad
  gL.append((kd+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kd,payload,pad,tI))
  if choice=="lzma":
   el+=ni;eY+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lQ+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lQ))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(chunk[start:start+ell]):
     covering_counts[x]+=1
    if tkind=="literal":
     lit_freq[arg]+=1
    else:
     ml_vals.append(ell);of_vals.append(arg)
     if slot>=0:
      rep_slots.append(slot)
     for t in range(ell):
      covered_counts[chunk[start+t]]+=1
   out=[]
   for tkind,start,ell,arg,slot,charge in tokens:
    if tkind=="literal":
     out.append(arg)
    elif not arg or arg>len(out):
     ok=False
     break
    else:
     for _ in range(ell):
      out.append(out[-arg])
  else:
   uncomp_bits+=payload;lQ+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lQ))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8 if coder=="lzma2"and n else 0
 if solid=="nonsolid"and len(lJ)>1:
  end_control=8*len(lJ)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hh(packed_bytes,n,coder=coder,oW=oW,bcj=
   bcj,j0=j0,files=files,folders=len(lJ)or 1,
   gL=gL or[0],ir=[len(c)for c in
   lJ]or[0])
 else:
  meta=hh(packed_bytes,n,coder=coder,oW=oW,bcj=
   bcj,j0=j0,files=files)
 signature=256;gV=8*meta["bytes"]
 if container_mode=="encoded_header":
  sW=meta["bytes"];gO=24+8*sW+8
  enc=hh(gO//8,sW);oa=1+enc["pack"]+enc["unpack"]+1
  gV=8*oa+gO
  meta=dict(meta,bytes=oa,encoded_header_packed=gO)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gV=0
 elif container_mode=="no_container":
  signature=0;gV=0
 g9=el+uncomp_bits
 split={"signature":signature,"metadata":gV,"chunk_headers":
  chunk_headers,"tokens":g9,"end_marker":eY,
  "padding":iM,"end_control":end_control}
 total=sum(split.values());payload=g9+eY;header=total-payload
 fixed=total-g9
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lJ),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fg={}
def gs(byte,mode):
 if mode=="lower":
  return"$'\\u01%02x'"%byte
 if mode=="bare":
  return"\\u01%02X"%byte
 if mode=="octal":
  return"$'\\%03o'"%byte
 if mode=="hexshell":
  return"$'\\x%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="offset0200":
  return"$'\\u02%02X'"%byte
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte not in(36,39,92):
   return chr(byte)
  return"$'\\u01%02X'"%byte
 return"$'\\u01%02X'"%byte
def eI(data,mode):
 return"".join(gs(byte,mode)for byte in data).encode("ascii")
def fG(mode):
 if mode=="lower":
  return re.compile(rb"\$'\\u01([0-9a-f]{2})'")
 if mode=="bare":
  return re.compile(rb"\\u01([0-9A-F]{2})")
 if mode=="octal":
  return re.compile(rb"\$'\\([0-7]{3})'")
 if mode=="hexshell":
  return re.compile(rb"\$'\\x([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 if mode=="offset0200":
  return re.compile(rb"\$'\\u02([0-9A-F]{2})'")
 return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
def jo(raw,mode):
 dist=[0]*16;ent=0;first= -1;oq=0;dollar=0;quote=0;nJ=0;u_count=0
 zero=0;one=0;pat=fG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nJ+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oq+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nJ-u_count-zero-one-oq
 return(dollar,quote,nJ,u_count,zero,one,ent,first,oq,tuple
  (dist),other)
def dd(data,mode,line_size,eol):
 raw=eI(data,mode)
 (dollar,quote,nJ,u_count,zero,one,ent,first,oq,dist,other)\
  =jo(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nJ,u_count,zero,one,ent,first,o0,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oq,dist,other)
 return body,encoded_chars,stats,lines
def gr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dd(data,alphabet_mode,line_size,eol)
def cR(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fG(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode=="octal":
    value=int(m.group(1),8)
   else:
    value=int(m.group(1),16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c in(36,39,92):
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nc(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=gr(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oD,u_count,zero_count,one_count,
  km,jY,o0,k8,max_line_len,mean_line_len
  ,nh,po,r7)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oD,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nh,"other_body_chars":8*r7,"line_crlfs":8*len(eol)*
  o0,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rq
  else 8*len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cR(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"shell",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oD)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jY),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nh),(
  "hex_digit_distribution",po),("other_body_chars",r7),(
  "body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"shell_text":text,"escape_chars":km,"shell_data":
  payload,"shell_encoded":sO}
hl=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gn(byte,mode):
 if mode=="minimal":
  return"\\%o"%byte
 if mode=="twodigit":
  if byte<64:
   return"\\%02o"%byte
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\%03o"%byte
 return"\\%03o"%byte
def ez(data,mode):
 return"".join(gn(byte,mode)for byte in data).encode("ascii")
def fB(mode):
 if mode=="minimal":
  return re.compile(rb"\\([0-7]{1,3})")
 if mode=="twodigit":
  return re.compile(rb"\\([0-7]{2,3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\([0-7]{3})")
def jk(raw,mode):
 mY=mode in hl;dist=[0]*(8 if mY else 16);ent=0;first= -1
 dollar=0;quote=0;nJ=0;u_count=0;x_count=0;kr=0;oq=0
 pat=fB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nJ+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nJ-u_count-x_count-kr-oq
 return(dollar,quote,nJ,u_count,x_count,kr,ent,first,
  oq,tuple(dist),other)
def c9(data,mode,line_size,eol):
 raw=ez(data,mode)
 (dollar,quote,nJ,u_count,x_count,kr,ent,first,oq,
  dist,other)=jk(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gn(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur or not lines:
   if cur:
    lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nJ,u_count,x_count,kr,ent,first,
  o0,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oq,dist,other)
 return body,encoded_chars,stats,lines
def gm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c9(data,alphabet_mode,line_size,eol)
def cL(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fB(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hl:
    value=int(m.group(1),8)
   else:
    value=int(m.group(1),16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=c9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mX(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=gm(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oD,u_count,x_count,octal_digit_count,
  km,jY,o0,k8,max_line_len,mean_line_len
  ,nh,po,r7)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oD,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nh,"other_body_chars":8*r7,"line_crlfs":8*len(eol)*
  o0,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rq
  else 8*len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cL(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"octal",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oD)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jY),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nh),("digit_distribution",po),("other_body_chars",
  r7),("body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"octal_text":text,"escape_chars":km,"octal_data":
  payload,"octal_encoded":sO}
dJ=("octalesc",)
def ji(byte,mode):
 if mode=="lower":
  return"\\x%02x"%byte
 if mode=="minimal":
  return"\\x%X"%byte
 if mode=="u00":
  return"\\u00%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\x%02X"%byte
 return"\\x%02X"%byte
def gk(data,mode):
 return"".join(ji(byte,mode)for byte in data).encode("ascii")
def ht(mode):
 if mode=="lower":
  return re.compile(rb"\\x([0-9a-f]{2})")
 if mode=="minimal":
  return re.compile(rb"\\x([0-9A-F]{1,2})")
 if mode=="u00":
  return re.compile(rb"\\u00([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\x([0-9A-F]{2})")
def nB(raw,mode):
 mY=mode in dJ;dist=[0]*(8 if mY else 16);ent=0
 first= -1;dollar=0;quote=0;nJ=0;u_count=0;x_count=0;kr=0;oq=0
 pat=ht(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nJ+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nJ-u_count-x_count-kr-oq
 return(dollar,quote,nJ,u_count,x_count,kr,ent,first,
  oq,tuple(dist),other)
def ew(data,mode,line_size,eol):
 raw=gk(data,mode)
 (dollar,quote,nJ,u_count,x_count,kr,ent,first,oq,
  dist,other)=nB(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ji(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur or not lines:
   if cur:
    lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nJ,u_count,x_count,kr,ent,first,
  o0,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oq,dist,other)
 return body,encoded_chars,stats,lines
def jh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ew(data,alphabet_mode,line_size,eol)
def dR(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ht(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dJ:
    value=int(m.group(1),8)
   else:
    value=int(m.group(1),16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=ew(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qT(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=jh(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oD,u_count,x_count,octal_digit_count,
  km,jY,o0,k8,max_line_len,mean_line_len
  ,nh,po,r7)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oD,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nh,"other_body_chars":8*r7,"line_crlfs":8*len(eol)*
  o0,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rq
  else 8*len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=dR(io,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"hex",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oD)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jY),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nh),("digit_distribution",po),("other_body_chars",
  r7),("body_chars",lR))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"hex_text":text,"escape_chars":km,"hex_data":
  payload,"hex_encoded":sO}
gb=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
co=("octalesc",)
def fx(byte,mode):
 if mode=="minimal":
  return"\\b"+format(byte,"b")
 if mode=="prefix0b":
  return"0b"+format(byte,"08b")
 if mode=="grouped":
  bits=format(byte,"08b")
  return"\\b"+bits[:4]+"_"+bits[4:]
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\b"+format(byte,"08b")
 return"\\b"+format(byte,"08b")
def dM(data,mode):
 return"".join(fx(byte,mode)for byte in data).encode("ascii")
def eq(mode):
 if mode=="minimal":
  return re.compile(rb"\\b([01]{1,8})")
 if mode=="prefix0b":
  return re.compile(rb"0b([01]{8})")
 if mode=="grouped":
  return re.compile(rb"\\b([01]{4})_([01]{4})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\b([01]{8})")
def fv(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hn(raw,mode):
 jI=mode in gb;mY=mode in co
 if jI:
  dist=[0]*2
 elif mY:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nJ=0;zero_count=0;x_count=0
 kr=0;oq=0;h0=0;pat=eq(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fv(m,mode);b_count+=token.count(98)
   nJ+=token.count(92);x_count+=token.count(120)
   if jI:
    h0+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nJ-zero_count-x_count-kr\
  -oq
 return(b_count,one_count,nJ,zero_count,x_count,kr,ent,
  first,oq,tuple(dist),other,h0)
def cI(data,mode,line_size,eol):
 raw=dM(data,mode)
 (b_count,one_count,nJ,zero_count,x_count,kr,ent,first,
  oq,dist,other,h0)=hn(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fx(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nJ,zero_count,x_count,kr,ent,
  first,o0,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oq,dist,other,h0)
 return body,encoded_chars,stats,lines
def fw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cI(data,alphabet_mode,line_size,eol)
def cq(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eq(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fv(m,mode)
   if mode in gb:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in co:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=cI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jH(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=fw(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oD,zero_count,x_count,octal_digit_count,
  km,jY,o0,k8,max_line_len,mean_line_len
  ,nh,po,r7,binary_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oD,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nh,"other_body_chars":8*r7,
  "line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rq else 8*len(j8),"footer_crlf":0 if
  rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cq(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"binary",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oD),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jY),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nh),(
  "digit_distribution",po),("other_body_chars",r7),(
  "body_chars",lR),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"binary_text":text,"escape_chars":km,"binary_data"
  :payload,"binary_encoded":sO}
fc=("primary","boundary","check","minimal","chrprint")
b6=("primary","boundary","check","minimal","chrprint",
 "dent")
bX=("binesc",)
b7=("octalesc",)
def ev(byte,mode):
 if mode=="minimal":
  return"\\d"+str(byte)
 if mode=="dent":
  return"&#%d;"%(0x100+byte)
 if mode=="binesc":
  return"\\b"+format(byte,"08b")
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\d%03d"%byte
 return"\\d%03d"%byte
def c6(data,mode):
 return"".join(ev(byte,mode)for byte in data).encode("ascii"
  )
def dO(mode):
 if mode=="minimal":
  return re.compile(rb"\\d(0|[1-9][0-9]{0,2})")
 if mode=="dent":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="binesc":
  return re.compile(rb"\\b([01]{8})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\d([0-9]{3})")
def et(m,mode):
 return m.group(1)
def gf(raw,mode):
 ih=mode in b6;jI=mode in bX
 mY=mode in b7
 if ih:
  dist=[0]*10
 elif jI:
  dist=[0]*2
 elif mY:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nJ=0;binary_digit_count=0
 x_count=0;kr=0;oq=0;pat=dO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=et(m,mode);d_count+=token.count(100)
   nJ+=token.count(92);x_count+=token.count(120)
   if ih:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jI:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nJ-binary_digit_count-x_count\
  -kr-oq
 total_digit_count=decimal_digit_count+binary_digit_count+kr+oq
 return(d_count,decimal_digit_count,nJ,binary_digit_count,x_count,
  kr,ent,first,oq,tuple(dist),other,total_digit_count)
def cr(data,mode,line_size,eol):
 raw=c6(data,mode)
 (d_count,decimal_digit_count,nJ,binary_digit_count,x_count,
  kr,ent,first,oq,dist,other,total_digit_count)=gf(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ev(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nJ,binary_digit_count,x_count,
  kr,ent,first,o0,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oq,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eu(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cr(data,alphabet_mode,line_size,eol)
def cd(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dO(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=et(m,mode)
   if mode in fc:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bX:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b7:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=cr(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ig(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=eu(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oD,binary_digit_count,x_count,
  octal_digit_count,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,
  total_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oD,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nh,"other_body_chars":8*
  r7,"line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rq else 8*len(j8),
  "footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cd(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"decimal",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oD),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jY),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nh),("digit_distribution",
  po),("other_body_chars",r7),("body_chars",lR),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"decimal_text":text,"escape_chars":km,
  "decimal_data":payload,"decimal_encoded":sO}
fj=("primary","boundary","check","minimal","chrprint")
ca=("primary","boundary","check","minimal","chrprint")
bJ=("descesc","dent")
bZ=("binesc",)
cb=("octalesc",)
def eJ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dX(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eL(byte,mode):
 if mode=="minimal":
  return"\\t"+dX(byte)
 if mode=="descesc":
  return"\\d%03d"%byte
 if mode=="dent":
  return"&#%d;"%(0x100+byte)
 if mode=="binesc":
  return"\\b"+format(byte,"08b")
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\t"+eJ(byte)
 return"\\t"+eJ(byte)
def de(data,mode):
 return"".join(eL(byte,mode)for byte in data).encode("ascii"
  )
def dY(mode):
 if mode=="minimal":
  return re.compile(rb"\\t(0|[12][0-2]{0,5})")
 if mode=="descesc":
  return re.compile(rb"\\d([0-9]{3})")
 if mode=="dent":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="binesc":
  return re.compile(rb"\\b([01]{8})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\t([0-2]{6})")
def cS(m,mode):
 return m.group(1)
def gv(raw,mode):
 i3=mode in ca
 ih=mode in bJ
 jI=mode in bZ;mY=mode in cb
 if i3:
  dist=[0]*3
 elif ih:
  dist=[0]*10
 elif jI:
  dist=[0]*2
 elif mY:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nJ=0;decimal_digit_count=0
 x_count=0;kr=0;oq=0;pat=dY(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cS(m,mode)
   t_count+=token.count(116);nJ+=token.count(92);x_count+=token.count(120)
   if i3:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ih:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jI:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nJ-decimal_digit_count\
  -x_count-kr-oq
 total_digit_count=ternary_digit_count+decimal_digit_count+kr+oq
 return(t_count,ternary_digit_count,nJ,decimal_digit_count,x_count
  ,kr,ent,first,oq,tuple(dist),other,total_digit_count)
def cx(data,mode,line_size,eol):
 raw=de(data,mode)
 (t_count,ternary_digit_count,nJ,decimal_digit_count,x_count,
  kr,ent,first,oq,dist,other,total_digit_count)=gv(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eL(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nJ,decimal_digit_count,x_count
  ,kr,ent,first,o0,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oq,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cx(data,alphabet_mode,line_size,eol)
def cg(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dY(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cS(m,mode)
   if mode in fj:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bZ:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cb:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=cx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def i2(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=eK(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oD,decimal_digit_count,x_count,
  octal_digit_count,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,
  total_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oD,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nh,"other_body_chars":8*
  r7,"line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rq else 8*len(j8),
  "footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cg(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"ternary",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oD),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jY),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nh),("digit_distribution",
  po),("other_body_chars",r7),("body_chars",lR),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"ternary_text":text,"escape_chars":km,
  "ternary_data":payload,"ternary_encoded":sO}
c5=("primary","boundary","check","minimal","chrprint")
bD=("primary","boundary","check","minimal",
 "chrprint")
bt=("ternesc",)
bs=("descesc","dent")
bx=("binesc",)
bE=("octalesc",)
def cM(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cu(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bq(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cO(byte,mode):
 if mode=="minimal":
  return"\\q"+cu(byte)
 if mode=="ternesc":
  return"\\t"+bq(byte)
 if mode=="descesc":
  return"\\d%03d"%byte
 if mode=="dent":
  return"&#%d;"%(0x100+byte)
 if mode=="binesc":
  return"\\b"+format(byte,"08b")
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\q"+cM(byte)
 return"\\q"+cM(byte)
def ce(data,mode):
 return"".join(cO(byte,mode)for byte in data).encode(
  "ascii")
def cv(mode):
 if mode=="minimal":
  return re.compile(rb"\\q(0|[123][0-3]{0,3})")
 if mode=="ternesc":
  return re.compile(rb"\\t([0-2]{6})")
 if mode=="descesc":
  return re.compile(rb"\\d([0-9]{3})")
 if mode=="dent":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="binesc":
  return re.compile(rb"\\b([01]{8})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\q([0-3]{4})")
def b0(m,mode):
 return m.group(1)
def dU(raw,mode):
 e6=mode in bD
 i3=mode in bt
 ih=mode in bs
 jI=mode in bx
 mY=mode in bE
 if e6:
  dist=[0]*4
 elif i3:
  dist=[0]*3
 elif ih:
  dist=[0]*10
 elif jI:
  dist=[0]*2
 elif mY:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nJ=0;ternary_digit_count=0
 x_count=0;kr=0;oq=0;pat=cv(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b0(m,mode)
   q_count+=token.count(113);nJ+=token.count(92);x_count+=token.count(120)
   if e6:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i3:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ih:
    for c in digits:
     dist[c-48]+=1
   elif jI:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nJ-ternary_digit_count\
  -x_count-kr-oq
 total_digit_count=quaternary_digit_count+ternary_digit_count+kr\
  +oq
 return(q_count,quaternary_digit_count,nJ,ternary_digit_count,
  x_count,kr,ent,first,oq,tuple(dist),other,
  total_digit_count)
def bT(data,mode,line_size,eol):
 raw=ce(data,mode)
 (q_count,quaternary_digit_count,nJ,ternary_digit_count,x_count,
  kr,ent,first,oq,dist,other,total_digit_count)=dU(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cO(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nJ,ternary_digit_count,
  x_count,kr,ent,first,o0,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bT(data,alphabet_mode,line_size,eol)
def bF(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cv(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b0(m,mode)
   if mode in c5:
    value=int(digits,4)
   elif mode in bt:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bx:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bE:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=bT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def e5(seq,line_size=64,alphabet_mode="primary",iN
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=cN(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oD,ternary_digit_count,x_count,
  octal_digit_count,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,
  total_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oD,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nh,
  "other_body_chars":8*r7,"line_crlfs":8*len(eol)*o0,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rq else 8*
  len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=bF(io,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"quaternary",data_mode,n,8*len(ke),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oD),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jY),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nh),("digit_distribution",
  po),("other_body_chars",r7),("body_chars",lR),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"quaternary_text":text,"escape_chars":km,
  "quaternary_data":payload,"quaternary_encoded":sO}
fh=("primary","boundary","check","minimal","chrprint")
b8=("primary","boundary","check","minimal","chrprint")
bu=("quatesc",)
bI=("ternesc",)
bH=("descesc","dent")
bY=("binesc",)
b9=("octalesc",)
def eC(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dV(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def br(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bG(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eE(byte,mode):
 if mode=="minimal":
  return"\\5"+dV(byte)
 if mode=="quatesc":
  return"\\q"+br(byte)
 if mode=="ternesc":
  return"\\t"+bG(byte)
 if mode=="descesc":
  return"\\d%03d"%byte
 if mode=="dent":
  return"&#%d;"%(0x100+byte)
 if mode=="binesc":
  return"\\b"+format(byte,"08b")
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\5"+eC(byte)
 return"\\5"+eC(byte)
def db(data,mode):
 return"".join(eE(byte,mode)for byte in data).encode("ascii"
  )
def dW(mode):
 if mode=="minimal":
  return re.compile(rb"\\5(0|[1234][0-4]{0,3})")
 if mode=="quatesc":
  return re.compile(rb"\\q([0-3]{4})")
 if mode=="ternesc":
  return re.compile(rb"\\t([0-2]{6})")
 if mode=="descesc":
  return re.compile(rb"\\d([0-9]{3})")
 if mode=="dent":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="binesc":
  return re.compile(rb"\\b([01]{8})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\5([0-4]{4})")
def cP(m,mode):
 return m.group(1)
def go(raw,mode):
 iS=mode in b8
 e6=mode in bu
 i3=mode in bI
 ih=mode in bH
 jI=mode in bY;mY=mode in b9
 if iS:
  dist=[0]*5
 elif e6:
  dist=[0]*4
 elif i3:
  dist=[0]*3
 elif ih:
  dist=[0]*10
 elif jI:
  dist=[0]*2
 elif mY:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nJ=0
 quaternary_digit_count=0;x_count=0;kr=0;oq=0
 pat=dW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cP(m,mode)
   if iS:
    five_count+=token.count(53)
   nJ+=token.count(92);x_count+=token.count(120)
   if iS:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif e6:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i3:
    for c in digits:
     dist[c-48]+=1
   elif ih:
    for c in digits:
     dist[c-48]+=1
   elif jI:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mY:
    kr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oq+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nJ-quaternary_digit_count\
  -x_count-kr-oq
 total_digit_count=senary_digit_count+quaternary_digit_count+kr+oq
 return(five_count,senary_digit_count,nJ,quaternary_digit_count,
  x_count,kr,ent,first,oq,tuple(dist),other,
  total_digit_count)
def cw(data,mode,line_size,eol):
 raw=db(data,mode)
 (five_count,senary_digit_count,nJ,quaternary_digit_count,x_count,
  kr,ent,first,oq,dist,other,total_digit_count)=go(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eE(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o0=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nJ,quaternary_digit_count,
  x_count,kr,ent,first,o0,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oq,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cw(data,alphabet_mode,line_size,eol)
def cf(body,mode,line_size,eol,oB):
 if not body:
  return b""if not oB else None
 qu=[];pos=0
 for idx,ln in enumerate(oB):
  sC=body[pos:pos+ln]
  if len(sC)!=ln:
   return None
  pos+=ln;qu.append(sC)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qu:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qu)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dW(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cP(m,mode)
   if mode in fh:
    value=int(digits,5)
   elif mode in bu:
    value=int(digits,4)
   elif mode in bI:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bY:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b9:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=cw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iR(seq,line_size=64,alphabet_mode="primary",iN=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=eD(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oD,quaternary_digit_count,x_count,
  octal_digit_count,km,jY,o0,k8,
  max_line_len,mean_line_len,nh,po,r7,
  total_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oD,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nh,
  "other_body_chars":8*r7,"line_crlfs":8*len(eol)*o0,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rq else 8*
  len(j8),"footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=cf(io,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"quinary",data_mode,n,8*len(ke),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oD),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jY),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nh),("digit_distribution",po),("other_body_chars",
  r7),("body_chars",lR),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"quinary_text":text,"escape_chars":km,
  "quinary_data":payload,"quinary_encoded":sO}
def b1(seq,line_size=64,alphabet_mode="primary",
 iN="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hD(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nP(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pr=(data_bits+7)//8;data_bytes=dict_bytes+pr
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pr*8-data_bits)).to_bytes(pr,"big")if pr else b""
  else:
   sym=bytes(pr)
  payload=dictionary+sym;byte_pad=pr*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kf=(f"-----begin {member_name}-----")
  j8=(f"-----end {member_name}-----")
 else:
  kf=(f"-----BEGIN {member_name}-----")
  j8=(f"-----END {member_name}-----")
 ke=kf.encode()+eol;j7=j8.encode()+eol
 sO,lR,stats,lines=bz(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,heptatriacontary_digit_count,oD,
  hexatriacontary_digit_count,x_count,octal_digit_count,km,
  jY,o0,k8,max_line_len,mean_line_len,nh,
  po,r7,total_digit_count)=stats
 oY=len(lines)
 rq=container_mode in("no_header_footer","header_footer_excluded")
 me=b""if rq else ke
 mf=b""if rq else j7;body=sO+(eol if lines else b"")
 text=me+body+mf
 split={"header":0 if rq else 8*len(kf),"header_crlf":0 if
  rq else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "heptatriacontary_digit_chars":8*heptatriacontary_digit_count,
  "backslash_chars":8*oD,"hexatriacontary_digit_chars":8*
  hexatriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nh,"other_body_chars":8*
  r7,"line_crlfs":8*len(eol)*o0,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rq else 8*len(j8),
  "footer_crlf":0 if rq else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iP=data_bits;kd=total-iP;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rq:
   if not raw.startswith(ke):
    ok=False
   raw=raw[len(ke):]
   if not raw.endswith(j7):
    ok=False
   raw=raw[:len(raw)-len(j7)]if j7 else raw
  io=raw
  if io!=body:
   ok=False
  iO=bm(io,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iO is None:
   ok=False;iO=b""
  l0=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iO)!=l0:
   ok=False
  if alphabet_mode=="check":
   if len(iO)<4:
    ok=False;iO=b""
   else:
    body,chk=(iO[:-4],iO[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iO=body
  if iO!=payload:
   ok=False
  if len(iO)!=data_bytes:
   ok=False
  fork=iO
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  else:
   if wlit and n:
    packed=int.from_bytes(fork,"big");decoded=[]
    for t in range(n):
     shift=data_bytes*8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
     decoded.append(distinct[_sym]if _sym<v else None)
   else:
    decoded=[]
  ok=bool(ok and decoded==seq)
 elements=[];element_bases=[];lQ=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lQ+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lQ))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kd/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kd\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o3=((0,n,"icosididary",data_mode,n,8*len(ke),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kf,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oY,len(ke),lR,o0,byte_pad,len
  (text),lR,oY,km,len(j7),len(
  j7),len(text),line_size,data_mode,len(ke),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kf.encode()),tuple(j8.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ke)),("data_bytes",data_bytes),("lines",
  oY),("encoded_chars",lR),("line_breaks",o0),(
  "escape_count",km),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("heptatriacontary_digit_count",
  heptatriacontary_digit_count),("backslase_count",oD),(
  "hexatriacontary_digit_count",hexatriacontary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jY),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nh),("digit_distribution",
  po),("other_body_chars",r7),("body_chars",lR),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kd,"preamble":kd,
  "payload":iP,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o3,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kd,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o0,"archive_pad_bytes":o0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oY,lR,o0,lR),
  "trailer_hex":(tuple(j7),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ke),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ke),"main_block":len
  (ke),"file_block":len(ke),"archive_block_bytes":len(
  ke)+len(j7),"dir_offset":len(ke),
  "dir_length":oY,"offsets":(len(ke),),"header_bytes":
  ke,"heptatriacontary_text":text,"escape_chars":km,
  "heptatriacontary_data":payload,"heptatriacontary_encoded":sO}
def bB(ids):
 key=tuple(ids)
 if key in fg:
  return fg[key]
 result=aW(list(ids));fg[key]=result
 return result
def aW(ids):
 freq=j9(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eh(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=b1(ids)
 b3=float(b1(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 bV=float(b1(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 bW=float(b1(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cn=float(b1(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cB=float(b1(ids,alphabet_mode=
  "dotriacontesc")["total"])
 ck=float(b1(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dH=float(b1(ids,alphabet_mode=
  "triacontesc")["total"])
 cW=float(b1(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dC=float(b1(ids,alphabet_mode=
  "octaicosesc")["total"])
 cY=float(b1(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dx=float(b1(ids,alphabet_mode=
  "hexaicosesc")["total"])
 c4=float(b1(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cm=float(b1(ids,alphabet_mode=
  "icositetresc")["total"])
 cZ=float(b1(ids,alphabet_mode=
  "icositriesc")["total"])
 dy=float(b1(ids,alphabet_mode=
  "icosididesc")["total"])
 dz=float(b1(ids,alphabet_mode=
  "icosihenesc")["total"])
 gP=float(b1(ids,alphabet_mode="icosaesc")[
  "total"])
 dm=float(b1(ids,alphabet_mode=
  "enneaesc")["total"])
 ef=float(b1(ids,alphabet_mode="octaesc"
  )["total"])
 dv=float(b1(ids,alphabet_mode=
  "heptaesc")["total"])
 d8=float(b1(ids,alphabet_mode="hexaesc"
  )["total"])
 dD=float(b1(ids,alphabet_mode=
  "pentaesc")["total"])
 dG=float(b1(ids,alphabet_mode=
  "tetraesc")["total"])
 e8=float(b1(ids,alphabet_mode="triesc")[
  "total"])
 eU=float(b1(ids,alphabet_mode="duoesc")[
  "total"])
 f9=float(b1(ids,alphabet_mode="unesc")[
  "total"])
 iJ=float(b1(ids,alphabet_mode="nonesc")[
  "total"])
 fW=float(b1(ids,alphabet_mode="octesc")[
  "total"])
 e7=float(b1(ids,alphabet_mode="septesc")
  ["total"])
 iU=float(b1(ids,alphabet_mode="senesc")[
  "total"])
 g0=float(iR(ids)["total"])
 ej=float(e5(ids)["total"])
 g8=float(i2(ids)["total"])
 gA=float(ig(ids)["total"])
 h3=float(jH(ids)["total"])
 os=float(qT(ids)["total"]);kt=float(mX(ids)["total"])
 kL=float(nc(ids)["total"])
 kz=float(m6(ids)["total"]);qY=float(s3(ids)["total"])
 nZ=float(qy(ids)["total"]);mp=float(op(ids)["total"])
 nk=float(pz(ids)["total"]);no=float(pB(ids)["total"])
 m4=float(o6(ids)["total"]);o2=float(rD(ids)["total"])
 rH=float(tw(ids)["total"]);hY=float(jE(ids)["total"])
 pH=float(si(ids)["total"])
 hT=float(jz(ids)["total"])
 hV=float(jB(ids)["total"])
 hU=float(jA(ids)["total"])
 hX=float(jD(ids)["total"])
 hR=float(jx(ids)["total"])
 hS=float(jy(ids)["total"])
 hW=float(jC(ids)["total"])
 ns=float(pG(ids)["total"]);pF=float(sg(ids)["total"])
 pC=float(sd(ids)["total"]);ou=float(qV(ids)["total"])
 ot=float(qU(ids)["total"]);on=float(qR(ids)["total"])
 pD=float(se(ids)["total"]);o1=float(rC(ids)["total"])
 pM=float(sk(ids)["total"]);nH=float(qh(ids)["total"])
 oA=float(q4(ids)["total"]);nI=float(qi(ids)["total"])
 nO=float(qo(ids)["total"]);pa=float(rI(ids)["total"])
 qg=float(ss(ids)["total"]);lP=float(nY(ids)["total"])
 pv=float(r6(ids)["total"])
 iV=float(kJ(ids)["total"])
 pK=float(sj(ids)["total"]);nt=float(pL(ids)["total"])
 mh=float(oo(ids)["total"]);sh=float(t2(ids)["total"])
 jN=float(lC(ids)["total"]);oP=float(rj(ids)["total"])
 fJ=float(gw(ids,0.5)[0])if n else 0.0
 ko=float(mH(ids)["total"])
 mI=float(oN(ids)["total"]);mF=float(oK(ids)["total"])
 oJ=float(rf(ids)["total"]);mG=float(oL(ids)["total"])
 oM=float(rh(ids)["total"])
 iY=float(kO(ids)["total"])
 oI=float(ra(ids)["total"]);nu=float(pN(ids)["total"])
 h5=float(jM(ids)["total"])
 gB=float(ii(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sM=lU(ids)
 pm_c=tr(ids);gol=kb(ids);rans_c=o9(ids);tans_c=pu(ids)
 oz,_,_=iv(freq)
 mq=float(sum(f*oz[x]for x,f in freq.items()))
 g5=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 s4=n*h_bits;_,rc=s8(ids);bwt=qn(ids);ppm=rF(ids)
 ctw=qz(ids);rep=f0(ids);dmc=qF(ids)
 mJ=float(oO(ids)["total"])
 iL=[("heptatriacontary",b_lz),("hexatriacontary",
  b3),("pentatriacontary",bV),(
  "tetratriacontary",bW),("tritriacontary",
  cn),("dotriacontary",cB),(
  "hentriacontary",ck),("triacontary",dH
  ),("enneaicosary",cW),("octaicosary",dC)
  ,("heptaicosary",cY),("hexaicosary",dx),
  ("pentaicosary",c4),("icositetradary",
  cm),("icositridary",cZ),(
  "icosididary",dy),("icosihenary",dz),(
  "icosary",gP),("enneadecary",dm),(
  "octodecary",ef),("heptadecary",dv),(
  "hexadecary",d8),("pentadecary",dD),(
  "tetradecary",dG),("tridecary",e8),(
  "duodecary",eU),("undecary",f9),("nonary",
  iJ),("octonary",fW),("septenary",e7)
  ,("senary",iU),("quinary",g0),("quaternary",
  ej),("ternary",g8),("decimal",gA),(
  "binary",h3),("hex",os),("octal",kt),("shell"
  ,kL),("regex",kz),("js",qY),("css",nZ),(
  "hent",mp),("uesc",nk),("utf7",no),("puny",
  m4),("pct",o2),("qp",rH),("base91",hY),(
  "z85",pH),("base45",hT),("base62",hV),(
  "base58",hU),("base85",hX),("base16",hR),
  ("base32",hS),("base64",hW),("yenc",ns),(
  "xxe",pF),("uue",pC),("hqx",ou),("hog",ot),
  ("grp",on),("wad",pD),("pak",o1),("zoo",pM)
  ,("arc",nH),("lha",oA),("arj",nI),("cab",nO
  ),("rar",pa),("ar",qg),("cpio",lP),("tar",
  pv),("7z",iV),("zip",pK),("zlib",nt),(
  "gzip",mh),("xz",sh),("bzip2",jN),("lzx",
  oP),("lznt1",ko),("lzrw",mI),("lzjb",mF
  ),("lzf",oJ),("lzma",mG),("lzo",oM),("snappy",
  iY),("lz4",oI),("zstd",nu),("brotli",
  h5),("deflate",gB),("lzss",mJ),("lzw",
  float(ri(ids)["total"])),("lz77",mJ),("adaptive_huffman",
  float(gx(ids))),("elias_delta",float(sM["totals"][
  "delta"])),("elias_gamma",float(sM["totals"]["gamma"])),(
  "elias_omega",float(sM["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",mq),
  ("shannon_length",g5),("fixed_length",float(n*nP(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",s4),(
  "arithmetic_terminated",s4+2 if n else 0.0),("adaptive_arithmetic"
  ,fJ),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",rc)]
 jQ=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iL)
 elems=core["elements"];counts=core["counts"];oF=counts.get("literal",0)
 rep_n=0;l3=0;tP=oF;iD=core["archive_blocks"]
 f7=core["extra_n"];sz=core["chunks"]
 def pq(vals):
  return(r12(tg(vals)),r12(oU(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(ts(vals)))
 def n3(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lK(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];q6=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 s6=sorted(q6,key=lambda r:(-r[1],repr(r[0])))[:10]
 mB=sorted(q6,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nP(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 ne=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "heptatriacontary_digit_chars",split["heptatriacontary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "hexatriacontary_digit_chars",split["hexatriacontary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 tI=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jO=[e[6]for e in elems]
 gZ=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-s4),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tP,oF,rep_n,l3,sz,
  iD,f7,n,r12(ratio(tP,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+l3,tP)),pq(ml_vals),pq(of_vals)
  ,pq(jO),n3(ml_vals),n3(of_vals),n3
  (core["rep_slots"]),n3([e[2]for e in elems]),ne,(core[
  "wlit"],core["chunk_size"],core["window"]),(sz,iD,
  f7),(tP,sz,n),tuple(s6),tuple(mB),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tI,lK((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lK((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sz,sz),("header_block",iD,sz),(
  "extra_block",f7,sz),("token",tP,tP),(
  "literal",oF,tP),("rep_match",rep_n,tP),(
  "explicit_match",l3,tP),("match",rep_n+l3,tP)
  ,("covered",n,n))),(core["chunk_size"],core["window"],core["trailer"],
  core["header_name_padded"]),core["per_chunk"],(split["header"],header,
  core["exp_bits"],8*core["namesize"],core["rep_bits"],core[
  "archive_pad_bytes"],core["packed_bits"],core["packed_bytes"],header,
  r12(ratio(header,b_lz)),core["total_bytes"],core["chunks"],core[
  "trailer"],core["files"],core["metadata"]["name_bytes"],core["lit_bits"
  ],core["rep_bits"],core["exp_bits"],core["uncomp_bits"],core["check"],
  core["check_hex"],core["files"],core["fields"],core["data_bytes"],core[
  "data_padded_bytes"],core["subtotal_bytes"],core["archive_pad_bytes"],
  core["archive_block"],core["dict_bytes"],core["header_vals"],core[
  "header_hex"],core["trailer_vals"],core["trailer_hex"],core["magic"],
  core["namesize"],core["mode"],core["header_name_padded"],core[
  "trailer_padded"],core["member_name"],core["end_magic"]))
 kR=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kx,prev=[],None
 for k in ks:
  pc=b1(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sI=(0.0,)*6
  else:
   sI=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kx.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sI);prev=vals
 bU=(gZ,jQ,kR,tuple(
  kx))
 primary=per_token
 def kS(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=b1(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lD(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 i4=[kS("line_76",line_size=76),kS("line_72",
  line_size=72),kS("no_wrapping",line_size=0),kS(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),kS
  ("minimal_heptatriacontary",alphabet_mode="minimal"),kS(
  "hexatriacontary_escape",alphabet_mode="hexatriacontesc"),kS(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),kS
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  kS("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  kS("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  kS("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  kS("triacontary_escape",alphabet_mode="triacontesc"),
  kS("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  kS("octaicosary_escape",alphabet_mode="octaicosesc"),
  kS("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  kS("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  kS("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  kS("icositetradary_escape",alphabet_mode="icositetresc"),
  kS("icositridary_escape",alphabet_mode="icositriesc"),
  kS("icosididary_escape",alphabet_mode="icosididesc"),
  kS("icosihenary_escape",alphabet_mode="icosihenesc"),
  kS("icosary_escape",alphabet_mode="icosaesc"),kS(
  "enneadecary_escape",alphabet_mode="enneaesc"),kS(
  "octodecary_escape",alphabet_mode="octaesc"),kS(
  "heptadecary_escape",alphabet_mode="heptaesc"),kS(
  "hexadecary_escape",alphabet_mode="hexaesc"),kS(
  "pentadecary_escape",alphabet_mode="pentaesc"),kS(
  "tetradecary_escape",alphabet_mode="tetraesc"),kS(
  "tridecary_escape",alphabet_mode="triesc"),kS(
  "duodecary_escape",alphabet_mode="duoesc"),kS(
  "undecary_escape",alphabet_mode="unesc"),kS("nonary_escape",
  alphabet_mode="nonesc"),kS("octonary_escape",alphabet_mode=
  "octesc"),kS("septenary_escape",alphabet_mode="septesc"),
  kS("senary_escape",alphabet_mode="senesc"),kS(
  "quinary_escape",alphabet_mode="quinesc"),kS(
  "quaternary_escape",alphabet_mode="quatesc"),kS(
  "ternary_escape",alphabet_mode="ternesc"),kS("decimal_escape",
  alphabet_mode="descesc"),kS("decimal_entity",alphabet_mode=
  "dent"),kS("binary_escape",alphabet_mode="binesc"),kS
  ("hex_escape",alphabet_mode="hexesc"),kS("octal_escape",
  alphabet_mode="octalesc"),kS("shell_escape",alphabet_mode=
  "shellesc"),kS("regex_escape",alphabet_mode="regexesc"),
  kS("js_escape",alphabet_mode="jsesc"),kS("css_escape"
  ,alphabet_mode="cssesc"),kS("html_entity",alphabet_mode="hent"
  ),kS("chr_printable",alphabet_mode="chrprint"),kS(
  "checksum_double_sha256",alphabet_mode="check"),kS("lf",
  line_mode="lf"),kS("longer_label",label_mode="longer"),
  kS("no_header_footer",container_mode="no_header_footer"),
  kS("header_footer_excluded",container_mode=
  "header_footer_excluded"),kS("crlfs_excluded",container_mode=
  "crlfs_excluded"),kS("container_excluded",container_mode=
  "data_only"),kS("data_8bit",data_mode="byte8"),kS(
  "data_utf8_newline",data_mode="utf8"),kS("data_dictionary",
  data_mode="dictionary"),kS("reversed",list(reversed(ids))),
  kS("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),kS("hapax_removed",[x for x in ids if x not in hapax]),
  kS("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  i4.append(kS(f"cap_{cap_k}_overflow",lD(
   cap_k)))
 half=n//2
 tn=[kS("first_half",ids[:half]),kS("second_half",
  ids[half:]),kS("even_positions",ids[1::2]),kS(
  "odd_positions",ids[0::2])]
 if hapax:
  n6=hD(hapax)[0];qG=[x for x in ids if x!=n6]
 else:
  qG=list(ids)
 sK=[]
 for x in ids:
  sK.append(x)
  if x in hapax:
   sK.append(x)
 kH=[kS("drop_one_hapax_type",qG),kS(
  "duplicate_hapax",sK)]
 variants=(tuple(i4),tuple(tn),tuple(kH))
 sgt=tK(freq)if n else{"h":0.0,"p0":0.0}
 rY=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=m8(freq)[0];katz_h=ix(freq)[0];jm_h=lX(jm_qs(freqs))
 kn_h,mkn_h,_=mw(freq);wb_h,pE,_=nq(freq)
 sQ,rQ,sd_b=eP(ids);huff_l=ratio(mq,n)
 pl=ratio(g5,n);sT=float(nP(v))if v>1 else 0.0
 jr=(gw(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rc,n)
 lz_c=len(mE(ids)["phrases"]);ta=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tt=ratio(sum(ppm["escape_counts"].values()),n)
 sQ=[("heptatriacontary",ratio(b_lz,n)*ln2),("hexatriacontary",ratio
  (b3,n)*ln2),("pentatriacontary",ratio(
  bV,n)*ln2),("tetratriacontary",ratio(
  bW,n)*ln2),("tritriacontary",ratio(
  cn,n)*ln2),("dotriacontary",ratio(cB
  ,n)*ln2),("hentriacontary",ratio(ck,n)*ln2),(
  "triacontary",ratio(dH,n)*ln2),("enneaicosary",ratio(
  cW,n)*ln2),("octaicosary",ratio(dC,n)*
  ln2),("heptaicosary",ratio(cY,n)*ln2),("hexaicosary",
  ratio(dx,n)*ln2),("pentaicosary",ratio(
  c4,n)*ln2),("icositetradary",ratio(cm
  ,n)*ln2),("icositridary",ratio(cZ,n)*ln2),(
  "icosididary",ratio(dy,n)*ln2),("icosihenary",ratio(
  dz,n)*ln2),("icosary",ratio(gP,n)*ln2),(
  "enneadecary",ratio(dm,n)*ln2),("octodecary",ratio(
  ef,n)*ln2),("heptadecary",ratio(dv,n)*ln2)
  ,("hexadecary",ratio(d8,n)*ln2),("pentadecary",ratio(
  dD,n)*ln2),("tetradecary",ratio(dG,n)*ln2
  ),("tridecary",ratio(e8,n)*ln2),("duodecary",ratio(
  eU,n)*ln2),("undecary",ratio(f9,n)*ln2),(
  "nonary",ratio(iJ,n)*ln2),("octonary",ratio(fW,n)
  *ln2),("septenary",ratio(e7,n)*ln2),("senary",ratio(
  iU,n)*ln2),("quinary",ratio(g0,n)*ln2),(
  "quaternary",ratio(ej,n)*ln2),("ternary",ratio(
  g8,n)*ln2),("decimal",ratio(gA,n)*ln2),("binary",
  ratio(h3,n)*ln2),("hex",ratio(os,n)*ln2),("octal",
  ratio(kt,n)*ln2),("shell",ratio(kL,n)*ln2),("regex",
  ratio(kz,n)*ln2),("js",ratio(qY,n)*ln2),("css",ratio(
  nZ,n)*ln2),("hent",ratio(mp,n)*ln2),("uesc",ratio(
  nk,n)*ln2),("utf7",ratio(no,n)*ln2),("puny",ratio(
  m4,n)*ln2),("pct",ratio(o2,n)*ln2),("qp",ratio(rH,
  n)*ln2),("base91",ratio(hY,n)*ln2),("z85",ratio(pH,n)*
  ln2),("base45",ratio(hT,n)*ln2),("base62",ratio(hV,
  n)*ln2),("base58",ratio(hU,n)*ln2),("base85",ratio(
  hX,n)*ln2),("base16",ratio(hR,n)*ln2),("base32",
  ratio(hS,n)*ln2),("base64",ratio(hW,n)*ln2),("yenc"
  ,ratio(ns,n)*ln2),("xxe",ratio(pF,n)*ln2),("uue",ratio(
  pC,n)*ln2),("hqx",ratio(ou,n)*ln2),("hog",ratio(ot
  ,n)*ln2),("grp",ratio(on,n)*ln2),("wad",ratio(pD,n)*ln2),
  ("pak",ratio(o1,n)*ln2),("zoo",ratio(pM,n)*ln2),("arc",
  ratio(nH,n)*ln2),("lha",ratio(oA,n)*ln2),("arj",ratio(
  nI,n)*ln2),("cab",ratio(nO,n)*ln2),("rar",ratio(pa
  ,n)*ln2),("ar",ratio(qg,n)*ln2),("cpio",ratio(lP,n)*ln2),
  ("tar",ratio(pv,n)*ln2),("7z",ratio(iV,n)*ln2),("zip",
  ratio(pK,n)*ln2),("zlib",ratio(nt,n)*ln2),("gzip",ratio(
  mh,n)*ln2),("xz",ratio(sh,n)*ln2),("bzip2",ratio(
  jN,n)*ln2),("lzx",ratio(oP,n)*ln2),("lznt1",ratio(
  ko,n)*ln2),("lzrw",ratio(mI,n)*ln2),("lzjb",ratio(
  mF,n)*ln2),("lzf",ratio(oJ,n)*ln2),("lzma",ratio(
  mG,n)*ln2),("lzo",ratio(oM,n)*ln2),("snappy",ratio(
  iY,n)*ln2),("lz4",ratio(oI,n)*ln2),("zstd",ratio(
  nu,n)*ln2),("brotli",ratio(h5,n)*ln2),("deflate",
  ratio(gB,n)*ln2),("lzss",ratio(mJ,n)*ln2),("lzw",
  ratio(ri(ids)["total"],n)*ln2),("lz77",ratio(mJ,n)*ln2),(
  "adaptive_huffman",ratio(gx(ids),n)*ln2),("elias_delta",
  ratio(sM["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sM[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sM["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tt),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",ta),(
  "huffman",huff_l*ln2),("shannon_length",pl*ln2),("fixed_length",
  sT*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(s4+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jr*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rY),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pE),("perks",ij(freqs,ratio(1,v))[0]),("laplace",
  ij(freqs,1.0)[0]),("jeffreys",ij(freqs,0.5)[0]),(
  "wolpert_wolf",ij(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tl(freqs)["primary"])]+sQ
 m5={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tJ=sd_b/ln2;entropy_comp=[]
 for label,val in sQ:
  val_b=val if label in m5 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tJ)),r12(ratio(val_b-per_token,tJ))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rQ]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qA=n0=sF=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qA+=ratio(count,v)
  n0+=ratio(k*count,n)
  ol=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sF+=ol
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rb=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rb
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qA),r12(n0),r12(ol),r12(sF),r12(rb),r12
   (cum_lz),r12(tg([occ_lengths[i]for i in idx])),r12(tg([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sF+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tg([occ_lengths[i
  ]for i in gt_idx])),r12(tg([first_pos[x]for x in gt]))))
 nX=(h_bits,per_token)
 ik=hD(x for x,f in freq.items()if f>=3);per_id=[]
 ty,tx={},{}
 for ident in ik:
  f=freq[ident];p=ratio(f,n);pj= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;to=list(ids);to.remove(ident)
  sb=[x for x in ids if x!=ident]
  def leave(seq):
   rW=j9(seq)
   hb=(eh(rW)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(b1(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nX):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rw=leave(to);typ,r9=leave(sb)
  ty[ident]=r9[1]-nX[1];tx[ident]=rw[1]-nX[1]
  lx=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pj),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lx),r12(ratio(lx,b_lz)))+occ+typ)
 if ik:
  nK=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  su=[hD(x for x in ik if test(ty[x]))for
   test in nK]
  n9=sorted(ik,key=lambda x:(-freq[x],repr(x)))
  qH=sorted(ik,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(ty[x]),r12(tx[x])
    )
  eligible=(len(ik),stats4([ty[x]for x in ik]),
   stats4([tx[x]for x in ik]),[(len(bd),bd)for bd in
   su],[entry(x)for x in n9[:10]],[entry(x)for x in qH[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oU(vals)),r12(ts(vals))]
  bands={"above_mean":hD(x for x,f in freq.items()if f*v>n),
   "at_mean":hD(x for x,f in freq.items()if f*v==n),
   "below_mean":hD(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"heptatriacontary":bU,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nj(ids):
 freq=j9(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def n4():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jU():
 out=[]
 for text in n4():
  out+=re.findall(r"analyze_results identifier-heptatriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def eT():
 return sum(len(re.findall(r"identifier-heptatriacontary-escape",t,flags=
  re.IGNORECASE))for t in n4())
def test_analyze_results_identifier_heptatriacontary_escape_total():
 ids=dB();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptatriacontary_escape_maximum():
 ids=dB()
 assert max(j9(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hQ(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_heptatriacontary_escape_minimum():
 ids=dB()
 assert min(j9(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hQ(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_heptatriacontary_escape_plugin():
 tv=bB(dB())
 assert tv["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_primary():
 tv=bB(dB())
 assert tv["heptatriacontary"]==EXPECTED_HEPTATRIACONTARY
 assert tv["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEPTATRIACONTARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","x_marker_chars",
  "heptatriacontary_digit_chars","backslash_chars",
  "hexatriacontary_digit_chars","x_chars","octal_digit_chars",
  "hex_digit_chars","other_body_chars","line_crlfs","final_crlf","footer"
  ,"footer_crlf",]
 assert prim[29][0][1]==216;assert prim[29][1][1]==16
 assert prim[29][2][1]==8*prim[42][22][7][1]
 assert prim[29][3][1]==8*prim[42][22][8][1]
 assert prim[29][4][1]==8*prim[42][22][9][1];assert prim[29][5][1]==0
 assert prim[29][6][1]==0;assert prim[29][7][1]==0;assert prim[29][8][1]==0
 assert prim[29][9][1]==0;assert prim[29][10][1]==16*prim[42][22][4][1]
 assert prim[29][11][1]==16;assert prim[29][12][1]==200;assert prim[29][13][1]==16
 assert prim[42][22][3][1]==4*prim[42][23]
 assert prim[42][22][19][1]==prim[42][22][3][1]
 assert prim[42][22][5][1]==prim[42][23];assert prim[42][22][7][1]==prim[42][23]
 assert prim[42][22][8][1]==2*prim[42][23];assert prim[42][22][9][1]==prim[42][23]
 assert prim[42][22][10][1]==0;assert prim[42][22][11][1]==0
 assert prim[42][22][12][1]==0;assert prim[42][22][16][1]==0
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==37
 assert prim[42][22][20]==("total_digit_count",2*prim[42][23]);assert prim[0]%8==0
 assert sum(r[1]for r in prim[29])==prim[0]
 assert prim[31]==(prim[15],prim[16],prim[17])
 assert prim[32]==(prim[11],prim[15],EXPECTED_TOTAL)
 assert prim[35]==(True,EXPECTED_TOTAL,prim[0],0)
 assert sum(r[1]for r in prim[37])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[38])==prim[13]+prim[14];assert prim[39][0][1]==prim[15]
 assert prim[39][3][1]==prim[11];assert prim[39][4][1]==prim[12]
 assert prim[39][5][1]==prim[13];assert prim[39][6][1]==prim[14]
 assert prim[40]==(64,64,0,prim[42][36])
 assert sum(r[1]for r in prim[41])==EXPECTED_TOTAL
 assert sum(r[4]for r in prim[41])==prim[11]
 assert sum(r[5]for r in prim[41])==8*prim[40][3];assert prim[42][0]==prim[29][0][1]
 assert prim[42][1]==prim[7];assert prim[42][2]==8*prim[42][5];assert prim[42][3]==88
 assert prim[42][6]==8*prim[42][23];assert prim[42][7]==prim[42][23]
 assert prim[42][8]==prim[7];assert prim[42][10]*8==prim[0];assert prim[42][11]==1
 assert prim[42][12]==0;assert prim[42][14]==11;assert prim[42][15]==prim[8]
 assert prim[42][19]==prim[42][10];assert prim[42][20]==tuple(b"IDENTIFIERS")
 assert prim[42][21]==1;assert prim[42][22][0][0]=="header"
 assert prim[42][22][1][0]=="data_bytes";assert prim[42][22][1][1]==prim[42][23]
 assert prim[42][22][2][0]=="lines";assert prim[42][22][3][0]=="encoded_chars"
 assert prim[42][22][4][0]=="line_breaks";assert prim[42][22][4][1]==prim[42][5]
 assert prim[42][29][12]==prim[42][22][3][1]
 assert prim[42][22][5][0]=="escape_count"
 assert prim[42][22][5][1]==prim[42][29][14]
 assert prim[42][22][6]==("text_bytes",prim[42][10])
 assert prim[42][24]==prim[42][23]+prim[42][5];assert prim[42][25]==prim[42][24]
 assert prim[42][26]==prim[42][5];assert prim[42][27]==2;assert prim[42][28]==0
 assert prim[42][29][0]==("-----BEGIN IDENTIFIERS-----")
 assert prim[42][29][1]=="IDENTIFIERS";assert prim[42][29][2]==64
 assert prim[42][29][3]=="primary";assert prim[42][29][4]==64
 assert prim[42][29][5]==prim[42][23];assert prim[42][29][8]==prim[42][29][12]
 assert prim[42][29][11]==prim[42][10];assert prim[42][29][18]==64
 assert prim[42][30][0]==tuple(b"IDENTIFIERS")
 assert prim[42][30][1]==tuple(b"-----BEGIN");assert prim[42][30][2]==tuple(b"64")
 assert prim[42][30][5]==tuple(b"-----END");assert prim[42][31][0]==prim[42][29][6]
 assert prim[42][31][1]==prim[42][29][8];assert prim[42][31][2]==prim[42][5]
 assert prim[42][31][3]==prim[42][29][12];assert prim[42][33]==("-----BEGIN",)
 assert prim[42][34]==11;assert prim[42][35]==64;assert prim[42][36]==prim[42][29][7]
 assert prim[42][37]==0;assert prim[42][38]=="IDENTIFIERS"
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEPTATRIACONTARY[1])==116
 assert EXPECTED_HEPTATRIACONTARY[1][0][0]=="heptatriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][1][0]=="hexatriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][2][0]=="pentatriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][3][0]=="tetratriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][4][0]=="tritriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][5][0]=="dotriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][6][0]=="hentriacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][7][0]=="triacontary"
 assert EXPECTED_HEPTATRIACONTARY[1][8][0]=="enneaicosary"
 assert EXPECTED_HEPTATRIACONTARY[1][9][0]=="octaicosary"
 assert EXPECTED_HEPTATRIACONTARY[1][10][0]=="heptaicosary"
 assert EXPECTED_HEPTATRIACONTARY[1][11][0]=="hexaicosary"
 assert EXPECTED_HEPTATRIACONTARY[1][12][0]=="pentaicosary"
 assert EXPECTED_HEPTATRIACONTARY[1][13][0]=="icositetradary"
 assert EXPECTED_HEPTATRIACONTARY[1][14][0]=="icositridary"
 assert EXPECTED_HEPTATRIACONTARY[1][15][0]=="icosididary"
 assert EXPECTED_HEPTATRIACONTARY[1][16][0]=="icosihenary"
 assert EXPECTED_HEPTATRIACONTARY[1][17][0]=="icosary"
 assert EXPECTED_HEPTATRIACONTARY[1][18][0]=="enneadecary"
 assert EXPECTED_HEPTATRIACONTARY[1][19][0]=="octodecary"
 assert EXPECTED_HEPTATRIACONTARY[1][20][0]=="heptadecary"
 assert EXPECTED_HEPTATRIACONTARY[1][21][0]=="hexadecary"
 assert EXPECTED_HEPTATRIACONTARY[1][22][0]=="pentadecary"
 assert EXPECTED_HEPTATRIACONTARY[1][23][0]=="tetradecary"
 assert EXPECTED_HEPTATRIACONTARY[1][24][0]=="tridecary"
 assert EXPECTED_HEPTATRIACONTARY[1][25][0]=="duodecary"
 assert EXPECTED_HEPTATRIACONTARY[1][26][0]=="undecary"
 assert EXPECTED_HEPTATRIACONTARY[1][27][0]=="nonary"
 assert EXPECTED_HEPTATRIACONTARY[1][28][0]=="octonary"
 assert EXPECTED_HEPTATRIACONTARY[1][29][0]=="septenary"
 assert EXPECTED_HEPTATRIACONTARY[1][30][0]=="senary"
 assert EXPECTED_HEPTATRIACONTARY[1][31][0]=="quinary"
 assert EXPECTED_HEPTATRIACONTARY[1][32][0]=="quaternary"
 assert EXPECTED_HEPTATRIACONTARY[1][33][0]=="ternary"
 assert EXPECTED_HEPTATRIACONTARY[1][34][0]=="decimal"
 assert EXPECTED_HEPTATRIACONTARY[1][35][0]=="binary"
 assert EXPECTED_HEPTATRIACONTARY[1][36][0]=="hex"
 assert EXPECTED_HEPTATRIACONTARY[1][37][0]=="octal"
 assert EXPECTED_HEPTATRIACONTARY[1][38][0]=="shell"
 assert EXPECTED_HEPTATRIACONTARY[1][39][0]=="regex"
 assert EXPECTED_HEPTATRIACONTARY[1][40][0]=="js"
 assert EXPECTED_HEPTATRIACONTARY[1][41][0]=="css"
 assert EXPECTED_HEPTATRIACONTARY[1][42][0]=="hent"
 assert EXPECTED_HEPTATRIACONTARY[1][43][0]=="uesc"
 assert EXPECTED_HEPTATRIACONTARY[1][44][0]=="utf7"
 assert EXPECTED_HEPTATRIACONTARY[1][45][0]=="puny"
 assert EXPECTED_HEPTATRIACONTARY[1][46][0]=="pct"
 assert EXPECTED_HEPTATRIACONTARY[1][47][0]=="qp"
 assert EXPECTED_HEPTATRIACONTARY[1][48][0]=="base91"
 assert EXPECTED_HEPTATRIACONTARY[1][49][0]=="z85"
 assert EXPECTED_HEPTATRIACONTARY[1][50][0]=="base45"
 assert EXPECTED_HEPTATRIACONTARY[1][51][0]=="base62"
 assert EXPECTED_HEPTATRIACONTARY[1][52][0]=="base58"
 assert EXPECTED_HEPTATRIACONTARY[1][53][0]=="base85"
 assert EXPECTED_HEPTATRIACONTARY[1][54][0]=="base16"
 assert EXPECTED_HEPTATRIACONTARY[1][55][0]=="base32"
 assert EXPECTED_HEPTATRIACONTARY[1][56][0]=="base64"
 assert EXPECTED_HEPTATRIACONTARY[1][57][0]=="yenc"
 assert EXPECTED_HEPTATRIACONTARY[1][58][0]=="xxe"
 assert EXPECTED_HEPTATRIACONTARY[1][59][0]=="uue"
 assert EXPECTED_HEPTATRIACONTARY[1][60][0]=="hqx"
 assert EXPECTED_HEPTATRIACONTARY[1][61][0]=="hog"
 assert EXPECTED_HEPTATRIACONTARY[1][62][0]=="grp"
 assert EXPECTED_HEPTATRIACONTARY[1][63][0]=="wad"
 assert EXPECTED_HEPTATRIACONTARY[1][64][0]=="pak"
 assert EXPECTED_HEPTATRIACONTARY[1][65][0]=="zoo"
 assert EXPECTED_HEPTATRIACONTARY[1][66][0]=="arc"
 assert EXPECTED_HEPTATRIACONTARY[1][67][0]=="lha"
 assert EXPECTED_HEPTATRIACONTARY[1][68][0]=="arj"
 assert EXPECTED_HEPTATRIACONTARY[1][69][0]=="cab"
 assert EXPECTED_HEPTATRIACONTARY[1][70][0]=="rar"
 assert EXPECTED_HEPTATRIACONTARY[1][71][0]=="ar"
 assert EXPECTED_HEPTATRIACONTARY[1][72][0]=="cpio"
 assert EXPECTED_HEPTATRIACONTARY[1][73][0]=="tar"
 assert EXPECTED_HEPTATRIACONTARY[1][74][0]=="7z"
 assert EXPECTED_HEPTATRIACONTARY[1][75][0]=="zip"
 assert EXPECTED_HEPTATRIACONTARY[1][76][0]=="zlib"
 assert EXPECTED_HEPTATRIACONTARY[1][77][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="heptatriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="hexatriacontary_digit_count"
 assert prim[42][22][11][0]=="x_count"
 assert prim[42][22][12][0]=="octal_digit_count"
 assert prim[42][22][13][0]=="first_escape_pos";assert prim[42][22][13][1]==0
 assert prim[42][22][16][0]=="hex_digit_count"
 assert prim[42][22][17][0]=="digit_distribution"
 assert sum(prim[42][22][17][1])==prim[42][22][20][1]
 assert prim[42][22][18][0]=="other_body_chars";assert prim[42][22][18][1]==0
 assert prim[42][22][19]==("body_chars",4*prim[42][23])
 assert prim[42][22][14][0]=="max_line_len"
 assert prim[42][22][15][0]=="mean_line_len";assert 0<prim[42][22][14][1]<=64
 assert 0<prim[42][22][15][1]<=prim[42][22][14][1]
 assert prim[42][22][4][1]==prim[42][22][2][1]-1
 assert EXPECTED_HEPTATRIACONTARY[1][78][0]=="xz"
 for row in EXPECTED_HEPTATRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEPTATRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_heptatriacontary_escape_prefix():
 rows=EXPECTED_HEPTATRIACONTARY[3];prim=EXPECTED_HEPTATRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_variants():
 tv=bB(dB())
 assert tv["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==66
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_heptatriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_comp():
 tv=bB(dB())
 assert tv["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==149
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["heptatriacontary",
  "hexatriacontary","pentatriacontary","tetratriacontary",
  "tritriacontary","dotriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tv["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tv["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_spectrum():
 tv=bB(dB())
 assert tv["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_heptatriacontary_escape_eligible():
 tv=bB(dB())
 assert tv["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_heptatriacontary_escape_elig_ids():
 qk=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qk+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qk)==EXPECTED_ELIGIBLE[0]
 assert len(set(qk))==len(qk);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qk);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qm=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qm==sorted(qm)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_heptatriacontary_escape_summary():
 tv=bB(dB())
 assert tv["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_heptatriacontary_escape_bands():
 tv=bB(dB())
 assert tv["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptatriacontary_escape_top_shares():
 ids=dB();assert nj(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_heptatriacontary_escape_top10():
 freq=j9(dB())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_heptatriacontary_escape_bottom10():
 freq=j9(dB())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_heptatriacontary_escape_dist():
 freq=j9(dB())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_heptatriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sJ(1)+gamma)<1e-9
 assert abs(r8(1)-math.pi**2/6)<1e-9;assert fT(5)=="00101"
 assert fP(5)=="01101";assert fX(4)=="101000"
 assert cK(1)==[0];assert cK(2)==[1]
 assert cK(3)==[0,0];assert cK(4)==[1,0]
 assert eM(0)==8
 assert bz(b"","primary",64,b"\r\n")==(b"",0,(0,0,0
  ,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bz(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bz(b"Hello","primary",64,b"\r\n")[0]==b"\\x1Z\\x2R\\x2Y"b"\\x2Y\\x30"
 assert bz(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x6X"
 assert bz(b"\x00\x01\x0a\xff","minimal",64,b"\r\n"
  )[0]==b"\\x0\\x1\\xA\\x6X"
 assert bz(b"\x00\xff","heptaicosesc",64,b"\r\n")[0
  ]==b"\\a00\\a9C"
 assert bm(b"\\a00\\a9C\r\n","heptaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","hexatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x73"
 assert bm(b"\\x00\\x73\r\n","hexatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bm(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bm(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bm(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bm(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bm(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bm(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","enneaicosesc",64,b"\r\n")[0
  ]==b"\\l00\\l8N"
 assert bm(b"\\l00\\l8N\r\n","enneaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bm(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bm(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","pentaicosesc",64,b"\r\n")[0
  ]==b"\\y00\\yA5"
 assert bm(b"\\y00\\yA5\r\n","pentaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icositetresc",64,b"\r\n")[0
  ]==b"\\k00\\kAF"
 assert bm(b"\\k00\\kAF\r\n","icositetresc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bm(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bm(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bm(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bm(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\iCG\r\n","icosaesc",64,b"\r\n",
  [4])is None
 assert bz(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bm(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\nD9\r\n","enneaesc",64,b"\r\n",
  [4])is None
 assert bz(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bm(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\oE4\r\n","octaesc",64,b"\r\n",[
  4])is None
 assert bz(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bm(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\eF1\r\n","heptaesc",64,b"\r\n",
  [4])is None
 assert bz(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bm(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bm(b"\\hff\r\n","hexaesc",64,b"\r\n",[
  4])is None
 assert bz(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bm(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\p121\r\n","pentaesc",64,b"\r\n"
  ,[5])is None
 assert bz(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bm(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\q144\r\n","tetraesc",64,b"\r\n"
  ,[5])is None
 assert bz(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bm(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\t169\r\n","triesc",64,b"\r\n",[
  5])is None
 assert bz(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bz(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bz(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bz(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bz(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bz(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bz(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x2I\\x00"
 assert bm(b"\\x00\r\n","primary",64,b"\r\n",[
  4])==b"\x00"
 assert bm(b"\\x1Z\\x2R\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bm(b"\\x6X\r\n","primary",64,b"\r\n",[
  4])==b"\xff"
 assert bm(b"\\x0a\r\n","primary",64,b"\r\n",[
  4])==b"$"
 assert bm(b"\\x0b\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0c\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0d\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0e\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0f\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0g\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0h\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0i\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0j\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0k\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0l\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0m\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0n\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0o\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0p\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0r\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0s\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0t\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0u\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0v\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0w\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0x\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0z\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x6Y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\xaa\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"\\x0Z\r\n","primary",64,b"\r\n",[
  4])==b"#"
 assert bm(b"\\v00\r\n","primary",64,b"\r\n",[
  4])is None
 assert bm(b"x00\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bm(b"\\x0\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bm(b"\\x0\\x1\\xA\\x6X\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bm(b"\\x00\r\n","minimal",64,b"\r\n",[
  4])is None
 assert bm(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\d194\r\n","duoesc",64,b"\r\n",[
  5])is None
 assert bm(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\u213\r\n","unesc",64,b"\r\n",[5
  ])is None
 assert bm(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\9314\r\n","nonesc",64,b"\r\n",[
  5])is None
 assert bm(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\8400\r\n","octesc",64,b"\r\n",[
  5])is None
 assert bm(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bm(b"\\7514\r\n","septesc",64,b"\r\n",
  [5])is None
 assert bm(b"\\t000000\\t100110\r\n","ternesc"
  ,64,b"\r\n",[16])==b"\x00\xff"
 assert bm(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bz(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bm(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bz(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bm(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bm(b"Hi&<>$'\\x2I\\x00\r\n","chrprint"
  ,64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bm(b"\\x00 \r\n","primary",64,b"\r\n",
  [5])is None
 assert bm(b"\\x00\t\r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bm(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 nQ=bz(b"foob","check",64,b"\r\n")
 rJ=bm(nQ[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nQ[3]])
 assert rJ[:4]==b"foob";assert len(rJ)==8
 single=b1(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptatriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptatriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("heptatriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("hexatriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=b1(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=b1(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 q8=b1([f"x{i}"for i in range(70)])
 assert q8["chunks"]==1;assert q8["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"hexatriacontesc"},{"alphabet_mode":"pentatriacontesc"
  },{"alphabet_mode":"tetratriacontesc"},{"alphabet_mode":
  "tritriacontesc"},{"alphabet_mode":"dotriacontesc"},{"alphabet_mode":
  "hentriacontesc"},{"alphabet_mode":"triacontesc"},{"alphabet_mode":
  "enneaicosesc"},{"alphabet_mode":"octaicosesc"},{"alphabet_mode":
  "heptaicosesc"},{"alphabet_mode":"hexaicosesc"},{"alphabet_mode":
  "pentaicosesc"},{"alphabet_mode":"icositetresc"},{"alphabet_mode":
  "icositriesc"},{"alphabet_mode":"icosididesc"},{"alphabet_mode":
  "icosihenesc"},{"alphabet_mode":"icosaesc"},{"alphabet_mode":"enneaesc"
  },{"alphabet_mode":"octaesc"},{"alphabet_mode":"heptaesc"},{
  "alphabet_mode":"hexaesc"},{"alphabet_mode":"pentaesc"},{
  "alphabet_mode":"tetraesc"},{"alphabet_mode":"triesc"},{"alphabet_mode"
  :"duoesc"},{"alphabet_mode":"unesc"},{"alphabet_mode":"nonesc"},{
  "alphabet_mode":"octesc"},{"alphabet_mode":"septesc"},{"alphabet_mode":
  "senesc"},{"alphabet_mode":"quinesc"},{"alphabet_mode":"quatesc"},{
  "alphabet_mode":"ternesc"},{"alphabet_mode":"descesc"},{"alphabet_mode"
  :"dent"},{"alphabet_mode":"binesc"},{"alphabet_mode":"hexesc"},{
  "alphabet_mode":"octalesc"},{"alphabet_mode":"shellesc"},{
  "alphabet_mode":"regexesc"},{"alphabet_mode":"jsesc"},{"alphabet_mode":
  "cssesc"},{"alphabet_mode":"hent"},{"alphabet_mode":"chrprint"},{
  "alphabet_mode":"check"},{"line_mode":"lf"},{"label_mode":"longer"},{
  "container_mode":"no_header_footer"},{"container_mode":
  "header_footer_excluded"},{"container_mode":"crlfs_excluded"},{
  "container_mode":"data_only"},{"data_mode":"byte8"},{"data_mode":"utf8"
  },{"data_mode":"dictionary"}):
  assert b1(seq,**kw)["decode_ok"]is True,kw
 assert iR(seq)["decode_ok"]is True
 assert e5(seq)["decode_ok"]is True
 assert i2(seq)["decode_ok"]is True
 assert nc(seq)["decode_ok"]is True
 assert m6(seq)["decode_ok"]is True;assert s3(seq)["decode_ok"]is True
 assert qy(seq)["decode_ok"]is True;assert op(seq)["decode_ok"]is True
 assert o6(seq)["decode_ok"]is True;assert rD(seq)["decode_ok"]is True
 assert jE(seq)["decode_ok"]is True;assert si(seq)["decode_ok"]is True
 assert jz(seq)["decode_ok"]is True
 assert jz(seq)["decode_ok"]is True
 assert jB(seq)["decode_ok"]is True;assert se(seq)["decode_ok"]is True
 assert rC(seq)["decode_ok"]is True;assert qh(seq)["decode_ok"]is True
 assert qi(seq)["decode_ok"]is True;assert qo(seq)["decode_ok"]is True
 assert rI(seq)["decode_ok"]is True;assert ss(seq)["decode_ok"]is True
 assert nY(seq)["decode_ok"]is True
 assert kJ(seq)["decode_ok"]is True;assert sj(seq)["decode_ok"]is True
 assert pL(seq)["decode_ok"]is True;assert oo(seq)["decode_ok"]is True
 assert t2(seq)["decode_ok"]is True;assert lC(seq)["decode_ok"]is True
 assert rj(seq)["decode_ok"]is True;assert mH(seq)["decode_ok"]is True
 assert oK(seq)["decode_ok"]is True;assert rf(seq)["decode_ok"]is True
 assert oL(seq)["decode_ok"]is True;assert rh(seq)["decode_ok"]is True
 assert kO(seq)["decode_ok"]is True;assert ra(seq)["decode_ok"]is True
 assert pN(seq)["decode_ok"]is True
 assert jM(seq)["decode_ok"]is True
 assert ii(seq)["decode_ok"]is True
 assert oO(seq)["decode_ok"]is True;assert sr(seq)["decode_ok"]is True
 assert gx(seq)==sr(seq)["total"];empty=bB([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["heptatriacontary"][3]==()
 rM=bB(["a"]*20);assert rM["eligible"][0]==1
 assert rM["plugin"][0]==0.0;assert rM["primary"]>0.0
 oV=["a","b","a","c","a","b"];mixed=bB(oV)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tr(seq)["decode_ok"]is True
 assert kb(seq)["decode_ok"]is True
 assert pu(seq)["decode_ok"]is True;assert o9(seq)["decode_ok"]is True
 assert lU(seq)["decode_ok"]is True;assert ri(seq)["decode_ok"]is True
def test_analyze_results_identifier_heptatriacontary_escape_first_last():
 ids=dB();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jU()==EXPECTED_DOC_ANCHORS
 assert eT()==EXPECTED_DOC_OCCURRENCES
