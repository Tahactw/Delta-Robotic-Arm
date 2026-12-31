"""Static parity contract (#9494): scripts/analyze_results.py identifier-dotriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_dotriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_dotriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_DOTRIACONTARY,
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
    bO,
    a8,
    aj,
    aB,
    ai,
    aE,
    ac,
    ay,
    al,
    ad,
    ak,
    az,
    aA,
    a0,
    aw,
    aJ,
    ax,
    aI,
    aC,
    aD,
    aR,
    aP,
    aV,
    a6,
    aU,
    aQ,
    a7,
    a1,
    aK,
    a2,
    aZ,
    a5,
    a9,
    bH,
    bB,
    af,
    ar,
    ae,
    av,
    aa,
    ao,
    ah,
    ab,
    ag,
    ap,
    aq,
    aW,
    am,
    aG,
    an,
    aF,
    at,
    au,
    aO,
    aL,
    aT,
    a3,
    aS,
    aN,
    a4,
    aX,
    aH,
    aY,
    bJ,
    bn,
    bC,
    bk,
    b3,
    bh,
    bI,
    ba,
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
def dg():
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
def jP(ids):
 return Counter(ids)
def hw(ids,target):
 return sorted(x for x,f in jP(ids).items()if f==target)
def oA(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sV(vals):
 return sum(vals)/len(vals)if vals else 0.0
def s8(vals):
 if not vals:
  return 0.0
 mu=sV(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sV(vals)),r12(oA(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dU(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sn(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rN(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def s0(freqs,n=None,v=None,js=None,ol=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if ol is None:
  ol=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,ol):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sn(big_a+1)-sum(((f+a)/big_a)*sn(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sR=rows[0]if rows else None
 for r in rows:
  if sR is None or r["w"]>sR["w"]:
   sR=r
 return{"rows":rows,"primary":primary,"map":sR,"n":n,"v":v}
iM=0.5772156649015328606
def dJ(k):
 qy=sum(1/j for j in range(1,k));psi_k= -iM+qy
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qD=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qD
def dN(freq):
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
def ev(ids):
 freq=jP(ids);n,v=len(ids),len(freq)
 lC=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 ke=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lC],[(label,0.0)for label in
   ke],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dU(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 s5=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dJ(f))for f in freq.
  values())
 qa=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qa*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qP=0.0
  for ident,f in freq.items():
   tg=dict(freq);tg[ident]-=1;qP+=(f/n)*dU(tg)
  oa=n*h-(n-1)*qP
 else:
  oa=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sx=[("miller_madow",h+corr),("panzeri_treves",s5),(
  "grassberger",grassberger),("hausser_strimmer",dN(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oa)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tn=sum(1 for f in freq.values()if f>10)
 sk=sum(1 for f in freq.values()if 2<=f<=10)
 ld=(tn+sk/theta if theta>0 else float(v))
 if qa>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qa*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qa+v1/qa*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jS=(v/qa if qa>0 else float(v))
 rx=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",ld),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jS),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sx,rx,sd_b
def hV(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sn(big_a+1)-sum(((f+beta)/big_a)*sn(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gU(freqs,th):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or th>=1:
  return 0.0
 return-sum((1-th)*(f/n)*math.log((1-th)*(f/n))for f in freqs)
def tG(freqs,th,split):
 base=gU(freqs,th)
 if th>0 and split>0:
  return base+th*math.log(split/th)
 return base
def m5(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);th=v1/(n+v1)if n+v1>0 else 0.0
 return(gU(freqs,th),tG(freqs,th,v1),th)
def lD(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jz(ps,qs):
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
def kn_qs(freqs,qh=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qh*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qh,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gC(freq):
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
 _,_,_,_,c1,c2,c3=gC(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def l9(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lD(qs),lD(qms),lam
def ia(freq):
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
def l8(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lD(jm_qs(freqs)),ia(freq))
def qF(freq,o8=5,qh=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>o8 for f in freqs];sl=n if n_q is None else n_q
 qs=[(f-qh)/sl if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);th=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  ts=sum(u for u,s in zip(lower,seen)if not s)
  alpha=th/ts if ts else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lD(qs),"alpha":alpha,"r":th,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def h9(freq):
 raw=qF(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,o8=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>o8 for f in freqs];sl=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sl if s and sl else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lD(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mM(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fJ(freq,kmax=10,rT=False,use_z=True,kq=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 q8=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(q8):
  q=q8[idx-1]if idx else 0;t=(q8[idx+1]if idx+1<len(q8)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in q8 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kq is not None:
  b=kq;a=sV([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rT else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sV(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oX(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tq(freq,kmax=10,rT=False,use_z=True,kq=None,
 th=None,qh="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fJ(freq,kmax=kmax,rT=
  rT,use_z=use_z,kq=kq)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if th is None else th
 def qv(k):
  if qh=="none":
   return float(k)
  if qh=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oX(k,b)
 fstars=[qv(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lD(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kn(freq):
 raw=tq(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dQ(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def h7(tH):
 items=sorted(tH.items())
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
def cb(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def iC(freq):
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
def eH(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=h7(freq);h_bits=dU(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gb(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nu(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mf(seq):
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
def sN(seq,m4=None):
 parse=mf(seq);v=(len(set(seq))if m4 is None else m4)
 literal=nu(max(v,1))
 bits=sum(nu(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nu(max(parse["dict_size"],1))
 return parse,float(bits)
def sO(seq):
 n=len(seq);freq=jP(seq)
 h_bits=(dU(freq)/math.log(2)if n else 0.0);parse,bits=sN(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mS(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kl(seq):
 sent="__sentinel__";ta=set(seq)
 while sent in ta:
  sent+="_"
 return sent
def iH(ranks):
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
def cy(ranks):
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
def mA(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tm(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def ce(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def p3(seq,gK="first",q2=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mS)
 if gK=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cy([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kl(seq);ext=seq+[sent]
  if gK=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iH([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tm(last)
 if q2 is not None:
  im=list(q2)
 elif sent is not None:
  im=[sent]+alphabet
 else:
  im=alphabet
 mtf=mA(last,im)
 h_mtf_bits=ce(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=ce(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nB=[];idx=primary_index
 for _ in range(m):
  nB.append(last[idx]);idx=lf[idx]
 tf=nB[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tf==ext,}
def rk(seq,oz=2,method="C",mZ=True,q0=None):
 seq=list(seq);n=len(seq);tC=len(set(seq))
 tD=(tC if q0 is None else q0)
 contexts={o:{}for o in range(oz+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;j8=None
  for order in range(oz,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sh=contexts[order].get(ctx)
   if not sh:
    escape_counts[order]+=1
    continue
   total=sum(sh.values());distinct=len(sh);c=sh.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;j8=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if j8 is None:
   j8= -1;prob*=(1/tD if tD>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(j8)
  if mZ or j8<0:
   top=oz
  else:
   top=j8
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sh=contexts[order].setdefault(ctx,Counter());sh[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def om(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qd(seq,oy=2,alpha=0.5,prior=0.5,k6=None):
 seq=list(seq);n=len(seq);tC=len(set(seq))
 tB=(tC if k6 is None else k6);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sZ(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(oy,t)+1)]
  for ctx in path:
   sZ(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tB)if tB>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kf=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tB>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tB))
  ny=None;nx=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==oy:
    new_pw=node["log_pe"]
   else:
    if ny is not None:
     node["sum_child"]+=(nx-ny)
    new_pw=om(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;ny,nx=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kf;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def q5(node,depth,oy=2,prior=0.5):
 if depth==oy:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kc(seq,tie="min_repr",lu="overlap",o8=2,cap=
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
  if lu=="nonoverlap":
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
  if best<o8:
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
def gj(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gj(a,rules)+gj(b,rules)
def fG(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kc(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nu(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qj(seq,alpha0=0.5,o8=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oD(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oD(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cz=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=o8 and(not guard or cz>st["tc"][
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
def oN(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hh(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pE(freq,m,alloc="primary"):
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
def oP(seq,m=None,alloc="primary",fp="asc",sB=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jP(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fp=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hh(freq)
 q=pE(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oF=(list(range(n))if sB else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oF:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sp=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sp+math.log2(x_final)
 else:
  total_bits=float(8*(sp+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rG=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rG[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rG[slot]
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
 qp=list(reversed(seq))if sB else list(seq)
 decode_ok=bool(ok and decoded==qp)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sp,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sp-len
  (stack),"decoded":decoded}
def hj(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def o6(seq,table_l=None,alloc="primary",fp="asc",
 sB=False,end_state=None,iF=None,spread=2654435761):
 seq=list(seq);freq=jP(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fp=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hh(freq)
 q=pE(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hj(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oF=(list(range(n))if sB else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oF:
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
 initial=cur;sp=sum(nb_by_pos)
 if iF is None:
  iF=r_bits
 total_bits=float(iF+sp)if n else 0.0;stack=list(emitted)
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
 qp=list(reversed(seq))if sB else list(seq)
 decode_ok=bool(ok and decoded==qp and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sp,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sp if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gs(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gr(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gs(m)
 return q+1+(b-1 if rem<cutoff else b)
def eF(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gs(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gH(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hh(freq)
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
def jR(ids,oO="freq_desc",sA=None,unary="zeros_one"):
 ids=list(ids);freq=jP(ids);order=gH(ids,freq,oO)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sA is not None:
  m_star=sA
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gr(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gr(r,m_star)for r in occ_ranks]
 codewords={x:eF(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gs(m_star);ok=True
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
def eC(v):
 return 2*(v.bit_length()-1)+1
def eB(v):
 fl=v.bit_length()-1
 return eC(fl+1)+fl
def eD(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gn(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fz(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fv(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fz(fl+1)+suffix
def fD(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cD(v):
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
def fM(v):
 return"0"*(v-1)+"1"
iL=(("delta",fv,eB),("gamma",
 fz,eC),("omega",fD,eD)
 ,("fibonacci",cD,gn),("unary",fM,
 lambda v:v))
def fX(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fW(bits,pos):
 head,pos=fX(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fY(bits,pos):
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
eP={"delta":fW,"gamma":fX,"omega":
 fY}
def lA(ids,oO="freq_desc",offset=0):
 ids=list(ids);freq=jP(ids);order=gH(ids,freq,oO)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iL:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=eP[label](bits,pos)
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
def mH(freq,limit=10,ob=False,rJ=False,
 fA=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nu(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hh(freq);rank={x:i for i,x in enumerate(asc)}
 def tt(x):
  return-rank[x]if rJ else rank[x]
 tu=[(freq[x],0,tt(x),x)for x in asc]
 tu.sort(key=lambda t:(t[0],t[1],t[2]))
 if fA:
  queue=sorted(tu,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tu)
 for _level in range(used,1,-1):
  rf=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rf.append((a[0]+b[0],1,len(rf),(a,b)))
  merged=tu+rf
  merged.sort(key=lambda t:(t[0],-t[1]if ob else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def s7(ids,limit=10,**kw):
 ids=list(ids);freq=jP(ids)
 lengths,feasible,used=mH(freq,limit,**kw);codewords={}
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
pu="\uffffNYT"
def pD(counts,distinct,mC,jW,gx):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gx is not None:
   weight=counts.get(x,0)+(gx or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jW:
  heap.append((mC,0,pu,len(distinct),("leaf",pu)))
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
def kK(seq,bitstring,distinct,width,l6,mC,
 mL,gx):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sG=(mL or gx is not None or len(counts)<v)
  root,_paths,r4=pD(counts,distinct,mC,sG,
   gx)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pu:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(l6):
    return False,pos,len(bitstring)-pos
   symbol=l6[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def r6(seq,mC=1.0,mL=False,jX="id_asc",
 kz=False,gT=False,gx=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kz:
  width=nu(v+1)
 else:
  width=nu(v)
 if jX=="first":
  l6=[]
  for x in seq:
   if x not in l6:
    l6.append(x)
 else:
  l6=list(distinct)
 qC={x:i for i,x in enumerate(l6)};counts={};rows=[];nq=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kg=x in counts;hQ=counts.get(x,0)
  if gT:
   counts[x]=hQ+1
  sG=(mL or gx is not None or len(counts)<v)
  _root,paths,r4=pD(counts,distinct,mC,sG,
   gx)
  if kg:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gx is not None or kg or gT:
   code=paths[x]
   if kg:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   q7=paths[pu];fixed=format(qC[x],"b").zfill(width)if width else""
   code=q7+fixed;split[0]+=len(q7);split[1]+=width
  if not kg:
   first_bits[x]=len(code)
  cum+=len(code);nq.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kg,hQ,code,len(code),cum))
  if not gT:
   counts[x]=hQ+1
 bitstring="".join(nq)
 gw=(mL or gx is not None or len(counts)<v)
 _root,final_paths,final_depths=pD(counts,distinct,mC,
  gw,gx)
 if gT:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=kK(seq,bitstring,distinct,width,
   l6,mC,mL,gx)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gc(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nu(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sE=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pu,v,nyt))
  sE(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);p7=c1 or c2
   if p7:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    p7))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kW(seq,i,window,max_len,overlap,ku):
 n=len(seq);p1,best_d=0,0;sT=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sT if overlap else min(sT,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>p1 or(ku and ell==p1 and ell>0):
   p1,best_d=ell,d
   if p1==sT and not ku:
    break
 return p1,best_d
def ou(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ku=False,ib=True,mv=True,gA=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nu(v)if v>1 else 0;md=(1 if ib else 0)+width
 nH=nu(window)if window>1 else 0
 qH=nu(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,r3=kW(seq,i+1,window,max_len,overlap,ku
    )
   if qm>=ell+1:
    hX=True
  if hX:
   charge=md;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mv else 0)+nH+qH);cum+=charge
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
def ha(seq,order):
 freq=jP(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hh(freq)
def mn(codes,initial,offset=0,cap=None,p5=None,mw=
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
  out.extend(cur);skip=(mw is not None and len(prev)>=mw)
  if not skip:
   if cap is not None and p5=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and p5=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qW(seq,order="sorted",offset=0,cap=None,p5=None,
 mw=None,m6="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=ha(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mw is not None and len(w)>=mw:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and p5=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and p5=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,r5,sY in raw:
  if m6=="fixed_final":
   width=nu(max(2,final_size))
  elif m6=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nu(vv))
  elif m6=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nu(sY+1))
  else:
   width=max(1,nu(sY))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sY),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sY))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mn([e[2]for e in emissions],initial,offset=offset,cap=cap,
  p5=p5,mw=mw)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def b4(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);m0=limit if feasible else nu(m)
 order={x:i for i,x in enumerate(alphabet)}
 tu=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tu)
 for _level in range(m0,1,-1):
  rf=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rf.append((a[0]+b[0],1,len(rf),(a,b)))
  queue=sorted(tu+rf,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kN(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hU(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ku=False,header_mode="primary",jC=4,qY=15,
 qu=False,lR=False,p6=False,ie=False,
 c8=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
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
 if p6:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=b4(freq,alphabet,qY)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kN(lengths,alphabet)
  qN={x:codes[x]for x in ll_alphabet if x in codes}
  lz={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qu:
   w_ll=nu(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=b4(ll_freq,ll_alphabet,qY)
  if lR:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=b4(dist_freq,dist_alphabet,qY)
  qN=kN(ll_lengths,ll_alphabet)
  lz=kN(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif p6:
  header=3+jC*len(alphabet)
 else:
  me=(len(ll_alphabet)if c8 is None else
   c8)
  header=(3+jC*me+jC*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;k7=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   k7.append(qN[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);k7.append(qN[("len",ell)])
   k7.append(lz[arg])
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
 k7.append(qN[("eob",)]);bits="".join(k7)
 rev_ll={c:x for x,c in qN.items()}
 rv={c:x for x,c in lz.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rv),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rv:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rv[hit_d]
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
def d6(seq,pos,go,mode):
 if mode=="single":
  return 0
 if go:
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
  if go:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cm(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jr(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,ku=False,hP="primary",oT=4,jC=4
 ,header_mode="primary",qY=15,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hO=[];s6=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s6.append((start,arg))
  else:
   o0=s6[0][0]if s6 else start
   hO.append((o0,list(s6),ell,arg));s6=[]
 if s6:
  hO.append((s6[0][0],list(s6),0,0))
 n_ctx=cm(hP);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};go=True
 for _start,lits,_ell,_d in hO:
  for pos1,sym in lits:
   ctx=d6(seq,pos1-1,go,hP);go=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[b4(lit_freq[c],distinct,64 if qY is
  None else qY)for c in range(n_ctx)]
 og=[kN(lit_lengths[c],distinct)for c in range(n_ctx)]
 nA=sorted({(len(lits),ell)for _s,lits,ell,_d in hO})
 cmd_alphabet=nA+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hO:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=b4(cmd_freq,cmd_alphabet,64 if qY is
  None else qY)
 nz=kN(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oT)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oT;explicit=0;hM=[]
 for _s,_lits,ell,d in hO:
  if not ell:
   hM.append(None)
   continue
  if oT and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hM.append(sym)
  if oT:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oT]
 dist_lengths=b4(dist_freq,dist_alphabet,64 if qY
  is None else qY)
 lz=kN(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jC*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;k7=[]
 for idx,(start,lits,ell,d)in enumerate(hO,1):
  pair=(len(lits),ell);sf=cmd_lengths[pair];k7.append(nz[pair])
  qL=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qL.append(ln);k7.append(og[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qi=0
  if ell:
   sym_d=hM[idx-1];qi=dist_lengths[sym_d]
   k7.append(lz[sym_d]);lt=start+len(lits)
   for j in range(ell):
    allocated[lt-1+j]+=(sf+qi)/ell
    covered_counts[seq[lt-1+j]]+=1
  charge=sf+sum(qL)+qi;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sf,
   qi,tuple(qL),sum(qL),charge,payload))
  hR=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hR+=seq[cs-1:cs-1+ell]
  for x in set(hR):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 k7.append(nz[("eob",)]);bits="".join(k7)
 ti={c:x for x,c in nz.items()}
 tj=[{c:x for x,c in codes.items()}for codes in og]
 rv={c:x for x,c in lz.items()}
 sS=max((len(c)for c in ti),default=0)
 sU=[max((len(c)for c in rev),default=0)for rev in tj]
 qZ=max((len(c)for c in rv),default=0)
 def rp(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qg=[];cX=True
 while True:
  sym,pos2=rp(ti,pos,sS)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hP=="single":
    ctx=0
   elif cX:
    base=0;ctx=(2*base+(len(decoded)%2)if hP=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hP=="primary":
     ctx=base
    elif hP=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cX=False;lit,pos2=rp(tj[ctx],pos,sU[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rp(rv,pos,qZ)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qg):
     ok=False
     break
    d=qg[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oT:
    qg=[d]+[x for x in qg if x!=d];qg=qg[:oT]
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
def kP(tH,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tx=sum(tH.get(x,0)for x in alphabet)
 if rest<=0 or tx<=0:
  return q
 raw={x:rest*tH.get(x,0)/tx for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tH.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pt(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,ku=False,oT=3,fse_l=4096,ic="fse",
 jC=4,header_mode="primary",qY=15,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rD=[];s6=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s6.append((start,arg))
  else:
   o2=s6[0][0]if s6 else start
   rD.append((o2,list(s6),ell,arg));s6=[]
 if s6:
  rD.append((s6[0][0],list(s6),0,0))
 gy=[];j0=[]
 for _s,lits,_ell,_d in rD:
  for pos1,sym in lits:
   gy.append(pos1);j0.append(sym)
 lit_n=len(j0);lit_freq=Counter(j0);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kP(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,64 if qY is
   None else qY)
  for pos1,sym in zip(gy,j0):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jQ=list(j0);fse_ok=True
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
   x=j0[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gy[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jQ=[]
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
   jQ.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jQ==j0 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rD})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rD);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rD if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rD if ell);ring=[]
 ring_hits=[0]*oT;explicit=0;repeat_n=0;mO=[]
 for _s,_lits,ell,d in rD:
  if not ell:
   mO.append(None)
   continue
  if oT and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mO.append(sym)
  if oT:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oT]
 mF={s for s in mO if s}
 of_alphabet=([("R",k+1)for k in range(oT)if("R",k+1)in mF
  ]+sorted((s for s in mF if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mO if s)
 limit=64 if qY is None else qY
 ll_lengths=b4(ll_freq,ll_alphabet,limit)
 ml_lengths=b4(ml_freq,ml_alphabet,limit)
 of_lengths=b4(of_freq,of_alphabet,limit)
 qN=kN(ll_lengths,ll_alphabet)
 q1=kN(ml_lengths,ml_alphabet)
 ra=kN(of_lengths,of_alphabet)
 c5=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jC*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*c5)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rB=0;lw=0;k7=[];jI=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rD,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mO[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jI
  if ell:
   lt=start+ll
   for j in range(ell):
    allocated[lt-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lt-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lw+=charge
  rB+=ll_len+ml_len+of_len;k7.append(qN[ll])
  if ell:
   k7.append(q1[ell]);k7.append(ra[of_sym])
  lq=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lq,lit_nb,ll_len,ml_len,
   of_len,charge,lw))
  hR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hR+=seq[cs-1:cs-1+ell]
  for x in set(hR):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rB+=eob_len;k7.append(qN[("eob",)])
 bits="".join(k7);payload=lit_bits+rB
 rev_ll={c:x for x,c in qN.items()};rev_ml={c:x for x,c in q1.items()}
 rev_of={c:x for x,c in ra.items()}
 def rp(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oi=list(jQ);pos=0;ok=fse_ok;qg=[]
 while ok:
  sym,pos2=rp(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oi):
   ok=False
   break
  decoded.extend(oi[:ll]);oi=oi[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rp(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rp(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qg):
    ok=False
    break
   d=qg[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oT:
   qg=[d]+[x for x in qg if x!=d];qg=qg[:oT]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oi and pos==rB==len(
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
def qQ(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,ku=False,ip=16,ic="fixed",mV=
 8,header_mode="primary",ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rD=[];s6=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s6.append((start,arg))
  else:
   o2=s6[0][0]if s6 else start
   rD.append((o2,list(s6),ell,arg));s6=[]
 if s6:
  rD.append((s6[0][0],list(s6),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rD for _p,sym in lits)
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nV(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lw=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rD,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nV(ll);ml_ext=8*nV(ell-4)if ell else 0
  rb=ip if ell else 0
  charge=(mV+ll_ext+ml_ext+rb+lit_bits);lw+=charge
  split["token"]+=mV;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rb;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lt=start+ll;per=(mV+ll_ext+ml_ext+rb)/ell
   for j in range(ell):
    allocated[lt-1+j]+=per;covered_counts[seq[lt-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mV,lit_bits,ll_ext,ml_ext,
   rb,charge,lw))
  hR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hR+=seq[cs-1:cs-1+ell]
  for x in set(hR):
   covering_counts[x]+=1
 payload=lw;decoded=[]
 oi=[sym for _s,lits,_e,_d in rD for _p,sym in lits];ok=True
 for _start,lits,ell,d in rD:
  ll=len(lits)
  if ll>len(oi):
   ok=False
   break
  decoded.extend(oi[:ll]);oi=oi[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oi)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kr(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,ku=False,nC="cheapest",ic="fixed",
 gE="primary",rK="primary",ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nO=[];s6=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s6.append((start,arg))
  else:
   if s6:
    nO.append((s6[0][0],list(s6),0,0));s6=[]
   nO.append((start,[],ell,arg))
 if s6:
  nO.append((s6[0][0],list(s6),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nO for _p,sym in lits)
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def o5(ll):
  if rK=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jx(ell,d):
  if nC=="copy2":
   return 24,"copy_2"
  if nC=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gE!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lw=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nO,1):
  if lits:
   ll=len(lits);tag=8*o5(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lw+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lw))
   hR=[sym for _p,sym in lits]
  else:
   charge,label=jx(ell,d);lw+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lw))
   hR=seq[start-1:start-1+ell]
  for x in set(hR):
   covering_counts[x]+=1
 payload=lw;decoded=[]
 oi=[sym for _s,lits,_e,_d in nO for _p,sym in lits];ok=True
 for _start,lits,ell,d in nO:
  ll=len(lits)
  if ll>len(oi):
   ok=False
   break
  decoded.extend(oi[:ll]);oi=oi[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oi)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qV(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,ku=False,nC="cheapest",ic="fixed",
 header_mode="primary",rK="primary",ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nO=[];s6=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s6.append((start,arg))
  else:
   if s6:
    nO.append((s6[0][0],list(s6),0,0));s6=[]
   nO.append((start,[],ell,arg))
 if s6:
  nO.append((s6[0][0],list(s6),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nO for _p,sym in lits)
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def o5(ll):
  if rK=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jx(ell,d):
  if nC=="medium":
   return 24,"medium_copy"
  if nC=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lY=0
 if header_mode!="excluded":
  lY=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lw=0
 split={"header":lY//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lY//2}
 for idx,(start,lits,ell,d)in enumerate(nO,1):
  if lits:
   ll=len(lits);tag=8*o5(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lw+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lw))
   hR=[sym for _p,sym in lits]
  else:
   charge,label=jx(ell,d);lw+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lw))
   hR=seq[start-1:start-1+ell]
  for x in set(hR):
   covering_counts[x]+=1
 payload=lw;decoded=[]
 oi=[sym for _s,lits,_e,_d in nO for _p,sym in lits];ok=True
 for _start,lits,ell,d in nO:
  ll=len(lits)
  if ll>len(oi):
   ok=False
   break
  decoded.extend(oi[:ll]);oi=oi[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lY+payload;ok=bool(ok and decoded==seq and not oi)
 return{"total":total,"header":lY,"preamble":lY,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oq(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,ku=False,rq=4,ic="fixed",header_mode=
 "primary",ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lX=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lw=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];oS= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hR=[arg]
  else:
   d=arg;qI=nu(ell)
   if rq>0 and d in ring:
    oS=ring.index(d);charge=4+qI;split["rep_match"]+=charge
   else:
    oS= -1;charge=20+qI;split["explicit_match"]+=charge
   if rq>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rq:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hR=seq[start-1:start-1+ell]
  lw+=charge
  elements.append((idx,kind,start,ell,d,oS,charge,lw))
  for x in set(hR):
   covering_counts[x]+=1
 payload=lw;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lX+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lX,"preamble":lX,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qT(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,ku=False,tk=32,ic="fixed",header_mode=
 "primary",o8=8,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tk):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lw=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iv=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iv;split["control"]+=8;split["literal_payload"]+=iv
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hR=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lw+charge))
  else:
   _k,start,d,ell=item
   if ell<=o8:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hR=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lw+charge))
  lw+=charge
  for x in set(hR):
   covering_counts[x]+=1
 payload=lw;decoded=[];ok=True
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
def op(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,ku=False,block=8,ic="fixed",header_mode=
 "primary",match_charge=16,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sH=len(raw)
 blocks=(sH+block-1)//block if sH else 0;full_blocks=sH//block
 partial_items=sH%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lw=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jp=block if idx<=full_blocks*block else partial_items
  mt=8.0/jp if jp else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mt
   allocated[start]+=charge;hR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mt;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hR=seq[start:start+ell]
  lw+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lw if lw!=int(lw)else int(
   lw)))
  for x in set(hR):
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
def ot(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,ku=False,block=8,ic="fixed",header_mode=
 "primary",match_charge=16,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ie:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kW(seq,i,window,max_len,overlap,ku)
  hX=ell<min_match
  if lazy and not hX and i+1<n:
   qm,_dn=kW(seq,i+1,window,max_len,overlap,ku)
   if qm>=ell+1:
    hX=True
  if hX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sH=len(raw)
 blocks=(sH+block-1)//block if sH else 0;full_blocks=sH//block
 partial_items=sH%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lw=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jp=block if idx<=full_blocks*block else partial_items
  mt=8.0/jp if jp else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mt
   allocated[start]+=charge;hR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mt;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hR=seq[start:start+ell]
  lw+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lw if lw!=int(lw)else int(
   lw)))
  for x in set(hR):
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
def g9(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mj(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,ku=False,block=8,ic="fixed",header_mode=
 "primary",match_charge=16,ie=False,c6=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 width_v=max(1,nu(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if ie:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=c6 if c6 else g9(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kW(chunk,i,eff_w,cap,overlap,ku);hX=ell<min_match
   if lazy and not hX and i+1<len(chunk):
    lb2=c6 if c6 else g9(i+1)
    qm,_dn=kW(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,ku)
    if qm>=ell+1:
     hX=True
   if hX:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ic=="huffman":
  lit_lengths=b4(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eK=[0]*len(chunks)
 for item in raw:
  eK[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eK)
 full_blocks=sum(c//block for c in eK)
 partial_blocks=sum(1 for c in eK if c%block)
 partial_items=eK[-1]%block if eK else 0;p9=Counter()
 jq=[];l7=[]
 for item in raw:
  ci=item[0];iw=p9[ci];p9[ci]+=1;bi=iw//block
  l7.append((ci,bi))
 jo=Counter(l7);block_starts=[];kh=set()
 for item,key in zip(raw,l7):
  if key not in kh:
   kh.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lw=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fF=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mt=8.0/jo[l7[idx-1]]
  h6=(16.0/eK[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mt+h6;allocated[start]+=charge
   hR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mt+h6
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hR=seq[start:start+ell]
  fF[ci]+=base;lw+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lw if lw!=int(lw)else
   int(lw)))
  for x in set(hR):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  r9=(eK[ci]+block-1)//block
  fF[ci]+=8*r9+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eK[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fF[ci])for ci in range(len(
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
def nh(of,ring,kd):
 if kd and of in ring:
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
 if kd:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qX(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,ku=False,kd=True,ic=
 "huffman",header_mode="primary",lJ=0,ie=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 qC={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nu(v))if v>1 else 1
 k9=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(k9):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if ie:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qC[block[i]],None
     ))
    i+=1
    continue
   ell,d=kW(block,i,window,max_len,overlap,ku)
   hX=ell<min_match
   if lazy and not hX and i+1<len(block):
    qm,_dn=kW(block,i+1,window,max_len,overlap,ku)
    if qm>=ell+1:
     hX=True
   if hX:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qC[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nh(d,ring,kd);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 eJ=[0]*len(k9)
 for item in raw:
  eJ[item[0]]+=1
 ij=[];fB=[];block_headers=[]
 for bi in range(len(k9)):
  items=[r for r in raw if r[0]==bi];ox=Counter(r[9]for r in items)
  qJ=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=h7(ox);ll,_,_=h7(qJ)
  ij.append(ml);fB.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   ox)+4*len(qJ))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lw=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fE=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and ic=="fixed":
   ow=width_v
  else:
   ow=ij[bi][sym]
  jY=fB[bi][ls]if ls is not None else 0
  lI=extra+(lJ if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=ow;split["length_tree"]+=jY
  split["extra_offset"]+=lI;jk=ow+jY+lI
  element_bases.append(jk)
  h6=(block_headers[bi]/eJ[bi]if eJ[
   bi]else 0.0)
  charge=jk+h6
  if kind=="literal":
   allocated[start]+=charge;hR=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hR=seq[start:start+ell]
  fE[bi]+=jk;lw+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lw if lw!=int(
   lw)else int(lw)))
  for x in set(hR):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(k9):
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
     if kd:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kd:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),eJ[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fE[bi])for bi in range(len(
  k9)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(k9),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in ij),"length_distinct":sum(
  len(x)for x in fB),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cn(tl):
 bits=bin(tl+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def la(seq,block_size=4096,ty=True,tz=True,tA=True
 ,fH=False,group_size=50,header_mode="primary",jL=
 False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq))
 k9=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sW=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];h5=0;lw=0.0;decoded=[];ok=True
 for bi,block in enumerate(k9):
  base=bi*block_size;fr=hh(set(block));sent=kl(block)
  if fH:
   alphabet=[sent]+fr
  else:
   alphabet=fr+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if ty:
   ext=block+[sent];order=cy([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jy=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jy=[base+j for j in range(len(block))]
  if tz:
   mtf=mA(last,alphabet)
  else:
   mtf=[]
  sW.extend(mtf)
  eu=([ln for val,ln in tm(mtf)if val==0]if tz
   else[])
  zero_runs.extend(eu);coded=[]
  if tz:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tA:
     tl=1
     while j+tl<len(mtf)and mtf[j+tl]==0:
      tl+=1
     cover=tuple(range(j,j+tl))
     for sym in cn(tl):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tl
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jv=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jv=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jL:
   width=max(1,nu(jv))if jv>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jv)}
   mT=0
  else:
   lengths=b4(freq,list(range(jv)),20);mT=5
   rl=lengths[0]
   for sym in range(jv):
    mT+=1+2*abs(lengths[sym]-rl);rl=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jv))
  groups= -(-len(coded)//group_size);h5+=groups;gJ=3+15+groups
  jT=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lr=sum(lengths[sym]for sym,_k,_c in coded)
  rc=(jT+gJ+mT);block_headers.append(jT)
  block_overheads.append(rc);split["block_header"]+=jT
  split["selector"]+=gJ;split["table_header"]+=mT
  split["coded"]+=lr
  per_block.append((bi,len(block),a_size,primary_index,len(
   eu),len(coded),groups,rc+lr))
  spread=(rc+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rc/len(coded);lw+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lw if lw!=int(lw)else
    int(lw)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oV=set()
   for j in cover:
    pos=jy[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oV.add(seq[pos])
   for x in oV:
    covering_counts[x]+=1
  if tz:
   for j,v in enumerate(mtf):
    if v==0 and jy[j]is not None:
     covered_counts[seq[jy[j]]]+=1
  tu=[sym for sym,_k,_c in coded]
  if jL:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tu)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kN(lengths,list(range(jv)))
   bitstr="".join(codes[sym]for sym in tu)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tu or consumed!=lr:
   ok=False
  if tz:
   sX=[];s6=[]
   for sym in got:
    if sym==eob:
     break
    if tA and sym in(0,1):
     s6.append(sym)
     continue
    if s6:
     tl=sum((d+1)*(1<<k)for k,d in enumerate(s6))
     sX.extend([0]*tl);s6=[]
    sX.append(0 if sym==0 else sym-1)
   if s6:
    tl=sum((d+1)*(1<<k)for k,d in enumerate(s6))
    sX.extend([0]*tl)
   lst=list(alphabet);qG=[]
   for idx in sX:
    x=lst[idx];qG.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qG=[alphabet[sym]for sym in got if sym!=eob]
  if ty:
   starts={}
   for pos,x in enumerate(sorted(qG,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qG:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nB=[];idx=primary_index
   for _ in range(len(qG)):
    nB.append(qG[idx]);idx=lf[idx]
   tf=nB[::-1];nr=tf[:-1]
   if tf!=ext:
    ok=False
  else:
   nr=qG
  if nr!=block:
   ok=False
  decoded.extend(nr)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(k9),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sW,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":h5,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def es(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tI(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ku=False,rq=4,dH=
 False,dk=True,li="choice",container_mode=
 "primary",gz=2):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 wlit=max(1,nu(v))if v else 0
 lk=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lw=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lk):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kW(chunk,i,window,max_len,overlap,ku)
   hX=ell<min_match
   if lazy and not hX and i+1<m:
    qm,_dn=kW(chunk,i+1,window,max_len,overlap,ku)
    if qm>=ell+1:
     hX=True
   if hX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mV=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gz+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qI=nu(ell)
    if rq>0 and arg in ring:
     slot=ring.index(arg);charge=4+qI;tkind="rep_match"
    else:
     slot= -1;charge=20+qI;tkind="explicit_match"
    if rq>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rq:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mV+=charge
  props=8 if(dk or ci==0)else 0;j2=40+props
  ii=mV+32;gR=24;fO=m*wlit
  if li=="uncompressed":
   choice="uncompressed"
  elif li=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if j2+ii<=gR+
    fO else"uncompressed")
  if dH or ci==0:
   reset="dict+state+props"
  elif dk:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jT=j2;iv=ii
  else:
   jT=gR;iv=fO;reset="uncompressed"
  chunk_headers+=jT;chunk_payloads+=iv
  to=(gR+fO-jT-iv)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jT,iv,to))
  counts[choice+"_chunk"]+=1;spread=jT/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lB=32/m
   for t in range(m):
    allocated[base+t]+=lB
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lw+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lw))
    element_bases.append(charge);hR=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hR):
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
   lw+=iv
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iv,lw))
   element_bases.append(iv)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 le=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+le)//8
  )
 varints=(es(1),es(unpadded),es(n)
  )
 n9=8+sum(varints);l5=n9+(-n9)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":le,"index":l5,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lk),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eU=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
d0=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dZ=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dn=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dv(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eU)-1):
  if eU[idx]<=ml<eU[idx+1]:
   return(257+idx,eU[idx],d0[idx])
 return 285,258,0
def cJ(of):
 of=min(max(of,1),32768)
 for idx in range(len(dZ)-1):
  if dZ[idx]<=of<dZ[idx+1]:
   return(idx,dZ[idx],dn[idx])
 return(29,dZ[29],dn[29])
def nf(lengths):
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
def n2(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ku=False,k8="dynamic",container_mode="primary",
 j4=None,c7=0):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 wlit=max(1,nu(v))if v else 0
 if j4:
  chunks=[seq[i:i+j4]for i in range(0,n,j4)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lw=0;decoded=[];ok=True;qt=tuple(0 for _ in range(286))
 lO=tuple(0 for _ in range(30));qr=tuple(0 for _ in range(19))
 nX=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j4 if j4 else 0);m=len(chunk)
  fu=hh(set(chunk))
  sym_of={x:i for i,x in enumerate(fu)};raw=[]
  if k8=="stored":
   raw=[]
  elif k8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kW(chunk,i,window,max_len,overlap,ku);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qm,_dn=kW(chunk,i+1,window,max_len,overlap,ku
      )
     if qm>=ell+1:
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
    ll_freq[dv(ell)[0]]+=1;dist_freq[cJ(arg)[0]]+=1
  if k8!="stored":
   ll_freq[256]+=1
  if k8 in("dynamic","static"):
   ig=b4(ll_freq,list(range(286)),15)
   fw=b4(dist_freq,list(range(30)),15)
  elif k8=="fixed":
   ig={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fw={x:5 for x in range(30)}
  else:
   ig={x:0 for x in range(286)};fw={x:0 for x in range(30)}
  sM=[ig[x]for x in range(286)]
  nI=[fw[x]for x in range(30)]
  if k8 in("dynamic","static"):
   rle=nf(sM+nI);se=Counter(sym for sym,_t,_e in rle)
   hL=b4(se,list(range(19)),7)
   table=sum(hL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k8=="fixed":
   rle=[];hL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qt=tuple(sM);lO=tuple(nI)
   qr=tuple(hL[x]for x in range(19));nX=list(rle)
  mV=0;mz=0;ik=0
  if k8=="stored":
   mV=m*wlit;lw+=mV
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mV,
    lw))
   element_bases.append(mV)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ig[sym_of[arg]];mz+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dv(ell);dsym,_db,dextra=cJ(arg)
     charge=(ig[lsym]+lextra+fw[dsym]+dextra);ik+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hR=chunk[start:start+ell]
     for x in set(hR):
      covering_counts[x]+=1
     for x in hR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mV+=charge;lw+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lw))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qo=(0 if k8=="stored"else ig[256])
  if k8!="stored":
   lw+=qo
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qo,
    lw))
   element_bases.append(qo);counts["eob"]+=1
  if k8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mV+qo))%8
  gzip_header=80+c7;trailer=64;gN=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gN=0
  il=(gzip_header+block_header+gN+mV+
   qo+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gN;split["tokens"]+=mV;split["eob"]+=qo
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mz+ik,mz,ik
   ,gzip_header,block_header,gN,mV,qo,padding,
   trailer,il))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qt
  ,"dist_lengths":lO,"cl_lengths":qr,"rle":nX,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pq(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ku=False,k8="dynamic",container_mode="primary",
 j4=None,c7=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 wlit=max(1,nu(v))if v else 0
 if j4:
  chunks=[seq[i:i+j4]for i in range(0,n,j4)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lw=0;decoded=[];ok=True;qt=tuple(0 for _ in range(286))
 lO=tuple(0 for _ in range(30));qr=tuple(0 for _ in range(19))
 nX=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j4 if j4 else 0);m=len(chunk)
  fu=hh(set(chunk))
  sym_of={x:i for i,x in enumerate(fu)};raw=[]
  if k8=="stored":
   raw=[]
  elif k8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kW(chunk,i,window,max_len,overlap,ku);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qm,_dn=kW(chunk,i+1,window,max_len,overlap,ku
      )
     if qm>=ell+1:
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
    ll_freq[dv(ell)[0]]+=1;dist_freq[cJ(arg)[0]]+=1
  if k8!="stored":
   ll_freq[256]+=1
  if k8 in("dynamic","static"):
   ig=b4(ll_freq,list(range(286)),15)
   fw=b4(dist_freq,list(range(30)),15)
  elif k8=="fixed":
   ig={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fw={x:5 for x in range(30)}
  else:
   ig={x:0 for x in range(286)};fw={x:0 for x in range(30)}
  sM=[ig[x]for x in range(286)]
  nI=[fw[x]for x in range(30)]
  if k8 in("dynamic","static"):
   rle=nf(sM+nI);se=Counter(sym for sym,_t,_e in rle)
   hL=b4(se,list(range(19)),7)
   table=sum(hL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k8=="fixed":
   rle=[];hL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qt=tuple(sM);lO=tuple(nI)
   qr=tuple(hL[x]for x in range(19));nX=list(rle)
  mV=0;mz=0;ik=0
  if k8=="stored":
   mV=m*wlit;lw+=mV
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mV,
    lw))
   element_bases.append(mV)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ig[sym_of[arg]];mz+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dv(ell);dsym,_db,dextra=cJ(arg)
     charge=(ig[lsym]+lextra+fw[dsym]+dextra);ik+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hR=chunk[start:start+ell]
     for x in set(hR):
      covering_counts[x]+=1
     for x in hR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mV+=charge;lw+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lw))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qo=(0 if k8=="stored"else ig[256])
  if k8!="stored":
   lw+=qo
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qo,
    lw))
   element_bases.append(qo);counts["eob"]+=1
  if k8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mV+qo))%8
  zlib_header=16+c7;trailer=32;gN=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gN=0
  il=(zlib_header+block_header+gN+mV+
   qo+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gN;split["tokens"]+=mV;split["eob"]+=qo
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mz+ik,mz,ik
   ,zlib_header,block_header,gN,mV,qo,padding,
   trailer,il))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qt
  ,"dist_lengths":lO,"cl_lengths":qr,"rle":nX,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rX(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ku=False,k8="dynamic",container_mode="primary",
 j4=None,c7=0):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 wlit=max(1,nu(v))if v else 0
 if j4:
  chunks=[seq[i:i+j4]for i in range(0,n,j4)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lw=0;decoded=[];ok=True;qt=tuple(0 for _ in range(286))
 lO=tuple(0 for _ in range(30));qr=tuple(0 for _ in range(19))
 nX=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j4 if j4 else 0);m=len(chunk)
  fu=hh(set(chunk))
  sym_of={x:i for i,x in enumerate(fu)};raw=[]
  if k8=="stored":
   raw=[]
  elif k8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kW(chunk,i,window,max_len,overlap,ku);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qm,_dn=kW(chunk,i+1,window,max_len,overlap,ku
      )
     if qm>=ell+1:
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
    ll_freq[dv(ell)[0]]+=1;dist_freq[cJ(arg)[0]]+=1
  if k8!="stored":
   ll_freq[256]+=1
  if k8 in("dynamic","static"):
   ig=b4(ll_freq,list(range(286)),15)
   fw=b4(dist_freq,list(range(30)),15)
  elif k8=="fixed":
   ig={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fw={x:5 for x in range(30)}
  else:
   ig={x:0 for x in range(286)};fw={x:0 for x in range(30)}
  sM=[ig[x]for x in range(286)]
  nI=[fw[x]for x in range(30)]
  if k8 in("dynamic","static"):
   rle=nf(sM+nI);se=Counter(sym for sym,_t,_e in rle)
   hL=b4(se,list(range(19)),7)
   table=sum(hL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k8=="fixed":
   rle=[];hL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qt=tuple(sM);lO=tuple(nI)
   qr=tuple(hL[x]for x in range(19));nX=list(rle)
  mV=0;mz=0;ik=0
  if k8=="stored":
   mV=m*wlit;lw+=mV
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mV,
    lw))
   element_bases.append(mV)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ig[sym_of[arg]];mz+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dv(ell);dsym,_db,dextra=cJ(arg)
     charge=(ig[lsym]+lextra+fw[dsym]+dextra);ik+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hR=chunk[start:start+ell]
     for x in set(hR):
      covering_counts[x]+=1
     for x in hR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mV+=charge;lw+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lw))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qo=(0 if k8=="stored"else ig[256])
  if k8!="stored":
   lw+=qo
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qo,
    lw))
   element_bases.append(qo);counts["eob"]+=1
  if k8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mV+qo))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=c7 if mi==0 else 0;gN=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gN=0
  il=(local_header+central_directory+eocd+extra+block_header+
   gN+mV+qo+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gN;split["tokens"]+=mV;split["eob"]+=qo
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mz+ik,mz,ik
   ,local_header,block_header,gN,mV,qo,padding,
   central_directory,eocd,extra,il))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qt
  ,"dist_lengths":lO,"cl_lengths":qr,"rle":nX,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if k8=="stored"else 8)}
iT=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def i5(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iT,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def f9(header):
 return sum(header)
def rL(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lF=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if lF:
  chunks=[seq[i:i+lF]for i in range(0,n,lF)]or[[]]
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
 gl=0;jF=0
 if fmt in("pax","longname"):
  gl=1;jF=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 ex=0;ge=0;ft=0;jT=0;ey=0
 lw=0;decoded=[];ok=True;h0=None;lP=0;rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rI=m*wlit;data_bytes=dict_bytes+(rI+7)//8;data_bits=rI
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hI=((data_bytes+511)//512)*512 if data_bytes else 0
  ns=hI-data_bytes
  hdr=i5(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   h0=hdr;lP=data_bytes
  jT+=4096;ey+=8*hI;ex+=data_bits
  ge+=byte_pad;ft+=ns;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hI//512
  oJ.append((ei,m,fmt,data_mode,m,4096,8*hI,8*ns+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lw+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 qn=8*512*end_blocks
 subtotal_bytes=512*gl+(512 if gl else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oJ)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 ka=8*record_bytes;lI=8*jF;nT=len(chunks)
 split={"header_name":800*nT,"header_rest":3296*nT,
  "extra_entry":lI,"data_bits":ex,"dictionary":8*
  dict_bytes*nT if data_mode=="dictionary"else 0,"byte_padding":
  ge,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oJ)),"end_blocks":qn,"record_padding":
  ka}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=ex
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
 checksum=f9(h0)if h0 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nT,
  "chunk_size":lF or 0,"window":blocking,"per_chunk":tuple(
  oJ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":ey,"packed_bytes":
  ey//8,"metadata":{"bytes":total_bytes,"pack":nT,
  "unpack":end_blocks,"files":nT+gl,"name_bytes":len(
  name)},"lit_bits":ex,"rep_bits":ge,"exp_bits":
  split["block_padding"],"uncomp_bits":ka,"files":nT+
  gl,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lP,
  "data_blocks_bytes":((lP+511)//512)*512 if lP else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gY=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def g2(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nd(fmt,lZ,q3):
 total=lZ+q3+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fc(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nE(seq,fmt="newc",trailer=True,archive_block=512,oC=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lF=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if lF:
  chunks=[seq[i:i+lF]for i in range(0,n,lF)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  name=b"x"
 elif oC=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 ex=0;ge=0;lw=0;decoded=[];ok=True;rj=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lQ=();lP=0;jJ=0;fy=0;subtotal_bytes=0
 def jF(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nk(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jF(kind)
  hdr,_vals=g2(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nd(fmt,len(hdr),len(ename));dpad=fc(fmt,len(edata))
  tw=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tw
  subtotal_bytes+=tw;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nk(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  hdr,vals=g2(name,data_bytes,fmt=fmt,check=check)
  npad=nd(fmt,len(hdr),len(name));dpad=fc(fmt,data_bytes)
  if ei==0:
   lQ=vals;lP=data_bytes;jJ=check;fy=dpad
  sQ=6 if fmt!="binary"else 2;split["header_magic"]+=8*sQ
  split["header_fields"]+=8*(len(hdr)-sQ);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jB=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jB
  ex+=data_bits;ge+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oJ.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 if extra_entry=="hardlink":
  nk("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=g2(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nd(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  i8=(-subtotal_bytes)%archive_block
 else:
  i8=0
 split["archive_padding"]=8*i8;total=sum(split.values())
 iv=ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nT=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nT,"chunk_size":lF or 0,"window":archive_block,
  "per_chunk":tuple(oJ),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lP+fy),
  "packed_bytes":lP+fy,"metadata":{"bytes":
  total_bytes,"pack":nT,"unpack":1 if trailer else 0,"files":
  nT+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":ex,"rep_bits":ge,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nT+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jJ,"check_hex":"%08x"%jJ,
  "data_bytes":lP,"data_padded_bytes":lP+fy,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":i8,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lQ,
  "header_hex":tuple("%08x"%x for x in lQ),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oJ[0][5]//8 if oJ else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kB=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
na=b"!<arch>\n"
eQ=b"!<thin>\n"
def kL(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def g0(data_bytes):
 return data_bytes%2
def r7(seq,fmt="primary",oC="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lF=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if lF:
  chunks=[seq[i:i+lF]for i in range(0,n,lF)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x/"
 elif oC=="no_slash":
  member_name="identifiers"
 elif oC=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 ex=0;ge=0;lw=0;decoded=[];ok=True;rj=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lQ=();gp=();lP=0;fy=0;lK=()
 gm=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nl(kt):
  nonlocal lK,gm
  hdr,vals,renders=kL("//",len(kt),mtime=mtime,uid=uid,
   gid=gid)
  dpad=g0(len(kt));tw=60+len(kt)+dpad
  split["extra_member"]+=8*tw;counts["extra_member"]+=1;lK=vals
  gm=renders
 if fmt=="gnu"or oC=="long":
  nl((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kL("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lK=vals
  gm=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
   name_field="#1/11";mQ=data_bytes+11;split["extra_member"]+=88
   dpad=g0(mQ)
  elif fmt=="gnu"or oC=="long":
   name_field="/0";mQ=data_bytes;dpad=g0(data_bytes)
  else:
   name_field=member_name;mQ=data_bytes;dpad=g0(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kL(name_field,mQ,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lQ=vals;gp=renders;lP=data_bytes;fy=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;ex+=data_bits
  ge+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oJ.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 total=sum(split.values());iv=0 if fmt=="thin"else ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nT=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nT,"chunk_size":lF or 0,"window":68,"per_chunk":tuple(
  oJ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lP)+
  fy),"packed_bytes":(0 if fmt=="thin"else lP)+
  fy,"metadata":{"bytes":total_bytes,"pack":nT,
  "unpack":extra_n,"files":nT+extra_n,"name_bytes":len(member_name
  )},"lit_bits":ex,"rep_bits":ge,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nT+
  extra_n,"extra_n":extra_n,"archive_blocks":nT+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lP,"check_hex":str(
  lP).ljust(10),"data_bytes":lP,"data_padded_bytes":
  lP+fy,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fy,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lQ,
  "header_hex":gp,"trailer_vals":lK,"trailer_hex":
  gm,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eY=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
d4=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nj(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hg(value):
 return len(nj(value))
def k0(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kZ(fields):
 size=len(fields);body=nj(size)+fields;crc=k0(body)
 return crc.to_bytes(4,"little")+body,crc,size
def em(solid=False):
 fields=(nj(1)+nj(0)+nj(1 if solid else 0))
 return kZ(fields)
def fi():
 fields=(nj(5)+nj(0)+nj(0))
 return kZ(fields)
def el(name,data_bytes,rQ=None):
 if rQ is None:
  rQ=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rQ,32,0,2,len(name_b))
 fields=b"".join(nj(x)for x in vals)+name_b;block,crc,size=kZ(fields)
 renders=tuple(tuple(nj(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hg(size)),("type",1),(
  "header_flags",1),("data_size",hg(data_bytes)),("file_flags",
  1),("unpacked_size",hg(rQ)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hg(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rn(seq,rar4=False,solid=False,extra_block=None,oC=
 "primary",container_mode="primary",data_mode="wlit",lF=None,
 gM=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if lF or gM:
  size=lF or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long":
  member_name="a"*101
 elif oC=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 ex=0;ge=0;lw=0;decoded=[];ok=True;rj=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jH={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jH[extra_block];counts["extra_member"]+=1
 first={};tF=len(chunks)if gM else 1;oZ=7 if rar4 else 8
 mq=13 if rar4 else 8;split["signature"]+=8*oZ*tF
 split["main_header"]+=8*mq*tF;split["end_header"]+=64*tF
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  directory=oC=="directory";stored=0 if directory else data_bytes
  rQ=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=el(member_name,stored,
   rQ)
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
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 total=sum(split.values())
 iv=0 if oC=="directory"else ex
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nL=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nL)
  for k in nL:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nT=len(chunks);total_bytes=total//8
 main_block,main_crc,ms=em(solid)
 nR,su,nS=fi()
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nT,"chunk_size":(lF or 4096)if(lF or
  gM)else 0,"window":51,"per_chunk":tuple(oJ),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nT,"unpack":extra_n,
  "files":nT+extra_n,"name_bytes":len(member_name)},"lit_bits":
  ex,"rep_bits":ge,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nT+extra_n,"extra_n"
  :extra_n,"archive_blocks":nT+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nj(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nT+extra_n+(2*(tF-1)if gM else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,ms,su,nS),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nS,su),
  "trailer_hex":tuple(tuple(nj(x))for x in(5,0,0)),"magic":
  d4 if rar4 else eY,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eR=tuple(b"MSCF")
def pK(value):
 return int(value).to_bytes(2,"little")
def pL(value):
 return int(value).to_bytes(4,"little")
def p4(seq,gQ=0,reserved_area=False,oL=False,
 set_id=0,n8=0,oC="primary",container_mode="primary",
 data_mode="wlit",lF=None,jM=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF or jM
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long":
  member_name="a"*101
 elif oC=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=oC=="directory";files=len(chunks)
 folders=files if jM else 1
 jF=12 if reserved_area else 24 if oL else 0
 extra_n=1 if reserved_area else 2 if oL else 0
 flags=0x0004 if reserved_area else 0x0003 if oL else 0
 coff_files=36+jF+8*folders;hK=16+len(member_name)+1
 data_start=coff_files+hK*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oJ=[];lj=[];ex=0
 ge=0;lw=0;decoded=[];ok=True;rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"cab",data_mode,m,8*hK,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 total_blocks=sum(r["blocks"]for r in lj)
 iG=sum(r["stored"]for r in lj)
 total_bytes=data_start+iG+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jM:
  for row in lj:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cf=[r["blocks"]for r in lj]if jM else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oL else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else ex,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":ge}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iv=0 if directory else ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0]
 jK=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,n8,folder_starts[0],total_blocks,gQ,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pL(total_bytes)),tuple(pL(
  coff_files)),tuple(pL(folder_starts[0])),tuple(pK(
  total_blocks)),tuple(pK(gQ)),tuple(pL(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oJ)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pL(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iG,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jK,jK,first["blocks"]),
  "trailer_hex":(tuple(pL(0)),tuple(pK(jK)),tuple(
  pK(jK))),"magic":eR,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hK,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gQ
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cf),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
r0=(0x60,0xEA)
def pI(value):
 return int(value).to_bytes(2,"little")
def pJ(value):
 return int(value).to_bytes(4,"little")
def pH(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pX(seq,method=0,nY=None,extended=False,et=0
 ,file_comment=0,oC="primary",container_mode="primary",data_mode=
 "wlit",lF=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long":
  member_name="a"*101
 elif oC=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hv="identifiers.arj";directory=oC=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mr={"volume":0x04,"chapter":0x08}.get(nY,0)
 file_flags=0x01 if nY=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if et else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hv)+1+et+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oJ=[];lj=[];ex=0
 ge=0;lw=0;decoded=[];ok=True;rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj)
 total_bytes=main_block+files*file_block+iG+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hv),"main_name_nul":8
  ,"main_comment":8*et,"main_comment_nul":8,"main_crc":32,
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
  directory else ex,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":ge,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iv=0 if directory else ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+2
 mp=(pI(0xEA60)+pI(30)+bytes([30,11,1,2,mr,0,
  2,0])+pJ(0)+pJ(0)+pJ(total_bytes)+pJ(0)+
  pI(0)+pI(0)+bytes([0,0]))
 assert len(mp)==34
 main_crc=pH(mp+hv.encode()+b"\x00"+b"c"*
  et+b"\x00")
 lM=(pI(0xEA60)+pI(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pJ(0)+pJ(first["stored"])+
  pJ(first["stored"])+pJ(pH(first["payload"]))+pI
  (0)+pI(0x20)+pI(0))
 assert len(lM)==34
 file_crc=pH(lM+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mr,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pH(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mp),tuple(hv.encode()),(0,),tuple(
  pJ(main_crc)),tuple(lM),tuple(member_name.encode()),(0,),
  tuple(pJ(file_crc)),tuple(pI(0xEA60)+pI(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pJ(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iG,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mr,file_flags),"trailer_hex":(
  tuple(pI(0xEA60)),tuple(pI(0)),tuple(pJ(main_crc))),
  "magic":r0,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mr,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iS="-lh0-"
def pP(value):
 return int(value).to_bytes(2,"little")
def pQ(value):
 return int(value).to_bytes(4,"little")
def kV(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def f1(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qK(seq,method="-lh0-",level=1,gk=None,oC=
 "primary",container_mode="primary",data_mode="wlit",lF=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long":
  member_name="a"*101
 elif oC=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=oC=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=f1(gk)
 extra_n=1 if gk else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 c9=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 lj=[];ex=0;ge=0;lw=0;decoded=[];ok=True
 rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj)
 total_bytes=files*header_block+iG+1;sD=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sD*files,"os_id":8*sD*files,"extended_size":16*sD*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else ex,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":ge,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iv=0 if directory else ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 crc16=kV(first["payload"])
 body=(method.encode()+pQ(first["stored"])+pQ(first["stored"]
  )+pQ(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pP(crc16)+b"U"+pP(len(extended_data)))
 assert len(body)==c9;checksum=sum(body)%256
 mQ=(pP(c9)if level==2 else bytes([
  c9]))
 header_bytes=(mQ+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(c9,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mQ),(checksum,),tuple(method.encode()),tuple(
  pQ(first["stored"])),tuple(member_name.encode()),tuple(pP(
  crc16)),(0x55,)if level else(),tuple(pP(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pP(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iO=2
iN=0x1A
def pF(value):
 return int(value).to_bytes(2,"little")
def pG(value):
 return int(value).to_bytes(4,"little")
def kM(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pW(seq,method=2,oC="primary",container_mode="primary",
 data_mode="wlit",lF=None):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long13":
  member_name="a"*13
 elif oC=="truncated":
  member_name=("a"*101)[:13]
 elif oC=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lL=member_name[:13];s1=13-len(lL)
 directory=oC=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oJ=[];lj=[];ex=0
 ge=0;lw=0;decoded=[];ok=True;rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj)
 total_bytes=files*header_block+iG+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lL)*
  files,"nul_padding":8*s1*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else ex,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":ge,
  "end_marker":16}
 total=sum(split.values());iv=0 if directory else ex
 if container_mode=="data_only":
  total=iv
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 crc16=kM(first["payload"]);field=lL.encode()+bytes(s1)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pG(first["stored"])+
  pF(0x0021)+pF(0)+pF(crc16)+pG(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lL,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lL),s1,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pG(first["stored"
  ])),tuple(pF(0x0021)),tuple(pF(crc16)),tuple(pG(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,s1,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pF(crc16))),"magic":(
  0x1A,method),"namesize":len(lL),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lL),s1),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iU=0
pC=0xFDC4A7DC
def pT(value):
 return int(value).to_bytes(2,"little")
def pU(value):
 return int(value).to_bytes(4,"little")
def k3(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def k4(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rY(seq,method=0,oC="primary",container_mode="primary",
 data_mode="wlit",lF=None,et=0,gi=0,
 tE=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long13":
  member_name="a"*13
 elif oC=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lL=member_name[:13];s1=13-len(lL);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if et else 0)+(1 if gi else 0)+(1 if
  tE else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oJ=[];lj=[];ex=0
 ge=0;lw=0;decoded=[];ok=True;rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ex+=data_bits;ge+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oJ.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj)
 jF=et+files*(gi+tE)
 total_bytes=archive_block_bytes+et+files*header_block+jF\
  -et+iG
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lL)*files,
  "nul_padding":8*s1*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jF,"data_bits":0 if directory else ex,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":ge}
 total=sum(split.values());iv=0 if directory else ex
 hu=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lE=tuple(k for k in split if k not in hu and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hu)
  for k in hu:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lE)
  for k in lE:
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 crc16=k3(first["payload"]);field=lL.encode()+bytes(s1)
 assert len(field)==13;first_offset=archive_block_bytes+et;offsets=[]
 pos=first_offset
 for r in lj:
  offsets.append(pos);pos+=header_block+tE+gi+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=k3(first["payload"])
 crc32=k4(first["payload"])
 ca=archive_block_bytes if et else 0
 c4=(offsets[0]+header_block+tE if gi else
  0)
 next_offset=offsets[1]if files>1 else 0
 gd=(pU(pC)+pU(first_offset)+pU(0)+
  bytes([2,10])+pU(ca)+pT(et)+
  bytes(12)+bytes(2))
 assert len(gd)==34
 jB=(pU(pC)+pU(next_offset)+pU(offsets[0
  ])+pT(0x0021)+pT(0)+pT(crc16)+pU(first["stored"
  ])+pU(first["stored"])+bytes([2,10,deleted,0])+pU(
  c4)+pT(gi)+field+bytes([tE,0])+
  pU(crc32)+bytes(1))
 assert len(jB)==header_block;header_bytes=gd+jB
 checksum=crc16
 header_vals=(pC,first_offset,0,2,10,ca,
  et,12,pC,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,c4,
  gi,lL,tE,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lL),s1,13,method)
 header_hex=(tuple(pU(pC)),tuple(pU(first_offset)),
  tuple(pU(0)),(2,),(10,),tuple(pU(ca)),
  tuple(pT(et)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pU(pC)),tuple(pU(next_offset)),tuple(pU(
  offsets[0])),tuple(pT(0x0021)),tuple(pT(0)),tuple(pT(
  crc16)),tuple(pU(first["stored"])),tuple(pU(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pU(c4)),tuple(
  pT(gi)),tuple(field),(tE,),(0,),tuple(pU(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,s1,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pT(crc16))),"magic":(
  pC,),"namesize":len(lL),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lL),s1),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kG=b"PACK"
def pR(value):
 return int(value).to_bytes(4,"little")
def rh(seq,oC="primary",container_mode="primary",data_mode=
 "wlit",lF=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="x"
 elif oC=="long56":
  member_name="a"*56
 elif oC=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lL=member_name[:56];s1=56-len(lL);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 lj=[];ex=0;ge=0;lw=0;decoded=[];ok=True
 rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ex+=data_bits;ge+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oJ.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj);jF=0
 total_bytes=archive_block_bytes+iG+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lL)*files,"nul_padding":8*s1*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  ex,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":ge}
 total=sum(split.values());iv=ex
 hu=("magic","directory_offset","directory_length")
 lE=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hu)
  for k in hu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lE)
  for k in lE:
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
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 field=lL.encode()+bytes(s1);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gd=(kG+pR(dir_offset)+pR(dir_length))
 assert len(gd)==12
 jB=(field+pR(offsets[0])+pR(first["stored"]))
 assert len(jB)==header_block;header_bytes=gd+jB
 header_vals=("PACK",dir_offset,dir_length,lL,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lL),s1,56,0,layout,data_mode)
 header_hex=(tuple(kG),tuple(pR(dir_offset)),tuple(pR
  (dir_length)),tuple(field),tuple(pR(offsets[0])),tuple(pR(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,s1,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lL),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lL),s1),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kI=b"PWAD"
def pS(value):
 return int(value).to_bytes(4,"little")
def rS(seq,oC="primary",mo="primary",container_mode=
 "primary",data_mode="wlit",lF=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="X"
 elif oC=="lower":
  member_name="identifi"
 elif oC=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lL=member_name[:8];s1=8-len(lL)
 magic=b"IWAD"if mo=="iwad"else kI;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 lj=[];ex=0;ge=0;lw=0;decoded=[];ok=True
 rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ex+=data_bits;ge+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oJ.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj);jF=0
 total_bytes=archive_block_bytes+iG+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lL)*files,"nul_padding":8*
  s1*files,"extra_entry":0,"data_bits":ex,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  ge}
 total=sum(split.values());iv=ex
 hu=("magic","numlumps","infotableofs")
 lE=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hu)
  for k in hu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lE)
  for k in lE:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 field=lL.encode()+bytes(s1);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gd=(magic+pS(files)+pS(dir_offset))
 assert len(gd)==12
 jB=(pS(offsets[0])+pS(first["stored"])+field)
 assert len(jB)==header_block;header_bytes=gd+jB
 header_vals=(magic.decode(),files,dir_offset,lL,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lL),s1,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pS(files)),tuple(pS(
  dir_offset)),tuple(pS(offsets[0])),tuple(pS(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,s1,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lL),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lL),s1),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eT=b"KenSilverman"
def pM(value):
 return int(value).to_bytes(4,"little")
def qx(seq,oC="primary",rF="primary",container_mode=
 "primary",data_mode="wlit",lF=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
  member_name="identifi.dat"
 elif oC=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lL=member_name[:12];s1=12-len(lL)
 signature=b"kensilverman"if rF=="lower_sig"else eT;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 lj=[];ex=0;ge=0;lw=0;decoded=[];ok=True
 rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ex+=data_bits;ge+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oJ.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj);jF=0
 total_bytes=archive_block_bytes+iG+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lL)*files
  ,"nul_padding":8*s1*files,"size":32*files,"extra_entry":0,
  "data_bits":ex,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":ge}
 total=sum(split.values());iv=ex
 hu=("signature","numfiles");lE=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hu)
  for k in hu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lE)
  for k in lE:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 field=lL.encode()+bytes(s1);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gd=(signature+pM(files));assert len(gd)==16
 jB=(field+pM(first["stored"]));assert len(jB)==header_block
 header_bytes=gd+jB
 header_vals=(signature.decode(),files,dir_offset,lL,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lL),s1,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pM(files)),tuple(pM(
  dir_offset)),tuple(field),tuple(pM(first["stored"])),tuple(
  pM(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,s1,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lL),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lL),s1),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eV=b"DHF"
def pN(value):
 return int(value).to_bytes(4,"little")
def qA(seq,oC="primary",rF="primary",container_mode=
 "primary",data_mode="wlit",lF=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 size=lF
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
  member_name="identifiers.d"
 elif oC=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lL=member_name[:13];s1=13-len(lL)
 signature=b"dhf"if rF=="lower_sig"else eV;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oJ=[]
 lj=[];ex=0;ge=0;lw=0;decoded=[];ok=True
 rj=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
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
  lj.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ex+=data_bits;ge+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oJ.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
   elements.append((len(elements)+1,ei,"literal",rj+t+1,1,(x,index[
    x]),charge,lw))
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
  rj+=m
 iG=sum(r["stored"]for r in lj);jF=0
 total_bytes=archive_block_bytes+iG+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lL)*files
  ,"nul_padding":8*s1*files,"size":32*files,"extra_entry":0,
  "data_bits":ex,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":ge}
 total=sum(split.values());iv=ex
 hu=("signature","numfiles");lE=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iv
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hu)
  for k in hu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lE)
  for k in lE:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iv
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lj[0];archive_blocks=files+1
 field=lL.encode()+bytes(s1);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lj:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gd=(signature+pN(files));assert len(gd)==7
 jB=(field+pN(first["stored"]));assert len(jB)==header_block
 header_bytes=gd+jB
 header_vals=(signature.decode(),files,dir_offset,lL,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lL),s1,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pN(files)),tuple(pN(
  dir_offset)),tuple(field),tuple(pN(first["stored"])),tuple(
  pN(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iv,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oJ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iG,"packed_bytes":iG,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ex,"rep_bits":
  ge,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iG,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,s1,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lL),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lL),s1),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
iR=b"(This file must be converted with BinHex 4.0)"
fS=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fS)==64
assert len(iR)==45
def kR(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def ec(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def g7(data):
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
def kS(data,rA):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rA and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qB(seq,ja="primary",line_mode="lf",wrap=64,oC=
 "primary",pa="primary",gI="empty",rz="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 o9="BINA"if pa=="bina_muse"else"TEXT"
 si="MUSE"if pa=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
 rt=payload if gI=="copy"else b"";name_bytes=member_name.encode()
 l0=(bytes([len(name_bytes)])+name_bytes+bytes([0])+o9.
  encode()+si.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rt).to_bytes(4,"big"))
 lW=kR(l0);qf=kR(payload)
 iz=kR(rt);header=l0+lW.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qf.to_bytes(2,"big")+rt+iz.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=l0+payload+rt
 else:
  binary=(header+payload+qf.to_bytes(2,"big")+rt+iz
   .to_bytes(2,"big"))
 hF=len(binary)
 if rz=="run":
  rle,escaped=g7(binary)
 else:
  rle,escaped=ec(binary)
 oU=len(rle);encoded_chars=(8*oU+5)//6
 rg=encoded_chars*6-8*oU
 acc=int.from_bytes(rle,"big")<<rg if oU else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fS[(acc>>shift)&63])
 ss="".join(chars).encode();assert len(ss)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[ss[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 ma=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=iR
 if ja in("no_banner","banner_excluded"):
  jb=b"";i9=0;fq=0
 elif ja=="banner_no_lf":
  jb=banner;i9=8*len(banner);fq=0
 else:
  jb=banner+eol;i9=8*len(banner);fq=8*len(eol)
 if ja=="colons_lfs_excluded":
  text=banner+ss
  split={"banner":i9,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jb+b":"+body+b":"+eol)
  split={"banner":i9,"banner_lf":fq,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*ma,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if ja not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if ja=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif ja=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if ja!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=ss:
   ok=False
  rev={c:i for i,c in enumerate(fS)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rg and value&((1<<rg)-1):
   ok=False
  ry=(value>>rg).to_bytes(oU,"big")if oU else b""
  if ry!=rle:
   ok=False
  jl=kS(ry,rz=="run")
  if jl!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jl[:data_bytes]if jl else b""
   rest=jl[data_bytes:]if jl else b""
   if len(rest)!=4+len(rt):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qf:
    ok=False
   elif rest[2:2+len(rt)]!=rt:
    ok=False
   elif int.from_bytes(rest[2+len(rt):],"big")!=iz:
    ok=False
  elif container_mode=="no_crcs":
   fork=jl[len(l0):len(l0)+data_bytes]if jl else b""
   if jl[:len(l0)]!=l0:
    ok=False
  else:
   if jl[:len(header)]!=header:
    ok=False
   fork=jl[len(header):len(header)+data_bytes]if jl else b""
   tail=jl[len(header)+data_bytes:]if jl else b""
   if len(tail)!=4+len(rt):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qf:
    ok=False
   elif tail[2:2+len(rt)]!=rt:
    ok=False
   elif int.from_bytes(tail[2+len(rt):],"big")!=iz:
    ok=False
   if kR(l0)!=lW:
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
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(iR.decode(),member_name,0,o9,si,0,
  data_bytes,len(rt),lW,qf,iz,hF,
  oU,escaped,encoded_chars,ma,rg,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(o9.encode()),tuple(si.
  encode()),tuple(lW.to_bytes(2,"big")),tuple(qf.to_bytes(2
  ,"big")),tuple(iz.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rt)),("encoded_chars",encoded_chars),("lines"
  ,ma))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oJ,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oU,"packed_bytes":oU,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jT,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hF,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hF,"archive_pad_bytes":rg,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lW,qf,
  iz,escaped),"trailer_hex":(tuple(lW.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(iR.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  ma,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":ss}
def cU(data,po):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if po=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cT(chars,po):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if po=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rR(seq,oK="644",oC="primary",line_mode="lf",
 po="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oK;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
 jV=f"begin {perm} {member_name}";jU=jV.encode()+eol
 pn=b"`"if po=="backtick"else b" ";zero_line=pn+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mB=len(chunks);gh=[];n0=0;space_count=0;ly=[]
 for chunk in chunks:
  enc,pad,spaces=cU(chunk,po);n0+=pad
  space_count+=spaces;gh.append(enc)
  if container_mode=="length_excluded":
   ly.append(enc)
  else:
   ly.append(bytes([32+len(chunk)])+enc)
 ss=b"".join(gh);encoded_chars=len(ss)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 q4=container_mode in("no_header_end","header_end_excluded")
 lS=b""if q4 else jU;lT=b""if q4 else end_line
 body=b"".join(line+eol for line in ly)
 text=lS+body+zero_line+lT
 split={"header":0 if q4 else 8*len(jV),"header_lf":0 if
  q4 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mB,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mB,"zero_line":8*len(zero_line),
  "end_line":0 if q4 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iu=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pn:
    length=raw[0]-32;sr=4*((length+2)//3)
    lg=cT(raw[1:1+sr],po)
    if lg is None or length<1:
     ok=False
     break
    parts.append(lg[:length]);raw=raw[1+sr:]
   if raw!=pn:
    ok=False
   iu=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pn:
    ok=False;ew=lines
   else:
    ew=lines[:-1]
   if len(ew)!=mB:
    ok=False
   parts=[]
   for line in ew:
    if container_mode=="length_excluded":
     lg=cT(line,po)
     if lg is None:
      ok=False;lg=b""
     parts.append(lg)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lg=cT(line[1:],po)
     if lg is None:
      ok=False;lg=b""
     parts.append(lg[:length])
   iu=b"".join(parts)
   if container_mode=="length_excluded":
    iu=iu[:data_bytes]
  if iu!=payload:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"uue",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,int(perm),po,chunk_size,
  data_bytes,mB,len(jU),encoded_chars,n0,byte_pad
  ,len(text),mB,mB,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jV.encode()),tuple(pn),tuple(b"end"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("chunks",
  mB),("encoded_chars",encoded_chars),("length_chars",mB)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oJ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n0,"archive_pad_bytes":n0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mB,encoded_chars,n0,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"crc32":0,
  "archive_block_bytes":len(jU)+len(zero_line)+len(end_line),
  "dir_offset":len(jU),"dir_length":mB,"offsets":(len(
  jU),),"header_bytes":jU,"uue_text":text,"uue_data":
  payload,"uue_encoded":ss}
gV=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cW(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kA=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kA+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gV[group])
 return bytes(out),pad,kA
def cV(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gV:
    group=gV.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rU(seq,oK="644",oC="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oK;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
 jV=f"begin {perm} {member_name}";jU=jV.encode()+eol
 pn=b" "if alphabet_mode=="uue"else b"+";zero_line=pn+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mB=len(chunks);gh=[];n0=0;zero_count=0;ly=[]
 for chunk in chunks:
  enc,pad,zeros=cW(chunk,alphabet_mode);n0+=pad
  zero_count+=zeros;gh.append(enc)
  if container_mode=="length_excluded":
   ly.append(enc)
  else:
   if alphabet_mode=="uue":
    jZ=bytes([32+len(chunk)])
   else:
    jZ=gV[len(chunk):len(chunk)+1]
   ly.append(jZ+enc)
 ss=b"".join(gh);encoded_chars=len(ss)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 q4=container_mode in("no_header_end","header_end_excluded")
 lS=b""if q4 else jU;lT=b""if q4 else end_line
 body=b"".join(line+eol for line in ly)
 text=lS+body+zero_line+lT
 split={"header":0 if q4 else 8*len(jV),"header_lf":0 if
  q4 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mB,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mB,"zero_line":8*len(zero_line),
  "end_line":0 if q4 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iu=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pn:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gV:
     length=gV.index(raw[0])
    else:
     length= -1
    sr=4*((length+2)//3)
    lg=cV(raw[1:1+sr],alphabet_mode)
    if lg is None or length<1:
     ok=False
     break
    parts.append(lg[:length]);raw=raw[1+sr:]
   if raw!=pn:
    ok=False
   iu=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pn:
    ok=False;ew=lines
   else:
    ew=lines[:-1]
   if len(ew)!=mB:
    ok=False
   parts=[]
   for line in ew:
    if container_mode=="length_excluded":
     lg=cV(line,alphabet_mode)
     if lg is None:
      ok=False;lg=b""
     parts.append(lg)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gV:
      length=gV.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lg=cV(line[1:],alphabet_mode)
     if lg is None:
      ok=False;lg=b""
     parts.append(lg[:length])
   iu=b"".join(parts)
   if container_mode=="length_excluded":
    iu=iu[:data_bytes]
  if iu!=payload:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"xxe",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mB,len(jU),encoded_chars,n0,byte_pad
  ,len(text),mB,mB,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jV.encode()),tuple(pn),tuple(b"end"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("chunks",
  mB),("encoded_chars",encoded_chars),("length_chars",mB)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oJ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n0,"archive_pad_bytes":n0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mB,encoded_chars,n0,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"crc32":0,
  "archive_block_bytes":len(jU)+len(zero_line)+len(end_line),
  "dir_offset":len(jU),"dir_length":mB,"offsets":(len(
  jU),),"header_bytes":jU,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":ss,"xxe_alphabet":gV}
def ht(payload,line_size,jD,container_mode):
 qb={0,10,13,61}
 if jD=="tab":
  qb=qb|{9}
 emitted=bytearray();pd=0;sy=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pY=len(emitted)%line_size==0
  mb=(pY and c in(32,46)and jD!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pd+=1
  elif c in qb or mb:
   emitted.append(61);emitted.append((c+64)%256);sy+=1
   if mb and c not in qb:
    line_start_escapes+=1
  else:
   emitted.append(c);pd+=1
 return(bytes(emitted),pd,sy,line_start_escapes)
def bX(emitted,container_mode):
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
def pl(seq,line_size=128,oC="primary",line_mode="crlf",
 jD="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hh(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nu(v))if v else 0
 if oC=="short":
  member_name="X.DAT"
 elif oC=="lower":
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jV=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jO=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jO+=f" pcrc32={crc32:08x}"
 jU=jV.encode()+eol;jN=jO.encode()+eol
 emitted,pd,sy,line_start_escapes=ht(payload,
  line_size,jD,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"unescaped_bytes":8*pd,
  "escape_introducers":8*(sy-line_start_escapes),"escaped_bytes":8*(
  sy-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oE,"footer":0 if q4 else 8
  *len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   if f"size={data_bytes}"not in jV:
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   if f"crc32={crc32:08x}"not in jO:
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oR=len(emitted)
   while oR>0:
    take=min(line_size,oR);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oR-=take
   if pos!=len(raw):
    ok=False
   hY=b"".join(parts)
  elif not eol:
   hY=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hY=b"".join(rows)
  if hY!=emitted:
   ok=False
  iu=bX(hY,container_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if binascii.crc32(iu)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"yenc",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,jD,line_size,
  data_bytes,oE,len(jU),len(emitted),sy,byte_pad,len
  (text),pd,oE,len(emitted),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("emitted_bytes",len(emitted)),("escape_count",sy),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sy,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sy,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sy,"archive_pad_bytes":sy,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(emitted),sy,
  line_start_escapes),"trailer_hex":(tuple(jN),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jU),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jU),
  "main_block":len(jU),"file_block":len(jU),"crc32":
  crc32,"archive_block_bytes":len(jU)+len(jN),
  "dir_offset":len(jU),"dir_length":oE,"offsets":(len(
  jU),),"header_bytes":jU,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pz=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pA=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def e5(payload,alphabet_mode,it,container_mode):
 alphabet=pA if alphabet_mode=="urlsafe"else pz;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lx=len(chars);mG=(-lx)%4
 if it=="none"or container_mode=="padding_excluded":
  oG=0
 else:
  oG=mG
 ss=("".join(chars)+"="*oG).encode()
 return ss,lx,oG
def by(ss,alphabet_mode):
 alphabet=pA if alphabet_mode=="urlsafe"else pz
 try:
  text=ss.decode("ascii")
 except Exception:
  return None
 rH=text.rstrip("=");oG=len(text)-len(rH)
 if oG>2 or"="in rH:
  return None
 if oG and len(text)%4:
  return None
 if len(rH)%4==1:
  return None
 if any(c not in alphabet for c in rH):
  return None
 padded=rH+"="*((-len(rH))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jh(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e5(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=by(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base64",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base64_text":text,"base64_data":payload,"base64_encoded":
  ss}
px=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pv=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nc={0:0,1:2,2:4,3:5,4:7,5:8}
pw={0:0,2:6,4:4,5:3,7:1}
def e1(payload,alphabet_mode,it,container_mode):
 alphabet=pv if alphabet_mode=="hex"else px;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nc[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lx=len(chars);mG=(-lx)%8
 if it=="none"or container_mode=="padding_excluded":
  oG=0
 else:
  oG=mG
 ss=("".join(chars)+"="*oG).encode()
 return ss,lx,oG
def bu(ss,alphabet_mode):
 alphabet=pv if alphabet_mode=="hex"else px
 try:
  text=ss.decode("ascii").upper()
 except Exception:
  return None
 rH=text.rstrip("=");oG=len(text)-len(rH)
 if"="in rH:
  return None
 rem=len(rH)%8
 if rem not in pw:
  return None
 if oG and(len(text)%8 or oG!=pw[rem]):
  return None
 if any(c not in alphabet for c in rH):
  return None
 padded=rH+"="*((-len(rH))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jd(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e1(payload,alphabet_mode,
  it,container_mode)
 if label_mode=="lower_encoded":
  ss=ss.lower()
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bu(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base32",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base32_text":text,"base32_data":payload,"base32_encoded":
  ss}
_B16="0123456789ABCDEF"
kC="0123456789abcdef"
def e0(payload,alphabet_mode,it,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  ss="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  ss=" ".join(pairs)
 elif alphabet_mode=="colon":
  ss=":".join(pairs)
 elif alphabet_mode=="0x":
  ss="".join("0x"+p for p in pairs)
 else:
  ss="".join(pairs)
 raw=ss.encode()
 return raw,len(raw),0
def bt(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 alphabet=kC if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jc(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e0(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bt(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base16",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base16_text":text,"base16_data":payload,"base16_encoded":
  ss}
def e7(payload,alphabet_mode):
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
def e6(payload,alphabet_mode,it,container_mode):
 groups=e7(payload,alphabet_mode)
 if alphabet_mode=="space":
  ss=b" ".join(groups)
 else:
  ss=b"".join(groups)
 return ss,len(ss),0
def bz(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
   if e7(raw,"primary")[0].decode()!=group:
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
def ji(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jV="<~";jO="~>"
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e6(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bz(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base85",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base85_text":text,"base85_data":payload,"base85_encoded":
  ss}
py=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iP=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iQ=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dp(alphabet_mode):
 if alphabet_mode=="flickr":
  return iP
 if alphabet_mode=="ripple":
  return iQ
 return py
def e3(payload,alphabet_mode,it,container_mode):
 alpha=dp(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kp="".join(reversed(digits));ss=alpha[0]*zeros+kp
 if alphabet_mode=="space":
  groups=[ss[i:i+8]for i in range(0,len(ss),8)];ss=" ".join(groups)
 raw=ss.encode()
 return raw,len(raw)-zeros,zeros
def bw(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 alpha=dp(alphabet_mode)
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
def jf(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e3(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bw(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base58",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base58_text":text,"base58_data":payload,"base58_encoded":
  ss}
gX=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kF=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kE=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dq(alphabet_mode):
 if alphabet_mode=="upper":
  return kF
 if alphabet_mode=="lower":
  return kE
 return gX
def e4(payload,alphabet_mode,it,container_mode):
 alpha=dq(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kp="".join(reversed(digits));ss=alpha[0]*zeros+kp
 if alphabet_mode=="space":
  groups=[ss[i:i+8]for i in range(0,len(ss),8)];ss=" ".join(groups)
 raw=ss.encode()
 return raw,len(raw)-zeros,zeros
def bx(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 alpha=dq(alphabet_mode)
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
def jg(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e4(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_data_chars":8*lx,
  "padding_chars":8*oG,"encoded_line_crlfs":8*len(eol)*oE,
  "footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bx(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base62",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,len(ss),len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("padding_count",oG),(
  "text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base62_text":text,"base62_data":payload,"base62_encoded":
  ss}
kD=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def e2(payload,alphabet_mode,it,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kD[d]for d in digits);i+=2
 lU=len(chars);iD=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kD[d]for d in digits);iD=2
 ss="".join(chars)
 if alphabet_mode=="space":
  groups=[ss[j:j+8]for j in range(0,len(ss),8)];ss=" ".join(groups)
  if groups:
   lU+=len(groups)-1
 raw=ss.encode()
 return raw,lU,iD
def bv(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 if any(c not in kD for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kD.index(c)for c in text];raw=bytearray()
 qw=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qw,3):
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
def je(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=e2(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"full_pair_chars":8*lx,
  "final_single_byte_chars":8*oG,"encoded_line_crlfs":8*len(eol)*
  oE,"footer":0 if q4 else 8*len(jO),"footer_crlf":
  0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bv(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base45",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,ss.count(b" "),len(jN),len
  (jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("final_single_byte_chars",
  oG),("space_chars",ss.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base45_text":text,"space_chars":ss.count(b" "),
  "base45_data":payload,"base45_encoded":ss}
kJ=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def i6(payload,alphabet_mode,it,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 oG=(-len(data))%4;padded=data+bytes(oG);chars=[]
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
  chars.extend(kJ[d]for d in digits)
 ss="".join(chars)
 if alphabet_mode=="space":
  groups=[ss[j:j+8]for j in range(0,len(ss),8)];ss=" ".join(groups)
 raw=ss.encode()
 return raw,len(raw),oG
def b9(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 if any(c not in kJ for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kJ.index(c)for c in text];raw=bytearray()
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
def rW(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,oG=i6(payload,alphabet_mode,
  it,container_mode)
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_chars":8*lx,
  "encoded_line_crlfs":8*len(eol)*oE,"footer":0 if q4 else 8
  *len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=b9(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)<lG:
   ok=False
  if any(iu[lG:]):
   ok=False
  iu=iu[:lG]
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"z85",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,ss.count(b" "),len(jN),len
  (jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("zero_pad_bytes",oG),
  ("space_chars",ss.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"z85_text":text,"space_chars":ss.count(b" "),
  "z85_data":payload,"z85_encoded":ss}
fQ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fT(mode):
 if mode=="rev_alpha":
  return fQ[::-1]
 return fQ
def ck(data,mode):
 alpha=fT(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def e8(payload,alphabet_mode,it,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 ss,stats=ck(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[ss[j:j+8]for j in range(0,len(ss),8)];ss=" ".join(groups)
 raw=ss.encode()
 return raw,len(raw),stats
def bA(ss,alphabet_mode):
 try:
  text=ss.decode("ascii")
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
 alpha=fT(alphabet_mode)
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
 back=bytes(raw);again,_stats=ck(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jj(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats=e8(payload,alphabet_mode,
  it,container_mode)
 (sb,sc,pair_count,final_n,final_b,oG)=stats
 if line_size:
  lines=[ss[i:i+line_size]for i in range(0,len(ss),line_size)]
 else:
  lines=[ss]if ss else[]
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=b"".join(line+eol for line in lines)
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"encoded_chars":8*lx,
  "encoded_line_crlfs":8*len(eol)*oE,"footer":0 if q4 else 8
  *len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  if not eol:
   hZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oE:
    ok=False
   hZ=b"".join(rows)
  if hZ!=ss:
   ok=False
  iu=bA(hZ,alphabet_mode)
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"base91",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),len(ss),oG,byte_pad,
  len(text),lx,oE,ss.count(b" "),len(jN),len
  (jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",len(ss)),("final_flush_chars",
  oG),("space_chars",ss.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sb),("chunk14_count",sc),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,len(ss),oG,lx)
  ,"trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"base91_text":text,"space_chars":ss.count(b" "),
  "base91_data":payload,"base91_encoded":ss}
def i2(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=i2(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def ni(data,i,cur,limit,mode):
 b=data[i];ln=i2(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fh(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=ni(data,i,len(cur),limit,mode)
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
def kY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fh(data,alphabet_mode,line_size,eol)
def eg(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oe):
   return None
  p8=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sg=row[:-1]
   else:
    sg=row
   if sg[-1:]in(b" ",b"\t"):
    return None
   p8.append(sg)
 else:
  p8=[];pos=0
  for j,ln in enumerate(oe):
   sg=body[pos:pos+ln]
   if len(sg)!=ln:
    return None
   pos+=ln
   if j<len(oe)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sg[-1:]in(b" ",b"\t"):
    return None
   p8.append(sg)
  if pos!=len(body):
   return None
 if[len(c)for c in p8]!=oe:
  return None
 text=b"".join(p8)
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
 back=bytes(out);again,_c,_s,_l=fh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tc(seq,line_size=76,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=kY(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"literal_chars":8*oh,"escaped_triplets"
  :24*nU,"literal_space_tab":8*j1,"escaped_space_tab":24*
  jE,"soft_breaks":8*oG,"soft_break_crlfs":8*len(eol)*
  oG,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q4
  else 8*len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=eg(hZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"qp",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("soft_breaks",oG),(
  "literal_space_tab",j1),("text_bytes",len(text)),(
  "literal_count",oh),("escaped_count",nU),(
  "escaped_space_tab",jE),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"qp_text":text,"space_chars":j1,"qp_data":payload,
  "qp_encoded":ss}
kH=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pB=set(b"!$&'()*+,;=")
def hc(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kH:
  return True
 if mode=="subdelims"and byte in pB:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kX(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hc(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def ef(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kX(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 oG=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],oG,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def i1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ef(data,alphabet_mode,line_size,eol)
def dy(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oe):
   return None
  p8=rows
 else:
  p8=[];pos=0
  for ln in oe:
   sg=body[pos:pos+ln]
   if len(sg)!=ln:
    return None
   pos+=ln;p8.append(sg)
  if pos!=len(body):
   return None
 if[len(c)for c in p8]!=oe:
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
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
  elif hc(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=ef(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ri(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=i1(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"literal_chars":8*oh,"percent_triplets"
  :24*nU,"line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if q4 else 8*len(jO),
  "footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=dy(hZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1)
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"pct",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "space_count",j1),("text_bytes",len(text)),("literal_count",
  oh),("escaped_count",nU),("plus_count",jE),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"pct_text":text,"space_chars":j1,"pct_data":
  payload,"pct_encoded":ss}
def hf(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def he(data,mode):
 offset=hf(mode)
 return"".join(chr(offset+byte)for byte in data)
def fg(data,mode):
 mapped=he(data,mode)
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
def dz(data,mode,line_size,eol):
 raw=fg(data,mode);mapped=he(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);q6=len(mapped)-basic
 sF=raw.count(b"-");h3=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,q6,sF,h3,oG,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dz(data,alphabet_mode,line_size,eol)
def cM(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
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
 offset=hf(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dz(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oM(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=hd(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"punycode_body_chars":8*(lx-
  j1),"delimiter_hyphens":8*j1,"line_crlfs":8*len(eol)*
  oG,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q4
  else 8*len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cM(hZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"puny",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "delimiter_hyphens",j1),("text_bytes",len(text)),(
  "basic_count",oh),("nonbasic_count",nU),(
  "first_hyphen_pos",jE),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"puny_text":text,"hyphen_chars":j1,"puny_data":
  payload,"puny_encoded":ss}
def hs(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hr(data,mode):
 offset=hs(mode)
 return"".join(chr(offset+byte)for byte in data)
r1=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hn(ch,mode):
 if mode=="optional":
  return ch in r1
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hp(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in r1:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in r1 and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fn(data,mode):
 mapped=hr(data,mode)
 if mode=="optional":
  return hp(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def k2(raw,mode):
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
def dG(data,mode,line_size,eol):
 raw=fn(data,mode);mapped=hr(data,mode)
 direct=sum(1 for ch in mapped if hn(ch,mode));tr=len(mapped)-direct
 starts,terms=k2(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tr,len(starts),starts[0]if starts else-1,oG,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def ho(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dG(data,alphabet_mode,line_size,eol)
def cS(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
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
 offset=hs(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pe(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=ho(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"utf7_body_chars":8*(lx-j1-
  mU),"shift_starts":8*j1,"shift_terminators":8*
  mU,"line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q4 else 8*len(jO),
  "footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cS(hZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"utf7",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "shift_starts",j1),("text_bytes",len(text)),("direct_count",
  oh),("shifted_count",nU),("first_shift_pos",jE),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mU),("shift_start_positions",o1),(
  "shift_terminator_positions",rM))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"utf7_text":text,"shift_chars":j1,"utf7_data":
  payload,"utf7_encoded":ss}
def hm(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hl(byte,mode):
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
def fm(data,mode):
 return"".join(hl(byte,mode)for byte in data).encode("ascii")
def k1(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;n4=0;i=0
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
    n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 no=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-no-u_count-n4
 return(no,u_count,esc,first,n4,tuple(dist),other)
def dF(data,mode,line_size,eol):
 raw=fm(data,mode)
 (no,u_count,esc,first,n4,dist,other)=k1(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(no,u_count,esc,first,oG,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,
  dist,other)
 return body,encoded_chars,stats,lines
def hk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dF(data,alphabet_mode,line_size,eol)
def cR(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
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
 back=bytes(out);again,_c,_s,_l=dF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pb(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=hk(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"backslash_chars":8*oh,"u_chars":8*
  nU,"hex_digit_chars":8*mU,"other_body_chars":8*rM,
  "line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cR(hZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"uesc",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("backslash_count"
  ,oh),("u_count",nU),("first_escape_pos",jE),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mU),("hex_digit_distribution",o1),(
  "other_body_chars",rM))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"uesc_text":text,"escape_chars":j1,"uesc_data":
  payload,"uesc_encoded":ss}
def g5(byte,mode):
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
def fd(data,mode):
 return"".join(g5(byte,mode)for byte in data).encode("ascii")
def fZ(mode):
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
def kQ(raw,mode):
 dist=[0]*16;ent=0;first= -1;n4=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fZ(mode);i=0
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
     n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-n4-semi
 return(amp,hash_count,ent,first,n4,tuple(dist),other,x_count,semi
  )
def dw(data,mode,line_size,eol):
 raw=fd(data,mode)
 (amp,hash_count,ent,first,n4,dist,other,x_count,semi)=kQ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,oG,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def g4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dw(data,alphabet_mode,line_size,eol)
def cK(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fZ(mode)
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
 back=bytes(out);again,_c,_s,_l=dw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n3(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=g4(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,x_count,
  mN)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"ampersand_chars":8*oh,"hash_chars":8*
  nU,"x_chars":8*x_count,"hex_digit_chars":8*mU,
  "semicolon_chars":8*mN,"other_body_chars":8*rM,
  "line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cK(hZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"hent",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "entity_count",j1),("text_bytes",len(text)),("ampersand_count"
  ,oh),("hash_count",nU),("first_entity_pos",jE),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mU),("hex_digit_distribution",o1),(
  "other_body_chars",rM),("x_count",x_count),("semicolon_count",
  mN),("body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"hent_text":text,"entity_chars":j1,"hent_data":
  payload,"hent_encoded":ss}
def iW(byte,mode):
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
def fU(data,mode):
 return"".join(iW(byte,mode)for byte in data).encode("ascii")
def g3(mode):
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
def ne(raw,mode):
 dist=[0]*16;ent=0;first= -1;n4=0;no=0;sK=0;space=0
 pat=g3(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);no+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sK+=lead
   for c in digits:
    n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-no-n4-space
 return(no,sK,ent,first,n4,tuple(dist),other,space,
  n4-sK)
def d7(data,mode,line_size,eol):
 raw=fU(data,mode)
 (no,sK,ent,first,n4,dist,other,space,ru)=ne(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(no,sK,ent,first,oG,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,
  dist,other,space,ru)
 return body,encoded_chars,stats,lines
def iV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d7(data,alphabet_mode,line_size,eol)
def dt(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=g3(mode)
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
 back=bytes(out);again,_c,_s,_l=d7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qc(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=iV(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,x_count,
  mN)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"backslash_chars":8*oh,
  "leading_zero_hex_digit_chars":8*nU,"other_hex_digit_chars":8*
  mN,"space_chars":8*x_count,"other_body_chars":8*rM,
  "line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=dt(hZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"css",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("backslash_count"
  ,oh),("leading_zero_hex_digit_count",nU),(
  "first_escape_pos",jE),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mU),(
  "hex_digit_distribution",o1),("other_body_chars",rM),(
  "space_count",x_count),("other_hex_digit_count",mN),(
  "body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"css_text":text,"escape_chars":j1,"css_data":
  payload,"css_encoded":ss}
def kU(byte,mode):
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
def g8(data,mode):
 return"".join(kU(byte,mode)for byte in data).encode("ascii")
def iZ(mode):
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
def pO(raw,mode):
 dist=[0]*16;ent=0;first= -1;n4=0;no=0;u_count=0;brace=0;nW=0
 pat=iZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);no+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nW+=1
   for c in digits:
    n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-no-u_count-brace-n4
 return(no,u_count,ent,first,n4,tuple(dist),other,brace,
  nW)
def fe(data,mode,line_size,eol):
 raw=g8(data,mode)
 (no,u_count,ent,first,n4,dist,other,brace,nW)=pO(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(no,u_count,ent,first,oG,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,
  dist,other,brace,nW)
 return body,encoded_chars,stats,lines
def kT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fe(data,alphabet_mode,line_size,eol)
def ed(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iZ(mode)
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
 back=bytes(out);again,_c,_s,_l=fe(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sI(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=kT(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,x_count,
  mN)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"backslash_chars":8*oh,"u_chars":8*
  nU,"brace_chars":8*x_count,"hex_digit_chars":8*mU,
  "other_body_chars":8*rM,"line_crlfs":8*len(eol)*oG,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q4 else 8*
  len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=ed(hZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"js",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("backslash_count"
  ,oh),("u_count",nU),("first_escape_pos",jE),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mU),("hex_digit_distribution",o1),(
  "other_body_chars",rM),("brace_count",x_count),(
  "first_hex_digit_one_count",mN),("body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"js_text":text,"escape_chars":j1,"js_data":payload
  ,"js_encoded":ss}
def f6(byte,mode):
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
def en(data,mode):
 return"".join(f6(byte,mode)for byte in data).encode("ascii")
def fj(mode):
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
def i3(raw,mode):
 dist=[0]*16;ent=0;first= -1;n4=0;no=0;x_count=0;brace=0;nW=0
 pat=fj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);no+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nW+=1
   for c in digits:
    n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-no-x_count-brace-n4
 return(no,x_count,ent,first,n4,tuple(dist),other,brace,
  nW)
def cO(data,mode,line_size,eol):
 raw=en(data,mode)
 (no,x_count,ent,first,n4,dist,other,brace,nW)=i3(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(no,x_count,ent,first,oG,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,
  dist,other,brace,nW)
 return body,encoded_chars,stats,lines
def f5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cO(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fj(mode)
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
 back=bytes(out);again,_c,_s,_l=cO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mK(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=f5(payload,alphabet_mode,
  line_size,eol)
 (oh,nU,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,x_count,
  mN)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"backslash_chars":8*oh,"x_chars":8*
  nU,"brace_chars":8*x_count,"hex_digit_chars":8*mU,
  "other_body_chars":8*rM,"line_crlfs":8*len(eol)*oG,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q4 else 8*
  len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cv(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"regex",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("backslash_count"
  ,oh),("x_count",nU),("first_escape_pos",jE),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mU),("hex_digit_distribution",o1),(
  "other_body_chars",rM),("brace_count",x_count),(
  "first_hex_digit_one_count",mN),("body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"regex_text":text,"escape_chars":j1,"regex_data":
  payload,"regex_encoded":ss}
eW={}
def rZ(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gW(packed_bytes,n,coder="lzma2",oC="identifiers",bcj
 =False,jG=False,files=1,folders=None,gq=None,
 h4=None):
 if folders is None:
  folders=1;gq=[packed_bytes];h4=[n]
 pack=(1+rZ(0)+rZ(folders)+1+sum(rZ(x)for x in
  gq)+1+1+4*folders+1)
 if coder=="lzma1":
  hN=1+3+rZ(5)+5
 elif coder=="copy":
  hN=1+1
 else:
  hN=1+1+rZ(1)+1
 if bcj:
  hN+=1+4
 unpack=(1+1+rZ(folders)+1+folders*(rZ(2 if bcj else 1)+
  hN)+1+sum(rZ(x)for x in h4)+(rZ(n)if bcj
  else 0)+1+1+4*folders+1)
 if oC=="none":
  name_prop=0;name_bytes=0
 elif oC=="x":
  name_bytes=4;name_prop=1+rZ(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rZ(1+24*files)+1+24*files
 lN=(1+rZ(files)+name_prop+(32 if jG else 0)+1)
 total=1+1+pack+unpack+1+lN+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lN,
  "name_bytes":name_bytes,"name_prop":name_prop}
def km(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ku=False,rq=4,coder="lzma2",
 container_mode="primary",oC="identifiers",solid=None,bcj=False,
 jG=False):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 wlit=max(1,nu(v))if v else 0
 nN=chunk_size if coder=="lzma2"else max(1,n)
 lk=[seq[i:i+nN]for i in range(0,n,nN)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dX=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eE=0;ir=0
 packed_bits=0;lw=0;decoded=[];ok=True;gq=[]
 for ci,chunk in enumerate(lk):
  base=ci*nN;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jT=0;counts["uncompressed_chunk"]+=1
   lw+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lw))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;ir+=pad;packed_bits+=payload+pad
   gq.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jT,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kW(chunk,i,window,max_len,overlap,ku)
   hX=ell<min_match
   if lazy and not hX and i+1<m:
    qm,_dn=kW(chunk,i+1,window,max_len,overlap,ku)
    if qm>=ell+1:
     hX=True
   if hX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rq>0 else[];tokens=[];mV=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qI=nu(ell)
    if rq>0 and arg in ring:
     slot=ring.index(arg);charge=4+qI;tkind="rep_match"
    else:
     slot= -1;charge=20+qI;tkind="explicit_match"
    if rq>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rq:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mV+=charge
  if coder=="lzma1":
   choice="lzma";jT=0;payload=mV+32;pad=(-payload)%8;to=0
   reset="lzma1"
  else:
   ii=mV+32;qU=(-ii)%8;fO=m*wlit
   mY=(-fO)%8
   if 48+ii+qU<=24+fO+mY:
    choice="lzma"
   else:
    choice="uncompressed"
   to=(24+fO+mY-(48+ii+qU))
   if choice=="lzma":
    jT=48;payload=ii;pad=qU;reset="dict+state+props"
   else:
    jT=24;payload=fO;pad=mY;reset="uncompressed"
    to= -to
  chunk_headers+=jT;ir+=pad;packed_bits+=jT+payload+pad
  gq.append((jT+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jT,payload,pad,to))
  if choice=="lzma":
   dX+=mV;eE+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lw+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lw))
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
   uncomp_bits+=payload;lw+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lw))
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
 if solid=="nonsolid"and len(lk)>1:
  end_control=8*len(lk)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gW(packed_bytes,n,coder=coder,oC=oC,bcj=
   bcj,jG=jG,files=files,folders=len(lk)or 1,
   gq=gq or[0],h4=[len(c)for c in
   lk]or[0])
 else:
  meta=gW(packed_bytes,n,coder=coder,oC=oC,bcj=
   bcj,jG=jG,files=files)
 signature=256;gB=8*meta["bytes"]
 if container_mode=="encoded_header":
  sC=meta["bytes"];gu=24+8*sC+8
  enc=gW(gu//8,sC);nQ=1+enc["pack"]+enc["unpack"]+1
  gB=8*nQ+gu
  meta=dict(meta,bytes=nQ,encoded_header_packed=gu)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gB=0
 elif container_mode=="no_container":
  signature=0;gB=0
 gP=dX+uncomp_bits
 split={"signature":signature,"metadata":gB,"chunk_headers":
  chunk_headers,"tokens":gP,"end_marker":eE,
  "padding":ir,"end_control":end_control}
 total=sum(split.values());payload=gP+eE;header=total-payload
 fixed=total-gP
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lk),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eW={}
def f8(byte,mode):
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
def eo(data,mode):
 return"".join(f8(byte,mode)for byte in data).encode("ascii")
def fk(mode):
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
def i4(raw,mode):
 dist=[0]*16;ent=0;first= -1;n4=0;dollar=0;quote=0;no=0;u_count=0
 zero=0;one=0;pat=fk(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);no+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    n4+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-no-u_count-zero-one-n4
 return(dollar,quote,no,u_count,zero,one,ent,first,n4,tuple
  (dist),other)
def cP(data,mode,line_size,eol):
 raw=eo(data,mode)
 (dollar,quote,no,u_count,zero,one,ent,first,n4,dist,other)\
  =i4(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,no,u_count,zero,one,ent,first,oG,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,n4,dist,other)
 return body,encoded_chars,stats,lines
def f7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cP(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fk(mode)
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
 back=bytes(out);again,_c,_s,_l=cP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mP(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=f7(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oh,u_count,zero_count,one_count,
  j1,jE,oG,kO,max_line_len,mean_line_len
  ,mU,o1,rM)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oh,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mU,"other_body_chars":8*rM,"line_crlfs":8*len(eol)*
  oG,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q4
  else 8*len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=cw(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"shell",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oh)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jE),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mU),(
  "hex_digit_distribution",o1),("other_body_chars",rM),(
  "body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"shell_text":text,"escape_chars":j1,"shell_data":
  payload,"shell_encoded":ss}
gZ=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def f3(byte,mode):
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
def ee(data,mode):
 return"".join(f3(byte,mode)for byte in data).encode("ascii")
def ff(mode):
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
def i0(raw,mode):
 mE=mode in gZ;dist=[0]*(8 if mE else 16);ent=0;first= -1
 dollar=0;quote=0;no=0;u_count=0;x_count=0;j6=0;n4=0
 pat=ff(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);no+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-no-u_count-x_count-j6-n4
 return(dollar,quote,no,u_count,x_count,j6,ent,first,
  n4,tuple(dist),other)
def cL(data,mode,line_size,eol):
 raw=ee(data,mode)
 (dollar,quote,no,u_count,x_count,j6,ent,first,n4,
  dist,other)=i0(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=f3(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,no,u_count,x_count,j6,ent,first,
  oG,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,n4,dist,other)
 return body,encoded_chars,stats,lines
def f2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cL(data,alphabet_mode,line_size,eol)
def co(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ff(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gZ:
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
 back=bytes(out);again,_c,_s,_l=cL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mD(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=f2(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oh,u_count,x_count,octal_digit_count,
  j1,jE,oG,kO,max_line_len,mean_line_len
  ,mU,o1,rM)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oh,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mU,"other_body_chars":8*rM,"line_crlfs":8*len(eol)*
  oG,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q4
  else 8*len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=co(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"octal",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oh)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jE),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mU),("digit_distribution",o1),("other_body_chars",
  rM),("body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"octal_text":text,"escape_chars":j1,"octal_data":
  payload,"octal_encoded":ss}
do=("octalesc",)
def iY(byte,mode):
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
def f0(data,mode):
 return"".join(iY(byte,mode)for byte in data).encode("ascii")
def g6(mode):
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
def ng(raw,mode):
 mE=mode in do;dist=[0]*(8 if mE else 16);ent=0
 first= -1;dollar=0;quote=0;no=0;u_count=0;x_count=0;j6=0;n4=0
 pat=g6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);no+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-no-u_count-x_count-j6-n4
 return(dollar,quote,no,u_count,x_count,j6,ent,first,
  n4,tuple(dist),other)
def eb(data,mode,line_size,eol):
 raw=f0(data,mode)
 (dollar,quote,no,u_count,x_count,j6,ent,first,n4,
  dist,other)=ng(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iY(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,no,u_count,x_count,j6,ent,first,
  oG,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,n4,dist,other)
 return body,encoded_chars,stats,lines
def iX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eb(data,alphabet_mode,line_size,eol)
def dx(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=g6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in do:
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
 back=bytes(out);again,_c,_s,_l=eb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qz(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=iX(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oh,u_count,x_count,octal_digit_count,
  j1,jE,oG,kO,max_line_len,mean_line_len
  ,mU,o1,rM)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oh,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mU,"other_body_chars":8*rM,"line_crlfs":8*len(eol)*
  oG,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q4
  else 8*len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=dx(hZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"hex",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oh)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jE),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mU),("digit_distribution",o1),("other_body_chars",
  rM),("body_chars",lx))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"hex_text":text,"escape_chars":j1,"hex_data":
  payload,"hex_encoded":ss}
fR=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
b0=("octalesc",)
def fb(byte,mode):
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
def dr(data,mode):
 return"".join(fb(byte,mode)for byte in data).encode("ascii")
def d5(mode):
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
def e9(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def g1(raw,mode):
 jn=mode in fR;mE=mode in b0
 if jn:
  dist=[0]*2
 elif mE:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;no=0;zero_count=0;x_count=0
 j6=0;n4=0;hG=0;pat=d5(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=e9(m,mode);b_count+=token.count(98)
   no+=token.count(92);x_count+=token.count(120)
   if jn:
    hG+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-no-zero_count-x_count-j6\
  -n4
 return(b_count,one_count,no,zero_count,x_count,j6,ent,
  first,n4,tuple(dist),other,hG)
def cl(data,mode,line_size,eol):
 raw=dr(data,mode)
 (b_count,one_count,no,zero_count,x_count,j6,ent,first,
  n4,dist,other,hG)=g1(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fb(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,no,zero_count,x_count,j6,ent,
  first,oG,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,n4,dist,other,hG)
 return body,encoded_chars,stats,lines
def fa(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cl(data,alphabet_mode,line_size,eol)
def b1(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d5(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=e9(m,mode)
   if mode in fR:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b0:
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
 back=bytes(out);again,_c,_s,_l=cl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jm(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=fa(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oh,zero_count,x_count,octal_digit_count,
  j1,jE,oG,kO,max_line_len,mean_line_len
  ,mU,o1,rM,binary_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oh,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mU,"other_body_chars":8*rM,
  "line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q4 else 8*len(jO),"footer_crlf":0 if
  q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=b1(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"binary",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oh),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jE),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mU),(
  "digit_distribution",o1),("other_body_chars",rM),(
  "body_chars",lx),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"binary_text":text,"escape_chars":j1,"binary_data"
  :payload,"binary_encoded":ss}
eS=("primary","boundary","check","minimal","chrprint")
bM=("primary","boundary","check","minimal","chrprint",
 "dent")
bE=("binesc",)
bN=("octalesc",)
def ea(byte,mode):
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
def cI(data,mode):
 return"".join(ea(byte,mode)for byte in data).encode("ascii"
  )
def du(mode):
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
def d8(m,mode):
 return m.group(1)
def fV(raw,mode):
 hT=mode in bM;jn=mode in bE
 mE=mode in bN
 if hT:
  dist=[0]*10
 elif jn:
  dist=[0]*2
 elif mE:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;no=0;binary_digit_count=0
 x_count=0;j6=0;n4=0;pat=du(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=d8(m,mode);d_count+=token.count(100)
   no+=token.count(92);x_count+=token.count(120)
   if hT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jn:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-no-binary_digit_count-x_count\
  -j6-n4
 total_digit_count=decimal_digit_count+binary_digit_count+j6+n4
 return(d_count,decimal_digit_count,no,binary_digit_count,x_count,
  j6,ent,first,n4,tuple(dist),other,total_digit_count)
def b2(data,mode,line_size,eol):
 raw=cI(data,mode)
 (d_count,decimal_digit_count,no,binary_digit_count,x_count,
  j6,ent,first,n4,dist,other,total_digit_count)=fV(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ea(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,no,binary_digit_count,x_count,
  j6,ent,first,oG,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,n4,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def d9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b2(data,alphabet_mode,line_size,eol)
def bT(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=du(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=d8(m,mode)
   if mode in eS:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bE:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bN:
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
 back=bytes(out);again,_c,_s,_l=b2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hS(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=d9(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oh,binary_digit_count,x_count,
  octal_digit_count,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,
  total_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oh,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mU,"other_body_chars":8*
  rM,"line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q4 else 8*len(jO),
  "footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=bT(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"decimal",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oh),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jE),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mU),("digit_distribution",
  o1),("other_body_chars",rM),("body_chars",lx),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"decimal_text":text,"escape_chars":j1,
  "decimal_data":payload,"decimal_encoded":ss}
eZ=("primary","boundary","check","minimal","chrprint")
bR=("primary","boundary","check","minimal","chrprint")
bs=("descesc","dent")
bG=("binesc",)
bS=("octalesc",)
def ep(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dD(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def er(byte,mode):
 if mode=="minimal":
  return"\\t"+dD(byte)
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
  return"\\t"+ep(byte)
 return"\\t"+ep(byte)
def cQ(data,mode):
 return"".join(er(byte,mode)for byte in data).encode("ascii"
  )
def dE(mode):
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
def cx(m,mode):
 return m.group(1)
def ga(raw,mode):
 iJ=mode in bR
 hT=mode in bs
 jn=mode in bG;mE=mode in bS
 if iJ:
  dist=[0]*3
 elif hT:
  dist=[0]*10
 elif jn:
  dist=[0]*2
 elif mE:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;no=0;decimal_digit_count=0
 x_count=0;j6=0;n4=0;pat=dE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cx(m,mode)
   t_count+=token.count(116);no+=token.count(92);x_count+=token.count(120)
   if iJ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-no-decimal_digit_count\
  -x_count-j6-n4
 total_digit_count=ternary_digit_count+decimal_digit_count+j6+n4
 return(t_count,ternary_digit_count,no,decimal_digit_count,x_count
  ,j6,ent,first,n4,tuple(dist),other,total_digit_count)
def b8(data,mode,line_size,eol):
 raw=cQ(data,mode)
 (t_count,ternary_digit_count,no,decimal_digit_count,x_count,
  j6,ent,first,n4,dist,other,total_digit_count)=ga(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=er(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,no,decimal_digit_count,x_count
  ,j6,ent,first,oG,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,n4,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b8(data,alphabet_mode,line_size,eol)
def bW(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dE(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cx(m,mode)
   if mode in eZ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bG:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bS:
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
 back=bytes(out);again,_c,_s,_l=b8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iI(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=eq(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oh,decimal_digit_count,x_count,
  octal_digit_count,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,
  total_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oh,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mU,"other_body_chars":8*
  rM,"line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q4 else 8*len(jO),
  "footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=bW(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"ternary",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oh),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jE),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mU),("digit_distribution",
  o1),("other_body_chars",rM),("body_chars",lx),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"ternary_text":text,"escape_chars":j1,
  "ternary_data":payload,"ternary_encoded":ss}
cH=("primary","boundary","check","minimal","chrprint")
bl=("primary","boundary","check","minimal",
 "chrprint")
bf=("ternesc",)
be=("descesc","dent")
bj=("binesc",)
bm=("octalesc",)
def cq(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def b5(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bb(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ct(byte,mode):
 if mode=="minimal":
  return"\\q"+b5(byte)
 if mode=="ternesc":
  return"\\t"+bb(byte)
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
  return"\\q"+cq(byte)
 return"\\q"+cq(byte)
def bU(data,mode):
 return"".join(ct(byte,mode)for byte in data).encode(
  "ascii")
def b6(mode):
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
def bK(m,mode):
 return m.group(1)
def dA(raw,mode):
 eM=mode in bl
 iJ=mode in bf
 hT=mode in be
 jn=mode in bj
 mE=mode in bm
 if eM:
  dist=[0]*4
 elif iJ:
  dist=[0]*3
 elif hT:
  dist=[0]*10
 elif jn:
  dist=[0]*2
 elif mE:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;no=0;ternary_digit_count=0
 x_count=0;j6=0;n4=0;pat=b6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bK(m,mode)
   q_count+=token.count(113);no+=token.count(92);x_count+=token.count(120)
   if eM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hT:
    for c in digits:
     dist[c-48]+=1
   elif jn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-no-ternary_digit_count\
  -x_count-j6-n4
 total_digit_count=quaternary_digit_count+ternary_digit_count+j6\
  +n4
 return(q_count,quaternary_digit_count,no,ternary_digit_count,
  x_count,j6,ent,first,n4,tuple(dist),other,
  total_digit_count)
def bD(data,mode,line_size,eol):
 raw=bU(data,mode)
 (q_count,quaternary_digit_count,no,ternary_digit_count,x_count,
  j6,ent,first,n4,dist,other,total_digit_count)=dA(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ct(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,no,ternary_digit_count,
  x_count,j6,ent,first,oG,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bD(data,alphabet_mode,line_size,eol)
def bo(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=b6(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bK(m,mode)
   if mode in cH:
    value=int(digits,4)
   elif mode in bf:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bj:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bm:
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
 back=bytes(out);again,_c,_s,_l=bD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def eL(seq,line_size=64,alphabet_mode="primary",it
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=cr(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oh,ternary_digit_count,x_count,
  octal_digit_count,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,
  total_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oh,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mU,
  "other_body_chars":8*rM,"line_crlfs":8*len(eol)*oG,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q4 else 8*
  len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=bo(hZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"quaternary",data_mode,n,8*len(jU),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oh),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jE),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mU),("digit_distribution",
  o1),("other_body_chars",rM),("body_chars",lx),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"quaternary_text":text,"escape_chars":j1,
  "quaternary_data":payload,"quaternary_encoded":ss}
eX=("primary","boundary","check","minimal","chrprint")
bP=("primary","boundary","check","minimal","chrprint")
bg=("quatesc",)
br=("ternesc",)
bq=("descesc","dent")
bF=("binesc",)
bQ=("octalesc",)
def eh(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dB(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bc(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bp(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ek(byte,mode):
 if mode=="minimal":
  return"\\5"+dB(byte)
 if mode=="quatesc":
  return"\\q"+bc(byte)
 if mode=="ternesc":
  return"\\t"+bp(byte)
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
  return"\\5"+eh(byte)
 return"\\5"+eh(byte)
def cN(data,mode):
 return"".join(ek(byte,mode)for byte in data).encode("ascii"
  )
def dC(mode):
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
def cu(m,mode):
 return m.group(1)
def f4(raw,mode):
 iy=mode in bP
 eM=mode in bg
 iJ=mode in br
 hT=mode in bq
 jn=mode in bF;mE=mode in bQ
 if iy:
  dist=[0]*5
 elif eM:
  dist=[0]*4
 elif iJ:
  dist=[0]*3
 elif hT:
  dist=[0]*10
 elif jn:
  dist=[0]*2
 elif mE:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;no=0
 quaternary_digit_count=0;x_count=0;j6=0;n4=0
 pat=dC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cu(m,mode)
   if iy:
    five_count+=token.count(53)
   no+=token.count(92);x_count+=token.count(120)
   if iy:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    for c in digits:
     dist[c-48]+=1
   elif hT:
    for c in digits:
     dist[c-48]+=1
   elif jn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mE:
    j6+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n4+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-no-quaternary_digit_count\
  -x_count-j6-n4
 total_digit_count=senary_digit_count+quaternary_digit_count+j6+n4
 return(five_count,senary_digit_count,no,quaternary_digit_count,
  x_count,j6,ent,first,n4,tuple(dist),other,
  total_digit_count)
def b7(data,mode,line_size,eol):
 raw=cN(data,mode)
 (five_count,senary_digit_count,no,quaternary_digit_count,x_count,
  j6,ent,first,n4,dist,other,total_digit_count)=f4(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ek(byte,mode).encode("ascii")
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
 oG=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,no,quaternary_digit_count,
  x_count,j6,ent,first,oG,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n4,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def ej(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b7(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,oe):
 if not body:
  return b""if not oe else None
 p8=[];pos=0
 for idx,ln in enumerate(oe):
  sg=body[pos:pos+ln]
  if len(sg)!=ln:
   return None
  pos+=ln;p8.append(sg)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cu(m,mode)
   if mode in eX:
    value=int(digits,5)
   elif mode in bg:
    value=int(digits,4)
   elif mode in br:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bF:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bQ:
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
 back=bytes(out);again,_c,_s,_l=b7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ix(seq,line_size=64,alphabet_mode="primary",it=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=ej(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oh,quaternary_digit_count,x_count,
  octal_digit_count,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,
  total_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oh,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mU,
  "other_body_chars":8*rM,"line_crlfs":8*len(eol)*oG,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q4 else 8*
  len(jO),"footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=bV(hZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"quinary",data_mode,n,8*len(jU),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oh),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jE),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mU),("digit_distribution",o1),("other_body_chars",
  rM),("body_chars",lx),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"quinary_text":text,"escape_chars":j1,
  "quinary_data":payload,"quinary_encoded":ss}
def cA(seq,line_size=64,alphabet_mode="primary",
 it="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hh(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nu(v))if v else 0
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
  o4=(data_bits+7)//8;data_bytes=dict_bytes+o4
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o4*8-data_bits)).to_bytes(o4,"big")if o4 else b""
  else:
   sym=bytes(o4)
  payload=dictionary+sym;byte_pad=o4*8-data_bits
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
  jV=(f"-----begin {member_name}-----")
  jO=(f"-----end {member_name}-----")
 else:
  jV=(f"-----BEGIN {member_name}-----")
  jO=(f"-----END {member_name}-----")
 jU=jV.encode()+eol;jN=jO.encode()+eol
 ss,lx,stats,lines=bI(payload,
  alphabet_mode,line_size,eol)
 (r_count,dotriacontary_digit_count,oh,hentriacontary_digit_count,
  x_count,octal_digit_count,j1,jE,oG,kO,
  max_line_len,mean_line_len,mU,o1,rM,
  total_digit_count)=stats
 oE=len(lines)
 q4=container_mode in("no_header_footer","header_footer_excluded")
 lS=b""if q4 else jU
 lT=b""if q4 else jN;body=ss+(eol if lines else b"")
 text=lS+body+lT
 split={"header":0 if q4 else 8*len(jV),"header_crlf":0 if
  q4 else 8*len(eol),"r_chars":8*r_count,
  "dotriacontary_digit_chars":8*dotriacontary_digit_count,
  "backslash_chars":8*oh,"hentriacontary_digit_chars":8*
  hentriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mU,"other_body_chars":8*
  rM,"line_crlfs":8*len(eol)*oG,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q4 else 8*len(jO),
  "footer_crlf":0 if q4 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iv=data_bits;jT=total-iv;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q4:
   if not raw.startswith(jU):
    ok=False
   raw=raw[len(jU):]
   if not raw.endswith(jN):
    ok=False
   raw=raw[:len(raw)-len(jN)]if jN else raw
  hZ=raw
  if hZ!=body:
   ok=False
  iu=ba(hZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iu is None:
   ok=False;iu=b""
  lG=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iu)!=lG:
   ok=False
  if alphabet_mode=="check":
   if len(iu)<4:
    ok=False;iu=b""
   else:
    body,chk=(iu[:-4],iu[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iu=body
  if iu!=payload:
   ok=False
  if len(iu)!=data_bytes:
   ok=False
  fork=iu
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fK=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fK-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lw=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lw+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lw))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jT/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jT\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oJ=((0,n,"icosididary",data_mode,n,8*len(jU),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jV,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oE,len(jU),lx,oG,byte_pad,len
  (text),lx,oE,j1,len(jN),len(
  jN),len(text),line_size,data_mode,len(jU),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jV.encode()),tuple(jO.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jU)),("data_bytes",data_bytes),("lines",
  oE),("encoded_chars",lx),("line_breaks",oG),(
  "escape_count",j1),("text_bytes",len(text)),("r_count",r_count
  ),("dotriacontary_digit_count",dotriacontary_digit_count),(
  "backslase_count",oh),("hentriacontary_digit_count",
  hentriacontary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jE),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mU),("digit_distribution",o1),("other_body_chars",
  rM),("body_chars",lx),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jT,"preamble":jT,
  "payload":iv,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oJ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jT,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oG,"archive_pad_bytes":oG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oE,lx,oG,lx),
  "trailer_hex":(tuple(jN),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jU),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jU),"main_block":len
  (jU),"file_block":len(jU),"archive_block_bytes":len(
  jU)+len(jN),"dir_offset":len(jU),
  "dir_length":oE,"offsets":(len(jU),),"header_bytes":
  jU,"dotriacontary_text":text,"escape_chars":j1,
  "dotriacontary_data":payload,"dotriacontary_encoded":ss}
def bL(ids):
 key=tuple(ids)
 if key in eW:
  return eW[key]
 result=aM(list(ids));eW[key]=result
 return result
def aM(ids):
 freq=jP(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dU(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cA(ids)
 bY=float(cA(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dm=float(cA(ids,alphabet_mode=
  "triacontesc")["total"])
 cC=float(cA(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dh=float(cA(ids,alphabet_mode=
  "octaicosesc")["total"])
 cE=float(cA(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dc=float(cA(ids,alphabet_mode=
  "hexaicosesc")["total"])
 cG=float(cA(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bZ=float(cA(ids,alphabet_mode=
  "icositetresc")["total"])
 cF=float(cA(ids,alphabet_mode=
  "icositriesc")["total"])
 dd=float(cA(ids,alphabet_mode=
  "icosididesc")["total"])
 de=float(cA(ids,alphabet_mode=
  "icosihenesc")["total"])
 gv=float(cA(ids,alphabet_mode="icosaesc")[
  "total"])
 cY=float(cA(ids,alphabet_mode="enneaesc")
  ["total"])
 dS=float(cA(ids,alphabet_mode="octaesc")[
  "total"])
 da=float(cA(ids,alphabet_mode="heptaesc")
  ["total"])
 dL=float(cA(ids,alphabet_mode="hexaesc")[
  "total"])
 di=float(cA(ids,alphabet_mode="pentaesc")
  ["total"])
 dl=float(cA(ids,alphabet_mode="tetraesc")
  ["total"])
 eO=float(cA(ids,alphabet_mode="triesc")[
  "total"])
 eA=float(cA(ids,alphabet_mode="duoesc")[
  "total"])
 fP=float(cA(ids,alphabet_mode="unesc")[
  "total"])
 io=float(cA(ids,alphabet_mode="nonesc")[
  "total"])
 fC=float(cA(ids,alphabet_mode="octesc")[
  "total"])
 eN=float(cA(ids,alphabet_mode="septesc")[
  "total"])
 iA=float(cA(ids,alphabet_mode="senesc")[
  "total"])
 gG=float(ix(ids)["total"])
 dV=float(eL(ids)["total"])
 gO=float(iI(ids)["total"])
 gf=float(hS(ids)["total"])
 hH=float(jm(ids)["total"])
 n5=float(qz(ids)["total"]);j7=float(mD(ids)["total"])
 ko=float(mP(ids)["total"])
 kb=float(mK(ids)["total"]);qE=float(sI(ids)["total"])
 nF=float(qc(ids)["total"]);l3=float(n3(ids)["total"])
 mX=float(pb(ids)["total"]);m3=float(pe(ids)["total"])
 mI=float(oM(ids)["total"]);oI=float(ri(ids)["total"])
 rm=float(tc(ids)["total"]);hE=float(jj(ids)["total"])
 pm=float(rW(ids)["total"])
 hz=float(je(ids)["total"])
 hB=float(jg(ids)["total"])
 hA=float(jf(ids)["total"])
 hD=float(ji(ids)["total"])
 hx=float(jc(ids)["total"])
 hy=float(jd(ids)["total"])
 hC=float(jh(ids)["total"])
 m7=float(pl(ids)["total"]);pk=float(rU(ids)["total"])
 pf=float(rR(ids)["total"]);n7=float(qB(ids)["total"])
 n6=float(qA(ids)["total"]);n1=float(qx(ids)["total"])
 pg=float(rS(ids)["total"]);oH=float(rh(ids)["total"])
 pr=float(rY(ids)["total"]);nm=float(pW(ids)["total"])
 od=float(qK(ids)["total"]);nn=float(pX(ids)["total"])
 nt=float(p4(ids)["total"]);oQ=float(rn(ids)["total"])
 pV=float(r7(ids)["total"]);lv=float(nE(ids)["total"])
 o7=float(rL(ids)["total"])
 iB=float(km(ids)["total"])
 pp=float(rX(ids)["total"]);m8=float(pq(ids)["total"])
 lV=float(n2(ids)["total"]);rV=float(tI(ids)["total"])
 jt=float(la(ids)["total"]);ov=float(qX(ids)["total"])
 fo=float(gb(ids,0.5)[0])if n else 0.0
 j3=float(mj(ids)["total"])
 mk=float(ot(ids)["total"]);mg=float(op(ids)["total"])
 oo=float(qT(ids)["total"]);mh=float(oq(ids)["total"])
 os=float(qV(ids)["total"])
 iE=float(kr(ids)["total"])
 on=float(qQ(ids)["total"]);m9=float(pt(ids)["total"])
 hJ=float(jr(ids)["total"])
 gg=float(hU(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sq=lA(ids)
 pm_c=s7(ids);gol=jR(ids);rans_c=oP(ids);tans_c=o6(ids)
 oc,_,_=h7(freq)
 l4=float(sum(f*oc[x]for x,f in freq.items()))
 gL=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sJ=n*h_bits;_,qS=sN(ids);bwt=p3(ids);ppm=rk(ids)
 ctw=qd(ids);rep=fG(ids);dmc=qj(ids)
 mm=float(ou(ids)["total"])
 iq=[("dotriacontary",b_lz),("hentriacontary",
  bY),("triacontary",dm),("enneaicosary"
  ,cC),("octaicosary",dh),("heptaicosary",
  cE),("hexaicosary",dc),("pentaicosary",
  cG),("icositetradary",bZ),(
  "icositridary",cF),("icosididary",dd),(
  "icosihenary",de),("icosary",gv),(
  "enneadecary",cY),("octodecary",dS),(
  "heptadecary",da),("hexadecary",dL),(
  "pentadecary",di),("tetradecary",dl),(
  "tridecary",eO),("duodecary",eA),("undecary",
  fP),("nonary",io),("octonary",fC),(
  "septenary",eN),("senary",iA),("quinary",
  gG),("quaternary",dV),("ternary",gO
  ),("decimal",gf),("binary",hH),("hex",n5),(
  "octal",j7),("shell",ko),("regex",kb),("js",
  qE),("css",nF),("hent",l3),("uesc",mX),(
  "utf7",m3),("puny",mI),("pct",oI),("qp",rm
  ),("base91",hE),("z85",pm),("base45",hz),(
  "base62",hB),("base58",hA),("base85",hD),
  ("base16",hx),("base32",hy),("base64",hC)
  ,("yenc",m7),("xxe",pk),("uue",pf),("hqx",
  n7),("hog",n6),("grp",n1),("wad",pg),("pak"
  ,oH),("zoo",pr),("arc",nm),("lha",od),(
  "arj",nn),("cab",nt),("rar",oQ),("ar",pV),(
  "cpio",lv),("tar",o7),("7z",iB),("zip",
  pp),("zlib",m8),("gzip",lV),("xz",rV),(
  "bzip2",jt),("lzx",ov),("lznt1",j3),("lzrw",
  mk),("lzjb",mg),("lzf",oo),("lzma",mh),(
  "lzo",os),("snappy",iE),("lz4",on),("zstd",
  m9),("brotli",hJ),("deflate",gg),("lzss",
  mm),("lzw",float(qW(ids)["total"])),("lz77",mm),(
  "adaptive_huffman",float(gc(ids))),("elias_delta",float(
  sq["totals"]["delta"])),("elias_gamma",float(sq["totals"][
  "gamma"])),("elias_omega",float(sq["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",l4),("shannon_length",gL),("fixed_length",
  float(n*nu(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",sJ),("arithmetic_terminated",sJ+2 if n
  else 0.0),("adaptive_arithmetic",fo),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",qS)]
 jw=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iq)
 elems=core["elements"];counts=core["counts"];oj=counts.get("literal",0)
 rep_n=0;lH=0;tv=oj;ih=core["archive_blocks"]
 fN=core["extra_n"];sd=core["chunks"]
 def o3(vals):
  return(r12(sV(vals)),r12(oA(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(s8(vals)))
 def nJ(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lm(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qM=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sL=sorted(qM,key=lambda r:(-r[1],repr(r[0])))[:10]
 mc=sorted(qM,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nu(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mR=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "r_chars",split["r_chars"]),("dotriacontary_digit_chars",split[
  "dotriacontary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("hentriacontary_digit_chars",split[
  "hentriacontary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 to=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];ju=[e[6]for e in elems]
 gF=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sJ),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tv,oj,rep_n,lH,sd,
  ih,fN,n,r12(ratio(tv,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lH,tv)),o3(ml_vals),o3(of_vals)
  ,o3(ju),nJ(ml_vals),nJ(of_vals),nJ
  (core["rep_slots"]),nJ([e[2]for e in elems]),mR,(core[
  "wlit"],core["chunk_size"],core["window"]),(sd,ih,
  fN),(tv,sd,n),tuple(sL),tuple(mc),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  to,lm((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lm((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sd,sd),("header_block",ih,sd),(
  "extra_block",fN,sd),("token",tv,tv),(
  "literal",oj,tv),("rep_match",rep_n,tv),(
  "explicit_match",lH,tv),("match",rep_n+lH,tv)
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
 kx=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 j9,prev=[],None
 for k in ks:
  pc=cA(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sm=(0.0,)*6
  else:
   sm=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  j9.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sm);prev=vals
 cd=(gF,jw,kx,tuple(
  j9))
 primary=per_token
 def ky(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cA(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lc(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 iK=[ky("line_76",line_size=76),ky("line_72",
  line_size=72),ky("no_wrapping",line_size=0),ky(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),ky
  ("minimal_dotriacontary",alphabet_mode="minimal"),ky(
  "hentriacontary_escape",alphabet_mode="hentriacontesc"),ky(
  "triacontary_escape",alphabet_mode="triacontesc"),ky(
  "enneaicosary_escape",alphabet_mode="enneaicosesc"),ky(
  "octaicosary_escape",alphabet_mode="octaicosesc"),ky(
  "heptaicosary_escape",alphabet_mode="heptaicosesc"),ky(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),ky(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),ky(
  "icositetradary_escape",alphabet_mode="icositetresc"),ky(
  "icositridary_escape",alphabet_mode="icositriesc"),ky(
  "icosididary_escape",alphabet_mode="icosididesc"),ky(
  "icosihenary_escape",alphabet_mode="icosihenesc"),ky(
  "icosary_escape",alphabet_mode="icosaesc"),ky(
  "enneadecary_escape",alphabet_mode="enneaesc"),ky(
  "octodecary_escape",alphabet_mode="octaesc"),ky(
  "heptadecary_escape",alphabet_mode="heptaesc"),ky(
  "hexadecary_escape",alphabet_mode="hexaesc"),ky(
  "pentadecary_escape",alphabet_mode="pentaesc"),ky(
  "tetradecary_escape",alphabet_mode="tetraesc"),ky(
  "tridecary_escape",alphabet_mode="triesc"),ky(
  "duodecary_escape",alphabet_mode="duoesc"),ky(
  "undecary_escape",alphabet_mode="unesc"),ky("nonary_escape",
  alphabet_mode="nonesc"),ky("octonary_escape",alphabet_mode=
  "octesc"),ky("septenary_escape",alphabet_mode="septesc"),
  ky("senary_escape",alphabet_mode="senesc"),ky(
  "quinary_escape",alphabet_mode="quinesc"),ky(
  "quaternary_escape",alphabet_mode="quatesc"),ky(
  "ternary_escape",alphabet_mode="ternesc"),ky("decimal_escape",
  alphabet_mode="descesc"),ky("decimal_entity",alphabet_mode=
  "dent"),ky("binary_escape",alphabet_mode="binesc"),ky
  ("hex_escape",alphabet_mode="hexesc"),ky("octal_escape",
  alphabet_mode="octalesc"),ky("shell_escape",alphabet_mode=
  "shellesc"),ky("regex_escape",alphabet_mode="regexesc"),
  ky("js_escape",alphabet_mode="jsesc"),ky("css_escape"
  ,alphabet_mode="cssesc"),ky("html_entity",alphabet_mode="hent"
  ),ky("chr_printable",alphabet_mode="chrprint"),ky(
  "checksum_double_sha256",alphabet_mode="check"),ky("lf",
  line_mode="lf"),ky("longer_label",label_mode="longer"),
  ky("no_header_footer",container_mode="no_header_footer"),
  ky("header_footer_excluded",container_mode=
  "header_footer_excluded"),ky("crlfs_excluded",container_mode=
  "crlfs_excluded"),ky("container_excluded",container_mode=
  "data_only"),ky("data_8bit",data_mode="byte8"),ky(
  "data_utf8_newline",data_mode="utf8"),ky("data_dictionary",
  data_mode="dictionary"),ky("reversed",list(reversed(ids))),
  ky("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),ky("hapax_removed",[x for x in ids if x not in hapax]),
  ky("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  iK.append(ky(f"cap_{cap_k}_overflow",lc(
   cap_k)))
 half=n//2
 s3=[ky("first_half",ids[:half]),ky("second_half",
  ids[half:]),ky("even_positions",ids[1::2]),ky(
  "odd_positions",ids[0::2])]
 if hapax:
  nM=hh(hapax)[0];qk=[x for x in ids if x!=nM]
 else:
  qk=list(ids)
 so=[]
 for x in ids:
  so.append(x)
  if x in hapax:
   so.append(x)
 kj=[ky("drop_one_hapax_type",qk),ky(
  "duplicate_hapax",so)]
 variants=(tuple(iK),tuple(s3),tuple(kj))
 sgt=tq(freq)if n else{"h":0.0,"p0":0.0}
 rE=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mM(freq)[0];katz_h=h9(freq)[0];jm_h=lD(jm_qs(freqs))
 kn_h,mkn_h,_=l9(freq);wb_h,pj,_=m5(freq)
 sv,rw,sd_b=ev(ids);huff_l=ratio(l4,n)
 oY=ratio(gL,n);sz=float(nu(v))if v>1 else 0.0
 i7=(gb(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qS,n)
 lz_c=len(mf(ids)["phrases"]);sP=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 s9=ratio(sum(ppm["escape_counts"].values()),n)
 sv=[("dotriacontary",ratio(b_lz,n)*ln2),("hentriacontary",ratio(
  bY,n)*ln2),("triacontary",ratio(dm,n)*
  ln2),("enneaicosary",ratio(cC,n)*ln2),("octaicosary",
  ratio(dh,n)*ln2),("heptaicosary",ratio(
  cE,n)*ln2),("hexaicosary",ratio(dc,n)*
  ln2),("pentaicosary",ratio(cG,n)*ln2),("icositetradary"
  ,ratio(bZ,n)*ln2),("icositridary",ratio(
  cF,n)*ln2),("icosididary",ratio(dd,n)*
  ln2),("icosihenary",ratio(de,n)*ln2),("icosary",ratio(
  gv,n)*ln2),("enneadecary",ratio(cY,n)*ln2),(
  "octodecary",ratio(dS,n)*ln2),("heptadecary",ratio(
  da,n)*ln2),("hexadecary",ratio(dL,n)*ln2),
  ("pentadecary",ratio(di,n)*ln2),("tetradecary",ratio(
  dl,n)*ln2),("tridecary",ratio(eO,n)*ln2),(
  "duodecary",ratio(eA,n)*ln2),("undecary",ratio(
  fP,n)*ln2),("nonary",ratio(io,n)*ln2),("octonary"
  ,ratio(fC,n)*ln2),("septenary",ratio(eN,n)*ln2
  ),("senary",ratio(iA,n)*ln2),("quinary",ratio(gG,n
  )*ln2),("quaternary",ratio(dV,n)*ln2),("ternary",ratio(
  gO,n)*ln2),("decimal",ratio(gf,n)*ln2),("binary",
  ratio(hH,n)*ln2),("hex",ratio(n5,n)*ln2),("octal",
  ratio(j7,n)*ln2),("shell",ratio(ko,n)*ln2),("regex",
  ratio(kb,n)*ln2),("js",ratio(qE,n)*ln2),("css",ratio(
  nF,n)*ln2),("hent",ratio(l3,n)*ln2),("uesc",ratio(
  mX,n)*ln2),("utf7",ratio(m3,n)*ln2),("puny",ratio(
  mI,n)*ln2),("pct",ratio(oI,n)*ln2),("qp",ratio(rm,
  n)*ln2),("base91",ratio(hE,n)*ln2),("z85",ratio(pm,n)*
  ln2),("base45",ratio(hz,n)*ln2),("base62",ratio(hB,
  n)*ln2),("base58",ratio(hA,n)*ln2),("base85",ratio(
  hD,n)*ln2),("base16",ratio(hx,n)*ln2),("base32",
  ratio(hy,n)*ln2),("base64",ratio(hC,n)*ln2),("yenc"
  ,ratio(m7,n)*ln2),("xxe",ratio(pk,n)*ln2),("uue",ratio(
  pf,n)*ln2),("hqx",ratio(n7,n)*ln2),("hog",ratio(n6
  ,n)*ln2),("grp",ratio(n1,n)*ln2),("wad",ratio(pg,n)*ln2),
  ("pak",ratio(oH,n)*ln2),("zoo",ratio(pr,n)*ln2),("arc",
  ratio(nm,n)*ln2),("lha",ratio(od,n)*ln2),("arj",ratio(
  nn,n)*ln2),("cab",ratio(nt,n)*ln2),("rar",ratio(oQ
  ,n)*ln2),("ar",ratio(pV,n)*ln2),("cpio",ratio(lv,n)*ln2),
  ("tar",ratio(o7,n)*ln2),("7z",ratio(iB,n)*ln2),("zip",
  ratio(pp,n)*ln2),("zlib",ratio(m8,n)*ln2),("gzip",ratio(
  lV,n)*ln2),("xz",ratio(rV,n)*ln2),("bzip2",ratio(
  jt,n)*ln2),("lzx",ratio(ov,n)*ln2),("lznt1",ratio(
  j3,n)*ln2),("lzrw",ratio(mk,n)*ln2),("lzjb",ratio(
  mg,n)*ln2),("lzf",ratio(oo,n)*ln2),("lzma",ratio(
  mh,n)*ln2),("lzo",ratio(os,n)*ln2),("snappy",ratio(
  iE,n)*ln2),("lz4",ratio(on,n)*ln2),("zstd",ratio(
  m9,n)*ln2),("brotli",ratio(hJ,n)*ln2),("deflate",
  ratio(gg,n)*ln2),("lzss",ratio(mm,n)*ln2),("lzw",
  ratio(qW(ids)["total"],n)*ln2),("lz77",ratio(mm,n)*ln2),(
  "adaptive_huffman",ratio(gc(ids),n)*ln2),("elias_delta",
  ratio(sq["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sq[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sq["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",s9),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sP),(
  "huffman",huff_l*ln2),("shannon_length",oY*ln2),("fixed_length",
  sz*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sJ+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  i7*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rE),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pj),("perks",hV(freqs,ratio(1,v))[0]),("laplace",
  hV(freqs,1.0)[0]),("jeffreys",hV(freqs,0.5)[0]),(
  "wolpert_wolf",hV(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",s0(freqs)["primary"])]+sv
 mJ={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tp=sd_b/ln2;entropy_comp=[]
 for label,val in sv:
  val_b=val if label in mJ else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tp)),r12(ratio(val_b-per_token,tp))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rw]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qe=nG=sj=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qe+=ratio(count,v)
  nG+=ratio(k*count,n)
  nZ=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sj+=nZ
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qR=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qR
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qe),r12(nG),r12(nZ),r12(sj),r12(qR),r12
   (cum_lz),r12(sV([occ_lengths[i]for i in idx])),r12(sV([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sj+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sV([occ_lengths[i
  ]for i in gt_idx])),r12(sV([first_pos[x]for x in gt]))))
 nD=(h_bits,per_token)
 hW=hh(x for x,f in freq.items()if f>=3);per_id=[]
 te,td={},{}
 for ident in hW:
  f=freq[ident];p=ratio(f,n);oW= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;s4=list(ids);s4.remove(ident)
  rP=[x for x in ids if x!=ident]
  def leave(seq):
   rC=jP(seq)
   hb=(dU(rC)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cA(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nD):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,q9=leave(s4);typ,rO=leave(rP)
  te[ident]=rO[1]-nD[1];td[ident]=q9[1]-nD[1]
  k5=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oW),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(k5),r12(ratio(k5,b_lz)))+occ+typ)
 if hW:
  np=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  r8=[hh(x for x in hW if test(te[x]))for
   test in np]
  nP=sorted(hW,key=lambda x:(-freq[x],repr(x)))
  ql=sorted(hW,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(te[x]),r12(td[x])
    )
  eligible=(len(hW),stats4([te[x]for x in hW]),
   stats4([td[x]for x in hW]),[(len(bd),bd)for bd in
   r8],[entry(x)for x in nP[:10]],[entry(x)for x in ql[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oA(vals)),r12(s8(vals))]
  bands={"above_mean":hh(x for x,f in freq.items()if f*v>n),
   "at_mean":hh(x for x,f in freq.items()if f*v==n),
   "below_mean":hh(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"dotriacontary":cd,"primary":r12
  (primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mW(ids):
 freq=jP(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nK():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jA():
 out=[]
 for text in nK():
  out+=re.findall(r"analyze_results identifier-dotriacontary-escape",text
   ,flags=re.IGNORECASE)
 return out
def ez():
 return sum(len(re.findall(r"identifier-dotriacontary-escape",t,flags=re.
  IGNORECASE))for t in nK())
def test_analyze_results_identifier_dotriacontary_escape_total():
 ids=dg();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_dotriacontary_escape_maximum():
 ids=dg()
 assert max(jP(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hw(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_dotriacontary_escape_minimum():
 ids=dg()
 assert min(jP(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hw(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_dotriacontary_escape_plugin():
 tb=bL(dg())
 assert tb["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_dotriacontary_escape_primary():
 tb=bL(dg())
 assert tb["dotriacontary"]==EXPECTED_DOTRIACONTARY
 assert tb["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_DOTRIACONTARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","r_chars",
  "dotriacontary_digit_chars","backslash_chars",
  "hentriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==32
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_DOTRIACONTARY[1])==111
 assert EXPECTED_DOTRIACONTARY[1][0][0]=="dotriacontary"
 assert EXPECTED_DOTRIACONTARY[1][1][0]=="hentriacontary"
 assert EXPECTED_DOTRIACONTARY[1][2][0]=="triacontary"
 assert EXPECTED_DOTRIACONTARY[1][3][0]=="enneaicosary"
 assert EXPECTED_DOTRIACONTARY[1][4][0]=="octaicosary"
 assert EXPECTED_DOTRIACONTARY[1][5][0]=="heptaicosary"
 assert EXPECTED_DOTRIACONTARY[1][6][0]=="hexaicosary"
 assert EXPECTED_DOTRIACONTARY[1][7][0]=="pentaicosary"
 assert EXPECTED_DOTRIACONTARY[1][8][0]=="icositetradary"
 assert EXPECTED_DOTRIACONTARY[1][9][0]=="icositridary"
 assert EXPECTED_DOTRIACONTARY[1][10][0]=="icosididary"
 assert EXPECTED_DOTRIACONTARY[1][11][0]=="icosihenary"
 assert EXPECTED_DOTRIACONTARY[1][12][0]=="icosary"
 assert EXPECTED_DOTRIACONTARY[1][13][0]=="enneadecary"
 assert EXPECTED_DOTRIACONTARY[1][14][0]=="octodecary"
 assert EXPECTED_DOTRIACONTARY[1][15][0]=="heptadecary"
 assert EXPECTED_DOTRIACONTARY[1][16][0]=="hexadecary"
 assert EXPECTED_DOTRIACONTARY[1][17][0]=="pentadecary"
 assert EXPECTED_DOTRIACONTARY[1][18][0]=="tetradecary"
 assert EXPECTED_DOTRIACONTARY[1][19][0]=="tridecary"
 assert EXPECTED_DOTRIACONTARY[1][20][0]=="duodecary"
 assert EXPECTED_DOTRIACONTARY[1][21][0]=="undecary"
 assert EXPECTED_DOTRIACONTARY[1][22][0]=="nonary"
 assert EXPECTED_DOTRIACONTARY[1][23][0]=="octonary"
 assert EXPECTED_DOTRIACONTARY[1][24][0]=="septenary"
 assert EXPECTED_DOTRIACONTARY[1][25][0]=="senary"
 assert EXPECTED_DOTRIACONTARY[1][26][0]=="quinary"
 assert EXPECTED_DOTRIACONTARY[1][27][0]=="quaternary"
 assert EXPECTED_DOTRIACONTARY[1][28][0]=="ternary"
 assert EXPECTED_DOTRIACONTARY[1][29][0]=="decimal"
 assert EXPECTED_DOTRIACONTARY[1][30][0]=="binary"
 assert EXPECTED_DOTRIACONTARY[1][31][0]=="hex"
 assert EXPECTED_DOTRIACONTARY[1][32][0]=="octal"
 assert EXPECTED_DOTRIACONTARY[1][33][0]=="shell"
 assert EXPECTED_DOTRIACONTARY[1][34][0]=="regex"
 assert EXPECTED_DOTRIACONTARY[1][35][0]=="js"
 assert EXPECTED_DOTRIACONTARY[1][36][0]=="css"
 assert EXPECTED_DOTRIACONTARY[1][37][0]=="hent"
 assert EXPECTED_DOTRIACONTARY[1][38][0]=="uesc"
 assert EXPECTED_DOTRIACONTARY[1][39][0]=="utf7"
 assert EXPECTED_DOTRIACONTARY[1][40][0]=="puny"
 assert EXPECTED_DOTRIACONTARY[1][41][0]=="pct"
 assert EXPECTED_DOTRIACONTARY[1][42][0]=="qp"
 assert EXPECTED_DOTRIACONTARY[1][43][0]=="base91"
 assert EXPECTED_DOTRIACONTARY[1][44][0]=="z85"
 assert EXPECTED_DOTRIACONTARY[1][45][0]=="base45"
 assert EXPECTED_DOTRIACONTARY[1][46][0]=="base62"
 assert EXPECTED_DOTRIACONTARY[1][47][0]=="base58"
 assert EXPECTED_DOTRIACONTARY[1][48][0]=="base85"
 assert EXPECTED_DOTRIACONTARY[1][49][0]=="base16"
 assert EXPECTED_DOTRIACONTARY[1][50][0]=="base32"
 assert EXPECTED_DOTRIACONTARY[1][51][0]=="base64"
 assert EXPECTED_DOTRIACONTARY[1][52][0]=="yenc"
 assert EXPECTED_DOTRIACONTARY[1][53][0]=="xxe"
 assert EXPECTED_DOTRIACONTARY[1][54][0]=="uue"
 assert EXPECTED_DOTRIACONTARY[1][55][0]=="hqx"
 assert EXPECTED_DOTRIACONTARY[1][56][0]=="hog"
 assert EXPECTED_DOTRIACONTARY[1][57][0]=="grp"
 assert EXPECTED_DOTRIACONTARY[1][58][0]=="wad"
 assert EXPECTED_DOTRIACONTARY[1][59][0]=="pak"
 assert EXPECTED_DOTRIACONTARY[1][60][0]=="zoo"
 assert EXPECTED_DOTRIACONTARY[1][61][0]=="arc"
 assert EXPECTED_DOTRIACONTARY[1][62][0]=="lha"
 assert EXPECTED_DOTRIACONTARY[1][63][0]=="arj"
 assert EXPECTED_DOTRIACONTARY[1][64][0]=="cab"
 assert EXPECTED_DOTRIACONTARY[1][65][0]=="rar"
 assert EXPECTED_DOTRIACONTARY[1][66][0]=="ar"
 assert EXPECTED_DOTRIACONTARY[1][67][0]=="cpio"
 assert EXPECTED_DOTRIACONTARY[1][68][0]=="tar"
 assert EXPECTED_DOTRIACONTARY[1][69][0]=="7z"
 assert EXPECTED_DOTRIACONTARY[1][70][0]=="zip"
 assert EXPECTED_DOTRIACONTARY[1][71][0]=="zlib"
 assert EXPECTED_DOTRIACONTARY[1][72][0]=="gzip";assert prim[42][22][7][0]=="r_count"
 assert prim[42][22][8][0]=="dotriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="hentriacontary_digit_count"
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
 assert EXPECTED_DOTRIACONTARY[1][73][0]=="xz"
 for row in EXPECTED_DOTRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_DOTRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_dotriacontary_escape_prefix():
 rows=EXPECTED_DOTRIACONTARY[3];prim=EXPECTED_DOTRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_dotriacontary_escape_variants():
 tb=bL(dg())
 assert tb["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==61
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_dotriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_dotriacontary_escape_comp():
 tb=bL(dg())
 assert tb["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==144
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["dotriacontary",
  "hentriacontary","triacontary","enneaicosary","octaicosary",
  "heptaicosary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tb["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tb["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_dotriacontary_escape_spectrum():
 tb=bL(dg())
 assert tb["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_dotriacontary_escape_eligible():
 tb=bL(dg())
 assert tb["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_dotriacontary_escape_elig_ids():
 pZ=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pZ+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pZ)==EXPECTED_ELIGIBLE[0]
 assert len(set(pZ))==len(pZ);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pZ);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_dotriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 p2=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert p2==sorted(p2)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_dotriacontary_escape_summary():
 tb=bL(dg())
 assert tb["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_dotriacontary_escape_bands():
 tb=bL(dg())
 assert tb["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_dotriacontary_escape_top_shares():
 ids=dg();assert mW(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_dotriacontary_escape_top10():
 freq=jP(dg())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_dotriacontary_escape_bottom10():
 freq=jP(dg())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_dotriacontary_escape_dist():
 freq=jP(dg())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_dotriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sn(1)+gamma)<1e-9
 assert abs(rN(1)-math.pi**2/6)<1e-9;assert fz(5)=="00101"
 assert fv(5)=="01101";assert fD(4)=="101000"
 assert cn(1)==[0];assert cn(2)==[1]
 assert cn(3)==[0,0];assert cn(4)==[1,0]
 assert es(0)==8
 assert bI(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,
  0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0),0,0),[])
 assert bI(b"\x00","primary",64,b"\r\n")[0]==b"\\r00"
 assert bI(b"Hello","primary",64,b"\r\n")[0]==b"\\r28\\r35\\r3C"b"\\r3C\\r3F"
 assert bI(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\r00\\r7V"
 assert bI(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0
  ]==b"\\r0\\r1\\rA\\r7V"
 assert bI(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]==b"\\a00\\a9C"
 assert ba(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\a9D\r\n","heptaicosesc",64,b"\r\n"
  ,[4])is None
 assert bI(b"\x00\xff","hentriacontesc",64,b"\r\n")[0]\
  ==b"\\f00\\f87"
 assert ba(b"\\f00\\f87\r\n","hentriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bI(b"\x00\xff","triacontesc",64,b"\r\n")[0]==b"\\m00\\m8F"
 assert ba(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\m8G\r\n","triacontesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]==b"\\l00\\l8N"
 assert ba(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\l8O\r\n","enneaicosesc",64,b"\r\n"
  ,[4])is None
 assert bI(b"\x00\xff","octaicosesc",64,b"\r\n")[0]==b"\\j00\\j93"
 assert ba(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\j94\r\n","octaicosesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert ba(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\z9M\r\n","hexaicosesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert ba(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\yA6\r\n","pentaicosesc",64,b"\r\n"
  ,[4])is None
 assert bI(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert ba(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\kB0\r\n","icositetresc",64,b"\r\n"
  ,[4])is None
 assert bI(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert ba(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\gB3\r\n","icositriesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert ba(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\vBE\r\n","icosididesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert ba(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\wC4\r\n","icosihenesc",64,b"\r\n",
  [4])is None
 assert bI(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert ba(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4]
  )is None
 assert bI(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert ba(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4]
  )is None
 assert bI(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert ba(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert ba(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bI(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert ba(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert ba(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4]
  )is None
 assert bI(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert ba(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert ba(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bI(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert ba(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\p121\r\n","pentaesc",64,b"\r\n",[5
  ])is None
 assert bI(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert ba(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\q144\r\n","tetraesc",64,b"\r\n",[5
  ])is None
 assert bI(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert ba(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bI(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bI(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bI(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bI(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bI(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bI(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bI(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]\
  ==b"Hi&<>$'\\r2S\\r00"
 assert ba(b"\\r00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert ba(b"\\r28\\r35\r\n","primary",64,b"\r\n"
  ,[8])==b"He"
 assert ba(b"\\r7V\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert ba(b"\\r0a\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0b\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0c\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0d\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0e\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0f\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0g\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0h\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0i\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0j\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0k\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0l\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0m\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0n\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0o\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0p\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0q\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0r\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0s\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0t\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0u\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0v\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r80\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\rVV\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\r0W\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert ba(b"f00\r\n","primary",64,b"\r\n",[3])is None
 assert ba(b"\\r0\r\n","primary",64,b"\r\n",[3])is None
 assert ba(b"\\r0\\r1\\rA\\r7V\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert ba(b"\\r00\r\n","minimal",64,b"\r\n",[4])is None
 assert ba(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert ba(b"\\u000\\u212\r\n","unesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert ba(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert ba(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert ba(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert ba(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert ba(b"\\7514\r\n","septesc",64,b"\r\n",[5]
  )is None
 assert ba(b"\\t000000\\t100110\r\n","ternesc",64
  ,b"\r\n",[16])==b"\x00\xff"
 assert ba(b"\\t100111\r\n","ternesc",64,b"\r\n",
  [8])is None
 assert bI(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert ba(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bI(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert ba(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert ba(b"Hi&<>$'\\r2S\\r00\r\n","chrprint",64
  ,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert ba(b"\\r00 \r\n","primary",64,b"\r\n",[5]
  )is None
 assert ba(b"\\r00\t\r\n","primary",64,b"\r\n",[5
  ])is None
 assert ba(b"\xff\\n00\r\n","primary",64,b"\r\n",
  [5])is None
 nw=bI(b"foob","check",64,b"\r\n")
 ro=ba(nw[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nw[3]])
 assert ro[:4]==b"foob";assert len(ro)==8
 single=cA(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["dotriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["dotriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("r_count",single["data_bytes"])
 assert single["fields"][8]==("dotriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("hentriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cA(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cA(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qO=cA([f"x{i}"for i in range(70)])
 assert qO["chunks"]==1;assert qO["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"hentriacontesc"},{"alphabet_mode":"triacontesc"},{
  "alphabet_mode":"enneaicosesc"},{"alphabet_mode":"octaicosesc"},{
  "alphabet_mode":"heptaicosesc"},{"alphabet_mode":"hexaicosesc"},{
  "alphabet_mode":"pentaicosesc"},{"alphabet_mode":"icositetresc"},{
  "alphabet_mode":"icositriesc"},{"alphabet_mode":"icosididesc"},{
  "alphabet_mode":"icosihenesc"},{"alphabet_mode":"icosaesc"},{
  "alphabet_mode":"enneaesc"},{"alphabet_mode":"octaesc"},{
  "alphabet_mode":"heptaesc"},{"alphabet_mode":"hexaesc"},{
  "alphabet_mode":"pentaesc"},{"alphabet_mode":"tetraesc"},{
  "alphabet_mode":"triesc"},{"alphabet_mode":"duoesc"},{"alphabet_mode":
  "unesc"},{"alphabet_mode":"nonesc"},{"alphabet_mode":"octesc"},{
  "alphabet_mode":"septesc"},{"alphabet_mode":"senesc"},{"alphabet_mode":
  "quinesc"},{"alphabet_mode":"quatesc"},{"alphabet_mode":"ternesc"},{
  "alphabet_mode":"descesc"},{"alphabet_mode":"dent"},{"alphabet_mode":
  "binesc"},{"alphabet_mode":"hexesc"},{"alphabet_mode":"octalesc"},{
  "alphabet_mode":"shellesc"},{"alphabet_mode":"regexesc"},{
  "alphabet_mode":"jsesc"},{"alphabet_mode":"cssesc"},{"alphabet_mode":
  "hent"},{"alphabet_mode":"chrprint"},{"alphabet_mode":"check"},{
  "line_mode":"lf"},{"label_mode":"longer"},{"container_mode":
  "no_header_footer"},{"container_mode":"header_footer_excluded"},{
  "container_mode":"crlfs_excluded"},{"container_mode":"data_only"},{
  "data_mode":"byte8"},{"data_mode":"utf8"},{"data_mode":"dictionary"}):
  assert cA(seq,**kw)["decode_ok"]is True,kw
 assert ix(seq)["decode_ok"]is True
 assert eL(seq)["decode_ok"]is True
 assert iI(seq)["decode_ok"]is True
 assert mP(seq)["decode_ok"]is True
 assert mK(seq)["decode_ok"]is True;assert sI(seq)["decode_ok"]is True
 assert qc(seq)["decode_ok"]is True;assert n3(seq)["decode_ok"]is True
 assert oM(seq)["decode_ok"]is True;assert ri(seq)["decode_ok"]is True
 assert jj(seq)["decode_ok"]is True;assert rW(seq)["decode_ok"]is True
 assert je(seq)["decode_ok"]is True
 assert je(seq)["decode_ok"]is True
 assert jg(seq)["decode_ok"]is True;assert rS(seq)["decode_ok"]is True
 assert rh(seq)["decode_ok"]is True;assert pW(seq)["decode_ok"]is True
 assert pX(seq)["decode_ok"]is True;assert p4(seq)["decode_ok"]is True
 assert rn(seq)["decode_ok"]is True;assert r7(seq)["decode_ok"]is True
 assert nE(seq)["decode_ok"]is True
 assert km(seq)["decode_ok"]is True;assert rX(seq)["decode_ok"]is True
 assert pq(seq)["decode_ok"]is True;assert n2(seq)["decode_ok"]is True
 assert tI(seq)["decode_ok"]is True;assert la(seq)["decode_ok"]is True
 assert qX(seq)["decode_ok"]is True;assert mj(seq)["decode_ok"]is True
 assert op(seq)["decode_ok"]is True;assert qT(seq)["decode_ok"]is True
 assert oq(seq)["decode_ok"]is True;assert qV(seq)["decode_ok"]is True
 assert kr(seq)["decode_ok"]is True;assert qQ(seq)["decode_ok"]is True
 assert pt(seq)["decode_ok"]is True
 assert jr(seq)["decode_ok"]is True
 assert hU(seq)["decode_ok"]is True
 assert ou(seq)["decode_ok"]is True;assert r6(seq)["decode_ok"]is True
 assert gc(seq)==r6(seq)["total"];empty=bL([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["dotriacontary"][3]==()
 rr=bL(["a"]*20);assert rr["eligible"][0]==1
 assert rr["plugin"][0]==0.0;assert rr["primary"]>0.0
 oB=["a","b","a","c","a","b"];mixed=bL(oB)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert s7(seq)["decode_ok"]is True
 assert jR(seq)["decode_ok"]is True
 assert o6(seq)["decode_ok"]is True;assert oP(seq)["decode_ok"]is True
 assert lA(seq)["decode_ok"]is True;assert qW(seq)["decode_ok"]is True
def test_analyze_results_identifier_dotriacontary_escape_first_last():
 ids=dg();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jA()==EXPECTED_DOC_ANCHORS
 assert ez()==EXPECTED_DOC_OCCURRENCES
