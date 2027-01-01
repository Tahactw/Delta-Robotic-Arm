"""Static parity contract (#9404): scripts/analyze_results.py identifier-enneaicosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_enneaicosary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_enneaicosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ENNEAICOSARY,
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
    bT,
    a4,
    af,
    aw,
    at,
    ah,
    ab,
    ag,
    au,
    av,
    aU,
    aq,
    aD,
    ar,
    aC,
    ax,
    ay,
    aL,
    aJ,
    aP,
    a0,
    aO,
    aK,
    a1,
    aV,
    aE,
    aW,
    aT,
    aZ,
    a5,
    bJ,
    bz,
    ac,
    an,
    ak,
    ae,
    aa,
    ad,
    al,
    am,
    aQ,
    ai,
    aA,
    aj,
    az,
    ao,
    ap,
    aI,
    aF,
    aN,
    aX,
    aM,
    aH,
    aY,
    aR,
    aB,
    aS,
    bL,
    bu,
    bA,
    bf,
    cb,
    bb,
    bK,
    a9,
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
def c6():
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
def jD(ids):
 return Counter(ids)
def hj(ids,target):
 return sorted(x for x,f in jD(ids).items()if f==target)
def on(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sJ(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sV(vals):
 if not vals:
  return 0.0
 mu=sJ(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sJ(vals)),r12(on(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dJ(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sb(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rB(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sO(freqs,n=None,v=None,js=None,n7=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if n7 is None:
  n7=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,n7):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sb(big_a+1)-sum(((f+a)/big_a)*sb(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sF=rows[0]if rows else None
 for r in rows:
  if sF is None or r["w"]>sF["w"]:
   sF=r
 return{"rows":rows,"primary":primary,"map":sF,"n":n,"v":v}
iA=0.5772156649015328606
def dy(k):
 qk=sum(1/j for j in range(1,k));psi_k= -iA+qk
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qp=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qp
def dC(freq):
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
def ej(ids):
 freq=jD(ids);n,v=len(ids),len(freq)
 lm=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 j2=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lm],[(label,0.0)for label in
   j2],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dJ(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sS=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dy(f))for f in freq.
  values())
 pX=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pX*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qD=0.0
  for ident,f in freq.items():
   s4=dict(freq);s4[ident]-=1;qD+=(f/n)*dJ(s4)
  nY=n*h-(n-1)*qD
 else:
  nY=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sj=[("miller_madow",h+corr),("panzeri_treves",sS),(
  "grassberger",grassberger),("hausser_strimmer",dC(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nY)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tb=sum(1 for f in freq.values()if f>10)
 r7=sum(1 for f in freq.values()if 2<=f<=10)
 k0=(tb+r7/theta if theta>0 else float(v))
 if pX>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pX*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pX+v1/pX*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jG=(v/pX if pX>0 else float(v))
 rk=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",k0),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jG),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sj,rk,sd_b
def hJ(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sb(big_a+1)-sum(((f+beta)/big_a)*sb(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gI(freqs,s5):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or s5>=1:
  return 0.0
 return-sum((1-s5)*(f/n)*math.log((1-s5)*(f/n))for f in freqs)
def tu(freqs,s5,split):
 base=gI(freqs,s5)
 if s5>0 and split>0:
  return base+s5*math.log(split/s5)
 return base
def mR(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);s5=v1/(n+v1)if n+v1>0 else 0.0
 return(gI(freqs,s5),tu(freqs,s5,v1),s5)
def lq(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jm(ps,qs):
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
def kn_qs(freqs,p5=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=p5*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-p5,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gp(freq):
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
 _,_,_,_,c1,c2,c3=gp(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lV(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lq(qs),lq(qms),lam
def hW(freq):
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
def lU(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lq(jm_qs(freqs)),hW(freq))
def qt(freq,oW=5,p5=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oW for f in freqs];r8=n if n_q is None else n_q
 qs=[(f-p5)/r8 if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);s5=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tg=sum(u for u,s in zip(lower,seen)if not s)
  alpha=s5/tg if tg else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lq(qs),"alpha":alpha,"r":s5,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hV(freq):
 raw=qt(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oW=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oW for f in freqs];r8=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/r8 if s and r8 else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lq(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mA(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fx(freq,kmax=10,rH=False,use_z=True,kd=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qW=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qW):
  q=qW[idx-1]if idx else 0;t=(qW[idx+1]if idx+1<len(qW)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qW if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kd is not None:
  b=kd;a=sJ([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rH else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sJ(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oL(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def te(freq,kmax=10,rH=False,use_z=True,kd=None,
 s5=None,p5="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fx(freq,kmax=kmax,rH=
  rH,use_z=use_z,kd=kd)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if s5 is None else s5
 def qh(k):
  if p5=="none":
   return float(k)
  if p5=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oL(k,b)
 fstars=[qh(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lq(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def ka(freq):
 raw=te(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dF(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hT(tv):
 items=sorted(tv.items())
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
def b3(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def ip(freq):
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
def ev(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hT(freq);h_bits=dJ(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fZ(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def ni(x):
 return math.ceil(math.log2(x))if x>1 else 0
def l3(seq):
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
def sB(seq,mQ=None):
 parse=l3(seq);v=(len(set(seq))if mQ is None else mQ)
 literal=ni(max(v,1))
 bits=sum(ni(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=ni(max(parse["dict_size"],1))
 return parse,float(bits)
def sC(seq):
 n=len(seq);freq=jD(seq)
 h_bits=(dJ(freq)/math.log(2)if n else 0.0);parse,bits=sB(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mG(x):
 return(1,x)if isinstance(x,str)else(0,x)
def j8(seq):
 sent="__sentinel__";sX=set(seq)
 while sent in sX:
  sent+="_"
 return sent
def iv(ranks):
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
def cn(ranks):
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
def mk(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def ta(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def b4(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pQ(seq,gy="first",qQ=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mG)
 if gy=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cn([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=j8(seq);ext=seq+[sent]
  if gy=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iv([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=ta(last)
 if qQ is not None:
  h8=list(qQ)
 elif sent is not None:
  h8=[sent]+alphabet
 else:
  h8=alphabet
 mtf=mk(last,h8)
 h_mtf_bits=b4(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=b4(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 no=[];idx=primary_index
 for _ in range(m):
  no.append(last[idx]);idx=lf[idx]
 s3=no[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  s3==ext,}
def q6(seq,om=2,method="C",mN=True,qO=None):
 seq=list(seq);n=len(seq);tq=len(set(seq))
 tr=(tq if qO is None else qO)
 contexts={o:{}for o in range(om+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jW=None
  for order in range(om,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();r4=contexts[order].get(ctx)
   if not r4:
    escape_counts[order]+=1
    continue
   total=sum(r4.values());distinct=len(r4);c=r4.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jW=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jW is None:
   jW= -1;prob*=(1/tr if tr>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jW)
  if mN or jW<0:
   top=om
  else:
   top=jW
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   r4=contexts[order].setdefault(ctx,Counter());r4[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def n8(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def p1(seq,ol=2,alpha=0.5,prior=0.5,kU=None):
 seq=list(seq);n=len(seq);tq=len(set(seq))
 tp=(tq if kU is None else kU);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sN(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(ol,t)+1)]
  for ctx in path:
   sN(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tp)if tp>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  j3=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tp>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tp))
  nl=None;nk=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==ol:
    new_pw=node["log_pe"]
   else:
    if nl is not None:
     node["sum_child"]+=(nk-nl)
    new_pw=n8(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nl,nk=old_pw,new_pw
  delta=nodes[()]["log_pw"]-j3;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qT(node,depth,ol=2,prior=0.5):
 if depth==ol:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def j0(seq,tie="min_repr",la="overlap",oW=2,cap=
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
  if la=="nonoverlap":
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
  if best<oW:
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
def f7(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return f7(a,rules)+f7(b,rules)
def fu(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=j0(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*ni(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def p7(seq,alpha0=0.5,oW=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oq(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oq(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  co=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oW and(not guard or co>st["tc"][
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
def oB(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def g4(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pr(freq,m,alloc="primary"):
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
def oD(seq,m=None,alloc="primary",fc="asc",sn=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jD(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fc=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=g4(freq)
 q=pr(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 ot=(list(range(n))if sn else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in ot:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sd=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sd+math.log2(x_final)
 else:
  total_bits=float(8*(sd+flush))
 stack=list(emitted);dstate=x_final;decoded=[];ru=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   ru[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=ru[slot]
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
 qd=list(reversed(seq))if sn else list(seq)
 decode_ok=bool(ok and decoded==qd)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sd,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sd-len
  (stack),"decoded":decoded}
def g5(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oU(seq,table_l=None,alloc="primary",fc="asc",
 sn=False,end_state=None,it=None,spread=2654435761):
 seq=list(seq);freq=jD(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fc=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=g4(freq)
 q=pr(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=g5(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 ot=(list(range(n))if sn else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in ot:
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
 initial=cur;sd=sum(nb_by_pos)
 if it is None:
  it=r_bits
 total_bits=float(it+sd)if n else 0.0;stack=list(emitted)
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
 qd=list(reversed(seq))if sn else list(seq)
 decode_ok=bool(ok and decoded==qd and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sd,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sd if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gg(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gf(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gg(m)
 return q+1+(b-1 if rem<cutoff else b)
def et(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gg(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gv(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return g4(freq)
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
def jF(ids,oC="freq_desc",sm=None,unary="zeros_one"):
 ids=list(ids);freq=jD(ids);order=gv(ids,freq,oC)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sm is not None:
  m_star=sm
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gf(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gf(r,m_star)for r in occ_ranks]
 codewords={x:et(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gg(m_star);ok=True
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
def eq(v):
 return 2*(v.bit_length()-1)+1
def ep(v):
 fl=v.bit_length()-1
 return eq(fl+1)+fl
def er(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gb(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fm(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fh(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fm(fl+1)+suffix
def fq(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cr(v):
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
def fA(v):
 return"0"*(v-1)+"1"
iz=(("delta",fh,ep),("gamma",
 fm,eq),("omega",fq,er)
 ,("fibonacci",cr,gb),("unary",fA,
 lambda v:v))
def fL(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fK(bits,pos):
 head,pos=fL(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fM(bits,pos):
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
eD={"delta":fK,"gamma":fL,"omega":
 fM}
def lj(ids,oC="freq_desc",offset=0):
 ids=list(ids);freq=jD(ids);order=gv(ids,freq,oC)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iz:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=eD[label](bits,pos)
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
def ms(freq,limit=10,nZ=False,rx=False,
 fn=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else ni(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=g4(freq);rank={x:i for i,x in enumerate(asc)}
 def th(x):
  return-rank[x]if rx else rank[x]
 ti=[(freq[x],0,th(x),x)for x in asc]
 ti.sort(key=lambda t:(t[0],t[1],t[2]))
 if fn:
  queue=sorted(ti,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(ti)
 for _level in range(used,1,-1):
  q1=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];q1.append((a[0]+b[0],1,len(q1),(a,b)))
  merged=ti+q1
  merged.sort(key=lambda t:(t[0],-t[1]if nZ else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sU(ids,limit=10,**kw):
 ids=list(ids);freq=jD(ids)
 lengths,feasible,used=ms(freq,limit,**kw);codewords={}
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
pf="\uffffNYT"
def pq(counts,distinct,mn,jK,gk):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gk is not None:
   weight=counts.get(x,0)+(gk or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jK:
  heap.append((mn,0,pf,len(distinct),("leaf",pf)))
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
def ky(seq,bitstring,distinct,width,lS,mn,
 mz,gk):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  ss=(mz or gk is not None or len(counts)<v)
  root,_paths,rR=pq(counts,distinct,mn,ss,
   gk)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pf:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lS):
    return False,pos,len(bitstring)-pos
   symbol=lS[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rT(seq,mn=1.0,mz=False,jL="id_asc",
 kj=False,gH=False,gk=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kj:
  width=ni(v+1)
 else:
  width=ni(v)
 if jL=="first":
  lS=[]
  for x in seq:
   if x not in lS:
    lS.append(x)
 else:
  lS=list(distinct)
 qo={x:i for i,x in enumerate(lS)};counts={};rows=[];ne=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  j4=x in counts;hE=counts.get(x,0)
  if gH:
   counts[x]=hE+1
  ss=(mz or gk is not None or len(counts)<v)
  _root,paths,rR=pq(counts,distinct,mn,ss,
   gk)
  if j4:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gk is not None or j4 or gH:
   code=paths[x]
   if j4:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qV=paths[pf];fixed=format(qo[x],"b").zfill(width)if width else""
   code=qV+fixed;split[0]+=len(qV);split[1]+=width
  if not j4:
   first_bits[x]=len(code)
  cum+=len(code);ne.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,j4,hE,code,len(code),cum))
  if not gH:
   counts[x]=hE+1
 bitstring="".join(ne)
 gj=(mz or gk is not None or len(counts)<v)
 _root,final_paths,final_depths=pq(counts,distinct,mn,
  gj,gk)
 if gH:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=ky(seq,bitstring,distinct,width,
   lS,mn,mz,gk)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def f0(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=ni(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sq=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pf,v,nyt))
  sq(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pU=c1 or c2
   if pU:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pU))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kK(seq,i,window,max_len,overlap,kg):
 n=len(seq);pO,best_d=0,0;sH=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sH if overlap else min(sH,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pO or(kg and ell==pO and ell>0):
   pO,best_d=ell,d
   if pO==sH and not kg:
    break
 return pO,best_d
def og(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kg=False,hX=True,mg=True,gn=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=ni(v)if v>1 else 0;lZ=(1 if hX else 0)+width
 nu=ni(window)if window>1 else 0
 qv=ni(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,rQ=kK(seq,i+1,window,max_len,overlap,kg
    )
   if qa>=ell+1:
    hL=True
  if hL:
   charge=lZ;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mg else 0)+nu+qv);cum+=charge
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
def gY(seq,order):
 freq=jD(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return g4(freq)
def l9(codes,initial,offset=0,cap=None,pS=None,mh=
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
  out.extend(cur);skip=(mh is not None and len(prev)>=mh)
  if not skip:
   if cap is not None and pS=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pS=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qK(seq,order="sorted",offset=0,cap=None,pS=None,
 mh=None,mS="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gY(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mh is not None and len(w)>=mh:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pS=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pS=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rS,sM in raw:
  if mS=="fixed_final":
   width=ni(max(2,final_size))
  elif mS=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,ni(vv))
  elif mS=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,ni(sM+1))
  else:
   width=max(1,ni(sM))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sM),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sM))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=l9([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pS=pS,mh=mh)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bW(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mO=limit if feasible else ni(m)
 order={x:i for i,x in enumerate(alphabet)}
 ti=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(ti)
 for _level in range(mO,1,-1):
  q1=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];q1.append((a[0]+b[0],1,len(q1),(a,b)))
  queue=sorted(ti+q1,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kB(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hI(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kg=False,header_mode="primary",jp=4,qM=15,
 qg=False,lF=False,pT=False,hZ=False,
 cU=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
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
 if pT:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bW(freq,alphabet,qM)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kB(lengths,alphabet)
  qB={x:codes[x]for x in ll_alphabet if x in codes}
  li={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qg:
   w_ll=ni(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bW(ll_freq,ll_alphabet,qM)
  if lF:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bW(dist_freq,dist_alphabet,qM)
  qB=kB(ll_lengths,ll_alphabet)
  li=kB(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pT:
  header=3+jp*len(alphabet)
 else:
  l0=(len(ll_alphabet)if cU is None else
   cU)
  header=(3+jp*l0+jp*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kV=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kV.append(qB[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kV.append(qB[("len",ell)])
   kV.append(li[arg])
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
 kV.append(qB[("eob",)]);bits="".join(kV)
 rev_ll={c:x for x,c in qB.items()}
 ri={c:x for x,c in li.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in ri),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in ri:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=ri[hit_d]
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
def dR(seq,pos,gc,mode):
 if mode=="single":
  return 0
 if gc:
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
  if gc:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b9(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jf(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kg=False,hD="primary",oH=4,jp=4
 ,header_mode="primary",qM=15,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hC=[];sT=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sT.append((start,arg))
  else:
   oO=sT[0][0]if sT else start
   hC.append((oO,list(sT),ell,arg));sT=[]
 if sT:
  hC.append((sT[0][0],list(sT),0,0))
 n_ctx=b9(hD);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gc=True
 for _start,lits,_ell,_d in hC:
  for pos1,sym in lits:
   ctx=dR(seq,pos1-1,gc,hD);gc=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bW(lit_freq[c],distinct,64 if qM is
  None else qM)for c in range(n_ctx)]
 n3=[kB(lit_lengths[c],distinct)for c in range(n_ctx)]
 nn=sorted({(len(lits),ell)for _s,lits,ell,_d in hC})
 cmd_alphabet=nn+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hC:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bW(cmd_freq,cmd_alphabet,64 if qM is
  None else qM)
 nm=kB(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oH)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oH;explicit=0;hA=[]
 for _s,_lits,ell,d in hC:
  if not ell:
   hA.append(None)
   continue
  if oH and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hA.append(sym)
  if oH:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oH]
 dist_lengths=bW(dist_freq,dist_alphabet,64 if qM
  is None else qM)
 li=kB(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jp*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kV=[]
 for idx,(start,lits,ell,d)in enumerate(hC,1):
  pair=(len(lits),ell);r1=cmd_lengths[pair];kV.append(nm[pair])
  qz=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qz.append(ln);kV.append(n3[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  p6=0
  if ell:
   sym_d=hA[idx-1];p6=dist_lengths[sym_d]
   kV.append(li[sym_d]);k9=start+len(lits)
   for j in range(ell):
    allocated[k9-1+j]+=(r1+p6)/ell
    covered_counts[seq[k9-1+j]]+=1
  charge=r1+sum(qz)+p6;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),r1,
   p6,tuple(qz),sum(qz),charge,payload))
  hF=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hF+=seq[cs-1:cs-1+ell]
  for x in set(hF):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kV.append(nm[("eob",)]);bits="".join(kV)
 s6={c:x for x,c in nm.items()}
 s7=[{c:x for x,c in codes.items()}for codes in n3]
 ri={c:x for x,c in li.items()}
 sG=max((len(c)for c in s6),default=0)
 sI=[max((len(c)for c in rev),default=0)for rev in s7]
 qN=max((len(c)for c in ri),default=0)
 def rb(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;p4=[];cM=True
 while True:
  sym,pos2=rb(s6,pos,sG)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hD=="single":
    ctx=0
   elif cM:
    base=0;ctx=(2*base+(len(decoded)%2)if hD=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hD=="primary":
     ctx=base
    elif hD=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cM=False;lit,pos2=rb(s7[ctx],pos,sI[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rb(ri,pos,qN)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(p4):
     ok=False
     break
    d=p4[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oH:
    p4=[d]+[x for x in p4 if x!=d];p4=p4[:oH]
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
def kD(tv,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tl=sum(tv.get(x,0)for x in alphabet)
 if rest<=0 or tl<=0:
  return q
 raw={x:rest*tv.get(x,0)/tl for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tv.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pe(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kg=False,oH=3,fse_l=4096,hY="fse",
 jp=4,header_mode="primary",qM=15,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rq=[];sT=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sT.append((start,arg))
  else:
   oQ=sT[0][0]if sT else start
   rq.append((oQ,list(sT),ell,arg));sT=[]
 if sT:
  rq.append((sT[0][0],list(sT),0,0))
 gl=[];jO=[]
 for _s,lits,_ell,_d in rq:
  for pos1,sym in lits:
   gl.append(pos1);jO.append(sym)
 lit_n=len(jO);lit_freq=Counter(jO);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kD(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,64 if qM is
   None else qM)
  for pos1,sym in zip(gl,jO):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jE=list(jO);fse_ok=True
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
   x=jO[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gl[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jE=[]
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
   jE.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jE==jO and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rq})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rq);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rq if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rq if ell);ring=[]
 ring_hits=[0]*oH;explicit=0;repeat_n=0;mC=[]
 for _s,_lits,ell,d in rq:
  if not ell:
   mC.append(None)
   continue
  if oH and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mC.append(sym)
  if oH:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oH]
 mq={s for s in mC if s}
 of_alphabet=([("R",k+1)for k in range(oH)if("R",k+1)in mq
  ]+sorted((s for s in mq if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mC if s)
 limit=64 if qM is None else qM
 ll_lengths=bW(ll_freq,ll_alphabet,limit)
 ml_lengths=bW(ml_freq,ml_alphabet,limit)
 of_lengths=bW(of_freq,of_alphabet,limit)
 qB=kB(ll_lengths,ll_alphabet)
 qP=kB(ml_lengths,ml_alphabet)
 qY=kB(of_lengths,of_alphabet)
 cR=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jp*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cR)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ro=0;ld=0;kV=[];jw=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rq,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mC[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jw
  if ell:
   k9=start+ll
   for j in range(ell):
    allocated[k9-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[k9-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;ld+=charge
  ro+=ll_len+ml_len+of_len;kV.append(qB[ll])
  if ell:
   kV.append(qP[ell]);kV.append(qY[of_sym])
  k7=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,k7,lit_nb,ll_len,ml_len,
   of_len,charge,ld))
  hF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hF+=seq[cs-1:cs-1+ell]
  for x in set(hF):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];ro+=eob_len;kV.append(qB[("eob",)])
 bits="".join(kV);payload=lit_bits+ro
 rev_ll={c:x for x,c in qB.items()};rev_ml={c:x for x,c in qP.items()}
 rev_of={c:x for x,c in qY.items()}
 def rb(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];n5=list(jE);pos=0;ok=fse_ok;p4=[]
 while ok:
  sym,pos2=rb(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(n5):
   ok=False
   break
  decoded.extend(n5[:ll]);n5=n5[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rb(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rb(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(p4):
    ok=False
    break
   d=p4[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oH:
   p4=[d]+[x for x in p4 if x!=d];p4=p4[:oH]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not n5 and pos==ro==len(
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
def qE(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kg=False,ia=16,hY="fixed",mJ=
 8,header_mode="primary",hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rq=[];sT=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sT.append((start,arg))
  else:
   oQ=sT[0][0]if sT else start
   rq.append((oQ,list(sT),ell,arg));sT=[]
 if sT:
  rq.append((sT[0][0],list(sT),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rq for _p,sym in lits)
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nJ(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ld=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rq,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nJ(ll);ml_ext=8*nJ(ell-4)if ell else 0
  qZ=ia if ell else 0
  charge=(mJ+ll_ext+ml_ext+qZ+lit_bits);ld+=charge
  split["token"]+=mJ;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qZ;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   k9=start+ll;per=(mJ+ll_ext+ml_ext+qZ)/ell
   for j in range(ell):
    allocated[k9-1+j]+=per;covered_counts[seq[k9-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mJ,lit_bits,ll_ext,ml_ext,
   qZ,charge,ld))
  hF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hF+=seq[cs-1:cs-1+ell]
  for x in set(hF):
   covering_counts[x]+=1
 payload=ld;decoded=[]
 n5=[sym for _s,lits,_e,_d in rq for _p,sym in lits];ok=True
 for _start,lits,ell,d in rq:
  ll=len(lits)
  if ll>len(n5):
   ok=False
   break
  decoded.extend(n5[:ll]);n5=n5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not n5)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ke(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kg=False,np="cheapest",hY="fixed",
 gr="primary",ry="primary",hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nC=[];sT=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sT.append((start,arg))
  else:
   if sT:
    nC.append((sT[0][0],list(sT),0,0));sT=[]
   nC.append((start,[],ell,arg))
 if sT:
  nC.append((sT[0][0],list(sT),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nC for _p,sym in lits)
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oT(ll):
  if ry=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jk(ell,d):
  if np=="copy2":
   return 24,"copy_2"
  if np=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gr!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ld=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nC,1):
  if lits:
   ll=len(lits);tag=8*oT(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ld+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ld))
   hF=[sym for _p,sym in lits]
  else:
   charge,label=jk(ell,d);ld+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ld))
   hF=seq[start-1:start-1+ell]
  for x in set(hF):
   covering_counts[x]+=1
 payload=ld;decoded=[]
 n5=[sym for _s,lits,_e,_d in nC for _p,sym in lits];ok=True
 for _start,lits,ell,d in nC:
  ll=len(lits)
  if ll>len(n5):
   ok=False
   break
  decoded.extend(n5[:ll]);n5=n5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not n5)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qJ(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kg=False,np="cheapest",hY="fixed",
 header_mode="primary",ry="primary",hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nC=[];sT=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sT.append((start,arg))
  else:
   if sT:
    nC.append((sT[0][0],list(sT),0,0));sT=[]
   nC.append((start,[],ell,arg))
 if sT:
  nC.append((sT[0][0],list(sT),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nC for _p,sym in lits)
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oT(ll):
  if ry=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jk(ell,d):
  if np=="medium":
   return 24,"medium_copy"
  if np=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lM=0
 if header_mode!="excluded":
  lM=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ld=0
 split={"header":lM//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lM//2}
 for idx,(start,lits,ell,d)in enumerate(nC,1):
  if lits:
   ll=len(lits);tag=8*oT(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;ld+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    ld))
   hF=[sym for _p,sym in lits]
  else:
   charge,label=jk(ell,d);ld+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,ld))
   hF=seq[start-1:start-1+ell]
  for x in set(hF):
   covering_counts[x]+=1
 payload=ld;decoded=[]
 n5=[sym for _s,lits,_e,_d in nC for _p,sym in lits];ok=True
 for _start,lits,ell,d in nC:
  ll=len(lits)
  if ll>len(n5):
   ok=False
   break
  decoded.extend(n5[:ll]);n5=n5[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lM+payload;ok=bool(ok and decoded==seq and not n5)
 return{"total":total,"header":lM,"preamble":lM,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oc(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kg=False,rc=4,hY="fixed",header_mode=
 "primary",hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lL=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ld=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];oG= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hF=[arg]
  else:
   d=arg;qw=ni(ell)
   if rc>0 and d in ring:
    oG=ring.index(d);charge=4+qw;split["rep_match"]+=charge
   else:
    oG= -1;charge=20+qw;split["explicit_match"]+=charge
   if rc>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rc:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hF=seq[start-1:start-1+ell]
  ld+=charge
  elements.append((idx,kind,start,ell,d,oG,charge,ld))
  for x in set(hF):
   covering_counts[x]+=1
 payload=ld;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lL+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lL,"preamble":lL,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qH(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kg=False,s8=32,hY="fixed",header_mode=
 "primary",oW=8,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<s8):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ld=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;ih=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+ih;split["control"]+=8;split["literal_payload"]+=ih
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hF=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,ld+charge))
  else:
   _k,start,d,ell=item
   if ell<=oW:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hF=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,ld+charge))
  ld+=charge
  for x in set(hF):
   covering_counts[x]+=1
 payload=ld;decoded=[];ok=True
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
def ob(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kg=False,block=8,hY="fixed",header_mode=
 "primary",match_charge=16,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;su=len(raw)
 blocks=(su+block-1)//block if su else 0;full_blocks=su//block
 partial_items=su%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ld=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jd=block if idx<=full_blocks*block else partial_items
  mf=8.0/jd if jd else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mf
   allocated[start]+=charge;hF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mf;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hF=seq[start:start+ell]
  ld+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ld if ld!=int(ld)else int(
   ld)))
  for x in set(hF):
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
def oe(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kg=False,block=8,hY="fixed",header_mode=
 "primary",match_charge=16,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hZ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kK(seq,i,window,max_len,overlap,kg)
  hL=ell<min_match
  if lazy and not hL and i+1<n:
   qa,_dn=kK(seq,i+1,window,max_len,overlap,kg)
   if qa>=ell+1:
    hL=True
  if hL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;su=len(raw)
 blocks=(su+block-1)//block if su else 0;full_blocks=su//block
 partial_items=su%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();ld=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jd=block if idx<=full_blocks*block else partial_items
  mf=8.0/jd if jd else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mf
   allocated[start]+=charge;hF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mf;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hF=seq[start:start+ell]
  ld+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),ld if ld!=int(ld)else int(
   ld)))
  for x in set(hF):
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
def gX(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def l6(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kg=False,block=8,hY="fixed",header_mode=
 "primary",match_charge=16,hZ=False,cS=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 width_v=max(1,ni(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hZ:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cS if cS else gX(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kK(chunk,i,eff_w,cap,overlap,kg);hL=ell<min_match
   if lazy and not hL and i+1<len(chunk):
    lb2=cS if cS else gX(i+1)
    qa,_dn=kK(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kg)
    if qa>=ell+1:
     hL=True
   if hL:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hY=="huffman":
  lit_lengths=bW(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 ey=[0]*len(chunks)
 for item in raw:
  ey[item[0]]+=1
 blocks=sum((c+block-1)//block for c in ey)
 full_blocks=sum(c//block for c in ey)
 partial_blocks=sum(1 for c in ey if c%block)
 partial_items=ey[-1]%block if ey else 0;pW=Counter()
 je=[];lT=[]
 for item in raw:
  ci=item[0];ii=pW[ci];pW[ci]+=1;bi=ii//block
  lT.append((ci,bi))
 jc=Counter(lT);block_starts=[];j5=set()
 for item,key in zip(raw,lT):
  if key not in j5:
   j5.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 ld=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 ft=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mf=8.0/jc[lT[idx-1]]
  hS=(16.0/ey[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mf+hS;allocated[start]+=charge
   hF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mf+hS
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hF=seq[start:start+ell]
  ft[ci]+=base;ld+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),ld if ld!=int(ld)else
   int(ld)))
  for x in set(hF):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rW=(ey[ci]+block-1)//block
  ft[ci]+=8*rW+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),ey[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),ft[ci])for ci in range(len(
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
def m4(of,ring,j1):
 if j1 and of in ring:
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
 if j1:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qL(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kg=False,j1=True,hY=
 "huffman",header_mode="primary",lx=0,hZ=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 qo={x:i for i,x in enumerate(distinct)}
 width_v=max(1,ni(v))if v>1 else 1
 kX=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kX):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hZ:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qo[block[i]],None
     ))
    i+=1
    continue
   ell,d=kK(block,i,window,max_len,overlap,kg)
   hL=ell<min_match
   if lazy and not hL and i+1<len(block):
    qa,_dn=kK(block,i+1,window,max_len,overlap,kg)
    if qa>=ell+1:
     hL=True
   if hL:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qo[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=m4(d,ring,j1);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 ex=[0]*len(kX)
 for item in raw:
  ex[item[0]]+=1
 h5=[];fo=[];block_headers=[]
 for bi in range(len(kX)):
  items=[r for r in raw if r[0]==bi];oj=Counter(r[9]for r in items)
  qx=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hT(oj);ll,_,_=hT(qx)
  h5.append(ml);fo.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oj)+4*len(qx))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();ld=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fr=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hY=="fixed":
   oi=width_v
  else:
   oi=h5[bi][sym]
  jM=fo[bi][ls]if ls is not None else 0
  lw=extra+(lx if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oi;split["length_tree"]+=jM
  split["extra_offset"]+=lw;i8=oi+jM+lw
  element_bases.append(i8)
  hS=(block_headers[bi]/ex[bi]if ex[
   bi]else 0.0)
  charge=i8+hS
  if kind=="literal":
   allocated[start]+=charge;hF=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hF=seq[start:start+ell]
  fr[bi]+=i8;ld+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),ld if ld!=int(
   ld)else int(ld)))
  for x in set(hF):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kX):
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
     if j1:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if j1:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),ex[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fr[bi])for bi in range(len(
  kX)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kX),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in h5),"length_distinct":sum(
  len(x)for x in fo),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def ca(s9):
 bits=bin(s9+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kY(seq,block_size=4096,tm=True,tn=True,to=True
 ,fv=False,group_size=50,header_mode="primary",jz=
 False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq))
 kX=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sK=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hR=0;ld=0.0;decoded=[];ok=True
 for bi,block in enumerate(kX):
  base=bi*block_size;fe=g4(set(block));sent=j8(block)
  if fv:
   alphabet=[sent]+fe
  else:
   alphabet=fe+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tm:
   ext=block+[sent];order=cn([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jl=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jl=[base+j for j in range(len(block))]
  if tn:
   mtf=mk(last,alphabet)
  else:
   mtf=[]
  sK.extend(mtf)
  eh=([ln for val,ln in ta(mtf)if val==0]if tn
   else[])
  zero_runs.extend(eh);coded=[]
  if tn:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and to:
     s9=1
     while j+s9<len(mtf)and mtf[j+s9]==0:
      s9+=1
     cover=tuple(range(j,j+s9))
     for sym in ca(s9):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=s9
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;ji=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;ji=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jz:
   width=max(1,ni(ji))if ji>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    ji)}
   mH=0
  else:
   lengths=bW(freq,list(range(ji)),20);mH=5
   q7=lengths[0]
   for sym in range(ji):
    mH+=1+2*abs(lengths[sym]-q7);q7=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(ji))
  groups= -(-len(coded)//group_size);hR+=groups;gx=3+15+groups
  jH=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  k8=sum(lengths[sym]for sym,_k,_c in coded)
  q0=(jH+gx+mH);block_headers.append(jH)
  block_overheads.append(q0);split["block_header"]+=jH
  split["selector"]+=gx;split["table_header"]+=mH
  split["coded"]+=k8
  per_block.append((bi,len(block),a_size,primary_index,len(
   eh),len(coded),groups,q0+k8))
  spread=(q0+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+q0/len(coded);ld+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),ld if ld!=int(ld)else
    int(ld)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oJ=set()
   for j in cover:
    pos=jl[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oJ.add(seq[pos])
   for x in oJ:
    covering_counts[x]+=1
  if tn:
   for j,v in enumerate(mtf):
    if v==0 and jl[j]is not None:
     covered_counts[seq[jl[j]]]+=1
  ti=[sym for sym,_k,_c in coded]
  if jz:
   bitstr="".join(format(sym,"b").zfill(width)for sym in ti)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kB(lengths,list(range(ji)))
   bitstr="".join(codes[sym]for sym in ti)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=ti or consumed!=k8:
   ok=False
  if tn:
   sL=[];sT=[]
   for sym in got:
    if sym==eob:
     break
    if to and sym in(0,1):
     sT.append(sym)
     continue
    if sT:
     s9=sum((d+1)*(1<<k)for k,d in enumerate(sT))
     sL.extend([0]*s9);sT=[]
    sL.append(0 if sym==0 else sym-1)
   if sT:
    s9=sum((d+1)*(1<<k)for k,d in enumerate(sT))
    sL.extend([0]*s9)
   lst=list(alphabet);qu=[]
   for idx in sL:
    x=lst[idx];qu.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qu=[alphabet[sym]for sym in got if sym!=eob]
  if tm:
   starts={}
   for pos,x in enumerate(sorted(qu,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qu:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   no=[];idx=primary_index
   for _ in range(len(qu)):
    no.append(qu[idx]);idx=lf[idx]
   s3=no[::-1];nf=s3[:-1]
   if s3!=ext:
    ok=False
  else:
   nf=qu
  if nf!=block:
   ok=False
  decoded.extend(nf)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kX),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sK,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hR,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def ef(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tw(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kg=False,rc=4,dw=
 False,da=True,k3="choice",container_mode=
 "primary",gm=2):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 wlit=max(1,ni(v))if v else 0
 k5=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;ld=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(k5):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kK(chunk,i,window,max_len,overlap,kg)
   hL=ell<min_match
   if lazy and not hL and i+1<m:
    qa,_dn=kK(chunk,i+1,window,max_len,overlap,kg)
    if qa>=ell+1:
     hL=True
   if hL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mJ=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gm+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qw=ni(ell)
    if rc>0 and arg in ring:
     slot=ring.index(arg);charge=4+qw;tkind="rep_match"
    else:
     slot= -1;charge=20+qw;tkind="explicit_match"
    if rc>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rc:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mJ+=charge
  props=8 if(da or ci==0)else 0;jQ=40+props
  h4=mJ+32;gF=24;fC=m*wlit
  if k3=="uncompressed":
   choice="uncompressed"
  elif k3=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jQ+h4<=gF+
    fC else"uncompressed")
  if dw or ci==0:
   reset="dict+state+props"
  elif da:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jH=jQ;ih=h4
  else:
   jH=gF;ih=fC;reset="uncompressed"
  chunk_headers+=jH;chunk_payloads+=ih
  tc=(gF+fC-jH-ih)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jH,ih,tc))
  counts[choice+"_chunk"]+=1;spread=jH/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lk=32/m
   for t in range(m):
    allocated[base+t]+=lk
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;ld+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ld))
    element_bases.append(charge);hF=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hF):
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
   ld+=ih
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    ih,ld))
   element_bases.append(ih)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 k1=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+k1)//8
  )
 varints=(ef(1),ef(unpadded),ef(n)
  )
 nX=8+sum(varints);lR=nX+(-nX)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":k1,"index":lR,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(k5),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eI=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dO=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dN=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dc=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dj(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eI)-1):
  if eI[idx]<=ml<eI[idx+1]:
   return(257+idx,eI[idx],dO[idx])
 return 285,258,0
def cy(of):
 of=min(max(of,1),32768)
 for idx in range(len(dN)-1):
  if dN[idx]<=of<dN[idx+1]:
   return(idx,dN[idx],dc[idx])
 return(29,dN[29],dc[29])
def m0(lengths):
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
def nQ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kg=False,kW="dynamic",container_mode="primary",
 jS=None,cT=0):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 wlit=max(1,ni(v))if v else 0
 if jS:
  chunks=[seq[i:i+jS]for i in range(0,n,jS)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ld=0;decoded=[];ok=True;qf=tuple(0 for _ in range(286))
 lC=tuple(0 for _ in range(30));qe=tuple(0 for _ in range(19))
 nL=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jS if jS else 0);m=len(chunk)
  fg=g4(set(chunk))
  sym_of={x:i for i,x in enumerate(fg)};raw=[]
  if kW=="stored":
   raw=[]
  elif kW=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kK(chunk,i,window,max_len,overlap,kg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qa,_dn=kK(chunk,i+1,window,max_len,overlap,kg
      )
     if qa>=ell+1:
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
    ll_freq[dj(ell)[0]]+=1;dist_freq[cy(arg)[0]]+=1
  if kW!="stored":
   ll_freq[256]+=1
  if kW in("dynamic","static"):
   h0=bW(ll_freq,list(range(286)),15)
   fi=bW(dist_freq,list(range(30)),15)
  elif kW=="fixed":
   h0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fi={x:5 for x in range(30)}
  else:
   h0={x:0 for x in range(286)};fi={x:0 for x in range(30)}
  sA=[h0[x]for x in range(286)]
  nw=[fi[x]for x in range(30)]
  if kW in("dynamic","static"):
   rle=m0(sA+nw);r0=Counter(sym for sym,_t,_e in rle)
   hz=bW(r0,list(range(19)),7)
   table=sum(hz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kW=="fixed":
   rle=[];hz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qf=tuple(sA);lC=tuple(nw)
   qe=tuple(hz[x]for x in range(19));nL=list(rle)
  mJ=0;mj=0;h6=0
  if kW=="stored":
   mJ=m*wlit;ld+=mJ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mJ,
    ld))
   element_bases.append(mJ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=h0[sym_of[arg]];mj+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dj(ell);dsym,_db,dextra=cy(arg)
     charge=(h0[lsym]+lextra+fi[dsym]+dextra);h6+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hF=chunk[start:start+ell]
     for x in set(hF):
      covering_counts[x]+=1
     for x in hF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mJ+=charge;ld+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ld))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qc=(0 if kW=="stored"else h0[256])
  if kW!="stored":
   ld+=qc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qc,
    ld))
   element_bases.append(qc);counts["eob"]+=1
  if kW=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mJ+qc))%8
  gzip_header=80+cT;trailer=64;gB=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gB=0
  h7=(gzip_header+block_header+gB+mJ+
   qc+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gB;split["tokens"]+=mJ;split["eob"]+=qc
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mj+h6,mj,h6
   ,gzip_header,block_header,gB,mJ,qc,padding,
   trailer,h7))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qf
  ,"dist_lengths":lC,"cl_lengths":qe,"rle":nL,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pb(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kg=False,kW="dynamic",container_mode="primary",
 jS=None,cT=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 wlit=max(1,ni(v))if v else 0
 if jS:
  chunks=[seq[i:i+jS]for i in range(0,n,jS)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 ld=0;decoded=[];ok=True;qf=tuple(0 for _ in range(286))
 lC=tuple(0 for _ in range(30));qe=tuple(0 for _ in range(19))
 nL=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jS if jS else 0);m=len(chunk)
  fg=g4(set(chunk))
  sym_of={x:i for i,x in enumerate(fg)};raw=[]
  if kW=="stored":
   raw=[]
  elif kW=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kK(chunk,i,window,max_len,overlap,kg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qa,_dn=kK(chunk,i+1,window,max_len,overlap,kg
      )
     if qa>=ell+1:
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
    ll_freq[dj(ell)[0]]+=1;dist_freq[cy(arg)[0]]+=1
  if kW!="stored":
   ll_freq[256]+=1
  if kW in("dynamic","static"):
   h0=bW(ll_freq,list(range(286)),15)
   fi=bW(dist_freq,list(range(30)),15)
  elif kW=="fixed":
   h0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fi={x:5 for x in range(30)}
  else:
   h0={x:0 for x in range(286)};fi={x:0 for x in range(30)}
  sA=[h0[x]for x in range(286)]
  nw=[fi[x]for x in range(30)]
  if kW in("dynamic","static"):
   rle=m0(sA+nw);r0=Counter(sym for sym,_t,_e in rle)
   hz=bW(r0,list(range(19)),7)
   table=sum(hz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kW=="fixed":
   rle=[];hz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qf=tuple(sA);lC=tuple(nw)
   qe=tuple(hz[x]for x in range(19));nL=list(rle)
  mJ=0;mj=0;h6=0
  if kW=="stored":
   mJ=m*wlit;ld+=mJ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mJ,
    ld))
   element_bases.append(mJ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=h0[sym_of[arg]];mj+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dj(ell);dsym,_db,dextra=cy(arg)
     charge=(h0[lsym]+lextra+fi[dsym]+dextra);h6+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hF=chunk[start:start+ell]
     for x in set(hF):
      covering_counts[x]+=1
     for x in hF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mJ+=charge;ld+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ld))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qc=(0 if kW=="stored"else h0[256])
  if kW!="stored":
   ld+=qc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qc,
    ld))
   element_bases.append(qc);counts["eob"]+=1
  if kW=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mJ+qc))%8
  zlib_header=16+cT;trailer=32;gB=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gB=0
  h7=(zlib_header+block_header+gB+mJ+
   qc+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gB;split["tokens"]+=mJ;split["eob"]+=qc
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mj+h6,mj,h6
   ,zlib_header,block_header,gB,mJ,qc,padding,
   trailer,h7))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qf
  ,"dist_lengths":lC,"cl_lengths":qe,"rle":nL,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rL(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kg=False,kW="dynamic",container_mode="primary",
 jS=None,cT=0):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 wlit=max(1,ni(v))if v else 0
 if jS:
  chunks=[seq[i:i+jS]for i in range(0,n,jS)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 ld=0;decoded=[];ok=True;qf=tuple(0 for _ in range(286))
 lC=tuple(0 for _ in range(30));qe=tuple(0 for _ in range(19))
 nL=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jS if jS else 0);m=len(chunk)
  fg=g4(set(chunk))
  sym_of={x:i for i,x in enumerate(fg)};raw=[]
  if kW=="stored":
   raw=[]
  elif kW=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kK(chunk,i,window,max_len,overlap,kg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qa,_dn=kK(chunk,i+1,window,max_len,overlap,kg
      )
     if qa>=ell+1:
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
    ll_freq[dj(ell)[0]]+=1;dist_freq[cy(arg)[0]]+=1
  if kW!="stored":
   ll_freq[256]+=1
  if kW in("dynamic","static"):
   h0=bW(ll_freq,list(range(286)),15)
   fi=bW(dist_freq,list(range(30)),15)
  elif kW=="fixed":
   h0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fi={x:5 for x in range(30)}
  else:
   h0={x:0 for x in range(286)};fi={x:0 for x in range(30)}
  sA=[h0[x]for x in range(286)]
  nw=[fi[x]for x in range(30)]
  if kW in("dynamic","static"):
   rle=m0(sA+nw);r0=Counter(sym for sym,_t,_e in rle)
   hz=bW(r0,list(range(19)),7)
   table=sum(hz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kW=="fixed":
   rle=[];hz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qf=tuple(sA);lC=tuple(nw)
   qe=tuple(hz[x]for x in range(19));nL=list(rle)
  mJ=0;mj=0;h6=0
  if kW=="stored":
   mJ=m*wlit;ld+=mJ
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mJ,
    ld))
   element_bases.append(mJ)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=h0[sym_of[arg]];mj+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dj(ell);dsym,_db,dextra=cy(arg)
     charge=(h0[lsym]+lextra+fi[dsym]+dextra);h6+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hF=chunk[start:start+ell]
     for x in set(hF):
      covering_counts[x]+=1
     for x in hF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mJ+=charge;ld+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     ld))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qc=(0 if kW=="stored"else h0[256])
  if kW!="stored":
   ld+=qc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qc,
    ld))
   element_bases.append(qc);counts["eob"]+=1
  if kW=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mJ+qc))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cT if mi==0 else 0;gB=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gB=0
  h7=(local_header+central_directory+eocd+extra+block_header+
   gB+mJ+qc+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gB;split["tokens"]+=mJ;split["eob"]+=qc
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mj+h6,mj,h6
   ,local_header,block_header,gB,mJ,qc,padding,
   central_directory,eocd,extra,h7))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qf
  ,"dist_lengths":lC,"cl_lengths":qe,"rle":nL,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kW=="stored"else 8)}
iH=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iT(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iH,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fX(header):
 return sum(header)
def rz(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lt=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if lt:
  chunks=[seq[i:i+lt]for i in range(0,n,lt)]or[[]]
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
 f9=0;jt=0
 if fmt in("pax","longname"):
  f9=1;jt=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 el=0;f2=0;ff=0;jH=0;em=0
 ld=0;decoded=[];ok=True;hO=None;lD=0;q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rw=m*wlit;data_bytes=dict_bytes+(rw+7)//8;data_bits=rw
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hw=((data_bytes+511)//512)*512 if data_bytes else 0
  ng=hw-data_bytes
  hdr=iT(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hO=hdr;lD=data_bytes
  jH+=4096;em+=8*hw;el+=data_bits
  f2+=byte_pad;ff+=ng;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hw//512
  ox.append((ei,m,fmt,data_mode,m,4096,8*hw,8*ng+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   ld+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 qb=8*512*end_blocks
 subtotal_bytes=512*f9+(512 if f9 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in ox)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jY=8*record_bytes;lw=8*jt;nH=len(chunks)
 split={"header_name":800*nH,"header_rest":3296*nH,
  "extra_entry":lw,"data_bits":el,"dictionary":8*
  dict_bytes*nH if data_mode=="dictionary"else 0,"byte_padding":
  f2,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in ox)),"end_blocks":qb,"record_padding":
  jY}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=el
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
 checksum=fX(hO)if hO else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nH,
  "chunk_size":lt or 0,"window":blocking,"per_chunk":tuple(
  ox),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":em,"packed_bytes":
  em//8,"metadata":{"bytes":total_bytes,"pack":nH,
  "unpack":end_blocks,"files":nH+f9,"name_bytes":len(
  name)},"lit_bits":el,"rep_bits":f2,"exp_bits":
  split["block_padding"],"uncomp_bits":jY,"files":nH+
  f9,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lD,
  "data_blocks_bytes":((lD+511)//512)*512 if lD else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gM=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gQ(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mY(fmt,lN,qR):
 total=lN+qR+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def e0(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nr(seq,fmt="newc",trailer=True,archive_block=512,op=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lt=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if lt:
  chunks=[seq[i:i+lt]for i in range(0,n,lt)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  name=b"x"
 elif op=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 el=0;f2=0;ld=0;decoded=[];ok=True;q5=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lE=();lD=0;jx=0;fk=0;subtotal_bytes=0
 def jt(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def m7(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jt(kind)
  hdr,_vals=gQ(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mY(fmt,len(hdr),len(ename));dpad=e0(fmt,len(edata))
  tk=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tk
  subtotal_bytes+=tk;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  m7(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  hdr,vals=gQ(name,data_bytes,fmt=fmt,check=check)
  npad=mY(fmt,len(hdr),len(name));dpad=e0(fmt,data_bytes)
  if ei==0:
   lE=vals;lD=data_bytes;jx=check;fk=dpad
  sE=6 if fmt!="binary"else 2;split["header_magic"]+=8*sE
  split["header_fields"]+=8*(len(hdr)-sE);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jo=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jo
  el+=data_bits;f2+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ox.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 if extra_entry=="hardlink":
  m7("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gQ(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mY(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iW=(-subtotal_bytes)%archive_block
 else:
  iW=0
 split["archive_padding"]=8*iW;total=sum(split.values())
 ih=el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nH=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nH,"chunk_size":lt or 0,"window":archive_block,
  "per_chunk":tuple(ox),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lD+fk),
  "packed_bytes":lD+fk,"metadata":{"bytes":
  total_bytes,"pack":nH,"unpack":1 if trailer else 0,"files":
  nH+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":el,"rep_bits":f2,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nH+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jx,"check_hex":"%08x"%jx,
  "data_bytes":lD,"data_padded_bytes":lD+fk,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iW,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lE,
  "header_hex":tuple("%08x"%x for x in lE),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":ox[0][5]//8 if ox else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
km=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mW=b"!<arch>\n"
eE=b"!<thin>\n"
def kz(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gO(data_bytes):
 return data_bytes%2
def rU(seq,fmt="primary",op="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lt=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if lt:
  chunks=[seq[i:i+lt]for i in range(0,n,lt)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x/"
 elif op=="no_slash":
  member_name="identifiers"
 elif op=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 el=0;f2=0;ld=0;decoded=[];ok=True;q5=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lE=();gd=();lD=0;fk=0;ly=()
 ga=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def m8(kf):
  nonlocal ly,ga
  hdr,vals,renders=kz("//",len(kf),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gO(len(kf));tk=60+len(kf)+dpad
  split["extra_member"]+=8*tk;counts["extra_member"]+=1;ly=vals
  ga=renders
 if fmt=="gnu"or op=="long":
  m8((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kz("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;ly=vals
  ga=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
   name_field="#1/11";mE=data_bytes+11;split["extra_member"]+=88
   dpad=gO(mE)
  elif fmt=="gnu"or op=="long":
   name_field="/0";mE=data_bytes;dpad=gO(data_bytes)
  else:
   name_field=member_name;mE=data_bytes;dpad=gO(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kz(name_field,mE,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lE=vals;gd=renders;lD=data_bytes;fk=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;el+=data_bits
  f2+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  ox.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 total=sum(split.values());ih=0 if fmt=="thin"else el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nH=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nH,"chunk_size":lt or 0,"window":68,"per_chunk":tuple(
  ox),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lD)+
  fk),"packed_bytes":(0 if fmt=="thin"else lD)+
  fk,"metadata":{"bytes":total_bytes,"pack":nH,
  "unpack":extra_n,"files":nH+extra_n,"name_bytes":len(member_name
  )},"lit_bits":el,"rep_bits":f2,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nH+
  extra_n,"extra_n":extra_n,"archive_blocks":nH+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lD,"check_hex":str(
  lD).ljust(10),"data_bytes":lD,"data_padded_bytes":
  lD+fk,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fk,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lE,
  "header_hex":gd,"trailer_vals":ly,"trailer_hex":
  ga,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eM=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dP=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def m6(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def g3(value):
 return len(m6(value))
def kO(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kN(fields):
 size=len(fields);body=m6(size)+fields;crc=kO(body)
 return crc.to_bytes(4,"little")+body,crc,size
def d9(solid=False):
 fields=(m6(1)+m6(0)+m6(1 if solid else 0))
 return kN(fields)
def e6():
 fields=(m6(5)+m6(0)+m6(0))
 return kN(fields)
def d8(name,data_bytes,rE=None):
 if rE is None:
  rE=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rE,32,0,2,len(name_b))
 fields=b"".join(m6(x)for x in vals)+name_b;block,crc,size=kN(fields)
 renders=tuple(tuple(m6(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",g3(size)),("type",1),(
  "header_flags",1),("data_size",g3(data_bytes)),("file_flags",
  1),("unpacked_size",g3(rE)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",g3(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def q9(seq,rar4=False,solid=False,extra_block=None,op=
 "primary",container_mode="primary",data_mode="wlit",lt=None,
 gA=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if lt or gA:
  size=lt or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long":
  member_name="a"*101
 elif op=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 el=0;f2=0;ld=0;decoded=[];ok=True;q5=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jv={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jv[extra_block];counts["extra_member"]+=1
 first={};tt=len(chunks)if gA else 1;oN=7 if rar4 else 8
 mc=13 if rar4 else 8;split["signature"]+=8*oN*tt
 split["main_header"]+=8*mc*tt;split["end_header"]+=64*tt
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  directory=op=="directory";stored=0 if directory else data_bytes
  rE=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=d8(member_name,stored,
   rE)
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
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 total=sum(split.values())
 ih=0 if op=="directory"else el
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nz=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nz)
  for k in nz:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nH=len(chunks);total_bytes=total//8
 main_block,main_crc,me=d9(solid)
 nF,sh,nG=e6()
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nH,"chunk_size":(lt or 4096)if(lt or
  gA)else 0,"window":51,"per_chunk":tuple(ox),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nH,"unpack":extra_n,
  "files":nH+extra_n,"name_bytes":len(member_name)},"lit_bits":
  el,"rep_bits":f2,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nH+extra_n,"extra_n"
  :extra_n,"archive_blocks":nH+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  m6(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nH+extra_n+(2*(tt-1)if gA else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,me,sh,nG),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nG,sh),
  "trailer_hex":tuple(tuple(m6(x))for x in(5,0,0)),"magic":
  dP if rar4 else eM,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eF=tuple(b"MSCF")
def py(value):
 return int(value).to_bytes(2,"little")
def pz(value):
 return int(value).to_bytes(4,"little")
def pR(seq,gE=0,reserved_area=False,oz=False,
 set_id=0,nW=0,op="primary",container_mode="primary",
 data_mode="wlit",lt=None,jA=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt or jA
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long":
  member_name="a"*101
 elif op=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=op=="directory";files=len(chunks)
 folders=files if jA else 1
 jt=12 if reserved_area else 24 if oz else 0
 extra_n=1 if reserved_area else 2 if oz else 0
 flags=0x0004 if reserved_area else 0x0003 if oz else 0
 coff_files=36+jt+8*folders;hy=16+len(member_name)+1
 data_start=coff_files+hy*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ox=[];k4=[];el=0
 f2=0;ld=0;decoded=[];ok=True;q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"cab",data_mode,m,8*hy,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 total_blocks=sum(r["blocks"]for r in k4)
 iu=sum(r["stored"]for r in k4)
 total_bytes=data_start+iu+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jA:
  for row in k4:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 b5=[r["blocks"]for r in k4]if jA else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oz else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else el,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":f2}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ih=0 if directory else el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0]
 jy=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nW,folder_starts[0],total_blocks,gE,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pz(total_bytes)),tuple(pz(
  coff_files)),tuple(pz(folder_starts[0])),tuple(py(
  total_blocks)),tuple(py(gE)),tuple(pz(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(ox)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pz(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iu,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jy,jy,first["blocks"]),
  "trailer_hex":(tuple(pz(0)),tuple(py(jy)),tuple(
  py(jy))),"magic":eF,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hy,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gE
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  b5),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rO=(0x60,0xEA)
def pw(value):
 return int(value).to_bytes(2,"little")
def px(value):
 return int(value).to_bytes(4,"little")
def pv(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pL(seq,method=0,nM=None,extended=False,eg=0
 ,file_comment=0,op="primary",container_mode="primary",data_mode=
 "wlit",lt=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long":
  member_name="a"*101
 elif op=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hh="identifiers.arj";directory=op=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);md={"volume":0x04,"chapter":0x08}.get(nM,0)
 file_flags=0x01 if nM=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eg else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hh)+1+eg+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ox=[];k4=[];el=0
 f2=0;ld=0;decoded=[];ok=True;q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4)
 total_bytes=main_block+files*file_block+iu+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hh),"main_name_nul":8
  ,"main_comment":8*eg,"main_comment_nul":8,"main_crc":32,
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
  directory else el,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":f2,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ih=0 if directory else el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+2
 mb=(pw(0xEA60)+pw(30)+bytes([30,11,1,2,md,0,
  2,0])+px(0)+px(0)+px(total_bytes)+px(0)+
  pw(0)+pw(0)+bytes([0,0]))
 assert len(mb)==34
 main_crc=pv(mb+hh.encode()+b"\x00"+b"c"*
  eg+b"\x00")
 lA=(pw(0xEA60)+pw(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+px(0)+px(first["stored"])+
  px(first["stored"])+px(pv(first["payload"]))+pw
  (0)+pw(0x20)+pw(0))
 assert len(lA)==34
 file_crc=pv(lA+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,md,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pv(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mb),tuple(hh.encode()),(0,),tuple(
  px(main_crc)),tuple(lA),tuple(member_name.encode()),(0,),
  tuple(px(file_crc)),tuple(pw(0xEA60)+pw(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(px(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iu,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,md,file_flags),"trailer_hex":(
  tuple(pw(0xEA60)),tuple(pw(0)),tuple(px(main_crc))),
  "magic":rO,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,md,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iG="-lh0-"
def pD(value):
 return int(value).to_bytes(2,"little")
def pE(value):
 return int(value).to_bytes(4,"little")
def kJ(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fP(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qy(seq,method="-lh0-",level=1,f8=None,op=
 "primary",container_mode="primary",data_mode="wlit",lt=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long":
  member_name="a"*101
 elif op=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=op=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fP(f8)
 extra_n=1 if f8 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cV=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 k4=[];el=0;f2=0;ld=0;decoded=[];ok=True
 q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4)
 total_bytes=files*header_block+iu+1;sp=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sp*files,"os_id":8*sp*files,"extended_size":16*sp*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else el,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":f2,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ih=0 if directory else el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 crc16=kJ(first["payload"])
 body=(method.encode()+pE(first["stored"])+pE(first["stored"]
  )+pE(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pD(crc16)+b"U"+pD(len(extended_data)))
 assert len(body)==cV;checksum=sum(body)%256
 mE=(pD(cV)if level==2 else bytes([
  cV]))
 header_bytes=(mE+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cV,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mE),(checksum,),tuple(method.encode()),tuple(
  pE(first["stored"])),tuple(member_name.encode()),tuple(pD(
  crc16)),(0x55,)if level else(),tuple(pD(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pD(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iC=2
iB=0x1A
def pt(value):
 return int(value).to_bytes(2,"little")
def pu(value):
 return int(value).to_bytes(4,"little")
def kA(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pK(seq,method=2,op="primary",container_mode="primary",
 data_mode="wlit",lt=None):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long13":
  member_name="a"*13
 elif op=="truncated":
  member_name=("a"*101)[:13]
 elif op=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lz=member_name[:13];sP=13-len(lz)
 directory=op=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ox=[];k4=[];el=0
 f2=0;ld=0;decoded=[];ok=True;q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4)
 total_bytes=files*header_block+iu+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lz)*
  files,"nul_padding":8*sP*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else el,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":f2,
  "end_marker":16}
 total=sum(split.values());ih=0 if directory else el
 if container_mode=="data_only":
  total=ih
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 crc16=kA(first["payload"]);field=lz.encode()+bytes(sP)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pu(first["stored"])+
  pt(0x0021)+pt(0)+pt(crc16)+pu(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lz,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lz),sP,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pu(first["stored"
  ])),tuple(pt(0x0021)),tuple(pt(crc16)),tuple(pu(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sP,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pt(crc16))),"magic":(
  0x1A,method),"namesize":len(lz),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lz),sP),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iI=0
pp=0xFDC4A7DC
def pH(value):
 return int(value).to_bytes(2,"little")
def pI(value):
 return int(value).to_bytes(4,"little")
def kR(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def kS(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rM(seq,method=0,op="primary",container_mode="primary",
 data_mode="wlit",lt=None,eg=0,f6=0,
 ts=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long13":
  member_name="a"*13
 elif op=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lz=member_name[:13];sP=13-len(lz);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eg else 0)+(1 if f6 else 0)+(1 if
  ts else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();ox=[];k4=[];el=0
 f2=0;ld=0;decoded=[];ok=True;q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  el+=data_bits;f2+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  ox.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4)
 jt=eg+files*(f6+ts)
 total_bytes=archive_block_bytes+eg+files*header_block+jt\
  -eg+iu
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lz)*files,
  "nul_padding":8*sP*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jt,"data_bits":0 if directory else el,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":f2}
 total=sum(split.values());ih=0 if directory else el
 hg=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lr=tuple(k for k in split if k not in hg and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hg)
  for k in hg:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lr)
  for k in lr:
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 crc16=kR(first["payload"]);field=lz.encode()+bytes(sP)
 assert len(field)==13;first_offset=archive_block_bytes+eg;offsets=[]
 pos=first_offset
 for r in k4:
  offsets.append(pos);pos+=header_block+ts+f6+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kR(first["payload"])
 crc32=kS(first["payload"])
 b2=archive_block_bytes if eg else 0
 cQ=(offsets[0]+header_block+ts if f6 else
  0)
 next_offset=offsets[1]if files>1 else 0
 f1=(pI(pp)+pI(first_offset)+pI(0)+
  bytes([2,10])+pI(b2)+pH(eg)+
  bytes(12)+bytes(2))
 assert len(f1)==34
 jo=(pI(pp)+pI(next_offset)+pI(offsets[0
  ])+pH(0x0021)+pH(0)+pH(crc16)+pI(first["stored"
  ])+pI(first["stored"])+bytes([2,10,deleted,0])+pI(
  cQ)+pH(f6)+field+bytes([ts,0])+
  pI(crc32)+bytes(1))
 assert len(jo)==header_block;header_bytes=f1+jo
 checksum=crc16
 header_vals=(pp,first_offset,0,2,10,b2,
  eg,12,pp,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cQ,
  f6,lz,ts,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lz),sP,13,method)
 header_hex=(tuple(pI(pp)),tuple(pI(first_offset)),
  tuple(pI(0)),(2,),(10,),tuple(pI(b2)),
  tuple(pH(eg)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pI(pp)),tuple(pI(next_offset)),tuple(pI(
  offsets[0])),tuple(pH(0x0021)),tuple(pH(0)),tuple(pH(
  crc16)),tuple(pI(first["stored"])),tuple(pI(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pI(cQ)),tuple(
  pH(f6)),tuple(field),(ts,),(0,),tuple(pI(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sP,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pH(crc16))),"magic":(
  pp,),"namesize":len(lz),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lz),sP),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kr=b"PACK"
def pF(value):
 return int(value).to_bytes(4,"little")
def q3(seq,op="primary",container_mode="primary",data_mode=
 "wlit",lt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="x"
 elif op=="long56":
  member_name="a"*56
 elif op=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lz=member_name[:56];sP=56-len(lz);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 k4=[];el=0;f2=0;ld=0;decoded=[];ok=True
 q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  el+=data_bits;f2+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ox.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4);jt=0
 total_bytes=archive_block_bytes+iu+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lz)*files,"nul_padding":8*sP*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  el,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":f2}
 total=sum(split.values());ih=el
 hg=("magic","directory_offset","directory_length")
 lr=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hg)
  for k in hg:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lr)
  for k in lr:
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
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 field=lz.encode()+bytes(sP);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 f1=(kr+pF(dir_offset)+pF(dir_length))
 assert len(f1)==12
 jo=(field+pF(offsets[0])+pF(first["stored"]))
 assert len(jo)==header_block;header_bytes=f1+jo
 header_vals=("PACK",dir_offset,dir_length,lz,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lz),sP,56,0,layout,data_mode)
 header_hex=(tuple(kr),tuple(pF(dir_offset)),tuple(pF
  (dir_length)),tuple(field),tuple(pF(offsets[0])),tuple(pF(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sP,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lz),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lz),sP),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
ku=b"PWAD"
def pG(value):
 return int(value).to_bytes(4,"little")
def rG(seq,op="primary",ma="primary",container_mode=
 "primary",data_mode="wlit",lt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="X"
 elif op=="lower":
  member_name="identifi"
 elif op=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lz=member_name[:8];sP=8-len(lz)
 magic=b"IWAD"if ma=="iwad"else ku;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 k4=[];el=0;f2=0;ld=0;decoded=[];ok=True
 q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  el+=data_bits;f2+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ox.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4);jt=0
 total_bytes=archive_block_bytes+iu+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lz)*files,"nul_padding":8*
  sP*files,"extra_entry":0,"data_bits":el,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  f2}
 total=sum(split.values());ih=el
 hg=("magic","numlumps","infotableofs")
 lr=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hg)
  for k in hg:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lr)
  for k in lr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 field=lz.encode()+bytes(sP);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 f1=(magic+pG(files)+pG(dir_offset))
 assert len(f1)==12
 jo=(pG(offsets[0])+pG(first["stored"])+field)
 assert len(jo)==header_block;header_bytes=f1+jo
 header_vals=(magic.decode(),files,dir_offset,lz,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lz),sP,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pG(files)),tuple(pG(
  dir_offset)),tuple(pG(offsets[0])),tuple(pG(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sP,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lz),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lz),sP),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eH=b"KenSilverman"
def pA(value):
 return int(value).to_bytes(4,"little")
def qj(seq,op="primary",rt="primary",container_mode=
 "primary",data_mode="wlit",lt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
  member_name="identifi.dat"
 elif op=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lz=member_name[:12];sP=12-len(lz)
 signature=b"kensilverman"if rt=="lower_sig"else eH;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 k4=[];el=0;f2=0;ld=0;decoded=[];ok=True
 q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  el+=data_bits;f2+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ox.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4);jt=0
 total_bytes=archive_block_bytes+iu+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lz)*files
  ,"nul_padding":8*sP*files,"size":32*files,"extra_entry":0,
  "data_bits":el,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":f2}
 total=sum(split.values());ih=el
 hg=("signature","numfiles");lr=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hg)
  for k in hg:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lr)
  for k in lr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 field=lz.encode()+bytes(sP);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 f1=(signature+pA(files));assert len(f1)==16
 jo=(field+pA(first["stored"]));assert len(jo)==header_block
 header_bytes=f1+jo
 header_vals=(signature.decode(),files,dir_offset,lz,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lz),sP,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pA(files)),tuple(pA(
  dir_offset)),tuple(field),tuple(pA(first["stored"])),tuple(
  pA(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sP,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lz),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lz),sP),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eJ=b"DHF"
def pB(value):
 return int(value).to_bytes(4,"little")
def qm(seq,op="primary",rt="primary",container_mode=
 "primary",data_mode="wlit",lt=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 size=lt
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
  member_name="identifiers.d"
 elif op=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lz=member_name[:13];sP=13-len(lz)
 signature=b"dhf"if rt=="lower_sig"else eJ;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();ox=[]
 k4=[];el=0;f2=0;ld=0;decoded=[];ok=True
 q5=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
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
  k4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  el+=data_bits;f2+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  ox.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
   elements.append((len(elements)+1,ei,"literal",q5+t+1,1,(x,index[
    x]),charge,ld))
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
  q5+=m
 iu=sum(r["stored"]for r in k4);jt=0
 total_bytes=archive_block_bytes+iu+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lz)*files
  ,"nul_padding":8*sP*files,"size":32*files,"extra_entry":0,
  "data_bits":el,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":f2}
 total=sum(split.values());ih=el
 hg=("signature","numfiles");lr=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ih
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hg)
  for k in hg:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lr)
  for k in lr:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ih
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=k4[0];archive_blocks=files+1
 field=lz.encode()+bytes(sP);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in k4:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 f1=(signature+pB(files));assert len(f1)==7
 jo=(field+pB(first["stored"]));assert len(jo)==header_block
 header_bytes=f1+jo
 header_vals=(signature.decode(),files,dir_offset,lz,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lz),sP,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pB(files)),tuple(pB(
  dir_offset)),tuple(field),tuple(pB(first["stored"])),tuple(
  pB(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ih,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(ox),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iu,"packed_bytes":iu,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":el,"rep_bits":
  f2,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iu,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sP,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lz),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lz),sP),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
iF=b"(This file must be converted with BinHex 4.0)"
fG=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fG)==64
assert len(iF)==45
def kF(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dX(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gV(data):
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
def kG(data,rn):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rn and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qn(seq,iY="primary",line_mode="lf",wrap=64,op=
 "primary",oY="primary",gw="empty",rm="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oX="BINA"if oY=="bina_muse"else"TEXT"
 r5="MUSE"if oY=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
 rg=payload if gw=="copy"else b"";name_bytes=member_name.encode()
 lO=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oX.
  encode()+r5.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rg).to_bytes(4,"big"))
 lK=kF(lO);p3=kF(payload)
 il=kF(rg);header=lO+lK.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+p3.to_bytes(2,"big")+rg+il.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lO+payload+rg
 else:
  binary=(header+payload+p3.to_bytes(2,"big")+rg+il
   .to_bytes(2,"big"))
 ht=len(binary)
 if rm=="run":
  rle,escaped=gV(binary)
 else:
  rle,escaped=dX(binary)
 oI=len(rle);encoded_chars=(8*oI+5)//6
 q2=encoded_chars*6-8*oI
 acc=int.from_bytes(rle,"big")<<q2 if oI else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fG[(acc>>shift)&63])
 sg="".join(chars).encode();assert len(sg)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sg[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lW=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=iF
 if iY in("no_banner","banner_excluded"):
  iZ=b"";iX=0;fd=0
 elif iY=="banner_no_lf":
  iZ=banner;iX=8*len(banner);fd=0
 else:
  iZ=banner+eol;iX=8*len(banner);fd=8*len(eol)
 if iY=="colons_lfs_excluded":
  text=banner+sg
  split={"banner":iX,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iZ+b":"+body+b":"+eol)
  split={"banner":iX,"banner_lf":fd,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lW,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iY not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iY=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iY=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iY!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sg:
   ok=False
  rev={c:i for i,c in enumerate(fG)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if q2 and value&((1<<q2)-1):
   ok=False
  rl=(value>>q2).to_bytes(oI,"big")if oI else b""
  if rl!=rle:
   ok=False
  i9=kG(rl,rm=="run")
  if i9!=binary:
   ok=False
  if container_mode=="no_header":
   fork=i9[:data_bytes]if i9 else b""
   rest=i9[data_bytes:]if i9 else b""
   if len(rest)!=4+len(rg):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=p3:
    ok=False
   elif rest[2:2+len(rg)]!=rg:
    ok=False
   elif int.from_bytes(rest[2+len(rg):],"big")!=il:
    ok=False
  elif container_mode=="no_crcs":
   fork=i9[len(lO):len(lO)+data_bytes]if i9 else b""
   if i9[:len(lO)]!=lO:
    ok=False
  else:
   if i9[:len(header)]!=header:
    ok=False
   fork=i9[len(header):len(header)+data_bytes]if i9 else b""
   tail=i9[len(header)+data_bytes:]if i9 else b""
   if len(tail)!=4+len(rg):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=p3:
    ok=False
   elif tail[2:2+len(rg)]!=rg:
    ok=False
   elif int.from_bytes(tail[2+len(rg):],"big")!=il:
    ok=False
   if kF(lO)!=lK:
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
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(iF.decode(),member_name,0,oX,r5,0,
  data_bytes,len(rg),lK,p3,il,ht,
  oI,escaped,encoded_chars,lW,q2,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oX.encode()),tuple(r5.
  encode()),tuple(lK.to_bytes(2,"big")),tuple(p3.to_bytes(2
  ,"big")),tuple(il.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rg)),("encoded_chars",encoded_chars),("lines"
  ,lW))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":ox,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oI,"packed_bytes":oI,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jH,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ht,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ht,"archive_pad_bytes":q2,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lK,p3,
  il,escaped),"trailer_hex":(tuple(lK.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(iF.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lW,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sg}
def cJ(data,o9):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if o9=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cI(chars,o9):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if o9=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rF(seq,oy="644",op="primary",line_mode="lf",
 o9="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oy;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
 jJ=f"begin {perm} {member_name}";jI=jJ.encode()+eol
 o8=b"`"if o9=="backtick"else b" ";zero_line=o8+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mm=len(chunks);f5=[];nO=0;space_count=0;lg=[]
 for chunk in chunks:
  enc,pad,spaces=cJ(chunk,o9);nO+=pad
  space_count+=spaces;f5.append(enc)
  if container_mode=="length_excluded":
   lg.append(enc)
  else:
   lg.append(bytes([32+len(chunk)])+enc)
 sg=b"".join(f5);encoded_chars=len(sg)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qS=container_mode in("no_header_end","header_end_excluded")
 lG=b""if qS else jI;lH=b""if qS else end_line
 body=b"".join(line+eol for line in lg)
 text=lG+body+zero_line+lH
 split={"header":0 if qS else 8*len(jJ),"header_lf":0 if
  qS else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mm,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mm,"zero_line":8*len(zero_line),
  "end_line":0 if qS else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ig=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o8:
    length=raw[0]-32;sf=4*((length+2)//3)
    k2=cI(raw[1:1+sf],o9)
    if k2 is None or length<1:
     ok=False
     break
    parts.append(k2[:length]);raw=raw[1+sf:]
   if raw!=o8:
    ok=False
   ig=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o8:
    ok=False;ek=lines
   else:
    ek=lines[:-1]
   if len(ek)!=mm:
    ok=False
   parts=[]
   for line in ek:
    if container_mode=="length_excluded":
     k2=cI(line,o9)
     if k2 is None:
      ok=False;k2=b""
     parts.append(k2)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     k2=cI(line[1:],o9)
     if k2 is None:
      ok=False;k2=b""
     parts.append(k2[:length])
   ig=b"".join(parts)
   if container_mode=="length_excluded":
    ig=ig[:data_bytes]
  if ig!=payload:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"uue",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,int(perm),o9,chunk_size,
  data_bytes,mm,len(jI),encoded_chars,nO,byte_pad
  ,len(text),mm,mm,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jJ.encode()),tuple(o8),tuple(b"end"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("chunks",
  mm),("encoded_chars",encoded_chars),("length_chars",mm)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":ox,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nO,"archive_pad_bytes":nO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mm,encoded_chars,nO,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"crc32":0,
  "archive_block_bytes":len(jI)+len(zero_line)+len(end_line),
  "dir_offset":len(jI),"dir_length":mm,"offsets":(len(
  jI),),"header_bytes":jI,"uue_text":text,"uue_data":
  payload,"uue_encoded":sg}
gJ=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cL(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kl=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kl+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gJ[group])
 return bytes(out),pad,kl
def cK(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gJ:
    group=gJ.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rI(seq,oy="644",op="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oy;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
 jJ=f"begin {perm} {member_name}";jI=jJ.encode()+eol
 o8=b" "if alphabet_mode=="uue"else b"+";zero_line=o8+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mm=len(chunks);f5=[];nO=0;zero_count=0;lg=[]
 for chunk in chunks:
  enc,pad,zeros=cL(chunk,alphabet_mode);nO+=pad
  zero_count+=zeros;f5.append(enc)
  if container_mode=="length_excluded":
   lg.append(enc)
  else:
   if alphabet_mode=="uue":
    jN=bytes([32+len(chunk)])
   else:
    jN=gJ[len(chunk):len(chunk)+1]
   lg.append(jN+enc)
 sg=b"".join(f5);encoded_chars=len(sg)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qS=container_mode in("no_header_end","header_end_excluded")
 lG=b""if qS else jI;lH=b""if qS else end_line
 body=b"".join(line+eol for line in lg)
 text=lG+body+zero_line+lH
 split={"header":0 if qS else 8*len(jJ),"header_lf":0 if
  qS else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mm,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mm,"zero_line":8*len(zero_line),
  "end_line":0 if qS else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ig=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=o8:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gJ:
     length=gJ.index(raw[0])
    else:
     length= -1
    sf=4*((length+2)//3)
    k2=cK(raw[1:1+sf],alphabet_mode)
    if k2 is None or length<1:
     ok=False
     break
    parts.append(k2[:length]);raw=raw[1+sf:]
   if raw!=o8:
    ok=False
   ig=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=o8:
    ok=False;ek=lines
   else:
    ek=lines[:-1]
   if len(ek)!=mm:
    ok=False
   parts=[]
   for line in ek:
    if container_mode=="length_excluded":
     k2=cK(line,alphabet_mode)
     if k2 is None:
      ok=False;k2=b""
     parts.append(k2)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gJ:
      length=gJ.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     k2=cK(line[1:],alphabet_mode)
     if k2 is None:
      ok=False;k2=b""
     parts.append(k2[:length])
   ig=b"".join(parts)
   if container_mode=="length_excluded":
    ig=ig[:data_bytes]
  if ig!=payload:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"xxe",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mm,len(jI),encoded_chars,nO,byte_pad
  ,len(text),mm,mm,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jJ.encode()),tuple(o8),tuple(b"end"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("chunks",
  mm),("encoded_chars",encoded_chars),("length_chars",mm)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":ox,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nO,"archive_pad_bytes":nO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mm,encoded_chars,nO,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"crc32":0,
  "archive_block_bytes":len(jI)+len(zero_line)+len(end_line),
  "dir_offset":len(jI),"dir_length":mm,"offsets":(len(
  jI),),"header_bytes":jI,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sg,"xxe_alphabet":gJ}
def hf(payload,line_size,jq,container_mode):
 pY={0,10,13,61}
 if jq=="tab":
  pY=pY|{9}
 emitted=bytearray();o0=0;sk=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pM=len(emitted)%line_size==0
  lX=(pM and c in(32,46)and jq!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);o0+=1
  elif c in pY or lX:
   emitted.append(61);emitted.append((c+64)%256);sk+=1
   if lX and c not in pY:
    line_start_escapes+=1
  else:
   emitted.append(c);o0+=1
 return(bytes(emitted),o0,sk,line_start_escapes)
def bP(emitted,container_mode):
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
def o6(seq,line_size=128,op="primary",line_mode="crlf",
 jq="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=g4(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,ni(v))if v else 0
 if op=="short":
  member_name="X.DAT"
 elif op=="lower":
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jJ=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jC=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jC+=f" pcrc32={crc32:08x}"
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 emitted,o0,sk,line_start_escapes=hf(payload,
  line_size,jq,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"unescaped_bytes":8*o0,
  "escape_introducers":8*(sk-line_start_escapes),"escaped_bytes":8*(
  sk-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*os,"footer":0 if qS else 8
  *len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   if f"size={data_bytes}"not in jJ:
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   if f"crc32={crc32:08x}"not in jC:
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oF=len(emitted)
   while oF>0:
    take=min(line_size,oF);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oF-=take
   if pos!=len(raw):
    ok=False
   hM=b"".join(parts)
  elif not eol:
   hM=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hM=b"".join(rows)
  if hM!=emitted:
   ok=False
  ig=bP(hM,container_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if binascii.crc32(ig)&0xFFFFFFFF!=crc32:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"yenc",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,jq,line_size,
  data_bytes,os,len(jI),len(emitted),sk,byte_pad,len
  (text),o0,os,len(emitted),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("emitted_bytes",len(emitted)),("escape_count",sk),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sk,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sk,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sk,"archive_pad_bytes":sk,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(emitted),sk,
  line_start_escapes),"trailer_hex":(tuple(jB),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jI),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jI),
  "main_block":len(jI),"file_block":len(jI),"crc32":
  crc32,"archive_block_bytes":len(jI)+len(jB),
  "dir_offset":len(jI),"dir_length":os,"offsets":(len(
  jI),),"header_bytes":jI,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pm=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pn=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eT(payload,alphabet_mode,ie,container_mode):
 alphabet=pn if alphabet_mode=="urlsafe"else pm;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 le=len(chars);mr=(-le)%4
 if ie=="none"or container_mode=="padding_excluded":
  ou=0
 else:
  ou=mr
 sg=("".join(chars)+"="*ou).encode()
 return sg,le,ou
def br(sg,alphabet_mode):
 alphabet=pn if alphabet_mode=="urlsafe"else pm
 try:
  text=sg.decode("ascii")
 except Exception:
  return None
 rv=text.rstrip("=");ou=len(text)-len(rv)
 if ou>2 or"="in rv:
  return None
 if ou and len(text)%4:
  return None
 if len(rv)%4==1:
  return None
 if any(c not in alphabet for c in rv):
  return None
 padded=rv+"="*((-len(rv))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def i5(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eT(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=br(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base64",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base64_text":text,"base64_data":payload,"base64_encoded":
  sg}
pk=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pg=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
mX={0:0,1:2,2:4,3:5,4:7,5:8}
pj={0:0,2:6,4:4,5:3,7:1}
def eP(payload,alphabet_mode,ie,container_mode):
 alphabet=pg if alphabet_mode=="hex"else pk;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mX[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 le=len(chars);mr=(-le)%8
 if ie=="none"or container_mode=="padding_excluded":
  ou=0
 else:
  ou=mr
 sg=("".join(chars)+"="*ou).encode()
 return sg,le,ou
def bn(sg,alphabet_mode):
 alphabet=pg if alphabet_mode=="hex"else pk
 try:
  text=sg.decode("ascii").upper()
 except Exception:
  return None
 rv=text.rstrip("=");ou=len(text)-len(rv)
 if"="in rv:
  return None
 rem=len(rv)%8
 if rem not in pj:
  return None
 if ou and(len(text)%8 or ou!=pj[rem]):
  return None
 if any(c not in alphabet for c in rv):
  return None
 padded=rv+"="*((-len(rv))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def i1(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eP(payload,alphabet_mode,
  ie,container_mode)
 if label_mode=="lower_encoded":
  sg=sg.lower()
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bn(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base32",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base32_text":text,"base32_data":payload,"base32_encoded":
  sg}
_B16="0123456789ABCDEF"
kn="0123456789abcdef"
def eO(payload,alphabet_mode,ie,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sg="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sg=" ".join(pairs)
 elif alphabet_mode=="colon":
  sg=":".join(pairs)
 elif alphabet_mode=="0x":
  sg="".join("0x"+p for p in pairs)
 else:
  sg="".join(pairs)
 raw=sg.encode()
 return raw,len(raw),0
def bm(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 alphabet=kn if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def i0(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eO(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bm(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base16",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base16_text":text,"base16_data":payload,"base16_encoded":
  sg}
def eV(payload,alphabet_mode):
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
def eU(payload,alphabet_mode,ie,container_mode):
 groups=eV(payload,alphabet_mode)
 if alphabet_mode=="space":
  sg=b" ".join(groups)
 else:
  sg=b"".join(groups)
 return sg,len(sg),0
def bs(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
   if eV(raw,"primary")[0].decode()!=group:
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
def i6(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jJ="<~";jC="~>"
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eU(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bs(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base85",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base85_text":text,"base85_data":payload,"base85_encoded":
  sg}
pl=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iD=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iE=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def de(alphabet_mode):
 if alphabet_mode=="flickr":
  return iD
 if alphabet_mode=="ripple":
  return iE
 return pl
def eR(payload,alphabet_mode,ie,container_mode):
 alpha=de(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kc="".join(reversed(digits));sg=alpha[0]*zeros+kc
 if alphabet_mode=="space":
  groups=[sg[i:i+8]for i in range(0,len(sg),8)];sg=" ".join(groups)
 raw=sg.encode()
 return raw,len(raw)-zeros,zeros
def bp(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 alpha=de(alphabet_mode)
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
def i3(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eR(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bp(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base58",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base58_text":text,"base58_data":payload,"base58_encoded":
  sg}
gL=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kq=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kp=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def df(alphabet_mode):
 if alphabet_mode=="upper":
  return kq
 if alphabet_mode=="lower":
  return kp
 return gL
def eS(payload,alphabet_mode,ie,container_mode):
 alpha=df(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kc="".join(reversed(digits));sg=alpha[0]*zeros+kc
 if alphabet_mode=="space":
  groups=[sg[i:i+8]for i in range(0,len(sg),8)];sg=" ".join(groups)
 raw=sg.encode()
 return raw,len(raw)-zeros,zeros
def bq(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 alpha=df(alphabet_mode)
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
def i4(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eS(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_data_chars":8*le,
  "padding_chars":8*ou,"encoded_line_crlfs":8*len(eol)*os,
  "footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bq(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base62",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,len(sg),len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("padding_count",ou),(
  "text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base62_text":text,"base62_data":payload,"base62_encoded":
  sg}
ko=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eQ(payload,alphabet_mode,ie,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(ko[d]for d in digits);i+=2
 lI=len(chars);iq=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(ko[d]for d in digits);iq=2
 sg="".join(chars)
 if alphabet_mode=="space":
  groups=[sg[j:j+8]for j in range(0,len(sg),8)];sg=" ".join(groups)
  if groups:
   lI+=len(groups)-1
 raw=sg.encode()
 return raw,lI,iq
def bo(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 if any(c not in ko for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[ko.index(c)for c in text];raw=bytearray()
 qi=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qi,3):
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
def i2(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=eQ(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"full_pair_chars":8*le,
  "final_single_byte_chars":8*ou,"encoded_line_crlfs":8*len(eol)*
  os,"footer":0 if qS else 8*len(jC),"footer_crlf":
  0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bo(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base45",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,sg.count(b" "),len(jB),len
  (jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("final_single_byte_chars",
  ou),("space_chars",sg.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base45_text":text,"space_chars":sg.count(b" "),
  "base45_data":payload,"base45_encoded":sg}
kx=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iU(payload,alphabet_mode,ie,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 ou=(-len(data))%4;padded=data+bytes(ou);chars=[]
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
  chars.extend(kx[d]for d in digits)
 sg="".join(chars)
 if alphabet_mode=="space":
  groups=[sg[j:j+8]for j in range(0,len(sg),8)];sg=" ".join(groups)
 raw=sg.encode()
 return raw,len(raw),ou
def b1(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 if any(c not in kx for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kx.index(c)for c in text];raw=bytearray()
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
def rK(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,ou=iU(payload,alphabet_mode,
  ie,container_mode)
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_chars":8*le,
  "encoded_line_crlfs":8*len(eol)*os,"footer":0 if qS else 8
  *len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=b1(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)<lu:
   ok=False
  if any(ig[lu:]):
   ok=False
  ig=ig[:lu]
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"z85",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,sg.count(b" "),len(jB),len
  (jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("zero_pad_bytes",ou),
  ("space_chars",sg.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"z85_text":text,"space_chars":sg.count(b" "),
  "z85_data":payload,"z85_encoded":sg}
fE=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fH(mode):
 if mode=="rev_alpha":
  return fE[::-1]
 return fE
def b7(data,mode):
 alpha=fH(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eW(payload,alphabet_mode,ie,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sg,stats=b7(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sg[j:j+8]for j in range(0,len(sg),8)];sg=" ".join(groups)
 raw=sg.encode()
 return raw,len(raw),stats
def bt(sg,alphabet_mode):
 try:
  text=sg.decode("ascii")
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
 alpha=fH(alphabet_mode)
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
 back=bytes(raw);again,_stats=b7(back,alphabet_mode)
 if again!=text:
  return None
 return back
def i7(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats=eW(payload,alphabet_mode,
  ie,container_mode)
 (rX,rY,pair_count,final_n,final_b,ou)=stats
 if line_size:
  lines=[sg[i:i+line_size]for i in range(0,len(sg),line_size)]
 else:
  lines=[sg]if sg else[]
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=b"".join(line+eol for line in lines)
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"encoded_chars":8*le,
  "encoded_line_crlfs":8*len(eol)*os,"footer":0 if qS else 8
  *len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  if not eol:
   hN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=os:
    ok=False
   hN=b"".join(rows)
  if hN!=sg:
   ok=False
  ig=bt(hN,alphabet_mode)
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"base91",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),len(sg),ou,byte_pad,
  len(text),le,os,sg.count(b" "),len(jB),len
  (jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",len(sg)),("final_flush_chars",
  ou),("space_chars",sg.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rX),("chunk14_count",rY),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,len(sg),ou,le)
  ,"trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"base91_text":text,"space_chars":sg.count(b" "),
  "base91_data":payload,"base91_encoded":sg}
def iQ(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iQ(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def m5(data,i,cur,limit,mode):
 b=data[i];ln=iQ(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def e5(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=m5(data,i,len(cur),limit,mode)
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
def kM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e5(data,alphabet_mode,line_size,eol)
def d4(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(n2):
   return None
  pV=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    r3=row[:-1]
   else:
    r3=row
   if r3[-1:]in(b" ",b"\t"):
    return None
   pV.append(r3)
 else:
  pV=[];pos=0
  for j,ln in enumerate(n2):
   r3=body[pos:pos+ln]
   if len(r3)!=ln:
    return None
   pos+=ln
   if j<len(n2)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if r3[-1:]in(b" ",b"\t"):
    return None
   pV.append(r3)
  if pos!=len(body):
   return None
 if[len(c)for c in pV]!=n2:
  return None
 text=b"".join(pV)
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
 back=bytes(out);again,_c,_s,_l=e5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sZ(seq,line_size=76,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=kM(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"literal_chars":8*n4,"escaped_triplets"
  :24*nI,"literal_space_tab":8*jP,"escaped_space_tab":24*
  jr,"soft_breaks":8*ou,"soft_break_crlfs":8*len(eol)*
  ou,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qS
  else 8*len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=d4(hN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"qp",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("soft_breaks",ou),(
  "literal_space_tab",jP),("text_bytes",len(text)),(
  "literal_count",n4),("escaped_count",nI),(
  "escaped_space_tab",jr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"qp_text":text,"space_chars":jP,"qp_data":payload,
  "qp_encoded":sg}
kt=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
po=set(b"!$&'()*+,;=")
def gZ(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kt:
  return True
 if mode=="subdelims"and byte in po:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kL(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gZ(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def d0(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kL(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 ou=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],ou,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d0(data,alphabet_mode,line_size,eol)
def dm(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(n2):
   return None
  pV=rows
 else:
  pV=[];pos=0
  for ln in n2:
   r3=body[pos:pos+ln]
   if len(r3)!=ln:
    return None
   pos+=ln;pV.append(r3)
  if pos!=len(body):
   return None
 if[len(c)for c in pV]!=n2:
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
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
  elif gZ(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=d0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q4(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=iP(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"literal_chars":8*n4,"percent_triplets"
  :24*nI,"line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qS else 8*len(jC),
  "footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=dm(hN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1)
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"pct",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "space_count",jP),("text_bytes",len(text)),("literal_count",
  n4),("escaped_count",nI),("plus_count",jr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"pct_text":text,"space_chars":jP,"pct_data":
  payload,"pct_encoded":sg}
def g2(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def g1(data,mode):
 offset=g2(mode)
 return"".join(chr(offset+byte)for byte in data)
def e4(data,mode):
 mapped=g1(data,mode)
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
def dn(data,mode,line_size,eol):
 raw=e4(data,mode);mapped=g1(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qU=len(mapped)-basic
 sr=raw.count(b"-");hP=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qU,sr,hP,ou,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def g0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dn(data,alphabet_mode,line_size,eol)
def cB(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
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
 offset=g2(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oA(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=g0(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"punycode_body_chars":8*(le-
  jP),"delimiter_hyphens":8*jP,"line_crlfs":8*len(eol)*
  ou,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qS
  else 8*len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cB(hN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"puny",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "delimiter_hyphens",jP),("text_bytes",len(text)),(
  "basic_count",n4),("nonbasic_count",nI),(
  "first_hyphen_pos",jr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"puny_text":text,"hyphen_chars":jP,"puny_data":
  payload,"puny_encoded":sg}
def he(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hd(data,mode):
 offset=he(mode)
 return"".join(chr(offset+byte)for byte in data)
rP=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def g9(ch,mode):
 if mode=="optional":
  return ch in rP
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hc(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rP:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rP and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fa(data,mode):
 mapped=hd(data,mode)
 if mode=="optional":
  return hc(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kQ(raw,mode):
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
def dv(data,mode,line_size,eol):
 raw=fa(data,mode);mapped=hd(data,mode)
 direct=sum(1 for ch in mapped if g9(ch,mode));tf=len(mapped)-direct
 starts,terms=kQ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tf,len(starts),starts[0]if starts else-1,ou,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def ha(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dv(data,alphabet_mode,line_size,eol)
def cH(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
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
 offset=he(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o1(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=ha(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"utf7_body_chars":8*(le-jP-
  mI),"shift_starts":8*jP,"shift_terminators":8*
  mI,"line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qS else 8*len(jC),
  "footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cH(hN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"utf7",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "shift_starts",jP),("text_bytes",len(text)),("direct_count",
  n4),("shifted_count",nI),("first_shift_pos",jr),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mI),("shift_start_positions",oP),(
  "shift_terminator_positions",rA))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"utf7_text":text,"shift_chars":jP,"utf7_data":
  payload,"utf7_encoded":sg}
def g8(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def g7(byte,mode):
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
def e9(data,mode):
 return"".join(g7(byte,mode)for byte in data).encode("ascii")
def kP(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nS=0;i=0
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
    nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nc=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nc-u_count-nS
 return(nc,u_count,esc,first,nS,tuple(dist),other)
def du(data,mode,line_size,eol):
 raw=e9(data,mode)
 (nc,u_count,esc,first,nS,dist,other)=kP(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nc,u_count,esc,first,ou,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,
  dist,other)
 return body,encoded_chars,stats,lines
def g6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return du(data,alphabet_mode,line_size,eol)
def cG(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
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
 back=bytes(out);again,_c,_s,_l=du(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oZ(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=g6(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"backslash_chars":8*n4,"u_chars":8*
  nI,"hex_digit_chars":8*mI,"other_body_chars":8*rA,
  "line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cG(hN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"uesc",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("backslash_count"
  ,n4),("u_count",nI),("first_escape_pos",jr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mI),("hex_digit_distribution",oP),(
  "other_body_chars",rA))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"uesc_text":text,"escape_chars":jP,"uesc_data":
  payload,"uesc_encoded":sg}
def gT(byte,mode):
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
def e1(data,mode):
 return"".join(gT(byte,mode)for byte in data).encode("ascii")
def fN(mode):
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
def kE(raw,mode):
 dist=[0]*16;ent=0;first= -1;nS=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fN(mode);i=0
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
     nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nS-semi
 return(amp,hash_count,ent,first,nS,tuple(dist),other,x_count,semi
  )
def dk(data,mode,line_size,eol):
 raw=e1(data,mode)
 (amp,hash_count,ent,first,nS,dist,other,x_count,semi)=kE(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,ou,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dk(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fN(mode)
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
 back=bytes(out);again,_c,_s,_l=dk(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nR(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=gS(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,x_count,
  mB)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"ampersand_chars":8*n4,"hash_chars":8*
  nI,"x_chars":8*x_count,"hex_digit_chars":8*mI,
  "semicolon_chars":8*mB,"other_body_chars":8*rA,
  "line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cz(hN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"hent",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "entity_count",jP),("text_bytes",len(text)),("ampersand_count"
  ,n4),("hash_count",nI),("first_entity_pos",jr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mI),("hex_digit_distribution",oP),(
  "other_body_chars",rA),("x_count",x_count),("semicolon_count",
  mB),("body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"hent_text":text,"entity_chars":jP,"hent_data":
  payload,"hent_encoded":sg}
def iK(byte,mode):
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
def fI(data,mode):
 return"".join(iK(byte,mode)for byte in data).encode("ascii")
def gR(mode):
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
def mZ(raw,mode):
 dist=[0]*16;ent=0;first= -1;nS=0;nc=0;sy=0;space=0
 pat=gR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nc+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sy+=lead
   for c in digits:
    nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nc-nS-space
 return(nc,sy,ent,first,nS,tuple(dist),other,space,
  nS-sy)
def dS(data,mode,line_size,eol):
 raw=fI(data,mode)
 (nc,sy,ent,first,nS,dist,other,space,rh)=mZ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nc,sy,ent,first,ou,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,
  dist,other,space,rh)
 return body,encoded_chars,stats,lines
def iJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dS(data,alphabet_mode,line_size,eol)
def dh(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gR(mode)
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
 back=bytes(out);again,_c,_s,_l=dS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pZ(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=iJ(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,x_count,
  mB)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"backslash_chars":8*n4,
  "leading_zero_hex_digit_chars":8*nI,"other_hex_digit_chars":8*
  mB,"space_chars":8*x_count,"other_body_chars":8*rA,
  "line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=dh(hN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"css",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("backslash_count"
  ,n4),("leading_zero_hex_digit_count",nI),(
  "first_escape_pos",jr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mI),(
  "hex_digit_distribution",oP),("other_body_chars",rA),(
  "space_count",x_count),("other_hex_digit_count",mB),(
  "body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"css_text":text,"escape_chars":jP,"css_data":
  payload,"css_encoded":sg}
def kI(byte,mode):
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
def gW(data,mode):
 return"".join(kI(byte,mode)for byte in data).encode("ascii")
def iN(mode):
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
def pC(raw,mode):
 dist=[0]*16;ent=0;first= -1;nS=0;nc=0;u_count=0;brace=0;nK=0
 pat=iN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nc+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nK+=1
   for c in digits:
    nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nc-u_count-brace-nS
 return(nc,u_count,ent,first,nS,tuple(dist),other,brace,
  nK)
def e2(data,mode,line_size,eol):
 raw=gW(data,mode)
 (nc,u_count,ent,first,nS,dist,other,brace,nK)=pC(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nc,u_count,ent,first,ou,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,
  dist,other,brace,nK)
 return body,encoded_chars,stats,lines
def kH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e2(data,alphabet_mode,line_size,eol)
def dY(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iN(mode)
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
 back=bytes(out);again,_c,_s,_l=e2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sv(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=kH(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,x_count,
  mB)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"backslash_chars":8*n4,"u_chars":8*
  nI,"brace_chars":8*x_count,"hex_digit_chars":8*mI,
  "other_body_chars":8*rA,"line_crlfs":8*len(eol)*ou,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qS else 8*
  len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=dY(hN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"js",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("backslash_count"
  ,n4),("u_count",nI),("first_escape_pos",jr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mI),("hex_digit_distribution",oP),(
  "other_body_chars",rA),("brace_count",x_count),(
  "first_hex_digit_one_count",mB),("body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"js_text":text,"escape_chars":jP,"js_data":payload
  ,"js_encoded":sg}
def fU(byte,mode):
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
def ea(data,mode):
 return"".join(fU(byte,mode)for byte in data).encode("ascii")
def e7(mode):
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
def iR(raw,mode):
 dist=[0]*16;ent=0;first= -1;nS=0;nc=0;x_count=0;brace=0;nK=0
 pat=e7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nc+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nK+=1
   for c in digits:
    nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nc-x_count-brace-nS
 return(nc,x_count,ent,first,nS,tuple(dist),other,brace,
  nK)
def cD(data,mode,line_size,eol):
 raw=ea(data,mode)
 (nc,x_count,ent,first,nS,dist,other,brace,nK)=iR(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nc,x_count,ent,first,ou,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,
  dist,other,brace,nK)
 return body,encoded_chars,stats,lines
def fT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cD(data,alphabet_mode,line_size,eol)
def ck(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e7(mode)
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
 back=bytes(out);again,_c,_s,_l=cD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mw(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=fT(payload,alphabet_mode,
  line_size,eol)
 (n4,nI,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,x_count,
  mB)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"backslash_chars":8*n4,"x_chars":8*
  nI,"brace_chars":8*x_count,"hex_digit_chars":8*mI,
  "other_body_chars":8*rA,"line_crlfs":8*len(eol)*ou,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qS else 8*
  len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=ck(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"regex",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("backslash_count"
  ,n4),("x_count",nI),("first_escape_pos",jr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mI),("hex_digit_distribution",oP),(
  "other_body_chars",rA),("brace_count",x_count),(
  "first_hex_digit_one_count",mB),("body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"regex_text":text,"escape_chars":jP,"regex_data":
  payload,"regex_encoded":sg}
eK={}
def rN(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gK(packed_bytes,n,coder="lzma2",op="identifiers",bcj
 =False,ju=False,files=1,folders=None,ge=None,
 hQ=None):
 if folders is None:
  folders=1;ge=[packed_bytes];hQ=[n]
 pack=(1+rN(0)+rN(folders)+1+sum(rN(x)for x in
  ge)+1+1+4*folders+1)
 if coder=="lzma1":
  hB=1+3+rN(5)+5
 elif coder=="copy":
  hB=1+1
 else:
  hB=1+1+rN(1)+1
 if bcj:
  hB+=1+4
 unpack=(1+1+rN(folders)+1+folders*(rN(2 if bcj else 1)+
  hB)+1+sum(rN(x)for x in hQ)+(rN(n)if bcj
  else 0)+1+1+4*folders+1)
 if op=="none":
  name_prop=0;name_bytes=0
 elif op=="x":
  name_bytes=4;name_prop=1+rN(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rN(1+24*files)+1+24*files
 lB=(1+rN(files)+name_prop+(32 if ju else 0)+1)
 total=1+1+pack+unpack+1+lB+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lB,
  "name_bytes":name_bytes,"name_prop":name_prop}
def j9(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kg=False,rc=4,coder="lzma2",
 container_mode="primary",op="identifiers",solid=None,bcj=False,
 ju=False):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 wlit=max(1,ni(v))if v else 0
 nB=chunk_size if coder=="lzma2"else max(1,n)
 k5=[seq[i:i+nB]for i in range(0,n,nB)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dM=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;es=0;ic=0
 packed_bits=0;ld=0;decoded=[];ok=True;ge=[]
 for ci,chunk in enumerate(k5):
  base=ci*nB;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jH=0;counts["uncompressed_chunk"]+=1
   ld+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ld))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;ic+=pad;packed_bits+=payload+pad
   ge.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jH,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kK(chunk,i,window,max_len,overlap,kg)
   hL=ell<min_match
   if lazy and not hL and i+1<m:
    qa,_dn=kK(chunk,i+1,window,max_len,overlap,kg)
    if qa>=ell+1:
     hL=True
   if hL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rc>0 else[];tokens=[];mJ=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qw=ni(ell)
    if rc>0 and arg in ring:
     slot=ring.index(arg);charge=4+qw;tkind="rep_match"
    else:
     slot= -1;charge=20+qw;tkind="explicit_match"
    if rc>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rc:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mJ+=charge
  if coder=="lzma1":
   choice="lzma";jH=0;payload=mJ+32;pad=(-payload)%8;tc=0
   reset="lzma1"
  else:
   h4=mJ+32;qI=(-h4)%8;fC=m*wlit
   mM=(-fC)%8
   if 48+h4+qI<=24+fC+mM:
    choice="lzma"
   else:
    choice="uncompressed"
   tc=(24+fC+mM-(48+h4+qI))
   if choice=="lzma":
    jH=48;payload=h4;pad=qI;reset="dict+state+props"
   else:
    jH=24;payload=fC;pad=mM;reset="uncompressed"
    tc= -tc
  chunk_headers+=jH;ic+=pad;packed_bits+=jH+payload+pad
  ge.append((jH+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jH,payload,pad,tc))
  if choice=="lzma":
   dM+=mJ;es+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    ld+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,ld))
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
   uncomp_bits+=payload;ld+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    ld))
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
 if solid=="nonsolid"and len(k5)>1:
  end_control=8*len(k5)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gK(packed_bytes,n,coder=coder,op=op,bcj=
   bcj,ju=ju,files=files,folders=len(k5)or 1,
   ge=ge or[0],hQ=[len(c)for c in
   k5]or[0])
 else:
  meta=gK(packed_bytes,n,coder=coder,op=op,bcj=
   bcj,ju=ju,files=files)
 signature=256;go=8*meta["bytes"]
 if container_mode=="encoded_header":
  so=meta["bytes"];gh=24+8*so+8
  enc=gK(gh//8,so);nE=1+enc["pack"]+enc["unpack"]+1
  go=8*nE+gh
  meta=dict(meta,bytes=nE,encoded_header_packed=gh)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  go=0
 elif container_mode=="no_container":
  signature=0;go=0
 gD=dM+uncomp_bits
 split={"signature":signature,"metadata":go,"chunk_headers":
  chunk_headers,"tokens":gD,"end_marker":es,
  "padding":ic,"end_control":end_control}
 total=sum(split.values());payload=gD+es;header=total-payload
 fixed=total-gD
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(k5),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eK={}
def fW(byte,mode):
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
def eb(data,mode):
 return"".join(fW(byte,mode)for byte in data).encode("ascii")
def e8(mode):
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
def iS(raw,mode):
 dist=[0]*16;ent=0;first= -1;nS=0;dollar=0;quote=0;nc=0;u_count=0
 zero=0;one=0;pat=e8(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nc+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nS+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nc-u_count-zero-one-nS
 return(dollar,quote,nc,u_count,zero,one,ent,first,nS,tuple
  (dist),other)
def cE(data,mode,line_size,eol):
 raw=eb(data,mode)
 (dollar,quote,nc,u_count,zero,one,ent,first,nS,dist,other)\
  =iS(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nc,u_count,zero,one,ent,first,ou,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nS,dist,other)
 return body,encoded_chars,stats,lines
def fV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cE(data,alphabet_mode,line_size,eol)
def cl(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e8(mode)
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
 back=bytes(out);again,_c,_s,_l=cE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mD(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=fV(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n4,u_count,zero_count,one_count,
  jP,jr,ou,kC,max_line_len,mean_line_len
  ,mI,oP,rA)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n4,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mI,"other_body_chars":8*rA,"line_crlfs":8*len(eol)*
  ou,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qS
  else 8*len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cl(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"shell",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n4)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mI),(
  "hex_digit_distribution",oP),("other_body_chars",rA),(
  "body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"shell_text":text,"escape_chars":jP,"shell_data":
  payload,"shell_encoded":sg}
gN=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fR(byte,mode):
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
def dZ(data,mode):
 return"".join(fR(byte,mode)for byte in data).encode("ascii")
def e3(mode):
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
def iO(raw,mode):
 mp=mode in gN;dist=[0]*(8 if mp else 16);ent=0;first= -1
 dollar=0;quote=0;nc=0;u_count=0;x_count=0;jU=0;nS=0
 pat=e3(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nc+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nc-u_count-x_count-jU-nS
 return(dollar,quote,nc,u_count,x_count,jU,ent,first,
  nS,tuple(dist),other)
def cA(data,mode,line_size,eol):
 raw=dZ(data,mode)
 (dollar,quote,nc,u_count,x_count,jU,ent,first,nS,
  dist,other)=iO(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fR(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nc,u_count,x_count,jU,ent,first,
  ou,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nS,dist,other)
 return body,encoded_chars,stats,lines
def fQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def cd(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e3(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gN:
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
 back=bytes(out);again,_c,_s,_l=cA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mo(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=fQ(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n4,u_count,x_count,octal_digit_count,
  jP,jr,ou,kC,max_line_len,mean_line_len
  ,mI,oP,rA)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n4,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mI,"other_body_chars":8*rA,"line_crlfs":8*len(eol)*
  ou,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qS
  else 8*len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=cd(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"octal",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n4)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mI),("digit_distribution",oP),("other_body_chars",
  rA),("body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"octal_text":text,"escape_chars":jP,"octal_data":
  payload,"octal_encoded":sg}
dd=("octalesc",)
def iM(byte,mode):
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
def fO(data,mode):
 return"".join(iM(byte,mode)for byte in data).encode("ascii")
def gU(mode):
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
def m3(raw,mode):
 mp=mode in dd;dist=[0]*(8 if mp else 16);ent=0
 first= -1;dollar=0;quote=0;nc=0;u_count=0;x_count=0;jU=0;nS=0
 pat=gU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nc+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nc-u_count-x_count-jU-nS
 return(dollar,quote,nc,u_count,x_count,jU,ent,first,
  nS,tuple(dist),other)
def dW(data,mode,line_size,eol):
 raw=fO(data,mode)
 (dollar,quote,nc,u_count,x_count,jU,ent,first,nS,
  dist,other)=m3(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iM(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nc,u_count,x_count,jU,ent,first,
  ou,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nS,dist,other)
 return body,encoded_chars,stats,lines
def iL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dW(data,alphabet_mode,line_size,eol)
def dl(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gU(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dd:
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
 back=bytes(out);again,_c,_s,_l=dW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ql(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=iL(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,n4,u_count,x_count,octal_digit_count,
  jP,jr,ou,kC,max_line_len,mean_line_len
  ,mI,oP,rA)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*n4,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mI,"other_body_chars":8*rA,"line_crlfs":8*len(eol)*
  ou,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qS
  else 8*len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=dl(hN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"hex",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",n4)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mI),("digit_distribution",oP),("other_body_chars",
  rA),("body_chars",le))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"hex_text":text,"escape_chars":jP,"hex_data":
  payload,"hex_encoded":sg}
fF=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bS=("octalesc",)
def eZ(byte,mode):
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
def dg(data,mode):
 return"".join(eZ(byte,mode)for byte in data).encode("ascii")
def dQ(mode):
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
def eX(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gP(raw,mode):
 jb=mode in fF;mp=mode in bS
 if jb:
  dist=[0]*2
 elif mp:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nc=0;zero_count=0;x_count=0
 jU=0;nS=0;hu=0;pat=dQ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eX(m,mode);b_count+=token.count(98)
   nc+=token.count(92);x_count+=token.count(120)
   if jb:
    hu+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nc-zero_count-x_count-jU\
  -nS
 return(b_count,one_count,nc,zero_count,x_count,jU,ent,
  first,nS,tuple(dist),other,hu)
def b8(data,mode,line_size,eol):
 raw=dg(data,mode)
 (b_count,one_count,nc,zero_count,x_count,jU,ent,first,
  nS,dist,other,hu)=gP(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eZ(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nc,zero_count,x_count,jU,ent,
  first,ou,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nS,dist,other,hu)
 return body,encoded_chars,stats,lines
def eY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b8(data,alphabet_mode,line_size,eol)
def bU(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dQ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eX(m,mode)
   if mode in fF:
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
def ja(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=eY(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,n4,zero_count,x_count,octal_digit_count,
  jP,jr,ou,kC,max_line_len,mean_line_len
  ,mI,oP,rA,binary_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*n4,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mI,"other_body_chars":8*rA,
  "line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qS else 8*len(jC),"footer_crlf":0 if
  qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=bU(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"binary",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",n4),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mI),(
  "digit_distribution",oP),("other_body_chars",rA),(
  "body_chars",le),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"binary_text":text,"escape_chars":jP,"binary_data"
  :payload,"binary_encoded":sg}
eG=("primary","boundary","check","minimal","chrprint")
bC=("primary","boundary","check","minimal","chrprint",
 "dent")
bw=("binesc",)
bD=("octalesc",)
def dV(byte,mode):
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
def cx(data,mode):
 return"".join(dV(byte,mode)for byte in data).encode("ascii"
  )
def di(mode):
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
def dT(m,mode):
 return m.group(1)
def fJ(raw,mode):
 hH=mode in bC;jb=mode in bw
 mp=mode in bD
 if hH:
  dist=[0]*10
 elif jb:
  dist=[0]*2
 elif mp:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nc=0;binary_digit_count=0
 x_count=0;jU=0;nS=0;pat=di(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dT(m,mode);d_count+=token.count(100)
   nc+=token.count(92);x_count+=token.count(120)
   if hH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jb:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nc-binary_digit_count-x_count\
  -jU-nS
 total_digit_count=decimal_digit_count+binary_digit_count+jU+nS
 return(d_count,decimal_digit_count,nc,binary_digit_count,x_count,
  jU,ent,first,nS,tuple(dist),other,total_digit_count)
def bV(data,mode,line_size,eol):
 raw=cx(data,mode)
 (d_count,decimal_digit_count,nc,binary_digit_count,x_count,
  jU,ent,first,nS,dist,other,total_digit_count)=fJ(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dV(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nc,binary_digit_count,x_count,
  jU,ent,first,ou,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nS,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bV(data,alphabet_mode,line_size,eol)
def bI(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=di(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dT(m,mode)
   if mode in eG:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bw:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bD:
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
 back=bytes(out);again,_c,_s,_l=bV(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hG(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=dU(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,n4,binary_digit_count,x_count,
  octal_digit_count,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,
  total_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*n4,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mI,"other_body_chars":8*
  rA,"line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qS else 8*len(jC),
  "footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=bI(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"decimal",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  n4),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mI),("digit_distribution",
  oP),("other_body_chars",rA),("body_chars",le),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"decimal_text":text,"escape_chars":jP,
  "decimal_data":payload,"decimal_encoded":sg}
eN=("primary","boundary","check","minimal","chrprint")
bG=("primary","boundary","check","minimal","chrprint")
bl=("descesc","dent")
by=("binesc",)
bH=("octalesc",)
def ec(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dr(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ee(byte,mode):
 if mode=="minimal":
  return"\\t"+dr(byte)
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
  return"\\t"+ec(byte)
 return"\\t"+ec(byte)
def cF(data,mode):
 return"".join(ee(byte,mode)for byte in data).encode("ascii"
  )
def dt(mode):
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
def cm(m,mode):
 return m.group(1)
def fY(raw,mode):
 ix=mode in bG
 hH=mode in bl
 jb=mode in by;mp=mode in bH
 if ix:
  dist=[0]*3
 elif hH:
  dist=[0]*10
 elif jb:
  dist=[0]*2
 elif mp:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nc=0;decimal_digit_count=0
 x_count=0;jU=0;nS=0;pat=dt(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cm(m,mode)
   t_count+=token.count(116);nc+=token.count(92);x_count+=token.count(120)
   if ix:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jb:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nc-decimal_digit_count\
  -x_count-jU-nS
 total_digit_count=ternary_digit_count+decimal_digit_count+jU+nS
 return(t_count,ternary_digit_count,nc,decimal_digit_count,x_count
  ,jU,ent,first,nS,tuple(dist),other,total_digit_count)
def b0(data,mode,line_size,eol):
 raw=cF(data,mode)
 (t_count,ternary_digit_count,nc,decimal_digit_count,x_count,
  jU,ent,first,nS,dist,other,total_digit_count)=fY(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ee(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nc,decimal_digit_count,x_count
  ,jU,ent,first,ou,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nS,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def ed(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b0(data,alphabet_mode,line_size,eol)
def bO(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dt(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cm(m,mode)
   if mode in eN:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in by:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bH:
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
 back=bytes(out);again,_c,_s,_l=b0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iw(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=ed(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,n4,decimal_digit_count,x_count,
  octal_digit_count,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,
  total_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*n4,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mI,"other_body_chars":8*
  rA,"line_crlfs":8*len(eol)*ou,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qS else 8*len(jC),
  "footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=bO(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"ternary",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  n4),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mI),("digit_distribution",
  oP),("other_body_chars",rA),("body_chars",le),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"ternary_text":text,"escape_chars":jP,
  "ternary_data":payload,"ternary_encoded":sg}
cw=("primary","boundary","check","minimal","chrprint")
bc=("primary","boundary","check","minimal",
 "chrprint")
a7=("ternesc",)
a6=("descesc","dent")
ba=("binesc",)
be=("octalesc",)
def ce(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bX(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a2(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cg(byte,mode):
 if mode=="minimal":
  return"\\q"+bX(byte)
 if mode=="ternesc":
  return"\\t"+a2(byte)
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
  return"\\q"+ce(byte)
 return"\\q"+ce(byte)
def bM(data,mode):
 return"".join(cg(byte,mode)for byte in data).encode(
  "ascii")
def bY(mode):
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
def bB(m,mode):
 return m.group(1)
def do(raw,mode):
 eA=mode in bc
 ix=mode in a7
 hH=mode in a6
 jb=mode in ba
 mp=mode in be
 if eA:
  dist=[0]*4
 elif ix:
  dist=[0]*3
 elif hH:
  dist=[0]*10
 elif jb:
  dist=[0]*2
 elif mp:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nc=0;ternary_digit_count=0
 x_count=0;jU=0;nS=0;pat=bY(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bB(m,mode)
   q_count+=token.count(113);nc+=token.count(92);x_count+=token.count(120)
   if eA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ix:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hH:
    for c in digits:
     dist[c-48]+=1
   elif jb:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nc-ternary_digit_count\
  -x_count-jU-nS
 total_digit_count=quaternary_digit_count+ternary_digit_count+jU\
  +nS
 return(q_count,quaternary_digit_count,nc,ternary_digit_count,
  x_count,jU,ent,first,nS,tuple(dist),other,
  total_digit_count)
def bv(data,mode,line_size,eol):
 raw=bM(data,mode)
 (q_count,quaternary_digit_count,nc,ternary_digit_count,x_count,
  jU,ent,first,nS,dist,other,total_digit_count)=do(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cg(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nc,ternary_digit_count,
  x_count,jU,ent,first,ou,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cf(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bv(data,alphabet_mode,line_size,eol)
def bg(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bY(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bB(m,mode)
   if mode in cw:
    value=int(digits,4)
   elif mode in a7:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ba:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in be:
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
 back=bytes(out);again,_c,_s,_l=bv(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ez(seq,line_size=64,alphabet_mode="primary",ie
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=cf(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,n4,ternary_digit_count,x_count,
  octal_digit_count,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,
  total_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*n4,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mI,
  "other_body_chars":8*rA,"line_crlfs":8*len(eol)*ou,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qS else 8*
  len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=bg(hN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"quaternary",data_mode,n,8*len(jI),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  n4),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mI),("digit_distribution",
  oP),("other_body_chars",rA),("body_chars",le),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"quaternary_text":text,"escape_chars":jP,
  "quaternary_data":payload,"quaternary_encoded":sg}
eL=("primary","boundary","check","minimal","chrprint")
bE=("primary","boundary","check","minimal","chrprint")
a8=("quatesc",)
bk=("ternesc",)
bj=("descesc","dent")
bx=("binesc",)
bF=("octalesc",)
def d5(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dp(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def a3(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bh(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def d7(byte,mode):
 if mode=="minimal":
  return"\\5"+dp(byte)
 if mode=="quatesc":
  return"\\q"+a3(byte)
 if mode=="ternesc":
  return"\\t"+bh(byte)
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
  return"\\5"+d5(byte)
 return"\\5"+d5(byte)
def cC(data,mode):
 return"".join(d7(byte,mode)for byte in data).encode("ascii"
  )
def dq(mode):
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
def cj(m,mode):
 return m.group(1)
def fS(raw,mode):
 ik=mode in bE
 eA=mode in a8
 ix=mode in bk
 hH=mode in bj
 jb=mode in bx;mp=mode in bF
 if ik:
  dist=[0]*5
 elif eA:
  dist=[0]*4
 elif ix:
  dist=[0]*3
 elif hH:
  dist=[0]*10
 elif jb:
  dist=[0]*2
 elif mp:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nc=0
 quaternary_digit_count=0;x_count=0;jU=0;nS=0
 pat=dq(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cj(m,mode)
   if ik:
    five_count+=token.count(53)
   nc+=token.count(92);x_count+=token.count(120)
   if ik:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ix:
    for c in digits:
     dist[c-48]+=1
   elif hH:
    for c in digits:
     dist[c-48]+=1
   elif jb:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mp:
    jU+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nS+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nc-quaternary_digit_count\
  -x_count-jU-nS
 total_digit_count=senary_digit_count+quaternary_digit_count+jU+nS
 return(five_count,senary_digit_count,nc,quaternary_digit_count,
  x_count,jU,ent,first,nS,tuple(dist),other,
  total_digit_count)
def bZ(data,mode,line_size,eol):
 raw=cC(data,mode)
 (five_count,senary_digit_count,nc,quaternary_digit_count,x_count,
  jU,ent,first,nS,dist,other,total_digit_count)=fS(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=d7(byte,mode).encode("ascii")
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
 ou=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nc,quaternary_digit_count,
  x_count,jU,ent,first,ou,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nS,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def d6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bZ(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,n2):
 if not body:
  return b""if not n2 else None
 pV=[];pos=0
 for idx,ln in enumerate(n2):
  r3=body[pos:pos+ln]
  if len(r3)!=ln:
   return None
  pos+=ln;pV.append(r3)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pV:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pV)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dq(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cj(m,mode)
   if mode in eL:
    value=int(digits,5)
   elif mode in a8:
    value=int(digits,4)
   elif mode in bk:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bx:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bF:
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
 back=bytes(out);again,_c,_s,_l=bZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ij(seq,line_size=64,alphabet_mode="primary",ie=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=d6(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,n4,quaternary_digit_count,x_count,
  octal_digit_count,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,
  total_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*n4,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mI,
  "other_body_chars":8*rA,"line_crlfs":8*len(eol)*ou,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qS else 8*
  len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=bN(hN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"quinary",data_mode,n,8*len(jI),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",n4),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mI),("digit_distribution",oP),("other_body_chars",
  rA),("body_chars",le),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"quinary_text":text,"escape_chars":jP,
  "quinary_data":payload,"quinary_encoded":sg}
def cO(seq,line_size=64,alphabet_mode="primary",
 ie="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=g4(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ni(v))if v else 0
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
  oS=(data_bits+7)//8;data_bytes=dict_bytes+oS
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oS*8-data_bits)).to_bytes(oS,"big")if oS else b""
  else:
   sym=bytes(oS)
  payload=dictionary+sym;byte_pad=oS*8-data_bits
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
  jJ=(f"-----begin {member_name}-----")
  jC=(f"-----end {member_name}-----")
 else:
  jJ=(f"-----BEGIN {member_name}-----")
  jC=(f"-----END {member_name}-----")
 jI=jJ.encode()+eol;jB=jC.encode()+eol
 sg,le,stats,lines=bK(payload,
  alphabet_mode,line_size,eol)
 (l_count,enneaicosary_digit_count,n4,octaicosary_digit_count,
  x_count,octal_digit_count,jP,jr,ou,kC,
  max_line_len,mean_line_len,mI,oP,rA,
  total_digit_count)=stats
 os=len(lines)
 qS=container_mode in("no_header_footer","header_footer_excluded")
 lG=b""if qS else jI
 lH=b""if qS else jB;body=sg+(eol if lines else b"")
 text=lG+body+lH
 split={"header":0 if qS else 8*len(jJ),"header_crlf":0 if
  qS else 8*len(eol),"l_chars":8*l_count,"enneaicosary_digit_chars"
  :8*enneaicosary_digit_count,"backslash_chars":8*n4,
  "octaicosary_digit_chars":8*octaicosary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mI
  ,"other_body_chars":8*rA,"line_crlfs":8*len(eol)*ou,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qS else 8*
  len(jC),"footer_crlf":0 if qS else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ih=data_bits;jH=total-ih;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qS:
   if not raw.startswith(jI):
    ok=False
   raw=raw[len(jI):]
   if not raw.endswith(jB):
    ok=False
   raw=raw[:len(raw)-len(jB)]if jB else raw
  hN=raw
  if hN!=body:
   ok=False
  ig=a9(hN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ig is None:
   ok=False;ig=b""
  lu=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ig)!=lu:
   ok=False
  if alphabet_mode=="check":
   if len(ig)<4:
    ok=False;ig=b""
   else:
    body,chk=(ig[:-4],ig[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ig=body
  if ig!=payload:
   ok=False
  if len(ig)!=data_bytes:
   ok=False
  fork=ig
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fy=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fy-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];ld=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;ld+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,ld))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jH/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jH\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 ox=((0,n,"icosididary",data_mode,n,8*len(jI),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jJ,member_name,line_size,alphabet_mode,line_size,
  data_bytes,os,len(jI),le,ou,byte_pad,len
  (text),le,os,jP,len(jB),len(
  jB),len(text),line_size,data_mode,len(jI),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jJ.encode()),tuple(jC.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jI)),("data_bytes",data_bytes),("lines",
  os),("encoded_chars",le),("line_breaks",ou),(
  "escape_count",jP),("text_bytes",len(text)),("l_count",l_count
  ),("enneaicosary_digit_count",enneaicosary_digit_count),(
  "backslase_count",n4),("octaicosary_digit_count",
  octaicosary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mI),("digit_distribution",oP),("other_body_chars",
  rA),("body_chars",le),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jH,"preamble":jH,
  "payload":ih,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  ox,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ou,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jH,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ou,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ou,"archive_pad_bytes":ou,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(os,le,ou,le),
  "trailer_hex":(tuple(jB),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jI),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jI),"main_block":len
  (jI),"file_block":len(jI),"archive_block_bytes":len(
  jI)+len(jB),"dir_offset":len(jI),
  "dir_length":os,"offsets":(len(jI),),"header_bytes":
  jI,"enneaicosary_text":text,"escape_chars":jP,
  "enneaicosary_data":payload,"enneaicosary_encoded":sg}
def bQ(ids):
 key=tuple(ids)
 if key in eK:
  return eK[key]
 result=aG(list(ids));eK[key]=result
 return result
def aG(ids):
 freq=jD(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dJ(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cO(ids)
 c7=float(cO(ids,alphabet_mode=
  "octaicosesc")["total"])
 ct=float(cO(ids,alphabet_mode=
  "heptaicosesc")["total"])
 cY=float(cO(ids,alphabet_mode=
  "hexaicosesc")["total"])
 cv=float(cO(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bR=float(cO(ids,alphabet_mode=
  "icositetresc")["total"])
 cu=float(cO(ids,alphabet_mode=
  "icositriesc")["total"])
 cZ=float(cO(ids,alphabet_mode=
  "icosididesc")["total"])
 c4=float(cO(ids,alphabet_mode=
  "icosihenesc")["total"])
 gi=float(cO(ids,alphabet_mode="icosaesc")[
  "total"])
 cN=float(cO(ids,alphabet_mode="enneaesc")[
  "total"])
 dH=float(cO(ids,alphabet_mode="octaesc")[
  "total"])
 cW=float(cO(ids,alphabet_mode="heptaesc")[
  "total"])
 dA=float(cO(ids,alphabet_mode="hexaesc")[
  "total"])
 c8=float(cO(ids,alphabet_mode="pentaesc")[
  "total"])
 db=float(cO(ids,alphabet_mode="tetraesc")[
  "total"])
 eC=float(cO(ids,alphabet_mode="triesc")[
  "total"])
 eo=float(cO(ids,alphabet_mode="duoesc")[
  "total"])
 fD=float(cO(ids,alphabet_mode="unesc")[
  "total"])
 h9=float(cO(ids,alphabet_mode="nonesc")["total"
  ])
 fp=float(cO(ids,alphabet_mode="octesc")[
  "total"])
 eB=float(cO(ids,alphabet_mode="septesc")[
  "total"])
 im=float(cO(ids,alphabet_mode="senesc")["total"
  ])
 gu=float(ij(ids)["total"])
 dK=float(ez(ids)["total"])
 gC=float(iw(ids)["total"])
 f3=float(hG(ids)["total"])
 hv=float(ja(ids)["total"])
 nT=float(ql(ids)["total"]);jV=float(mo(ids)["total"])
 kb=float(mD(ids)["total"])
 jZ=float(mw(ids)["total"]);qr=float(sv(ids)["total"])
 ns=float(pZ(ids)["total"]);lP=float(nR(ids)["total"])
 mL=float(oZ(ids)["total"]);mP=float(o1(ids)["total"])
 mt=float(oA(ids)["total"]);ow=float(q4(ids)["total"])
 q8=float(sZ(ids)["total"]);hs=float(i7(ids)["total"])
 o7=float(rK(ids)["total"])
 hm=float(i2(ids)["total"])
 ho=float(i4(ids)["total"])
 hn=float(i3(ids)["total"])
 hr=float(i6(ids)["total"])
 hk=float(i0(ids)["total"])
 hl=float(i1(ids)["total"])
 hp=float(i5(ids)["total"])
 mT=float(o6(ids)["total"]);o5=float(rI(ids)["total"])
 o2=float(rF(ids)["total"]);nV=float(qn(ids)["total"])
 nU=float(qm(ids)["total"]);nP=float(qj(ids)["total"])
 o3=float(rG(ids)["total"]);ov=float(q3(ids)["total"])
 pd=float(rM(ids)["total"]);m9=float(pK(ids)["total"])
 n1=float(qy(ids)["total"]);na=float(pL(ids)["total"])
 nh=float(pR(ids)["total"]);oE=float(q9(ids)["total"])
 pJ=float(rU(ids)["total"]);lc=float(nr(ids)["total"])
 oV=float(rz(ids)["total"])
 io=float(j9(ids)["total"])
 pa=float(rL(ids)["total"]);mU=float(pb(ids)["total"])
 lJ=float(nQ(ids)["total"]);rJ=float(tw(ids)["total"])
 jg=float(kY(ids)["total"]);oh=float(qL(ids)["total"])
 fb=float(fZ(ids,0.5)[0])if n else 0.0
 jR=float(l6(ids)["total"])
 l7=float(oe(ids)["total"]);l4=float(ob(ids)["total"])
 oa=float(qH(ids)["total"]);l5=float(oc(ids)["total"])
 od=float(qJ(ids)["total"])
 ir=float(ke(ids)["total"])
 n9=float(qE(ids)["total"]);mV=float(pe(ids)["total"])
 hx=float(jf(ids)["total"])
 f4=float(hI(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];se=lj(ids)
 pm_c=sU(ids);gol=jF(ids);rans_c=oD(ids);tans_c=oU(ids)
 n0,_,_=hT(freq)
 lQ=float(sum(f*n0[x]for x,f in freq.items()))
 gz=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sx=n*h_bits;_,qG=sB(ids);bwt=pQ(ids);ppm=q6(ids)
 ctw=p1(ids);rep=fu(ids);dmc=p7(ids)
 l8=float(og(ids)["total"])
 ib=[("enneaicosary",b_lz),("octaicosary",c7),(
  "heptaicosary",ct),("hexaicosary",cY),(
  "pentaicosary",cv),("icositetradary",
  bR),("icositridary",cu),(
  "icosididary",cZ),("icosihenary",c4),(
  "icosary",gi),("enneadecary",cN),(
  "octodecary",dH),("heptadecary",cW),(
  "hexadecary",dA),("pentadecary",c8),(
  "tetradecary",db),("tridecary",eC),(
  "duodecary",eo),("undecary",fD),("nonary",
  h9),("octonary",fp),("septenary",eB)
  ,("senary",im),("quinary",gu),("quaternary",
  dK),("ternary",gC),("decimal",f3),(
  "binary",hv),("hex",nT),("octal",jV),("shell"
  ,kb),("regex",jZ),("js",qr),("css",ns),(
  "hent",lP),("uesc",mL),("utf7",mP),("puny",
  mt),("pct",ow),("qp",q8),("base91",hs),(
  "z85",o7),("base45",hm),("base62",ho),(
  "base58",hn),("base85",hr),("base16",hk),
  ("base32",hl),("base64",hp),("yenc",mT),(
  "xxe",o5),("uue",o2),("hqx",nV),("hog",nU),
  ("grp",nP),("wad",o3),("pak",ov),("zoo",pd)
  ,("arc",m9),("lha",n1),("arj",na),("cab",nh
  ),("rar",oE),("ar",pJ),("cpio",lc),("tar",
  oV),("7z",io),("zip",pa),("zlib",mU),(
  "gzip",lJ),("xz",rJ),("bzip2",jg),("lzx",
  oh),("lznt1",jR),("lzrw",l7),("lzjb",l4
  ),("lzf",oa),("lzma",l5),("lzo",od),("snappy",
  ir),("lz4",n9),("zstd",mV),("brotli",
  hx),("deflate",f4),("lzss",l8),("lzw",
  float(qK(ids)["total"])),("lz77",l8),("adaptive_huffman",
  float(f0(ids))),("elias_delta",float(se["totals"][
  "delta"])),("elias_gamma",float(se["totals"]["gamma"])),(
  "elias_omega",float(se["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lQ),
  ("shannon_length",gz),("fixed_length",float(n*ni(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sx),(
  "arithmetic_terminated",sx+2 if n else 0.0),("adaptive_arithmetic"
  ,fb),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qG)]
 jj=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  ib)
 elems=core["elements"];counts=core["counts"];n6=counts.get("literal",0)
 rep_n=0;lv=0;tj=n6;h3=core["archive_blocks"]
 fB=core["extra_n"];rZ=core["chunks"]
 def oR(vals):
  return(r12(sJ(vals)),r12(on(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sV(vals)))
 def nx(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def k6(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qA=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sz=sorted(qA,key=lambda r:(-r[1],repr(r[0])))[:10]
 lY=sorted(qA,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=ni(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mF=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "l_chars",split["l_chars"]),("enneaicosary_digit_chars",split[
  "enneaicosary_digit_chars"]),("backslash_chars",split["backslash_chars"
  ]),("octaicosary_digit_chars",split["octaicosary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 tc=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jh=[e[6]for e in elems]
 gs=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sx),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tj,n6,rep_n,lv,rZ,
  h3,fB,n,r12(ratio(tj,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lv,tj)),oR(ml_vals),oR(of_vals)
  ,oR(jh),nx(ml_vals),nx(of_vals),nx
  (core["rep_slots"]),nx([e[2]for e in elems]),mF,(core[
  "wlit"],core["chunk_size"],core["window"]),(rZ,h3,
  fB),(tj,rZ,n),tuple(sz),tuple(lY),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tc,k6((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),k6((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rZ,rZ),("header_block",h3,rZ),(
  "extra_block",fB,rZ),("token",tj,tj),(
  "literal",n6,tj),("rep_match",rep_n,tj),(
  "explicit_match",lv,tj),("match",rep_n+lv,tj)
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
 kh=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jX,prev=[],None
 for k in ks:
  pc=cO(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   r9=(0.0,)*6
  else:
   r9=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jX.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+r9);prev=vals
 cq=(gs,jj,kh,tuple(
  jX))
 primary=per_token
 def ki(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cO(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kZ(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 iy=[ki("line_76",line_size=76),ki("line_72",
  line_size=72),ki("no_wrapping",line_size=0),ki(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),ki
  ("minimal_enneaicosary",alphabet_mode="minimal"),ki(
  "octaicosary_escape",alphabet_mode="octaicosesc"),ki(
  "heptaicosary_escape",alphabet_mode="heptaicosesc"),ki(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),ki(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),ki(
  "icositetradary_escape",alphabet_mode="icositetresc"),ki(
  "icositridary_escape",alphabet_mode="icositriesc"),ki(
  "icosididary_escape",alphabet_mode="icosididesc"),ki(
  "icosihenary_escape",alphabet_mode="icosihenesc"),ki(
  "icosary_escape",alphabet_mode="icosaesc"),ki(
  "enneadecary_escape",alphabet_mode="enneaesc"),ki(
  "octodecary_escape",alphabet_mode="octaesc"),ki(
  "heptadecary_escape",alphabet_mode="heptaesc"),ki(
  "hexadecary_escape",alphabet_mode="hexaesc"),ki(
  "pentadecary_escape",alphabet_mode="pentaesc"),ki(
  "tetradecary_escape",alphabet_mode="tetraesc"),ki(
  "tridecary_escape",alphabet_mode="triesc"),ki(
  "duodecary_escape",alphabet_mode="duoesc"),ki(
  "undecary_escape",alphabet_mode="unesc"),ki("nonary_escape",
  alphabet_mode="nonesc"),ki("octonary_escape",alphabet_mode=
  "octesc"),ki("septenary_escape",alphabet_mode="septesc"),
  ki("senary_escape",alphabet_mode="senesc"),ki(
  "quinary_escape",alphabet_mode="quinesc"),ki(
  "quaternary_escape",alphabet_mode="quatesc"),ki(
  "ternary_escape",alphabet_mode="ternesc"),ki("decimal_escape",
  alphabet_mode="descesc"),ki("decimal_entity",alphabet_mode=
  "dent"),ki("binary_escape",alphabet_mode="binesc"),ki
  ("hex_escape",alphabet_mode="hexesc"),ki("octal_escape",
  alphabet_mode="octalesc"),ki("shell_escape",alphabet_mode=
  "shellesc"),ki("regex_escape",alphabet_mode="regexesc"),
  ki("js_escape",alphabet_mode="jsesc"),ki("css_escape"
  ,alphabet_mode="cssesc"),ki("html_entity",alphabet_mode="hent"
  ),ki("chr_printable",alphabet_mode="chrprint"),ki(
  "checksum_double_sha256",alphabet_mode="check"),ki("lf",
  line_mode="lf"),ki("longer_label",label_mode="longer"),
  ki("no_header_footer",container_mode="no_header_footer"),
  ki("header_footer_excluded",container_mode=
  "header_footer_excluded"),ki("crlfs_excluded",container_mode=
  "crlfs_excluded"),ki("container_excluded",container_mode=
  "data_only"),ki("data_8bit",data_mode="byte8"),ki(
  "data_utf8_newline",data_mode="utf8"),ki("data_dictionary",
  data_mode="dictionary"),ki("reversed",list(reversed(ids))),
  ki("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),ki("hapax_removed",[x for x in ids if x not in hapax]),
  ki("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  iy.append(ki(f"cap_{cap_k}_overflow",kZ(
   cap_k)))
 half=n//2
 sQ=[ki("first_half",ids[:half]),ki("second_half",
  ids[half:]),ki("even_positions",ids[1::2]),ki(
  "odd_positions",ids[0::2])]
 if hapax:
  nA=g4(hapax)[0];p8=[x for x in ids if x!=nA]
 else:
  p8=list(ids)
 sc=[]
 for x in ids:
  sc.append(x)
  if x in hapax:
   sc.append(x)
 j7=[ki("drop_one_hapax_type",p8),ki(
  "duplicate_hapax",sc)]
 variants=(tuple(iy),tuple(sQ),tuple(j7))
 sgt=te(freq)if n else{"h":0.0,"p0":0.0}
 rr=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mA(freq)[0];katz_h=hV(freq)[0];jm_h=lq(jm_qs(freqs))
 kn_h,mkn_h,_=lV(freq);wb_h,o4,_=mR(freq)
 si,rj,sd_b=ej(ids);huff_l=ratio(lQ,n)
 oM=ratio(gz,n);sl=float(ni(v))if v>1 else 0.0
 iV=(fZ(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qG,n)
 lz_c=len(l3(ids)["phrases"]);sD=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sW=ratio(sum(ppm["escape_counts"].values()),n)
 si=[("enneaicosary",ratio(b_lz,n)*ln2),("octaicosary",ratio(
  c7,n)*ln2),("heptaicosary",ratio(ct,n)*
  ln2),("hexaicosary",ratio(cY,n)*ln2),("pentaicosary",
  ratio(cv,n)*ln2),("icositetradary",ratio(
  bR,n)*ln2),("icositridary",ratio(cu,n
  )*ln2),("icosididary",ratio(cZ,n)*ln2),("icosihenary",
  ratio(c4,n)*ln2),("icosary",ratio(gi,n)*ln2),
  ("enneadecary",ratio(cN,n)*ln2),("octodecary",ratio(
  dH,n)*ln2),("heptadecary",ratio(cW,n)*ln2)
  ,("hexadecary",ratio(dA,n)*ln2),("pentadecary",ratio(
  c8,n)*ln2),("tetradecary",ratio(db,n)*ln2
  ),("tridecary",ratio(eC,n)*ln2),("duodecary",ratio(
  eo,n)*ln2),("undecary",ratio(fD,n)*ln2),(
  "nonary",ratio(h9,n)*ln2),("octonary",ratio(fp,n)
  *ln2),("septenary",ratio(eB,n)*ln2),("senary",ratio(
  im,n)*ln2),("quinary",ratio(gu,n)*ln2),(
  "quaternary",ratio(dK,n)*ln2),("ternary",ratio(
  gC,n)*ln2),("decimal",ratio(f3,n)*ln2),("binary",
  ratio(hv,n)*ln2),("hex",ratio(nT,n)*ln2),("octal",
  ratio(jV,n)*ln2),("shell",ratio(kb,n)*ln2),("regex",
  ratio(jZ,n)*ln2),("js",ratio(qr,n)*ln2),("css",ratio(
  ns,n)*ln2),("hent",ratio(lP,n)*ln2),("uesc",ratio(
  mL,n)*ln2),("utf7",ratio(mP,n)*ln2),("puny",ratio(
  mt,n)*ln2),("pct",ratio(ow,n)*ln2),("qp",ratio(q8,
  n)*ln2),("base91",ratio(hs,n)*ln2),("z85",ratio(o7,n)*
  ln2),("base45",ratio(hm,n)*ln2),("base62",ratio(ho,
  n)*ln2),("base58",ratio(hn,n)*ln2),("base85",ratio(
  hr,n)*ln2),("base16",ratio(hk,n)*ln2),("base32",
  ratio(hl,n)*ln2),("base64",ratio(hp,n)*ln2),("yenc"
  ,ratio(mT,n)*ln2),("xxe",ratio(o5,n)*ln2),("uue",ratio(
  o2,n)*ln2),("hqx",ratio(nV,n)*ln2),("hog",ratio(nU
  ,n)*ln2),("grp",ratio(nP,n)*ln2),("wad",ratio(o3,n)*ln2),
  ("pak",ratio(ov,n)*ln2),("zoo",ratio(pd,n)*ln2),("arc",
  ratio(m9,n)*ln2),("lha",ratio(n1,n)*ln2),("arj",ratio(
  na,n)*ln2),("cab",ratio(nh,n)*ln2),("rar",ratio(oE
  ,n)*ln2),("ar",ratio(pJ,n)*ln2),("cpio",ratio(lc,n)*ln2),
  ("tar",ratio(oV,n)*ln2),("7z",ratio(io,n)*ln2),("zip",
  ratio(pa,n)*ln2),("zlib",ratio(mU,n)*ln2),("gzip",ratio(
  lJ,n)*ln2),("xz",ratio(rJ,n)*ln2),("bzip2",ratio(
  jg,n)*ln2),("lzx",ratio(oh,n)*ln2),("lznt1",ratio(
  jR,n)*ln2),("lzrw",ratio(l7,n)*ln2),("lzjb",ratio(
  l4,n)*ln2),("lzf",ratio(oa,n)*ln2),("lzma",ratio(
  l5,n)*ln2),("lzo",ratio(od,n)*ln2),("snappy",ratio(
  ir,n)*ln2),("lz4",ratio(n9,n)*ln2),("zstd",ratio(
  mV,n)*ln2),("brotli",ratio(hx,n)*ln2),("deflate",
  ratio(f4,n)*ln2),("lzss",ratio(l8,n)*ln2),("lzw",
  ratio(qK(ids)["total"],n)*ln2),("lz77",ratio(l8,n)*ln2),(
  "adaptive_huffman",ratio(f0(ids),n)*ln2),("elias_delta",
  ratio(se["totals"]["delta"],n)*ln2),("elias_gamma",ratio(se[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(se["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sW),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sD),(
  "huffman",huff_l*ln2),("shannon_length",oM*ln2),("fixed_length",
  sl*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sx+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iV*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rr),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  o4),("perks",hJ(freqs,ratio(1,v))[0]),("laplace",
  hJ(freqs,1.0)[0]),("jeffreys",hJ(freqs,0.5)[0]),(
  "wolpert_wolf",hJ(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sO(freqs)["primary"])]+si
 mv={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 td=sd_b/ln2;entropy_comp=[]
 for label,val in si:
  val_b=val if label in mv else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,td)),r12(ratio(val_b-per_token,td))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rj]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];p2=nt=r6=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);p2+=ratio(count,v)
  nt+=ratio(k*count,n)
  nN=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);r6+=nN
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qF=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qF
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   p2),r12(nt),r12(nN),r12(r6),r12(qF),r12
   (cum_lz),r12(sJ([occ_lengths[i]for i in idx])),r12(sJ([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  r6+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sJ([occ_lengths[i
  ]for i in gt_idx])),r12(sJ([first_pos[x]for x in gt]))))
 nq=(h_bits,per_token)
 hK=g4(x for x,f in freq.items()if f>=3);per_id=[]
 s1,s0={},{}
 for ident in hK:
  f=freq[ident];p=ratio(f,n);oK= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sR=list(ids);sR.remove(ident)
  rD=[x for x in ids if x!=ident]
  def leave(seq):
   rp=jD(seq)
   hb=(dJ(rp)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cO(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nq):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qX=leave(sR);typ,rC=leave(rD)
  s1[ident]=rC[1]-nq[1];s0[ident]=qX[1]-nq[1]
  kT=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oK),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kT),r12(ratio(kT,b_lz)))+occ+typ)
 if hK:
  nd=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rV=[g4(x for x in hK if test(s1[x]))for
   test in nd]
  nD=sorted(hK,key=lambda x:(-freq[x],repr(x)))
  p9=sorted(hK,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(s1[x]),r12(s0[x])
    )
  eligible=(len(hK),stats4([s1[x]for x in hK]),
   stats4([s0[x]for x in hK]),[(len(bd),bd)for bd in
   rV],[entry(x)for x in nD[:10]],[entry(x)for x in p9[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(on(vals)),r12(sV(vals))]
  bands={"above_mean":g4(x for x,f in freq.items()if f*v>n),
   "at_mean":g4(x for x,f in freq.items()if f*v==n),
   "below_mean":g4(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"enneaicosary":cq,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mK(ids):
 freq=jD(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def ny():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jn():
 out=[]
 for text in ny():
  out+=re.findall(r"analyze_results identifier-enneaicosary-escape",text,
   flags=re.IGNORECASE)
 return out
def en():
 return sum(len(re.findall(r"identifier-enneaicosary-escape",t,flags=re.
  IGNORECASE))for t in ny())
def test_analyze_results_identifier_enneaicosary_escape_total():
 ids=c6();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneaicosary_escape_maximum():
 ids=c6()
 assert max(jD(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hj(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_enneaicosary_escape_minimum():
 ids=c6()
 assert min(jD(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hj(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_enneaicosary_escape_plugin():
 sY=bQ(c6())
 assert sY["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_enneaicosary_escape_primary():
 sY=bQ(c6())
 assert sY["enneaicosary"]==EXPECTED_ENNEAICOSARY
 assert sY["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ENNEAICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","l_chars",
  "enneaicosary_digit_chars","backslash_chars","octaicosary_digit_chars",
  "x_chars","octal_digit_chars","hex_digit_chars","other_body_chars",
  "line_crlfs","final_crlf","footer","footer_crlf",]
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==29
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ENNEAICOSARY[1])==108
 assert EXPECTED_ENNEAICOSARY[1][0][0]=="enneaicosary"
 assert EXPECTED_ENNEAICOSARY[1][1][0]=="octaicosary"
 assert EXPECTED_ENNEAICOSARY[1][2][0]=="heptaicosary"
 assert EXPECTED_ENNEAICOSARY[1][3][0]=="hexaicosary"
 assert EXPECTED_ENNEAICOSARY[1][4][0]=="pentaicosary"
 assert EXPECTED_ENNEAICOSARY[1][5][0]=="icositetradary"
 assert EXPECTED_ENNEAICOSARY[1][6][0]=="icositridary"
 assert EXPECTED_ENNEAICOSARY[1][7][0]=="icosididary"
 assert EXPECTED_ENNEAICOSARY[1][8][0]=="icosihenary"
 assert EXPECTED_ENNEAICOSARY[1][9][0]=="icosary"
 assert EXPECTED_ENNEAICOSARY[1][10][0]=="enneadecary"
 assert EXPECTED_ENNEAICOSARY[1][11][0]=="octodecary"
 assert EXPECTED_ENNEAICOSARY[1][12][0]=="heptadecary"
 assert EXPECTED_ENNEAICOSARY[1][13][0]=="hexadecary"
 assert EXPECTED_ENNEAICOSARY[1][14][0]=="pentadecary"
 assert EXPECTED_ENNEAICOSARY[1][15][0]=="tetradecary"
 assert EXPECTED_ENNEAICOSARY[1][16][0]=="tridecary"
 assert EXPECTED_ENNEAICOSARY[1][17][0]=="duodecary"
 assert EXPECTED_ENNEAICOSARY[1][18][0]=="undecary"
 assert EXPECTED_ENNEAICOSARY[1][19][0]=="nonary"
 assert EXPECTED_ENNEAICOSARY[1][20][0]=="octonary"
 assert EXPECTED_ENNEAICOSARY[1][21][0]=="septenary"
 assert EXPECTED_ENNEAICOSARY[1][22][0]=="senary"
 assert EXPECTED_ENNEAICOSARY[1][23][0]=="quinary"
 assert EXPECTED_ENNEAICOSARY[1][24][0]=="quaternary"
 assert EXPECTED_ENNEAICOSARY[1][25][0]=="ternary"
 assert EXPECTED_ENNEAICOSARY[1][26][0]=="decimal"
 assert EXPECTED_ENNEAICOSARY[1][27][0]=="binary"
 assert EXPECTED_ENNEAICOSARY[1][28][0]=="hex"
 assert EXPECTED_ENNEAICOSARY[1][29][0]=="octal"
 assert EXPECTED_ENNEAICOSARY[1][30][0]=="shell"
 assert EXPECTED_ENNEAICOSARY[1][31][0]=="regex"
 assert EXPECTED_ENNEAICOSARY[1][32][0]=="js"
 assert EXPECTED_ENNEAICOSARY[1][33][0]=="css"
 assert EXPECTED_ENNEAICOSARY[1][34][0]=="hent"
 assert EXPECTED_ENNEAICOSARY[1][35][0]=="uesc"
 assert EXPECTED_ENNEAICOSARY[1][36][0]=="utf7"
 assert EXPECTED_ENNEAICOSARY[1][37][0]=="puny"
 assert EXPECTED_ENNEAICOSARY[1][38][0]=="pct"
 assert EXPECTED_ENNEAICOSARY[1][39][0]=="qp"
 assert EXPECTED_ENNEAICOSARY[1][40][0]=="base91"
 assert EXPECTED_ENNEAICOSARY[1][41][0]=="z85"
 assert EXPECTED_ENNEAICOSARY[1][42][0]=="base45"
 assert EXPECTED_ENNEAICOSARY[1][43][0]=="base62"
 assert EXPECTED_ENNEAICOSARY[1][44][0]=="base58"
 assert EXPECTED_ENNEAICOSARY[1][45][0]=="base85"
 assert EXPECTED_ENNEAICOSARY[1][46][0]=="base16"
 assert EXPECTED_ENNEAICOSARY[1][47][0]=="base32"
 assert EXPECTED_ENNEAICOSARY[1][48][0]=="base64"
 assert EXPECTED_ENNEAICOSARY[1][49][0]=="yenc"
 assert EXPECTED_ENNEAICOSARY[1][50][0]=="xxe"
 assert EXPECTED_ENNEAICOSARY[1][51][0]=="uue"
 assert EXPECTED_ENNEAICOSARY[1][52][0]=="hqx"
 assert EXPECTED_ENNEAICOSARY[1][53][0]=="hog"
 assert EXPECTED_ENNEAICOSARY[1][54][0]=="grp"
 assert EXPECTED_ENNEAICOSARY[1][55][0]=="wad"
 assert EXPECTED_ENNEAICOSARY[1][56][0]=="pak"
 assert EXPECTED_ENNEAICOSARY[1][57][0]=="zoo"
 assert EXPECTED_ENNEAICOSARY[1][58][0]=="arc"
 assert EXPECTED_ENNEAICOSARY[1][59][0]=="lha"
 assert EXPECTED_ENNEAICOSARY[1][60][0]=="arj"
 assert EXPECTED_ENNEAICOSARY[1][61][0]=="cab"
 assert EXPECTED_ENNEAICOSARY[1][62][0]=="rar"
 assert EXPECTED_ENNEAICOSARY[1][63][0]=="ar"
 assert EXPECTED_ENNEAICOSARY[1][64][0]=="cpio"
 assert EXPECTED_ENNEAICOSARY[1][65][0]=="tar"
 assert EXPECTED_ENNEAICOSARY[1][66][0]=="7z"
 assert EXPECTED_ENNEAICOSARY[1][67][0]=="zip"
 assert EXPECTED_ENNEAICOSARY[1][68][0]=="zlib"
 assert EXPECTED_ENNEAICOSARY[1][69][0]=="gzip";assert prim[42][22][7][0]=="l_count"
 assert prim[42][22][8][0]=="enneaicosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="octaicosary_digit_count"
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
 assert EXPECTED_ENNEAICOSARY[1][70][0]=="xz"
 for row in EXPECTED_ENNEAICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ENNEAICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_enneaicosary_escape_prefix():
 rows=EXPECTED_ENNEAICOSARY[3];prim=EXPECTED_ENNEAICOSARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_enneaicosary_escape_variants():
 sY=bQ(c6())
 assert sY["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==58
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_enneaicosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneaicosary_escape_comp():
 sY=bQ(c6())
 assert sY["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==141
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["enneaicosary",
  "octaicosary","heptaicosary","hexaicosary","pentaicosary",
  "icositetradary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sY["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sY["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_enneaicosary_escape_spectrum():
 sY=bQ(c6())
 assert sY["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_enneaicosary_escape_eligible():
 sY=bQ(c6())
 assert sY["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_enneaicosary_escape_elig_ids():
 pN=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pN+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pN)==EXPECTED_ELIGIBLE[0]
 assert len(set(pN))==len(pN);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pN);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneaicosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pP=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pP==sorted(pP)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_enneaicosary_escape_summary():
 sY=bQ(c6())
 assert sY["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_enneaicosary_escape_bands():
 sY=bQ(c6())
 assert sY["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneaicosary_escape_top_shares():
 ids=c6();assert mK(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_enneaicosary_escape_top10():
 freq=jD(c6())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_enneaicosary_escape_bottom10():
 freq=jD(c6())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_enneaicosary_escape_dist():
 freq=jD(c6())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_enneaicosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sb(1)+gamma)<1e-9
 assert abs(rB(1)-math.pi**2/6)<1e-9;assert fm(5)=="00101"
 assert fh(5)=="01101";assert fq(4)=="101000"
 assert ca(1)==[0];assert ca(2)==[1]
 assert ca(3)==[0,0];assert ca(4)==[1,0]
 assert ef(0)==8
 assert bK(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0
  ,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0),0,0),[])
 assert bK(b"\x00","primary",64,b"\r\n")[0]==b"\\l00"
 assert bK(b"Hello","primary",64,b"\r\n")[0]==b"\\l2E\\l3E\\l3L"b"\\l3L\\l3O"
 assert bK(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\l00\\l8N"
 assert bK(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\l0\\l1\\lA\\l8N"
 assert bK(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]==b"\\a00\\a9C"
 assert a9(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\a9D\r\n","heptaicosesc",64,b"\r\n",
  [4])is None
 assert bK(b"\x00\xff","octaicosesc",64,b"\r\n")[0]==b"\\j00\\j93"
 assert a9(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\j94\r\n","octaicosesc",64,b"\r\n",[
  4])is None
 assert bK(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert a9(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\z9M\r\n","hexaicosesc",64,b"\r\n",[
  4])is None
 assert bK(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert a9(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\yA6\r\n","pentaicosesc",64,b"\r\n",
  [4])is None
 assert bK(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert a9(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\kB0\r\n","icositetresc",64,b"\r\n",
  [4])is None
 assert bK(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a9(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\gB3\r\n","icositriesc",64,b"\r\n",[
  4])is None
 assert bK(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a9(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\vBE\r\n","icosididesc",64,b"\r\n",[
  4])is None
 assert bK(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a9(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a9(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[
  4])is None
 assert bK(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a9(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a9(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bK(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a9(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a9(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bK(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a9(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a9(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bK(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a9(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a9(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bK(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a9(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a9(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bK(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a9(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a9(b"\\p121\r\n","pentaesc",64,b"\r\n",[5]
  )is None
 assert bK(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a9(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a9(b"\\q144\r\n","tetraesc",64,b"\r\n",[5]
  )is None
 assert bK(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a9(b"\\t000\\t168\r\n","triesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a9(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bK(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bK(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bK(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bK(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bK(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bK(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bK(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\l35\\l00"
 assert a9(b"\\l00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert a9(b"\\l2E\\l3E\r\n","primary",64,b"\r\n",
  [8])==b"He"
 assert a9(b"\\l8N\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert a9(b"\\l0a\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0b\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0c\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0d\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0e\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0f\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0g\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0h\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0i\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0j\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0k\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0l\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0m\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0n\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0o\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0p\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0q\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0r\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0s\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l8O\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\lSS\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\l0T\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert a9(b"l00\r\n","primary",64,b"\r\n",[3])is None
 assert a9(b"\\l0\r\n","primary",64,b"\r\n",[3])is None
 assert a9(b"\\l0\\l1\\lA\\l8N\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a9(b"\\l00\r\n","minimal",64,b"\r\n",[4])is None
 assert a9(b"\\d000\\d193\r\n","duoesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a9(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert a9(b"\\u000\\u212\r\n","unesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a9(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a9(b"\\9000\\9313\r\n","nonesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a9(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert a9(b"\\8000\\8377\r\n","octesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a9(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert a9(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a9(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert a9(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert a9(b"\\t100111\r\n","ternesc",64,b"\r\n",[
  8])is None
 assert bK(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a9(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bK(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a9(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a9(b"Hi&<>$'\\l35\\l00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a9(b"\\l00 \r\n","primary",64,b"\r\n",[5])is None
 assert a9(b"\\l00\t\r\n","primary",64,b"\r\n",[5]
  )is None
 assert a9(b"\xff\\n00\r\n","primary",64,b"\r\n",[
  5])is None
 nj=bK(b"foob","check",64,b"\r\n")
 ra=a9(nj[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nj[3]])
 assert ra[:4]==b"foob";assert len(ra)==8
 single=cO(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneaicosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneaicosary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("l_count",single["data_bytes"])
 assert single["fields"][8]==("enneaicosary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("octaicosary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cO(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cO(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qC=cO([f"x{i}"for i in range(70)]);assert qC["chunks"]==1
 assert qC["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"octaicosesc"},{"alphabet_mode":"heptaicosesc"},{
  "alphabet_mode":"hexaicosesc"},{"alphabet_mode":"pentaicosesc"},{
  "alphabet_mode":"icositetresc"},{"alphabet_mode":"icositriesc"},{
  "alphabet_mode":"icosididesc"},{"alphabet_mode":"icosihenesc"},{
  "alphabet_mode":"icosaesc"},{"alphabet_mode":"enneaesc"},{
  "alphabet_mode":"octaesc"},{"alphabet_mode":"heptaesc"},{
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
  assert cO(seq,**kw)["decode_ok"]is True,kw
 assert ij(seq)["decode_ok"]is True
 assert ez(seq)["decode_ok"]is True
 assert iw(seq)["decode_ok"]is True
 assert mD(seq)["decode_ok"]is True
 assert mw(seq)["decode_ok"]is True;assert sv(seq)["decode_ok"]is True
 assert pZ(seq)["decode_ok"]is True;assert nR(seq)["decode_ok"]is True
 assert oA(seq)["decode_ok"]is True;assert q4(seq)["decode_ok"]is True
 assert i7(seq)["decode_ok"]is True;assert rK(seq)["decode_ok"]is True
 assert i2(seq)["decode_ok"]is True
 assert i2(seq)["decode_ok"]is True
 assert i4(seq)["decode_ok"]is True;assert rG(seq)["decode_ok"]is True
 assert q3(seq)["decode_ok"]is True;assert pK(seq)["decode_ok"]is True
 assert pL(seq)["decode_ok"]is True;assert pR(seq)["decode_ok"]is True
 assert q9(seq)["decode_ok"]is True;assert rU(seq)["decode_ok"]is True
 assert nr(seq)["decode_ok"]is True
 assert j9(seq)["decode_ok"]is True;assert rL(seq)["decode_ok"]is True
 assert pb(seq)["decode_ok"]is True;assert nQ(seq)["decode_ok"]is True
 assert tw(seq)["decode_ok"]is True;assert kY(seq)["decode_ok"]is True
 assert qL(seq)["decode_ok"]is True;assert l6(seq)["decode_ok"]is True
 assert ob(seq)["decode_ok"]is True;assert qH(seq)["decode_ok"]is True
 assert oc(seq)["decode_ok"]is True;assert qJ(seq)["decode_ok"]is True
 assert ke(seq)["decode_ok"]is True;assert qE(seq)["decode_ok"]is True
 assert pe(seq)["decode_ok"]is True
 assert jf(seq)["decode_ok"]is True
 assert hI(seq)["decode_ok"]is True
 assert og(seq)["decode_ok"]is True;assert rT(seq)["decode_ok"]is True
 assert f0(seq)==rT(seq)["total"];empty=bQ([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["enneaicosary"][3]==()
 rf=bQ(["a"]*20);assert rf["eligible"][0]==1
 assert rf["plugin"][0]==0.0;assert rf["primary"]>0.0
 oo=["a","b","a","c","a","b"];mixed=bQ(oo)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sU(seq)["decode_ok"]is True
 assert jF(seq)["decode_ok"]is True
 assert oU(seq)["decode_ok"]is True;assert oD(seq)["decode_ok"]is True
 assert lj(seq)["decode_ok"]is True;assert qK(seq)["decode_ok"]is True
def test_analyze_results_identifier_enneaicosary_escape_first_last():
 ids=c6();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jn()==EXPECTED_DOC_ANCHORS
 assert en()==EXPECTED_DOC_OCCURRENCES
