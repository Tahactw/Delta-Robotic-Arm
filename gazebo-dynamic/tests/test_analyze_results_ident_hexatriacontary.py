"""Static parity contract (#9613): scripts/analyze_results.py identifier-hexatriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_hexatriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_hexatriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEXATRIACONTARY,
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
    bE,
    bh,
    ar,
    aJ,
    aq,
    aM,
    ah,
    al,
    aj,
    ad,
    ac,
    aG,
    au,
    ai,
    at,
    aH,
    aI,
    a8,
    aE,
    aR,
    aF,
    aQ,
    aK,
    aL,
    aZ,
    aX,
    a3,
    bf,
    a2,
    aY,
    bg,
    a9,
    aS,
    ba,
    a7,
    be,
    bj,
    by,
    bu,
    an,
    aA,
    am,
    aD,
    ae,
    ak,
    ag,
    ab,
    aa,
    ax,
    ap,
    af,
    ao,
    ay,
    az,
    a4,
    av,
    aO,
    aw,
    aN,
    aB,
    aC,
    aW,
    aT,
    a1,
    bb,
    a0,
    aV,
    bc,
    a5,
    aP,
    a6,
    bA,
    bs,
    bv,
    bm,
    bW,
    bl,
    bz,
    bk,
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
def dx():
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
def j5(ids):
 return Counter(ids)
def hM(ids,target):
 return sorted(x for x,f in j5(ids).items()if f==target)
def oQ(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tc(vals):
 return sum(vals)/len(vals)if vals else 0.0
def to(vals):
 if not vals:
  return 0.0
 mu=tc(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tc(vals)),r12(oQ(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def ed(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sF(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def r4(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def th(freqs,n=None,v=None,js=None,oC=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oC is None:
  oC=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oC):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sF(big_a+1)-sum(((f+a)/big_a)*sF(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);s8=rows[0]if rows else None
 for r in rows:
  if s8 is None or r["w"]>s8["w"]:
   s8=r
 return{"rows":rows,"primary":primary,"map":s8,"n":n,"v":v}
i2=0.5772156649015328606
def dZ(k):
 qO=sum(1/j for j in range(1,k));psi_k= -i2+qO
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qT=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qT
def d6(freq):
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
def eL(ids):
 freq=j5(ids);n,v=len(ids),len(freq)
 lS=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 ky=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lS],[(label,0.0)for label in
   ky],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=ed(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tl=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dZ(f))for f in freq.
  values())
 qr=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qr*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  q5=0.0
  for ident,f in freq.items():
   tw=dict(freq);tw[ident]-=1;q5+=(f/n)*ed(tw)
  ot=n*h-(n-1)*q5
 else:
  ot=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sN=[("miller_madow",h+corr),("panzeri_treves",tl),(
  "grassberger",grassberger),("hausser_strimmer",d6(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",ot)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tD=sum(1 for f in freq.values()if f>10)
 sC=sum(1 for f in freq.values()if 2<=f<=10)
 lA=(tD+sC/theta if theta>0 else float(v))
 if qr>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qr*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qr+v1/qr*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 j8=(v/qr if qr>0 else float(v))
 rN=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lA),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  j8),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sN,rN,sd_b
def ie(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sF(big_a+1)-sum(((f+beta)/big_a)*sF(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def ha(freqs,tx):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tx>=1:
  return 0.0
 return-sum((1-tx)*(f/n)*math.log((1-tx)*(f/n))for f in freqs)
def tW(freqs,tx,split):
 base=ha(freqs,tx)
 if tx>0 and split>0:
  return base+tx*math.log(split/tx)
 return base
def nm(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tx=v1/(n+v1)if n+v1>0 else 0.0
 return(ha(freqs,tx),tW(freqs,tx,v1),tx)
def lT(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jP(ps,qs):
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
def kn_qs(freqs,qz=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qz*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qz,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gS(freq):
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
 _,_,_,_,c1,c2,c3=gS(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mr(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lT(qs),lT(qms),lam
def iu(freq):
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
def mq(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lT(jm_qs(freqs)),iu(freq))
def qV(freq,pr=5,qz=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pr for f in freqs];sD=n if n_q is None else n_q
 qs=[(f-qz)/sD if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tx=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tI=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tx/tI if tI else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lT(qs),"alpha":alpha,"r":tx,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def it(freq):
 raw=qV(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pr=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pr for f in freqs];sD=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sD if s and sD else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lT(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def m4(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fZ(freq,kmax=10,sb=False,use_z=True,kJ=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rq=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rq):
  q=rq[idx-1]if idx else 0;t=(rq[idx+1]if idx+1<len(rq)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rq if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kJ is not None:
  b=kJ;a=tc([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sb else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tc(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pe(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tG(freq,kmax=10,sb=False,use_z=True,kJ=None,
 tx=None,qz="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fZ(freq,kmax=kmax,sb=
  sb,use_z=use_z,kJ=kJ)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tx is None else tx
 def qL(k):
  if qz=="none":
   return float(k)
  if qz=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pe(k,b)
 fstars=[qL(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lT(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kG(freq):
 raw=tG(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def d9(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iq(tX):
 items=sorted(tX.items())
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
def cw(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def iS(freq):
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
def eX(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iq(freq);h_bits=ed(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gr(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nL(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mA(seq):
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
def s4(seq,nl=None):
 parse=mA(seq);v=(len(set(seq))if nl is None else nl)
 literal=nL(max(v,1))
 bits=sum(nL(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nL(max(parse["dict_size"],1))
 return parse,float(bits)
def s5(seq):
 n=len(seq);freq=j5(seq)
 h_bits=(ed(freq)/math.log(2)if n else 0.0);parse,bits=s4(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def na(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kE(seq):
 sent="__sentinel__";tq=set(seq)
 while sent in tq:
  sent+="_"
 return sent
def iX(ranks):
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
def cP(ranks):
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
def mQ(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tC(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cy(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qj(seq,g0="first",rk=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=na)
 if g0=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cP([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kE(seq);ext=seq+[sent]
  if g0=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iX([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tC(last)
 if rk is not None:
  iE=list(rk)
 elif sent is not None:
  iE=[sent]+alphabet
 else:
  iE=alphabet
 mtf=mQ(last,iE)
 h_mtf_bits=cy(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cy(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nR=[];idx=primary_index
 for _ in range(m):
  nR.append(last[idx]);idx=lf[idx]
 tv=nR[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tv==ext,}
def rB(seq,oP=2,method="C",ni=True,ri=None):
 seq=list(seq);n=len(seq);tS=len(set(seq))
 tT=(tS if ri is None else ri)
 contexts={o:{}for o in range(oP+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kp=None
  for order in range(oP,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sz=contexts[order].get(ctx)
   if not sz:
    escape_counts[order]+=1
    continue
   total=sum(sz.values());distinct=len(sz);c=sz.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kp=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kp is None:
   kp= -1;prob*=(1/tT if tT>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kp)
  if ni or kp<0:
   top=oP
  else:
   top=kp
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sz=contexts[order].setdefault(ctx,Counter());sz[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oD(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qv(seq,oO=2,alpha=0.5,prior=0.5,lu=None):
 seq=list(seq);n=len(seq);tS=len(set(seq))
 tR=(tS if lu is None else lu);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tg(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(oO,t)+1)]
  for ctx in path:
   tg(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tR)if tR>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kz=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tR>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tR))
  nO=None;nN=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==oO:
    new_pw=node["log_pe"]
   else:
    if nO is not None:
     node["sum_child"]+=(nN-nO)
    new_pw=oD(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nO,nN=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kz;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rn(node,depth,oO=2,prior=0.5):
 if depth==oO:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def ku(seq,tie="min_repr",lK="overlap",pr=2,cap=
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
  if lK=="nonoverlap":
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
  if best<pr:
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
def gA(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gA(a,rules)+gA(b,rules)
def fW(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=ku(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nL(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qB(seq,alpha0=0.5,pr=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oT(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oT(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cQ=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pr and(not guard or cQ>st["tc"][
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
def o3(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hz(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pU(freq,m,alloc="primary"):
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
def o5(seq,m=None,alloc="primary",fG="asc",sR=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=j5(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fG=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hz(freq)
 q=pU(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oV=(list(range(n))if sR else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oV:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sH=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sH+math.log2(x_final)
 else:
  total_bits=float(8*(sH+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rW=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rW[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rW[slot]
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
 qH=list(reversed(seq))if sR else list(seq)
 decode_ok=bool(ok and decoded==qH)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sH,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sH-len
  (stack),"decoded":decoded}
def hA(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pp(seq,table_l=None,alloc="primary",fG="asc",
 sR=False,end_state=None,iV=None,spread=2654435761):
 seq=list(seq);freq=j5(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fG=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hz(freq)
 q=pU(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hA(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oV=(list(range(n))if sR else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oV:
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
 initial=cur;sH=sum(nb_by_pos)
 if iV is None:
  iV=r_bits
 total_bits=float(iV+sH)if n else 0.0;stack=list(emitted)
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
 qH=list(reversed(seq))if sR else list(seq)
 decode_ok=bool(ok and decoded==qH and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sH,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sH if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gJ(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gI(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gJ(m)
 return q+1+(b-1 if rem<cutoff else b)
def eV(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gJ(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gX(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hz(freq)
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
def j7(ids,o4="freq_desc",sQ=None,unary="zeros_one"):
 ids=list(ids);freq=j5(ids);order=gX(ids,freq,o4)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sQ is not None:
  m_star=sQ
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gI(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gI(r,m_star)for r in occ_ranks]
 codewords={x:eV(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gJ(m_star);ok=True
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
def eS(v):
 return 2*(v.bit_length()-1)+1
def eR(v):
 fl=v.bit_length()-1
 return eS(fl+1)+fl
def eT(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gE(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fP(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fL(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fP(fl+1)+suffix
def fT(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cT(v):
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
def f2(v):
 return"0"*(v-1)+"1"
i1=(("delta",fL,eR),("gamma",
 fP,eS),("omega",fT,eT)
 ,("fibonacci",cT,gE),("unary",f2,
 lambda v:v))
def gd(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gc(bits,pos):
 head,pos=gd(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def ge(bits,pos):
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
e5={"delta":gc,"gamma":gd,"omega":
 ge}
def lQ(ids,o4="freq_desc",offset=0):
 ids=list(ids);freq=j5(ids);order=gX(ids,freq,o4)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in i1:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=e5[label](bits,pos)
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
def mX(freq,limit=10,ou=False,rZ=False,
 fQ=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nL(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hz(freq);rank={x:i for i,x in enumerate(asc)}
 def tJ(x):
  return-rank[x]if rZ else rank[x]
 tK=[(freq[x],0,tJ(x),x)for x in asc]
 tK.sort(key=lambda t:(t[0],t[1],t[2]))
 if fQ:
  queue=sorted(tK,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tK)
 for _level in range(used,1,-1):
  rw=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rw.append((a[0]+b[0],1,len(rw),(a,b)))
  merged=tK+rw
  merged.sort(key=lambda t:(t[0],-t[1]if ou else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tn(ids,limit=10,**kw):
 ids=list(ids);freq=j5(ids)
 lengths,feasible,used=mX(freq,limit,**kw);codewords={}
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
pK="\uffffNYT"
def pT(counts,distinct,mS,kc,gN):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gN is not None:
   weight=counts.get(x,0)+(gN or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kc:
  heap.append((mS,0,pK,len(distinct),("leaf",pK)))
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
def k0(seq,bitstring,distinct,width,mo,mS,
 m3,gN):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sW=(m3 or gN is not None or len(counts)<v)
  root,_paths,sl=pT(counts,distinct,mS,sW,
   gN)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pK:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mo):
    return False,pos,len(bitstring)-pos
   symbol=mo[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sn(seq,mS=1.0,m3=False,kd="id_asc",
 kP=False,g9=False,gN=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kP:
  width=nL(v+1)
 else:
  width=nL(v)
 if kd=="first":
  mo=[]
  for x in seq:
   if x not in mo:
    mo.append(x)
 else:
  mo=list(distinct)
 qS={x:i for i,x in enumerate(mo)};counts={};rows=[];nH=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kA=x in counts;h8=counts.get(x,0)
  if g9:
   counts[x]=h8+1
  sW=(m3 or gN is not None or len(counts)<v)
  _root,paths,sl=pT(counts,distinct,mS,sW,
   gN)
  if kA:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gN is not None or kA or g9:
   code=paths[x]
   if kA:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rp=paths[pK];fixed=format(qS[x],"b").zfill(width)if width else""
   code=rp+fixed;split[0]+=len(rp);split[1]+=width
  if not kA:
   first_bits[x]=len(code)
  cum+=len(code);nH.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kA,h8,code,len(code),cum))
  if not g9:
   counts[x]=h8+1
 bitstring="".join(nH)
 gM=(m3 or gN is not None or len(counts)<v)
 _root,final_paths,final_depths=pT(counts,distinct,mS,
  gM,gN)
 if g9:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=k0(seq,bitstring,distinct,width,
   mo,mS,m3,gN)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gs(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nL(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sU=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pK,v,nyt))
  sU(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qn=c1 or c2
   if qn:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qn))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def ld(seq,i,window,max_len,overlap,kM):
 n=len(seq);qh,best_d=0,0;ta=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=ta if overlap else min(ta,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qh or(kM and ell==qh and ell>0):
   qh,best_d=ell,d
   if qh==ta and not kM:
    break
 return qh,best_d
def oK(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kM=False,iv=True,mN=True,gQ=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nL(v)if v>1 else 0;mw=(1 if iv else 0)+width
 nX=nL(window)if window>1 else 0
 qX=nL(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,sk=ld(seq,i+1,window,max_len,overlap,kM
    )
   if qE>=ell+1:
    ih=True
  if ih:
   charge=mw;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mN else 0)+nX+qX);cum+=charge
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
def ht(seq,order):
 freq=j5(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hz(freq)
def mG(codes,initial,offset=0,cap=None,ql=None,mO=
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
  out.extend(cur);skip=(mO is not None and len(prev)>=mO)
  if not skip:
   if cap is not None and ql=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and ql=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rc(seq,order="sorted",offset=0,cap=None,ql=None,
 mO=None,nn="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=ht(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mO is not None and len(w)>=mO:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and ql=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and ql=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sm,tf in raw:
  if nn=="fixed_final":
   width=nL(max(2,final_size))
  elif nn=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nL(vv))
  elif nn=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nL(tf+1))
  else:
   width=max(1,nL(tf))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tf),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tf))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mG([e[2]for e in emissions],initial,offset=offset,cap=cap,
  ql=ql,mO=mO)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cn(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nj=limit if feasible else nL(m)
 order={x:i for i,x in enumerate(alphabet)}
 tK=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tK)
 for _level in range(nj,1,-1):
  rw=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rw.append((a[0]+b[0],1,len(rw),(a,b)))
  queue=sorted(tK+rw,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def k3(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def ic(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kM=False,header_mode="primary",jS=4,rg=15,
 qK=False,l9=False,qm=False,ix=False,
 do=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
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
 if qm:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cn(freq,alphabet,rg)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=k3(lengths,alphabet)
  q3={x:codes[x]for x in ll_alphabet if x in codes}
  lP={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qK:
   w_ll=nL(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cn(ll_freq,ll_alphabet,rg)
  if l9:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cn(dist_freq,dist_alphabet,rg)
  q3=k3(ll_lengths,ll_alphabet)
  lP=k3(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qm:
  header=3+jS*len(alphabet)
 else:
  mz=(len(ll_alphabet)if do is None else
   do)
  header=(3+jS*mz+jS*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lv=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lv.append(q3[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lv.append(q3[("len",ell)])
   lv.append(lP[arg])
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
 lv.append(q3[("eob",)]);bits="".join(lv)
 rev_ll={c:x for x,c in q3.items()}
 rL={c:x for x,c in lP.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rL),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rL:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rL[hit_d]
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
def en(seq,pos,gF,mode):
 if mode=="single":
  return 0
 if gF:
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
  if gF:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cF(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jI(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kM=False,h7="primary",o9=4,jS=4
 ,header_mode="primary",rg=15,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 h6=[];tm=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tm.append((start,arg))
  else:
   pj=tm[0][0]if tm else start
   h6.append((pj,list(tm),ell,arg));tm=[]
 if tm:
  h6.append((tm[0][0],list(tm),0,0))
 n_ctx=cF(h7);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gF=True
 for _start,lits,_ell,_d in h6:
  for pos1,sym in lits:
   ctx=en(seq,pos1-1,gF,h7);gF=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cn(lit_freq[c],distinct,64 if rg is
  None else rg)for c in range(n_ctx)]
 oy=[k3(lit_lengths[c],distinct)for c in range(n_ctx)]
 nQ=sorted({(len(lits),ell)for _s,lits,ell,_d in h6})
 cmd_alphabet=nQ+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in h6:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cn(cmd_freq,cmd_alphabet,64 if rg is
  None else rg)
 nP=k3(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(o9)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*o9;explicit=0;h4=[]
 for _s,_lits,ell,d in h6:
  if not ell:
   h4.append(None)
   continue
  if o9 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;h4.append(sym)
  if o9:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:o9]
 dist_lengths=cn(dist_freq,dist_alphabet,64 if rg
  is None else rg)
 lP=k3(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jS*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lv=[]
 for idx,(start,lits,ell,d)in enumerate(h6,1):
  pair=(len(lits),ell);sx=cmd_lengths[pair];lv.append(nP[pair])
  q1=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   q1.append(ln);lv.append(oy[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qA=0
  if ell:
   sym_d=h4[idx-1];qA=dist_lengths[sym_d]
   lv.append(lP[sym_d]);lJ=start+len(lits)
   for j in range(ell):
    allocated[lJ-1+j]+=(sx+qA)/ell
    covered_counts[seq[lJ-1+j]]+=1
  charge=sx+sum(q1)+qA;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sx,
   qA,tuple(q1),sum(q1),charge,payload))
  h9=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);h9+=seq[cs-1:cs-1+ell]
  for x in set(h9):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lv.append(nP[("eob",)]);bits="".join(lv)
 ty={c:x for x,c in nP.items()}
 tz=[{c:x for x,c in codes.items()}for codes in oy]
 rL={c:x for x,c in lP.items()}
 s9=max((len(c)for c in ty),default=0)
 tb=[max((len(c)for c in rev),default=0)for rev in tz]
 rh=max((len(c)for c in rL),default=0)
 def rG(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qy=[];dh=True
 while True:
  sym,pos2=rG(ty,pos,s9)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if h7=="single":
    ctx=0
   elif dh:
    base=0;ctx=(2*base+(len(decoded)%2)if h7=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if h7=="primary":
     ctx=base
    elif h7=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dh=False;lit,pos2=rG(tz[ctx],pos,tb[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rG(rL,pos,rh)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qy):
     ok=False
     break
    d=qy[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if o9:
    qy=[d]+[x for x in qy if x!=d];qy=qy[:o9]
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
def k5(tX,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tN=sum(tX.get(x,0)for x in alphabet)
 if rest<=0 or tN<=0:
  return q
 raw={x:rest*tX.get(x,0)/tN for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tX.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pJ(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kM=False,o9=3,fse_l=4096,iw="fse",
 jS=4,header_mode="primary",rg=15,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rT=[];tm=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tm.append((start,arg))
  else:
   pl=tm[0][0]if tm else start
   rT.append((pl,list(tm),ell,arg));tm=[]
 if tm:
  rT.append((tm[0][0],list(tm),0,0))
 gO=[];kg=[]
 for _s,lits,_ell,_d in rT:
  for pos1,sym in lits:
   gO.append(pos1);kg.append(sym)
 lit_n=len(kg);lit_freq=Counter(kg);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=k5(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,64 if rg is
   None else rg)
  for pos1,sym in zip(gO,kg):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  j6=list(kg);fse_ok=True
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
   x=kg[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gO[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;j6=[]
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
   j6.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and j6==kg and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rT})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rT);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rT if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rT if ell);ring=[]
 ring_hits=[0]*o9;explicit=0;repeat_n=0;m6=[]
 for _s,_lits,ell,d in rT:
  if not ell:
   m6.append(None)
   continue
  if o9 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  m6.append(sym)
  if o9:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:o9]
 mV={s for s in m6 if s}
 of_alphabet=([("R",k+1)for k in range(o9)if("R",k+1)in mV
  ]+sorted((s for s in mV if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in m6 if s)
 limit=64 if rg is None else rg
 ll_lengths=cn(ll_freq,ll_alphabet,limit)
 ml_lengths=cn(ml_freq,ml_alphabet,limit)
 of_lengths=cn(of_freq,of_alphabet,limit)
 q3=k3(ll_lengths,ll_alphabet)
 rj=k3(ml_lengths,ml_alphabet)
 rt=k3(of_lengths,of_alphabet)
 dl=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jS*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dl)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rR=0;lM=0;lv=[];jY=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rT,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=m6[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jY
  if ell:
   lJ=start+ll
   for j in range(ell):
    allocated[lJ-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lJ-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lM+=charge
  rR+=ll_len+ml_len+of_len;lv.append(q3[ll])
  if ell:
   lv.append(rj[ell]);lv.append(rt[of_sym])
  lH=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lH,lit_nb,ll_len,ml_len,
   of_len,charge,lM))
  h9=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;h9+=seq[cs-1:cs-1+ell]
  for x in set(h9):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rR+=eob_len;lv.append(q3[("eob",)])
 bits="".join(lv);payload=lit_bits+rR
 rev_ll={c:x for x,c in q3.items()};rev_ml={c:x for x,c in rj.items()}
 rev_of={c:x for x,c in rt.items()}
 def rG(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oA=list(j6);pos=0;ok=fse_ok;qy=[]
 while ok:
  sym,pos2=rG(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oA):
   ok=False
   break
  decoded.extend(oA[:ll]);oA=oA[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rG(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rG(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qy):
    ok=False
    break
   d=qy[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if o9:
   qy=[d]+[x for x in qy if x!=d];qy=qy[:o9]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oA and pos==rR==len(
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
def q6(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kM=False,iG=16,iw="fixed",ne=
 8,header_mode="primary",ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rT=[];tm=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tm.append((start,arg))
  else:
   pl=tm[0][0]if tm else start
   rT.append((pl,list(tm),ell,arg));tm=[]
 if tm:
  rT.append((tm[0][0],list(tm),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rT for _p,sym in lits)
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ob(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lM=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rT,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*ob(ll);ml_ext=8*ob(ell-4)if ell else 0
  ru=iG if ell else 0
  charge=(ne+ll_ext+ml_ext+ru+lit_bits);lM+=charge
  split["token"]+=ne;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=ru;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lJ=start+ll;per=(ne+ll_ext+ml_ext+ru)/ell
   for j in range(ell):
    allocated[lJ-1+j]+=per;covered_counts[seq[lJ-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,ne,lit_bits,ll_ext,ml_ext,
   ru,charge,lM))
  h9=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;h9+=seq[cs-1:cs-1+ell]
  for x in set(h9):
   covering_counts[x]+=1
 payload=lM;decoded=[]
 oA=[sym for _s,lits,_e,_d in rT for _p,sym in lits];ok=True
 for _start,lits,ell,d in rT:
  ll=len(lits)
  if ll>len(oA):
   ok=False
   break
  decoded.extend(oA[:ll]);oA=oA[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oA)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kK(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kM=False,nS="cheapest",iw="fixed",
 gU="primary",r0="primary",ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 n4=[];tm=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tm.append((start,arg))
  else:
   if tm:
    n4.append((tm[0][0],list(tm),0,0));tm=[]
   n4.append((start,[],ell,arg))
 if tm:
  n4.append((tm[0][0],list(tm),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in n4 for _p,sym in lits)
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def po(ll):
  if r0=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jN(ell,d):
  if nS=="copy2":
   return 24,"copy_2"
  if nS=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gU!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lM=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(n4,1):
  if lits:
   ll=len(lits);tag=8*po(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lM+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lM))
   h9=[sym for _p,sym in lits]
  else:
   charge,label=jN(ell,d);lM+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lM))
   h9=seq[start-1:start-1+ell]
  for x in set(h9):
   covering_counts[x]+=1
 payload=lM;decoded=[]
 oA=[sym for _s,lits,_e,_d in n4 for _p,sym in lits];ok=True
 for _start,lits,ell,d in n4:
  ll=len(lits)
  if ll>len(oA):
   ok=False
   break
  decoded.extend(oA[:ll]);oA=oA[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oA)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rb(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kM=False,nS="cheapest",iw="fixed",
 header_mode="primary",r0="primary",ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 n4=[];tm=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tm.append((start,arg))
  else:
   if tm:
    n4.append((tm[0][0],list(tm),0,0));tm=[]
   n4.append((start,[],ell,arg))
 if tm:
  n4.append((tm[0][0],list(tm),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in n4 for _p,sym in lits)
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def po(ll):
  if r0=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jN(ell,d):
  if nS=="medium":
   return 24,"medium_copy"
  if nS=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mg=0
 if header_mode!="excluded":
  mg=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lM=0
 split={"header":mg//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mg//2}
 for idx,(start,lits,ell,d)in enumerate(n4,1):
  if lits:
   ll=len(lits);tag=8*po(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lM+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lM))
   h9=[sym for _p,sym in lits]
  else:
   charge,label=jN(ell,d);lM+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lM))
   h9=seq[start-1:start-1+ell]
  for x in set(h9):
   covering_counts[x]+=1
 payload=lM;decoded=[]
 oA=[sym for _s,lits,_e,_d in n4 for _p,sym in lits];ok=True
 for _start,lits,ell,d in n4:
  ll=len(lits)
  if ll>len(oA):
   ok=False
   break
  decoded.extend(oA[:ll]);oA=oA[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mg+payload;ok=bool(ok and decoded==seq and not oA)
 return{"total":total,"header":mg,"preamble":mg,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oH(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kM=False,rH=4,iw="fixed",header_mode=
 "primary",ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mf=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lM=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];o8= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;h9=[arg]
  else:
   d=arg;qY=nL(ell)
   if rH>0 and d in ring:
    o8=ring.index(d);charge=4+qY;split["rep_match"]+=charge
   else:
    o8= -1;charge=20+qY;split["explicit_match"]+=charge
   if rH>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rH:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   h9=seq[start-1:start-1+ell]
  lM+=charge
  elements.append((idx,kind,start,ell,d,o8,charge,lM))
  for x in set(h9):
   covering_counts[x]+=1
 payload=lM;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mf+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mf,"preamble":mf,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def q9(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kM=False,tA=32,iw="fixed",header_mode=
 "primary",pr=8,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append(("literal",i));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tA):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lM=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iL=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iL;split["control"]+=8;split["literal_payload"]+=iL
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   h9=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lM+charge))
  else:
   _k,start,d,ell=item
   if ell<=pr:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   h9=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lM+charge))
  lM+=charge
  for x in set(h9):
   covering_counts[x]+=1
 payload=lM;decoded=[];ok=True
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
def oG(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kM=False,block=8,iw="fixed",header_mode=
 "primary",match_charge=16,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sX=len(raw)
 blocks=(sX+block-1)//block if sX else 0;full_blocks=sX//block
 partial_items=sX%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lM=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jG=block if idx<=full_blocks*block else partial_items
  mM=8.0/jG if jG else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mM
   allocated[start]+=charge;h9=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mM;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   h9=seq[start:start+ell]
  lM+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lM if lM!=int(lM)else int(
   lM)))
  for x in set(h9):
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
def oJ(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kM=False,block=8,iw="fixed",header_mode=
 "primary",match_charge=16,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if ix:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ld(seq,i,window,max_len,overlap,kM)
  ih=ell<min_match
  if lazy and not ih and i+1<n:
   qE,_dn=ld(seq,i+1,window,max_len,overlap,kM)
   if qE>=ell+1:
    ih=True
  if ih:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sX=len(raw)
 blocks=(sX+block-1)//block if sX else 0;full_blocks=sX//block
 partial_items=sX%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lM=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jG=block if idx<=full_blocks*block else partial_items
  mM=8.0/jG if jG else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mM
   allocated[start]+=charge;h9=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mM;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   h9=seq[start:start+ell]
  lM+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lM if lM!=int(lM)else int(
   lM)))
  for x in set(h9):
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
def hs(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mD(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kM=False,block=8,iw="fixed",header_mode=
 "primary",match_charge=16,ix=False,dm=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 width_v=max(1,nL(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if ix:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dm if dm else hs(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=ld(chunk,i,eff_w,cap,overlap,kM);ih=ell<min_match
   if lazy and not ih and i+1<len(chunk):
    lb2=dm if dm else hs(i+1)
    qE,_dn=ld(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kM)
    if qE>=ell+1:
     ih=True
   if ih:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iw=="huffman":
  lit_lengths=cn(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 e0=[0]*len(chunks)
 for item in raw:
  e0[item[0]]+=1
 blocks=sum((c+block-1)//block for c in e0)
 full_blocks=sum(c//block for c in e0)
 partial_blocks=sum(1 for c in e0 if c%block)
 partial_items=e0[-1]%block if e0 else 0;qp=Counter()
 jH=[];mp=[]
 for item in raw:
  ci=item[0];iM=qp[ci];qp[ci]+=1;bi=iM//block
  mp.append((ci,bi))
 jF=Counter(mp);block_starts=[];kB=set()
 for item,key in zip(raw,mp):
  if key not in kB:
   kB.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lM=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fV=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mM=8.0/jF[mp[idx-1]]
  ip=(16.0/e0[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mM+ip;allocated[start]+=charge
   h9=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mM+ip
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   h9=seq[start:start+ell]
  fV[ci]+=base;lM+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lM if lM!=int(lM)else
   int(lM)))
  for x in set(h9):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sq=(e0[ci]+block-1)//block
  fV[ci]+=8*sq+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),e0[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fV[ci])for ci in range(len(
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
def ny(of,ring,kx):
 if kx and of in ring:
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
 if kx:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rf(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kM=False,kx=True,iw=
 "huffman",header_mode="primary",lZ=0,ix=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 qS={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nL(v))if v>1 else 1
 lx=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lx):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if ix:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qS[block[i]],None
     ))
    i+=1
    continue
   ell,d=ld(block,i,window,max_len,overlap,kM)
   ih=ell<min_match
   if lazy and not ih and i+1<len(block):
    qE,_dn=ld(block,i+1,window,max_len,overlap,kM)
    if qE>=ell+1:
     ih=True
   if ih:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qS[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=ny(d,ring,kx);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 eZ=[0]*len(lx)
 for item in raw:
  eZ[item[0]]+=1
 iB=[];fR=[];block_headers=[]
 for bi in range(len(lx)):
  items=[r for r in raw if r[0]==bi];oN=Counter(r[9]for r in items)
  qZ=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iq(oN);ll,_,_=iq(qZ)
  iB.append(ml);fR.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oN)+4*len(qZ))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lM=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fU=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iw=="fixed":
   oM=width_v
  else:
   oM=iB[bi][sym]
  ke=fR[bi][ls]if ls is not None else 0
  lY=extra+(lZ if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oM;split["length_tree"]+=ke
  split["extra_offset"]+=lY;jB=oM+ke+lY
  element_bases.append(jB)
  ip=(block_headers[bi]/eZ[bi]if eZ[
   bi]else 0.0)
  charge=jB+ip
  if kind=="literal":
   allocated[start]+=charge;h9=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   h9=seq[start:start+ell]
  fU[bi]+=jB;lM+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lM if lM!=int(
   lM)else int(lM)))
  for x in set(h9):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lx):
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
     if kx:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kx:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),eZ[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fU[bi])for bi in range(len(
  lx)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lx),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iB),"length_distinct":sum(
  len(x)for x in fR),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cG(tB):
 bits=bin(tB+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def ly(seq,block_size=4096,tO=True,tP=True,tQ=True
 ,fX=False,group_size=50,header_mode="primary",j1=
 False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq))
 lx=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];td=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];io=0;lM=0.0;decoded=[];ok=True
 for bi,block in enumerate(lx):
  base=bi*block_size;fI=hz(set(block));sent=kE(block)
  if fX:
   alphabet=[sent]+fI
  else:
   alphabet=fI+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tO:
   ext=block+[sent];order=cP([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jO=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jO=[base+j for j in range(len(block))]
  if tP:
   mtf=mQ(last,alphabet)
  else:
   mtf=[]
  td.extend(mtf)
  eK=([ln for val,ln in tC(mtf)if val==0]if tP
   else[])
  zero_runs.extend(eK);coded=[]
  if tP:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tQ:
     tB=1
     while j+tB<len(mtf)and mtf[j+tB]==0:
      tB+=1
     cover=tuple(range(j,j+tB))
     for sym in cG(tB):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tB
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jL=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jL=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if j1:
   width=max(1,nL(jL))if jL>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jL)}
   nc=0
  else:
   lengths=cn(freq,list(range(jL)),20);nc=5
   rC=lengths[0]
   for sym in range(jL):
    nc+=1+2*abs(lengths[sym]-rC);rC=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jL))
  groups= -(-len(coded)//group_size);io+=groups;gZ=3+15+groups
  j9=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lI=sum(lengths[sym]for sym,_k,_c in coded)
  rv=(j9+gZ+nc);block_headers.append(j9)
  block_overheads.append(rv);split["block_header"]+=j9
  split["selector"]+=gZ;split["table_header"]+=nc
  split["coded"]+=lI
  per_block.append((bi,len(block),a_size,primary_index,len(
   eK),len(coded),groups,rv+lI))
  spread=(rv+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rv/len(coded);lM+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lM if lM!=int(lM)else
    int(lM)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pb=set()
   for j in cover:
    pos=jO[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pb.add(seq[pos])
   for x in pb:
    covering_counts[x]+=1
  if tP:
   for j,v in enumerate(mtf):
    if v==0 and jO[j]is not None:
     covered_counts[seq[jO[j]]]+=1
  tK=[sym for sym,_k,_c in coded]
  if j1:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tK)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=k3(lengths,list(range(jL)))
   bitstr="".join(codes[sym]for sym in tK)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tK or consumed!=lI:
   ok=False
  if tP:
   te=[];tm=[]
   for sym in got:
    if sym==eob:
     break
    if tQ and sym in(0,1):
     tm.append(sym)
     continue
    if tm:
     tB=sum((d+1)*(1<<k)for k,d in enumerate(tm))
     te.extend([0]*tB);tm=[]
    te.append(0 if sym==0 else sym-1)
   if tm:
    tB=sum((d+1)*(1<<k)for k,d in enumerate(tm))
    te.extend([0]*tB)
   lst=list(alphabet);qW=[]
   for idx in te:
    x=lst[idx];qW.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qW=[alphabet[sym]for sym in got if sym!=eob]
  if tO:
   starts={}
   for pos,x in enumerate(sorted(qW,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qW:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nR=[];idx=primary_index
   for _ in range(len(qW)):
    nR.append(qW[idx]);idx=lf[idx]
   tv=nR[::-1];nI=tv[:-1]
   if tv!=ext:
    ok=False
  else:
   nI=qW
  if nI!=block:
   ok=False
  decoded.extend(nI)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lx),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":td,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":io,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eI(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tY(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kM=False,rH=4,dX=
 False,dB=True,lD="choice",container_mode=
 "primary",gP=2):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 wlit=max(1,nL(v))if v else 0
 lF=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lM=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lF):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=ld(chunk,i,window,max_len,overlap,kM)
   ih=ell<min_match
   if lazy and not ih and i+1<m:
    qE,_dn=ld(chunk,i+1,window,max_len,overlap,kM)
    if qE>=ell+1:
     ih=True
   if ih:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];ne=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gP+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qY=nL(ell)
    if rH>0 and arg in ring:
     slot=ring.index(arg);charge=4+qY;tkind="rep_match"
    else:
     slot= -1;charge=20+qY;tkind="explicit_match"
    if rH>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rH:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   ne+=charge
  props=8 if(dB or ci==0)else 0;ki=40+props
  iA=ne+32;g7=24;f4=m*wlit
  if lD=="uncompressed":
   choice="uncompressed"
  elif lD=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if ki+iA<=g7+
    f4 else"uncompressed")
  if dX or ci==0:
   reset="dict+state+props"
  elif dB:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   j9=ki;iL=iA
  else:
   j9=g7;iL=f4;reset="uncompressed"
  chunk_headers+=j9;chunk_payloads+=iL
  tE=(g7+f4-j9-iL)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   j9,iL,tE))
  counts[choice+"_chunk"]+=1;spread=j9/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lR=32/m
   for t in range(m):
    allocated[base+t]+=lR
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lM+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lM))
    element_bases.append(charge);h9=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(h9):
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
   lM+=iL
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iL,lM))
   element_bases.append(iL)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lB=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lB)//8
  )
 varints=(eI(1),eI(unpadded),eI(n)
  )
 os=8+sum(varints);mn=os+(-os)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lB,"index":mn,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lF),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fa=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
ek=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
ej=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dE=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dL(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fa)-1):
  if fa[idx]<=ml<fa[idx+1]:
   return(257+idx,fa[idx],ek[idx])
 return 285,258,0
def cZ(of):
 of=min(max(of,1),32768)
 for idx in range(len(ej)-1):
  if ej[idx]<=of<ej[idx+1]:
   return(idx,ej[idx],dE[idx])
 return(29,ej[29],dE[29])
def nw(lengths):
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
def oj(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kM=False,lw="dynamic",container_mode="primary",
 kl=None,dn=0):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 wlit=max(1,nL(v))if v else 0
 if kl:
  chunks=[seq[i:i+kl]for i in range(0,n,kl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lM=0;decoded=[];ok=True;qJ=tuple(0 for _ in range(286))
 l6=tuple(0 for _ in range(30));qI=tuple(0 for _ in range(19))
 od=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kl if kl else 0);m=len(chunk)
  fK=hz(set(chunk))
  sym_of={x:i for i,x in enumerate(fK)};raw=[]
  if lw=="stored":
   raw=[]
  elif lw=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ld(chunk,i,window,max_len,overlap,kM);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qE,_dn=ld(chunk,i+1,window,max_len,overlap,kM
      )
     if qE>=ell+1:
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
    ll_freq[dL(ell)[0]]+=1;dist_freq[cZ(arg)[0]]+=1
  if lw!="stored":
   ll_freq[256]+=1
  if lw in("dynamic","static"):
   iy=cn(ll_freq,list(range(286)),15)
   fM=cn(dist_freq,list(range(30)),15)
  elif lw=="fixed":
   iy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fM={x:5 for x in range(30)}
  else:
   iy={x:0 for x in range(286)};fM={x:0 for x in range(30)}
  s3=[iy[x]for x in range(286)]
  nY=[fM[x]for x in range(30)]
  if lw in("dynamic","static"):
   rle=nw(s3+nY);sv=Counter(sym for sym,_t,_e in rle)
   h3=cn(sv,list(range(19)),7)
   table=sum(h3[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lw=="fixed":
   rle=[];h3={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h3={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qJ=tuple(s3);l6=tuple(nY)
   qI=tuple(h3[x]for x in range(19));od=list(rle)
  ne=0;mP=0;iC=0
  if lw=="stored":
   ne=m*wlit;lM+=ne
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ne,
    lM))
   element_bases.append(ne)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iy[sym_of[arg]];mP+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dL(ell);dsym,_db,dextra=cZ(arg)
     charge=(iy[lsym]+lextra+fM[dsym]+dextra);iC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     h9=chunk[start:start+ell]
     for x in set(h9):
      covering_counts[x]+=1
     for x in h9:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ne+=charge;lM+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lM))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qG=(0 if lw=="stored"else iy[256])
  if lw!="stored":
   lM+=qG
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qG,
    lM))
   element_bases.append(qG);counts["eob"]+=1
  if lw=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ne+qG))%8
  gzip_header=80+dn;trailer=64;g3=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   g3=0
  iD=(gzip_header+block_header+g3+ne+
   qG+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=g3;split["tokens"]+=ne;split["eob"]+=qG
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mP+iC,mP,iC
   ,gzip_header,block_header,g3,ne,qG,padding,
   trailer,iD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qJ
  ,"dist_lengths":l6,"cl_lengths":qI,"rle":od,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pH(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kM=False,lw="dynamic",container_mode="primary",
 kl=None,dn=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 wlit=max(1,nL(v))if v else 0
 if kl:
  chunks=[seq[i:i+kl]for i in range(0,n,kl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lM=0;decoded=[];ok=True;qJ=tuple(0 for _ in range(286))
 l6=tuple(0 for _ in range(30));qI=tuple(0 for _ in range(19))
 od=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kl if kl else 0);m=len(chunk)
  fK=hz(set(chunk))
  sym_of={x:i for i,x in enumerate(fK)};raw=[]
  if lw=="stored":
   raw=[]
  elif lw=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ld(chunk,i,window,max_len,overlap,kM);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qE,_dn=ld(chunk,i+1,window,max_len,overlap,kM
      )
     if qE>=ell+1:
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
    ll_freq[dL(ell)[0]]+=1;dist_freq[cZ(arg)[0]]+=1
  if lw!="stored":
   ll_freq[256]+=1
  if lw in("dynamic","static"):
   iy=cn(ll_freq,list(range(286)),15)
   fM=cn(dist_freq,list(range(30)),15)
  elif lw=="fixed":
   iy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fM={x:5 for x in range(30)}
  else:
   iy={x:0 for x in range(286)};fM={x:0 for x in range(30)}
  s3=[iy[x]for x in range(286)]
  nY=[fM[x]for x in range(30)]
  if lw in("dynamic","static"):
   rle=nw(s3+nY);sv=Counter(sym for sym,_t,_e in rle)
   h3=cn(sv,list(range(19)),7)
   table=sum(h3[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lw=="fixed":
   rle=[];h3={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h3={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qJ=tuple(s3);l6=tuple(nY)
   qI=tuple(h3[x]for x in range(19));od=list(rle)
  ne=0;mP=0;iC=0
  if lw=="stored":
   ne=m*wlit;lM+=ne
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ne,
    lM))
   element_bases.append(ne)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iy[sym_of[arg]];mP+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dL(ell);dsym,_db,dextra=cZ(arg)
     charge=(iy[lsym]+lextra+fM[dsym]+dextra);iC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     h9=chunk[start:start+ell]
     for x in set(h9):
      covering_counts[x]+=1
     for x in h9:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ne+=charge;lM+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lM))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qG=(0 if lw=="stored"else iy[256])
  if lw!="stored":
   lM+=qG
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qG,
    lM))
   element_bases.append(qG);counts["eob"]+=1
  if lw=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ne+qG))%8
  zlib_header=16+dn;trailer=32;g3=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   g3=0
  iD=(zlib_header+block_header+g3+ne+
   qG+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=g3;split["tokens"]+=ne;split["eob"]+=qG
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mP+iC,mP,iC
   ,zlib_header,block_header,g3,ne,qG,padding,
   trailer,iD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qJ
  ,"dist_lengths":l6,"cl_lengths":qI,"rle":od,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sf(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kM=False,lw="dynamic",container_mode="primary",
 kl=None,dn=0):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 wlit=max(1,nL(v))if v else 0
 if kl:
  chunks=[seq[i:i+kl]for i in range(0,n,kl)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lM=0;decoded=[];ok=True;qJ=tuple(0 for _ in range(286))
 l6=tuple(0 for _ in range(30));qI=tuple(0 for _ in range(19))
 od=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kl if kl else 0);m=len(chunk)
  fK=hz(set(chunk))
  sym_of={x:i for i,x in enumerate(fK)};raw=[]
  if lw=="stored":
   raw=[]
  elif lw=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ld(chunk,i,window,max_len,overlap,kM);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qE,_dn=ld(chunk,i+1,window,max_len,overlap,kM
      )
     if qE>=ell+1:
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
    ll_freq[dL(ell)[0]]+=1;dist_freq[cZ(arg)[0]]+=1
  if lw!="stored":
   ll_freq[256]+=1
  if lw in("dynamic","static"):
   iy=cn(ll_freq,list(range(286)),15)
   fM=cn(dist_freq,list(range(30)),15)
  elif lw=="fixed":
   iy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fM={x:5 for x in range(30)}
  else:
   iy={x:0 for x in range(286)};fM={x:0 for x in range(30)}
  s3=[iy[x]for x in range(286)]
  nY=[fM[x]for x in range(30)]
  if lw in("dynamic","static"):
   rle=nw(s3+nY);sv=Counter(sym for sym,_t,_e in rle)
   h3=cn(sv,list(range(19)),7)
   table=sum(h3[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lw=="fixed":
   rle=[];h3={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];h3={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qJ=tuple(s3);l6=tuple(nY)
   qI=tuple(h3[x]for x in range(19));od=list(rle)
  ne=0;mP=0;iC=0
  if lw=="stored":
   ne=m*wlit;lM+=ne
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,ne,
    lM))
   element_bases.append(ne)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iy[sym_of[arg]];mP+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dL(ell);dsym,_db,dextra=cZ(arg)
     charge=(iy[lsym]+lextra+fM[dsym]+dextra);iC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     h9=chunk[start:start+ell]
     for x in set(h9):
      covering_counts[x]+=1
     for x in h9:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    ne+=charge;lM+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lM))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qG=(0 if lw=="stored"else iy[256])
  if lw!="stored":
   lM+=qG
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qG,
    lM))
   element_bases.append(qG);counts["eob"]+=1
  if lw=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+ne+qG))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dn if mi==0 else 0;g3=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   g3=0
  iD=(local_header+central_directory+eocd+extra+block_header+
   g3+ne+qG+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=g3;split["tokens"]+=ne;split["eob"]+=qG
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mP+iC,mP,iC
   ,local_header,block_header,g3,ne,qG,padding,
   central_directory,eocd,extra,iD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qJ
  ,"dist_lengths":l6,"cl_lengths":qI,"rle":od,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lw=="stored"else 8)}
i9=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jl(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(i9,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gp(header):
 return sum(header)
def r1(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lV=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if lV:
  chunks=[seq[i:i+lV]for i in range(0,n,lV)]or[[]]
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
 gC=0;jV=0
 if fmt in("pax","longname"):
  gC=1;jV=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 eN=0;gv=0;fJ=0;j9=0;eO=0
 lM=0;decoded=[];ok=True;ik=None;l7=0;rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rY=m*wlit;data_bytes=dict_bytes+(rY+7)//8;data_bits=rY
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hY=((data_bytes+511)//512)*512 if data_bytes else 0
  nJ=hY-data_bytes
  hdr=jl(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   ik=hdr;l7=data_bytes
  j9+=4096;eO+=8*hY;eN+=data_bits
  gv+=byte_pad;fJ+=nJ;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hY//512
  oZ.append((ei,m,fmt,data_mode,m,4096,8*hY,8*nJ+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lM+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 qF=8*512*end_blocks
 subtotal_bytes=512*gC+(512 if gC else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oZ)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kr=8*record_bytes;lY=8*jV;n9=len(chunks)
 split={"header_name":800*n9,"header_rest":3296*n9,
  "extra_entry":lY,"data_bits":eN,"dictionary":8*
  dict_bytes*n9 if data_mode=="dictionary"else 0,"byte_padding":
  gv,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oZ)),"end_blocks":qF,"record_padding":
  kr}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eN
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
 checksum=gp(ik)if ik else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":n9,
  "chunk_size":lV or 0,"window":blocking,"per_chunk":tuple(
  oZ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eO,"packed_bytes":
  eO//8,"metadata":{"bytes":total_bytes,"pack":n9,
  "unpack":end_blocks,"files":n9+gC,"name_bytes":len(
  name)},"lit_bits":eN,"rep_bits":gv,"exp_bits":
  split["block_padding"],"uncomp_bits":kr,"files":n9+
  gC,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":l7,
  "data_blocks_bytes":((l7+511)//512)*512 if l7 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hf=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hk(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nt(fmt,mh,rl):
 total=mh+rl+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fu(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nU(seq,fmt="newc",trailer=True,archive_block=512,oS=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lV=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if lV:
  chunks=[seq[i:i+lV]for i in range(0,n,lV)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  name=b"x"
 elif oS=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 eN=0;gv=0;lM=0;decoded=[];ok=True;rA=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 l8=();l7=0;jZ=0;fO=0;subtotal_bytes=0
 def jV(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nB(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jV(kind)
  hdr,_vals=hk(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nt(fmt,len(hdr),len(ename));dpad=fu(fmt,len(edata))
  tM=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tM
  subtotal_bytes+=tM;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nB(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  hdr,vals=hk(name,data_bytes,fmt=fmt,check=check)
  npad=nt(fmt,len(hdr),len(name));dpad=fu(fmt,data_bytes)
  if ei==0:
   l8=vals;l7=data_bytes;jZ=check;fO=dpad
  s7=6 if fmt!="binary"else 2;split["header_magic"]+=8*s7
  split["header_fields"]+=8*(len(hdr)-s7);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jR=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jR
  eN+=data_bits;gv+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oZ.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 if extra_entry=="hardlink":
  nB("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hk(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nt(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jo=(-subtotal_bytes)%archive_block
 else:
  jo=0
 split["archive_padding"]=8*jo;total=sum(split.values())
 iL=eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n9=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n9,"chunk_size":lV or 0,"window":archive_block,
  "per_chunk":tuple(oZ),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(l7+fO),
  "packed_bytes":l7+fO,"metadata":{"bytes":
  total_bytes,"pack":n9,"unpack":1 if trailer else 0,"files":
  n9+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eN,"rep_bits":gv,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  n9+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jZ,"check_hex":"%08x"%jZ,
  "data_bytes":l7,"data_padded_bytes":l7+fO,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jo,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":l8,
  "header_hex":tuple("%08x"%x for x in l8),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oZ[0][5]//8 if oZ else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kR=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nr=b"!<arch>\n"
e6=b"!<thin>\n"
def k1(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hh(data_bytes):
 return data_bytes%2
def so(seq,fmt="primary",oS="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lV=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if lV:
  chunks=[seq[i:i+lV]for i in range(0,n,lV)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x/"
 elif oS=="no_slash":
  member_name="identifiers"
 elif oS=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 eN=0;gv=0;lM=0;decoded=[];ok=True;rA=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 l8=();gG=();l7=0;fO=0;l0=()
 gD=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nC(kL):
  nonlocal l0,gD
  hdr,vals,renders=k1("//",len(kL),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hh(len(kL));tM=60+len(kL)+dpad
  split["extra_member"]+=8*tM;counts["extra_member"]+=1;l0=vals
  gD=renders
 if fmt=="gnu"or oS=="long":
  nC((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=k1("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;l0=vals
  gD=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
   name_field="#1/11";m8=data_bytes+11;split["extra_member"]+=88
   dpad=hh(m8)
  elif fmt=="gnu"or oS=="long":
   name_field="/0";m8=data_bytes;dpad=hh(data_bytes)
  else:
   name_field=member_name;m8=data_bytes;dpad=hh(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=k1(name_field,m8,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   l8=vals;gG=renders;l7=data_bytes;fO=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eN+=data_bits
  gv+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oZ.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 total=sum(split.values());iL=0 if fmt=="thin"else eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n9=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n9,"chunk_size":lV or 0,"window":68,"per_chunk":tuple(
  oZ),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else l7)+
  fO),"packed_bytes":(0 if fmt=="thin"else l7)+
  fO,"metadata":{"bytes":total_bytes,"pack":n9,
  "unpack":extra_n,"files":n9+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eN,"rep_bits":gv,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":n9+
  extra_n,"extra_n":extra_n,"archive_blocks":n9+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":l7,"check_hex":str(
  l7).ljust(10),"data_bytes":l7,"data_padded_bytes":
  l7+fO,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fO,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":l8,
  "header_hex":gG,"trailer_vals":l0,"trailer_hex":
  gD,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fe=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
el=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nA(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hy(value):
 return len(nA(value))
def lj(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def li(fields):
 size=len(fields);body=nA(size)+fields;crc=lj(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eC(solid=False):
 fields=(nA(1)+nA(0)+nA(1 if solid else 0))
 return li(fields)
def fA():
 fields=(nA(5)+nA(0)+nA(0))
 return li(fields)
def eB(name,data_bytes,r7=None):
 if r7 is None:
  r7=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,r7,32,0,2,len(name_b))
 fields=b"".join(nA(x)for x in vals)+name_b;block,crc,size=li(fields)
 renders=tuple(tuple(nA(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hy(size)),("type",1),(
  "header_flags",1),("data_size",hy(data_bytes)),("file_flags",
  1),("unpacked_size",hy(r7)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hy(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rE(seq,rar4=False,solid=False,extra_block=None,oS=
 "primary",container_mode="primary",data_mode="wlit",lV=None,
 g2=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if lV or g2:
  size=lV or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long":
  member_name="a"*101
 elif oS=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 eN=0;gv=0;lM=0;decoded=[];ok=True;rA=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jX={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jX[extra_block];counts["extra_member"]+=1
 first={};tV=len(chunks)if g2 else 1;pg=7 if rar4 else 8
 mJ=13 if rar4 else 8;split["signature"]+=8*pg*tV
 split["main_header"]+=8*mJ*tV;split["end_header"]+=64*tV
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  directory=oS=="directory";stored=0 if directory else data_bytes
  r7=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eB(member_name,stored,
   r7)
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
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 total=sum(split.values())
 iL=0 if oS=="directory"else eN
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  n1=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in n1)
  for k in n1:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n9=len(chunks);total_bytes=total//8
 main_block,main_crc,mL=eC(solid)
 n7,sL,n8=fA()
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n9,"chunk_size":(lV or 4096)if(lV or
  g2)else 0,"window":51,"per_chunk":tuple(oZ),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":n9,"unpack":extra_n,
  "files":n9+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eN,"rep_bits":gv,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":n9+extra_n,"extra_n"
  :extra_n,"archive_blocks":n9+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nA(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+n9+extra_n+(2*(tV-1)if g2 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mL,sL,n8),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,n8,sL),
  "trailer_hex":tuple(tuple(nA(x))for x in(5,0,0)),"magic":
  el if rar4 else fe,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
e7=tuple(b"MSCF")
def p1(value):
 return int(value).to_bytes(2,"little")
def p2(value):
 return int(value).to_bytes(4,"little")
def qk(seq,g6=0,reserved_area=False,o1=False,
 set_id=0,oq=0,oS="primary",container_mode="primary",
 data_mode="wlit",lV=None,j2=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV or j2
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long":
  member_name="a"*101
 elif oS=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=oS=="directory";files=len(chunks)
 folders=files if j2 else 1
 jV=12 if reserved_area else 24 if o1 else 0
 extra_n=1 if reserved_area else 2 if o1 else 0
 flags=0x0004 if reserved_area else 0x0003 if o1 else 0
 coff_files=36+jV+8*folders;h0=16+len(member_name)+1
 data_start=coff_files+h0*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oZ=[];lE=[];eN=0
 gv=0;lM=0;decoded=[];ok=True;rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"cab",data_mode,m,8*h0,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 total_blocks=sum(r["blocks"]for r in lE)
 iW=sum(r["stored"]for r in lE)
 total_bytes=data_start+iW+8*total_blocks;folder_starts=[]
 cursor=data_start
 if j2:
  for row in lE:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cz=[r["blocks"]for r in lE]if j2 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if o1 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eN,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gv}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iL=0 if directory else eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0]
 j0=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oq,folder_starts[0],total_blocks,g6,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(p2(total_bytes)),tuple(p2(
  coff_files)),tuple(p2(folder_starts[0])),tuple(p1(
  total_blocks)),tuple(p1(g6)),tuple(p2(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oZ)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(p2(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iW,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,j0,j0,first["blocks"]),
  "trailer_hex":(tuple(p2(0)),tuple(p1(j0)),tuple(
  p1(j0))),"magic":e7,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":h0,
  "trailer_padded":8,"member_name":member_name,"end_magic":(g6
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cz),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
si=(0x60,0xEA)
def pY(value):
 return int(value).to_bytes(2,"little")
def pZ(value):
 return int(value).to_bytes(4,"little")
def pX(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qe(seq,method=0,oe=None,extended=False,eJ=0
 ,file_comment=0,oS="primary",container_mode="primary",data_mode=
 "wlit",lV=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long":
  member_name="a"*101
 elif oS=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hL="identifiers.arj";directory=oS=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mK={"volume":0x04,"chapter":0x08}.get(oe,0)
 file_flags=0x01 if oe=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eJ else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hL)+1+eJ+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oZ=[];lE=[];eN=0
 gv=0;lM=0;decoded=[];ok=True;rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE)
 total_bytes=main_block+files*file_block+iW+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hL),"main_name_nul":8
  ,"main_comment":8*eJ,"main_comment_nul":8,"main_crc":32,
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
  directory else eN,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gv,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iL=0 if directory else eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+2
 mI=(pY(0xEA60)+pY(30)+bytes([30,11,1,2,mK,0,
  2,0])+pZ(0)+pZ(0)+pZ(total_bytes)+pZ(0)+
  pY(0)+pY(0)+bytes([0,0]))
 assert len(mI)==34
 main_crc=pX(mI+hL.encode()+b"\x00"+b"c"*
  eJ+b"\x00")
 l4=(pY(0xEA60)+pY(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pZ(0)+pZ(first["stored"])+
  pZ(first["stored"])+pZ(pX(first["payload"]))+pY
  (0)+pY(0x20)+pY(0))
 assert len(l4)==34
 file_crc=pX(l4+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mK,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pX(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mI),tuple(hL.encode()),(0,),tuple(
  pZ(main_crc)),tuple(l4),tuple(member_name.encode()),(0,),
  tuple(pZ(file_crc)),tuple(pY(0xEA60)+pY(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pZ(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iW,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mK,file_flags),"trailer_hex":(
  tuple(pY(0xEA60)),tuple(pY(0)),tuple(pZ(main_crc))),
  "magic":si,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mK,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
i8="-lh0-"
def p6(value):
 return int(value).to_bytes(2,"little")
def p7(value):
 return int(value).to_bytes(4,"little")
def lc(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def gh(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def q0(seq,method="-lh0-",level=1,gB=None,oS=
 "primary",container_mode="primary",data_mode="wlit",lV=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long":
  member_name="a"*101
 elif oS=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=oS=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gh(gB)
 extra_n=1 if gB else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dp=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 lE=[];eN=0;gv=0;lM=0;decoded=[];ok=True
 rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE)
 total_bytes=files*header_block+iW+1;sT=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sT*files,"os_id":8*sT*files,"extended_size":16*sT*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eN,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gv,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iL=0 if directory else eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 crc16=lc(first["payload"])
 body=(method.encode()+p7(first["stored"])+p7(first["stored"]
  )+p7(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(p6(crc16)+b"U"+p6(len(extended_data)))
 assert len(body)==dp;checksum=sum(body)%256
 m8=(p6(dp)if level==2 else bytes([
  dp]))
 header_bytes=(m8+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dp,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(m8),(checksum,),tuple(method.encode()),tuple(
  p7(first["stored"])),tuple(member_name.encode()),tuple(p6(
  crc16)),(0x55,)if level else(),tuple(p6(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  p6(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
i4=2
i3=0x1A
def pV(value):
 return int(value).to_bytes(2,"little")
def pW(value):
 return int(value).to_bytes(4,"little")
def k2(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qd(seq,method=2,oS="primary",container_mode="primary",
 data_mode="wlit",lV=None):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long13":
  member_name="a"*13
 elif oS=="truncated":
  member_name=("a"*101)[:13]
 elif oS=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 l3=member_name[:13];ti=13-len(l3)
 directory=oS=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oZ=[];lE=[];eN=0
 gv=0;lM=0;decoded=[];ok=True;rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE)
 total_bytes=files*header_block+iW+2
 split={"marker":8*files,"method":8*files,"filename":8*len(l3)*
  files,"nul_padding":8*ti*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eN,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gv,
  "end_marker":16}
 total=sum(split.values());iL=0 if directory else eN
 if container_mode=="data_only":
  total=iL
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 crc16=k2(first["payload"]);field=l3.encode()+bytes(ti)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pW(first["stored"])+
  pV(0x0021)+pV(0)+pV(crc16)+pW(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,l3,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(l3),ti,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pW(first["stored"
  ])),tuple(pV(0x0021)),tuple(pV(crc16)),tuple(pW(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,ti,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pV(crc16))),"magic":(
  0x1A,method),"namesize":len(l3),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(l3),ti),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
ja=0
pS=0xFDC4A7DC
def qa(value):
 return int(value).to_bytes(2,"little")
def qb(value):
 return int(value).to_bytes(4,"little")
def lq(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lr(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sg(seq,method=0,oS="primary",container_mode="primary",
 data_mode="wlit",lV=None,eJ=0,gz=0,
 tU=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long13":
  member_name="a"*13
 elif oS=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 l3=member_name[:13];ti=13-len(l3);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eJ else 0)+(1 if gz else 0)+(1 if
  tU else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oZ=[];lE=[];eN=0
 gv=0;lM=0;decoded=[];ok=True;rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eN+=data_bits;gv+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oZ.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE)
 jV=eJ+files*(gz+tU)
 total_bytes=archive_block_bytes+eJ+files*header_block+jV\
  -eJ+iW
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(l3)*files,
  "nul_padding":8*ti*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jV,"data_bits":0 if directory else eN,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gv}
 total=sum(split.values());iL=0 if directory else eN
 hK=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lU=tuple(k for k in split if k not in hK and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hK)
  for k in hK:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lU)
  for k in lU:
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 crc16=lq(first["payload"]);field=l3.encode()+bytes(ti)
 assert len(field)==13;first_offset=archive_block_bytes+eJ;offsets=[]
 pos=first_offset
 for r in lE:
  offsets.append(pos);pos+=header_block+tU+gz+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lq(first["payload"])
 crc32=lr(first["payload"])
 cv=archive_block_bytes if eJ else 0
 dk=(offsets[0]+header_block+tU if gz else
  0)
 next_offset=offsets[1]if files>1 else 0
 gu=(qb(pS)+qb(first_offset)+qb(0)+
  bytes([2,10])+qb(cv)+qa(eJ)+
  bytes(12)+bytes(2))
 assert len(gu)==34
 jR=(qb(pS)+qb(next_offset)+qb(offsets[0
  ])+qa(0x0021)+qa(0)+qa(crc16)+qb(first["stored"
  ])+qb(first["stored"])+bytes([2,10,deleted,0])+qb(
  dk)+qa(gz)+field+bytes([tU,0])+
  qb(crc32)+bytes(1))
 assert len(jR)==header_block;header_bytes=gu+jR
 checksum=crc16
 header_vals=(pS,first_offset,0,2,10,cv,
  eJ,12,pS,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dk,
  gz,l3,tU,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(l3),ti,13,method)
 header_hex=(tuple(qb(pS)),tuple(qb(first_offset)),
  tuple(qb(0)),(2,),(10,),tuple(qb(cv)),
  tuple(qa(eJ)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qb(pS)),tuple(qb(next_offset)),tuple(qb(
  offsets[0])),tuple(qa(0x0021)),tuple(qa(0)),tuple(qa(
  crc16)),tuple(qb(first["stored"])),tuple(qb(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qb(dk)),tuple(
  qa(gz)),tuple(field),(tU,),(0,),tuple(qb(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,ti,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qa(crc16))),"magic":(
  pS,),"namesize":len(l3),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(l3),ti),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kW=b"PACK"
def p8(value):
 return int(value).to_bytes(4,"little")
def ry(seq,oS="primary",container_mode="primary",data_mode=
 "wlit",lV=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="x"
 elif oS=="long56":
  member_name="a"*56
 elif oS=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 l3=member_name[:56];ti=56-len(l3);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 lE=[];eN=0;gv=0;lM=0;decoded=[];ok=True
 rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eN+=data_bits;gv+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oZ.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE);jV=0
 total_bytes=archive_block_bytes+iW+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(l3)*files,"nul_padding":8*ti*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eN,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gv}
 total=sum(split.values());iL=eN
 hK=("magic","directory_offset","directory_length")
 lU=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hK)
  for k in hK:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lU)
  for k in lU:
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
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 field=l3.encode()+bytes(ti);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gu=(kW+p8(dir_offset)+p8(dir_length))
 assert len(gu)==12
 jR=(field+p8(offsets[0])+p8(first["stored"]))
 assert len(jR)==header_block;header_bytes=gu+jR
 header_vals=("PACK",dir_offset,dir_length,l3,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l3),ti,56,0,layout,data_mode)
 header_hex=(tuple(kW),tuple(p8(dir_offset)),tuple(p8
  (dir_length)),tuple(field),tuple(p8(offsets[0])),tuple(p8(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ti,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  l3),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(l3),ti),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kY=b"PWAD"
def p9(value):
 return int(value).to_bytes(4,"little")
def r9(seq,oS="primary",mH="primary",container_mode=
 "primary",data_mode="wlit",lV=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="X"
 elif oS=="lower":
  member_name="identifi"
 elif oS=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 l3=member_name[:8];ti=8-len(l3)
 magic=b"IWAD"if mH=="iwad"else kY;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 lE=[];eN=0;gv=0;lM=0;decoded=[];ok=True
 rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eN+=data_bits;gv+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oZ.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE);jV=0
 total_bytes=archive_block_bytes+iW+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(l3)*files,"nul_padding":8*
  ti*files,"extra_entry":0,"data_bits":eN,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gv}
 total=sum(split.values());iL=eN
 hK=("magic","numlumps","infotableofs")
 lU=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hK)
  for k in hK:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lU)
  for k in lU:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 field=l3.encode()+bytes(ti);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gu=(magic+p9(files)+p9(dir_offset))
 assert len(gu)==12
 jR=(p9(offsets[0])+p9(first["stored"])+field)
 assert len(jR)==header_block;header_bytes=gu+jR
 header_vals=(magic.decode(),files,dir_offset,l3,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l3),ti,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(p9(files)),tuple(p9(
  dir_offset)),tuple(p9(offsets[0])),tuple(p9(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ti,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(l3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l3),ti),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
e9=b"KenSilverman"
def p3(value):
 return int(value).to_bytes(4,"little")
def qN(seq,oS="primary",rV="primary",container_mode=
 "primary",data_mode="wlit",lV=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
  member_name="identifi.dat"
 elif oS=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 l3=member_name[:12];ti=12-len(l3)
 signature=b"kensilverman"if rV=="lower_sig"else e9;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 lE=[];eN=0;gv=0;lM=0;decoded=[];ok=True
 rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eN+=data_bits;gv+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oZ.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE);jV=0
 total_bytes=archive_block_bytes+iW+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(l3)*files
  ,"nul_padding":8*ti*files,"size":32*files,"extra_entry":0,
  "data_bits":eN,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gv}
 total=sum(split.values());iL=eN
 hK=("signature","numfiles");lU=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hK)
  for k in hK:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lU)
  for k in lU:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 field=l3.encode()+bytes(ti);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gu=(signature+p3(files));assert len(gu)==16
 jR=(field+p3(first["stored"]));assert len(jR)==header_block
 header_bytes=gu+jR
 header_vals=(signature.decode(),files,dir_offset,l3,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l3),ti,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(p3(files)),tuple(p3(
  dir_offset)),tuple(field),tuple(p3(first["stored"])),tuple(
  p3(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ti,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(l3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l3),ti),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fb=b"DHF"
def p4(value):
 return int(value).to_bytes(4,"little")
def qQ(seq,oS="primary",rV="primary",container_mode=
 "primary",data_mode="wlit",lV=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 size=lV
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
  member_name="identifiers.d"
 elif oS=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 l3=member_name[:13];ti=13-len(l3)
 signature=b"dhf"if rV=="lower_sig"else fb;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oZ=[]
 lE=[];eN=0;gv=0;lM=0;decoded=[];ok=True
 rA=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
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
  lE.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eN+=data_bits;gv+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oZ.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
   elements.append((len(elements)+1,ei,"literal",rA+t+1,1,(x,index[
    x]),charge,lM))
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
  rA+=m
 iW=sum(r["stored"]for r in lE);jV=0
 total_bytes=archive_block_bytes+iW+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(l3)*files
  ,"nul_padding":8*ti*files,"size":32*files,"extra_entry":0,
  "data_bits":eN,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gv}
 total=sum(split.values());iL=eN
 hK=("signature","numfiles");lU=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hK)
  for k in hK:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lU)
  for k in lU:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lE[0];archive_blocks=files+1
 field=l3.encode()+bytes(ti);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lE:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gu=(signature+p4(files));assert len(gu)==7
 jR=(field+p4(first["stored"]));assert len(jR)==header_block
 header_bytes=gu+jR
 header_vals=(signature.decode(),files,dir_offset,l3,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  l3),ti,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(p4(files)),tuple(p4(
  dir_offset)),tuple(field),tuple(p4(first["stored"])),tuple(
  p4(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oZ),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iW,"packed_bytes":iW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eN,"rep_bits":
  gv,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ti,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(l3),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  l3),ti),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
i7=b"(This file must be converted with BinHex 4.0)"
f8=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(f8)==64
assert len(i7)==45
def k7(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def et(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hp(data):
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
def k8(data,rQ):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rQ and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qR(seq,jq="primary",line_mode="lf",wrap=64,oS=
 "primary",pu="primary",gY="empty",rP="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pt="BINA"if pu=="bina_muse"else"TEXT"
 sA="MUSE"if pu=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
 rJ=payload if gY=="copy"else b"";name_bytes=member_name.encode()
 mj=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pt.
  encode()+sA.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rJ).to_bytes(4,"big"))
 me=k7(mj);qx=k7(payload)
 iP=k7(rJ);header=mj+me.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qx.to_bytes(2,"big")+rJ+iP.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mj+payload+rJ
 else:
  binary=(header+payload+qx.to_bytes(2,"big")+rJ+iP
   .to_bytes(2,"big"))
 hV=len(binary)
 if rP=="run":
  rle,escaped=hp(binary)
 else:
  rle,escaped=et(binary)
 pa=len(rle);encoded_chars=(8*pa+5)//6
 rx=encoded_chars*6-8*pa
 acc=int.from_bytes(rle,"big")<<rx if pa else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(f8[(acc>>shift)&63])
 sK="".join(chars).encode();assert len(sK)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sK[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 ms=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=i7
 if jq in("no_banner","banner_excluded"):
  jr=b"";jp=0;fH=0
 elif jq=="banner_no_lf":
  jr=banner;jp=8*len(banner);fH=0
 else:
  jr=banner+eol;jp=8*len(banner);fH=8*len(eol)
 if jq=="colons_lfs_excluded":
  text=banner+sK
  split={"banner":jp,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jr+b":"+body+b":"+eol)
  split={"banner":jp,"banner_lf":fH,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*ms,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jq not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jq=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jq=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jq!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sK:
   ok=False
  rev={c:i for i,c in enumerate(f8)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rx and value&((1<<rx)-1):
   ok=False
  rO=(value>>rx).to_bytes(pa,"big")if pa else b""
  if rO!=rle:
   ok=False
  jC=k8(rO,rP=="run")
  if jC!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jC[:data_bytes]if jC else b""
   rest=jC[data_bytes:]if jC else b""
   if len(rest)!=4+len(rJ):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qx:
    ok=False
   elif rest[2:2+len(rJ)]!=rJ:
    ok=False
   elif int.from_bytes(rest[2+len(rJ):],"big")!=iP:
    ok=False
  elif container_mode=="no_crcs":
   fork=jC[len(mj):len(mj)+data_bytes]if jC else b""
   if jC[:len(mj)]!=mj:
    ok=False
  else:
   if jC[:len(header)]!=header:
    ok=False
   fork=jC[len(header):len(header)+data_bytes]if jC else b""
   tail=jC[len(header)+data_bytes:]if jC else b""
   if len(tail)!=4+len(rJ):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qx:
    ok=False
   elif tail[2:2+len(rJ)]!=rJ:
    ok=False
   elif int.from_bytes(tail[2+len(rJ):],"big")!=iP:
    ok=False
   if k7(mj)!=me:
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
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(i7.decode(),member_name,0,pt,sA,0,
  data_bytes,len(rJ),me,qx,iP,hV,
  pa,escaped,encoded_chars,ms,rx,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pt.encode()),tuple(sA.
  encode()),tuple(me.to_bytes(2,"big")),tuple(qx.to_bytes(2
  ,"big")),tuple(iP.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rJ)),("encoded_chars",encoded_chars),("lines"
  ,ms))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oZ,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pa,"packed_bytes":pa,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":j9,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hV,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hV,"archive_pad_bytes":rx,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(me,qx,
  iP,escaped),"trailer_hex":(tuple(me.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(i7.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  ms,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sK}
def de(data,pF):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pF=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dd(chars,pF):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pF=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def r8(seq,o0="644",oS="primary",line_mode="lf",
 pF="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o0;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
 kb=f"begin {perm} {member_name}";ka=kb.encode()+eol
 pE=b"`"if pF=="backtick"else b" ";zero_line=pE+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mR=len(chunks);gy=[];oh=0;space_count=0;lO=[]
 for chunk in chunks:
  enc,pad,spaces=de(chunk,pF);oh+=pad
  space_count+=spaces;gy.append(enc)
  if container_mode=="length_excluded":
   lO.append(enc)
  else:
   lO.append(bytes([32+len(chunk)])+enc)
 sK=b"".join(gy);encoded_chars=len(sK)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rm=container_mode in("no_header_end","header_end_excluded")
 ma=b""if rm else ka;mb=b""if rm else end_line
 body=b"".join(line+eol for line in lO)
 text=ma+body+zero_line+mb
 split={"header":0 if rm else 8*len(kb),"header_lf":0 if
  rm else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mR,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mR,"zero_line":8*len(zero_line),
  "end_line":0 if rm else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iK=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pE:
    length=raw[0]-32;sJ=4*((length+2)//3)
    lC=dd(raw[1:1+sJ],pF)
    if lC is None or length<1:
     ok=False
     break
    parts.append(lC[:length]);raw=raw[1+sJ:]
   if raw!=pE:
    ok=False
   iK=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pE:
    ok=False;eM=lines
   else:
    eM=lines[:-1]
   if len(eM)!=mR:
    ok=False
   parts=[]
   for line in eM:
    if container_mode=="length_excluded":
     lC=dd(line,pF)
     if lC is None:
      ok=False;lC=b""
     parts.append(lC)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lC=dd(line[1:],pF)
     if lC is None:
      ok=False;lC=b""
     parts.append(lC[:length])
   iK=b"".join(parts)
   if container_mode=="length_excluded":
    iK=iK[:data_bytes]
  if iK!=payload:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"uue",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,int(perm),pF,chunk_size,
  data_bytes,mR,len(ka),encoded_chars,oh,byte_pad
  ,len(text),mR,mR,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kb.encode()),tuple(pE),tuple(b"end"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("chunks",
  mR),("encoded_chars",encoded_chars),("length_chars",mR)
  ,("text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oZ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oh,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oh,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oh,"archive_pad_bytes":oh,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mR,encoded_chars,oh,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"crc32":0,
  "archive_block_bytes":len(ka)+len(zero_line)+len(end_line),
  "dir_offset":len(ka),"dir_length":mR,"offsets":(len(
  ka),),"header_bytes":ka,"uue_text":text,"uue_data":
  payload,"uue_encoded":sK}
hc=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dg(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kQ=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kQ+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hc[group])
 return bytes(out),pad,kQ
def df(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hc:
    group=hc.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sc(seq,o0="644",oS="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o0;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
 kb=f"begin {perm} {member_name}";ka=kb.encode()+eol
 pE=b" "if alphabet_mode=="uue"else b"+";zero_line=pE+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mR=len(chunks);gy=[];oh=0;zero_count=0;lO=[]
 for chunk in chunks:
  enc,pad,zeros=dg(chunk,alphabet_mode);oh+=pad
  zero_count+=zeros;gy.append(enc)
  if container_mode=="length_excluded":
   lO.append(enc)
  else:
   if alphabet_mode=="uue":
    kf=bytes([32+len(chunk)])
   else:
    kf=hc[len(chunk):len(chunk)+1]
   lO.append(kf+enc)
 sK=b"".join(gy);encoded_chars=len(sK)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rm=container_mode in("no_header_end","header_end_excluded")
 ma=b""if rm else ka;mb=b""if rm else end_line
 body=b"".join(line+eol for line in lO)
 text=ma+body+zero_line+mb
 split={"header":0 if rm else 8*len(kb),"header_lf":0 if
  rm else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mR,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mR,"zero_line":8*len(zero_line),
  "end_line":0 if rm else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iK=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pE:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hc:
     length=hc.index(raw[0])
    else:
     length= -1
    sJ=4*((length+2)//3)
    lC=df(raw[1:1+sJ],alphabet_mode)
    if lC is None or length<1:
     ok=False
     break
    parts.append(lC[:length]);raw=raw[1+sJ:]
   if raw!=pE:
    ok=False
   iK=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pE:
    ok=False;eM=lines
   else:
    eM=lines[:-1]
   if len(eM)!=mR:
    ok=False
   parts=[]
   for line in eM:
    if container_mode=="length_excluded":
     lC=df(line,alphabet_mode)
     if lC is None:
      ok=False;lC=b""
     parts.append(lC)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hc:
      length=hc.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lC=df(line[1:],alphabet_mode)
     if lC is None:
      ok=False;lC=b""
     parts.append(lC[:length])
   iK=b"".join(parts)
   if container_mode=="length_excluded":
    iK=iK[:data_bytes]
  if iK!=payload:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"xxe",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mR,len(ka),encoded_chars,oh,byte_pad
  ,len(text),mR,mR,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kb.encode()),tuple(pE),tuple(b"end"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("chunks",
  mR),("encoded_chars",encoded_chars),("length_chars",mR)
  ,("text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oZ,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oh,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oh,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oh,"archive_pad_bytes":oh,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mR,encoded_chars,oh,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"crc32":0,
  "archive_block_bytes":len(ka)+len(zero_line)+len(end_line),
  "dir_offset":len(ka),"dir_length":mR,"offsets":(len(
  ka),),"header_bytes":ka,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sK,"xxe_alphabet":hc}
def hJ(payload,line_size,jT,container_mode):
 qt={0,10,13,61}
 if jT=="tab":
  qt=qt|{9}
 emitted=bytearray();pw=0;sO=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qf=len(emitted)%line_size==0
  mt=(qf and c in(32,46)and jT!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pw+=1
  elif c in qt or mt:
   emitted.append(61);emitted.append((c+64)%256);sO+=1
   if mt and c not in qt:
    line_start_escapes+=1
  else:
   emitted.append(c);pw+=1
 return(bytes(emitted),pw,sO,line_start_escapes)
def cb(emitted,container_mode):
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
def pC(seq,line_size=128,oS="primary",line_mode="crlf",
 jT="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hz(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nL(v))if v else 0
 if oS=="short":
  member_name="X.DAT"
 elif oS=="lower":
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kb=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 j4=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  j4+=f" pcrc32={crc32:08x}"
 ka=kb.encode()+eol;j3=j4.encode()+eol
 emitted,pw,sO,line_start_escapes=hJ(payload,
  line_size,jT,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"unescaped_bytes":8*pw,
  "escape_introducers":8*(sO-line_start_escapes),"escaped_bytes":8*(
  sO-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oU,"footer":0 if rm else 8
  *len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   if f"size={data_bytes}"not in kb:
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   if f"crc32={crc32:08x}"not in j4:
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;o7=len(emitted)
   while o7>0:
    take=min(line_size,o7);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);o7-=take
   if pos!=len(raw):
    ok=False
   ii=b"".join(parts)
  elif not eol:
   ii=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ii=b"".join(rows)
  if ii!=emitted:
   ok=False
  iK=cb(ii,container_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if binascii.crc32(iK)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"yenc",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,jT,line_size,
  data_bytes,oU,len(ka),len(emitted),sO,byte_pad,len
  (text),pw,oU,len(emitted),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"=yend"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("emitted_bytes",len(emitted)),("escape_count",sO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sO,"archive_pad_bytes":sO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(emitted),sO,
  line_start_escapes),"trailer_hex":(tuple(j3),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(ka),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(ka),
  "main_block":len(ka),"file_block":len(ka),"crc32":
  crc32,"archive_block_bytes":len(ka)+len(j3),
  "dir_offset":len(ka),"dir_length":oU,"offsets":(len(
  ka),),"header_bytes":ka,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pP=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pQ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fm(payload,alphabet_mode,iJ,container_mode):
 alphabet=pQ if alphabet_mode=="urlsafe"else pP;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lN=len(chars);mW=(-lN)%4
 if iJ=="none"or container_mode=="padding_excluded":
  oW=0
 else:
  oW=mW
 sK=("".join(chars)+"="*oW).encode()
 return sK,lN,oW
def bN(sK,alphabet_mode):
 alphabet=pQ if alphabet_mode=="urlsafe"else pP
 try:
  text=sK.decode("ascii")
 except Exception:
  return None
 rX=text.rstrip("=");oW=len(text)-len(rX)
 if oW>2 or"="in rX:
  return None
 if oW and len(text)%4:
  return None
 if len(rX)%4==1:
  return None
 if any(c not in alphabet for c in rX):
  return None
 padded=rX+"="*((-len(rX))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jy(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fm(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bN(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base64",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base64_text":text,"base64_data":payload,"base64_encoded":
  sK}
pN=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pL=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
ns={0:0,1:2,2:4,3:5,4:7,5:8}
pM={0:0,2:6,4:4,5:3,7:1}
def fh(payload,alphabet_mode,iJ,container_mode):
 alphabet=pL if alphabet_mode=="hex"else pN;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=ns[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lN=len(chars);mW=(-lN)%8
 if iJ=="none"or container_mode=="padding_excluded":
  oW=0
 else:
  oW=mW
 sK=("".join(chars)+"="*oW).encode()
 return sK,lN,oW
def bJ(sK,alphabet_mode):
 alphabet=pL if alphabet_mode=="hex"else pN
 try:
  text=sK.decode("ascii").upper()
 except Exception:
  return None
 rX=text.rstrip("=");oW=len(text)-len(rX)
 if"="in rX:
  return None
 rem=len(rX)%8
 if rem not in pM:
  return None
 if oW and(len(text)%8 or oW!=pM[rem]):
  return None
 if any(c not in alphabet for c in rX):
  return None
 padded=rX+"="*((-len(rX))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def ju(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fh(payload,alphabet_mode,
  iJ,container_mode)
 if label_mode=="lower_encoded":
  sK=sK.lower()
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bJ(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base32",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base32_text":text,"base32_data":payload,"base32_encoded":
  sK}
_B16="0123456789ABCDEF"
kS="0123456789abcdef"
def fg(payload,alphabet_mode,iJ,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sK="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sK=" ".join(pairs)
 elif alphabet_mode=="colon":
  sK=":".join(pairs)
 elif alphabet_mode=="0x":
  sK="".join("0x"+p for p in pairs)
 else:
  sK="".join(pairs)
 raw=sK.encode()
 return raw,len(raw),0
def bI(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 alphabet=kS if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jt(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fg(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bI(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base16",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base16_text":text,"base16_data":payload,"base16_encoded":
  sK}
def fo(payload,alphabet_mode):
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
def fn(payload,alphabet_mode,iJ,container_mode):
 groups=fo(payload,alphabet_mode)
 if alphabet_mode=="space":
  sK=b" ".join(groups)
 else:
  sK=b"".join(groups)
 return sK,len(sK),0
def bO(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
   if fo(raw,"primary")[0].decode()!=group:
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
def jz(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kb="<~";j4="~>"
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fn(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bO(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base85",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base85_text":text,"base85_data":payload,"base85_encoded":
  sK}
pO=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
i5=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
i6=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dG(alphabet_mode):
 if alphabet_mode=="flickr":
  return i5
 if alphabet_mode=="ripple":
  return i6
 return pO
def fj(payload,alphabet_mode,iJ,container_mode):
 alpha=dG(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kI="".join(reversed(digits));sK=alpha[0]*zeros+kI
 if alphabet_mode=="space":
  groups=[sK[i:i+8]for i in range(0,len(sK),8)];sK=" ".join(groups)
 raw=sK.encode()
 return raw,len(raw)-zeros,zeros
def bL(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 alpha=dG(alphabet_mode)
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
def jw(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fj(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bL(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base58",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base58_text":text,"base58_data":payload,"base58_encoded":
  sK}
he=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kV=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kU=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dH(alphabet_mode):
 if alphabet_mode=="upper":
  return kV
 if alphabet_mode=="lower":
  return kU
 return he
def fk(payload,alphabet_mode,iJ,container_mode):
 alpha=dH(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kI="".join(reversed(digits));sK=alpha[0]*zeros+kI
 if alphabet_mode=="space":
  groups=[sK[i:i+8]for i in range(0,len(sK),8)];sK=" ".join(groups)
 raw=sK.encode()
 return raw,len(raw)-zeros,zeros
def bM(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 alpha=dH(alphabet_mode)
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
def jx(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fk(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_data_chars":8*lN,
  "padding_chars":8*oW,"encoded_line_crlfs":8*len(eol)*oU,
  "footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bM(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base62",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,len(sK),len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("padding_count",oW),(
  "text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base62_text":text,"base62_data":payload,"base62_encoded":
  sK}
kT=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fi(payload,alphabet_mode,iJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kT[d]for d in digits);i+=2
 mc=len(chars);iT=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kT[d]for d in digits);iT=2
 sK="".join(chars)
 if alphabet_mode=="space":
  groups=[sK[j:j+8]for j in range(0,len(sK),8)];sK=" ".join(groups)
  if groups:
   mc+=len(groups)-1
 raw=sK.encode()
 return raw,mc,iT
def bK(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 if any(c not in kT for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kT.index(c)for c in text];raw=bytearray()
 qM=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qM,3):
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
def jv(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=fi(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"full_pair_chars":8*lN,
  "final_single_byte_chars":8*oW,"encoded_line_crlfs":8*len(eol)*
  oU,"footer":0 if rm else 8*len(j4),"footer_crlf":
  0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bK(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base45",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,sK.count(b" "),len(j3),len
  (j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("final_single_byte_chars",
  oW),("space_chars",sK.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base45_text":text,"space_chars":sK.count(b" "),
  "base45_data":payload,"base45_encoded":sK}
kZ=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jm(payload,alphabet_mode,iJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 oW=(-len(data))%4;padded=data+bytes(oW);chars=[]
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
  chars.extend(kZ[d]for d in digits)
 sK="".join(chars)
 if alphabet_mode=="space":
  groups=[sK[j:j+8]for j in range(0,len(sK),8)];sK=" ".join(groups)
 raw=sK.encode()
 return raw,len(raw),oW
def cu(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 if any(c not in kZ for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kZ.index(c)for c in text];raw=bytearray()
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
def se(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,oW=jm(payload,alphabet_mode,
  iJ,container_mode)
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_chars":8*lN,
  "encoded_line_crlfs":8*len(eol)*oU,"footer":0 if rm else 8
  *len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=cu(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)<lW:
   ok=False
  if any(iK[lW:]):
   ok=False
  iK=iK[:lW]
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"z85",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,sK.count(b" "),len(j3),len
  (j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("zero_pad_bytes",oW),
  ("space_chars",sK.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"z85_text":text,"space_chars":sK.count(b" "),
  "z85_data":payload,"z85_encoded":sK}
f6=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def f9(mode):
 if mode=="rev_alpha":
  return f6[::-1]
 return f6
def cD(data,mode):
 alpha=f9(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fp(payload,alphabet_mode,iJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sK,stats=cD(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sK[j:j+8]for j in range(0,len(sK),8)];sK=" ".join(groups)
 raw=sK.encode()
 return raw,len(raw),stats
def bP(sK,alphabet_mode):
 try:
  text=sK.decode("ascii")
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
 alpha=f9(alphabet_mode)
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
 back=bytes(raw);again,_stats=cD(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jA(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats=fp(payload,alphabet_mode,
  iJ,container_mode)
 (sr,ss,pair_count,final_n,final_b,oW)=stats
 if line_size:
  lines=[sK[i:i+line_size]for i in range(0,len(sK),line_size)]
 else:
  lines=[sK]if sK else[]
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=b"".join(line+eol for line in lines)
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"encoded_chars":8*lN,
  "encoded_line_crlfs":8*len(eol)*oU,"footer":0 if rm else 8
  *len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  if not eol:
   ij=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oU:
    ok=False
   ij=b"".join(rows)
  if ij!=sK:
   ok=False
  iK=bP(ij,alphabet_mode)
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"base91",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),len(sK),oW,byte_pad,
  len(text),lN,oU,sK.count(b" "),len(j3),len
  (j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",len(sK)),("final_flush_chars",
  oW),("space_chars",sK.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sr),("chunk14_count",ss),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,len(sK),oW,lN)
  ,"trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"base91_text":text,"space_chars":sK.count(b" "),
  "base91_data":payload,"base91_encoded":sK}
def ji(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=ji(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nz(data,i,cur,limit,mode):
 b=data[i];ln=ji(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fz(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nz(data,i,len(cur),limit,mode)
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
def lg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fz(data,alphabet_mode,line_size,eol)
def ex(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(ox):
   return None
  qo=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sy=row[:-1]
   else:
    sy=row
   if sy[-1:]in(b" ",b"\t"):
    return None
   qo.append(sy)
 else:
  qo=[];pos=0
  for j,ln in enumerate(ox):
   sy=body[pos:pos+ln]
   if len(sy)!=ln:
    return None
   pos+=ln
   if j<len(ox)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sy[-1:]in(b" ",b"\t"):
    return None
   qo.append(sy)
  if pos!=len(body):
   return None
 if[len(c)for c in qo]!=ox:
  return None
 text=b"".join(qo)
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
 back=bytes(out);again,_c,_s,_l=fz(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ts(seq,line_size=76,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=lg(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"literal_chars":8*oz,"escaped_triplets"
  :24*oa,"literal_space_tab":8*kh,"escaped_space_tab":24*
  jU,"soft_breaks":8*oW,"soft_break_crlfs":8*len(eol)*
  oW,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rm
  else 8*len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=ex(ij,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"qp",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("soft_breaks",oW),(
  "literal_space_tab",kh),("text_bytes",len(text)),(
  "literal_count",oz),("escaped_count",oa),(
  "escaped_space_tab",jU),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"qp_text":text,"space_chars":kh,"qp_data":payload,
  "qp_encoded":sK}
kX=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pR=set(b"!$&'()*+,;=")
def hu(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kX:
  return True
 if mode=="subdelims"and byte in pR:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def le(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hu(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def ew(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=le(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 oW=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],oW,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ew(data,alphabet_mode,line_size,eol)
def dO(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(ox):
   return None
  qo=rows
 else:
  qo=[];pos=0
  for ln in ox:
   sy=body[pos:pos+ln]
   if len(sy)!=ln:
    return None
   pos+=ln;qo.append(sy)
  if pos!=len(body):
   return None
 if[len(c)for c in qo]!=ox:
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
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
  elif hu(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=ew(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rz(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=jh(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"literal_chars":8*oz,"percent_triplets"
  :24*oa,"line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rm else 8*len(j4),
  "footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=dO(ij,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1)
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"pct",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "space_count",kh),("text_bytes",len(text)),("literal_count",
  oz),("escaped_count",oa),("plus_count",jU),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"pct_text":text,"space_chars":kh,"pct_data":
  payload,"pct_encoded":sK}
def hx(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hw(data,mode):
 offset=hx(mode)
 return"".join(chr(offset+byte)for byte in data)
def fy(data,mode):
 mapped=hw(data,mode)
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
def dP(data,mode,line_size,eol):
 raw=fy(data,mode);mapped=hw(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);ro=len(mapped)-basic
 sV=raw.count(b"-");il=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,ro,sV,il,oW,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dP(data,alphabet_mode,line_size,eol)
def c6(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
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
 offset=hx(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o2(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=hv(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"punycode_body_chars":8*(lN-
  kh),"delimiter_hyphens":8*kh,"line_crlfs":8*len(eol)*
  oW,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rm
  else 8*len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=c6(ij,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"puny",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "delimiter_hyphens",kh),("text_bytes",len(text)),(
  "basic_count",oz),("nonbasic_count",oa),(
  "first_hyphen_pos",jU),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"puny_text":text,"hyphen_chars":kh,"puny_data":
  payload,"puny_encoded":sK}
def hI(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hH(data,mode):
 offset=hI(mode)
 return"".join(chr(offset+byte)for byte in data)
sj=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hE(ch,mode):
 if mode=="optional":
  return ch in sj
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hG(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sj:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sj and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fE(data,mode):
 mapped=hH(data,mode)
 if mode=="optional":
  return hG(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lm(raw,mode):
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
def dW(data,mode,line_size,eol):
 raw=fE(data,mode);mapped=hH(data,mode)
 direct=sum(1 for ch in mapped if hE(ch,mode));tH=len(mapped)-direct
 starts,terms=lm(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tH,len(starts),starts[0]if starts else-1,oW,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dW(data,alphabet_mode,line_size,eol)
def dc(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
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
 offset=hI(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def px(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=hF(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"utf7_body_chars":8*(lN-kh-
  nd),"shift_starts":8*kh,"shift_terminators":8*
  nd,"line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rm else 8*len(j4),
  "footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=dc(ij,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"utf7",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "shift_starts",kh),("text_bytes",len(text)),("direct_count",
  oz),("shifted_count",oa),("first_shift_pos",jU),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nd),("shift_start_positions",pk),(
  "shift_terminator_positions",r3))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"utf7_text":text,"shift_chars":kh,"utf7_data":
  payload,"utf7_encoded":sK}
def hD(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hC(byte,mode):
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
def fD(data,mode):
 return"".join(hC(byte,mode)for byte in data).encode("ascii")
def lk(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;om=0;i=0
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
    om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nF=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nF-u_count-om
 return(nF,u_count,esc,first,om,tuple(dist),other)
def dV(data,mode,line_size,eol):
 raw=fD(data,mode)
 (nF,u_count,esc,first,om,dist,other)=lk(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nF,u_count,esc,first,oW,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,
  dist,other)
 return body,encoded_chars,stats,lines
def hB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dV(data,alphabet_mode,line_size,eol)
def db(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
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
 back=bytes(out);again,_c,_s,_l=dV(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pv(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=hB(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"backslash_chars":8*oz,"u_chars":8*
  oa,"hex_digit_chars":8*nd,"other_body_chars":8*r3,
  "line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=db(ij,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"uesc",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("backslash_count"
  ,oz),("u_count",oa),("first_escape_pos",jU),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nd),("hex_digit_distribution",pk),(
  "other_body_chars",r3))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"uesc_text":text,"escape_chars":kh,"uesc_data":
  payload,"uesc_encoded":sK}
def hn(byte,mode):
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
def fv(data,mode):
 return"".join(hn(byte,mode)for byte in data).encode("ascii")
def gf(mode):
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
def k6(raw,mode):
 dist=[0]*16;ent=0;first= -1;om=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gf(mode);i=0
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
     om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-om-semi
 return(amp,hash_count,ent,first,om,tuple(dist),other,x_count,semi
  )
def dM(data,mode,line_size,eol):
 raw=fv(data,mode)
 (amp,hash_count,ent,first,om,dist,other,x_count,semi)=k6(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,oW,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dM(data,alphabet_mode,line_size,eol)
def c4(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gf(mode)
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
 back=bytes(out);again,_c,_s,_l=dM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ol(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=hm(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,x_count,
  m5)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"ampersand_chars":8*oz,"hash_chars":8*
  oa,"x_chars":8*x_count,"hex_digit_chars":8*nd,
  "semicolon_chars":8*m5,"other_body_chars":8*r3,
  "line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=c4(ij,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"hent",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "entity_count",kh),("text_bytes",len(text)),("ampersand_count"
  ,oz),("hash_count",oa),("first_entity_pos",jU),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nd),("hex_digit_distribution",pk),(
  "other_body_chars",r3),("x_count",x_count),("semicolon_count",
  m5),("body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"hent_text":text,"entity_chars":kh,"hent_data":
  payload,"hent_encoded":sK}
def jc(byte,mode):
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
def ga(data,mode):
 return"".join(jc(byte,mode)for byte in data).encode("ascii")
def hl(mode):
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
def nu(raw,mode):
 dist=[0]*16;ent=0;first= -1;om=0;nF=0;s0=0;space=0
 pat=hl(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nF+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));s0+=lead
   for c in digits:
    om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nF-om-space
 return(nF,s0,ent,first,om,tuple(dist),other,space,
  om-s0)
def eo(data,mode,line_size,eol):
 raw=ga(data,mode)
 (nF,s0,ent,first,om,dist,other,space,rK)=nu(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nF,s0,ent,first,oW,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,
  dist,other,space,rK)
 return body,encoded_chars,stats,lines
def jb(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eo(data,alphabet_mode,line_size,eol)
def dJ(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hl(mode)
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
 back=bytes(out);again,_c,_s,_l=eo(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qu(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=jb(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,x_count,
  m5)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"backslash_chars":8*oz,
  "leading_zero_hex_digit_chars":8*oa,"other_hex_digit_chars":8*
  m5,"space_chars":8*x_count,"other_body_chars":8*r3,
  "line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=dJ(ij,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"css",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("backslash_count"
  ,oz),("leading_zero_hex_digit_count",oa),(
  "first_escape_pos",jU),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nd),(
  "hex_digit_distribution",pk),("other_body_chars",r3),(
  "space_count",x_count),("other_hex_digit_count",m5),(
  "body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"css_text":text,"escape_chars":kh,"css_data":
  payload,"css_encoded":sK}
def la(byte,mode):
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
def hr(data,mode):
 return"".join(la(byte,mode)for byte in data).encode("ascii")
def jf(mode):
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
def p5(raw,mode):
 dist=[0]*16;ent=0;first= -1;om=0;nF=0;u_count=0;brace=0;oc=0
 pat=jf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nF+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oc+=1
   for c in digits:
    om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nF-u_count-brace-om
 return(nF,u_count,ent,first,om,tuple(dist),other,brace,
  oc)
def fw(data,mode,line_size,eol):
 raw=hr(data,mode)
 (nF,u_count,ent,first,om,dist,other,brace,oc)=p5(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nF,u_count,ent,first,oW,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,
  dist,other,brace,oc)
 return body,encoded_chars,stats,lines
def k9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fw(data,alphabet_mode,line_size,eol)
def eu(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jf(mode)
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
 back=bytes(out);again,_c,_s,_l=fw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sY(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=k9(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,x_count,
  m5)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"backslash_chars":8*oz,"u_chars":8*
  oa,"brace_chars":8*x_count,"hex_digit_chars":8*nd,
  "other_body_chars":8*r3,"line_crlfs":8*len(eol)*oW,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rm else 8*
  len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=eu(ij,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"js",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("backslash_count"
  ,oz),("u_count",oa),("first_escape_pos",jU),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nd),("hex_digit_distribution",pk),(
  "other_body_chars",r3),("brace_count",x_count),(
  "first_hex_digit_one_count",m5),("body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"js_text":text,"escape_chars":kh,"js_data":payload
  ,"js_encoded":sK}
def gm(byte,mode):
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
def eD(data,mode):
 return"".join(gm(byte,mode)for byte in data).encode("ascii")
def fB(mode):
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
def jj(raw,mode):
 dist=[0]*16;ent=0;first= -1;om=0;nF=0;x_count=0;brace=0;oc=0
 pat=fB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nF+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oc+=1
   for c in digits:
    om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nF-x_count-brace-om
 return(nF,x_count,ent,first,om,tuple(dist),other,brace,
  oc)
def c8(data,mode,line_size,eol):
 raw=eD(data,mode)
 (nF,x_count,ent,first,om,dist,other,brace,oc)=jj(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nF,x_count,ent,first,oW,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,
  dist,other,brace,oc)
 return body,encoded_chars,stats,lines
def gl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def cM(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fB(mode)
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
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m0(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=gl(payload,alphabet_mode,
  line_size,eol)
 (oz,oa,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,x_count,
  m5)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"backslash_chars":8*oz,"x_chars":8*
  oa,"brace_chars":8*x_count,"hex_digit_chars":8*nd,
  "other_body_chars":8*r3,"line_crlfs":8*len(eol)*oW,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rm else 8*
  len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=cM(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"regex",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("backslash_count"
  ,oz),("x_count",oa),("first_escape_pos",jU),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nd),("hex_digit_distribution",pk),(
  "other_body_chars",r3),("brace_count",x_count),(
  "first_hex_digit_one_count",m5),("body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"regex_text":text,"escape_chars":kh,"regex_data":
  payload,"regex_encoded":sK}
fc={}
def sh(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hd(packed_bytes,n,coder="lzma2",oS="identifiers",bcj
 =False,jW=False,files=1,folders=None,gH=None,
 im=None):
 if folders is None:
  folders=1;gH=[packed_bytes];im=[n]
 pack=(1+sh(0)+sh(folders)+1+sum(sh(x)for x in
  gH)+1+1+4*folders+1)
 if coder=="lzma1":
  h5=1+3+sh(5)+5
 elif coder=="copy":
  h5=1+1
 else:
  h5=1+1+sh(1)+1
 if bcj:
  h5+=1+4
 unpack=(1+1+sh(folders)+1+folders*(sh(2 if bcj else 1)+
  h5)+1+sum(sh(x)for x in im)+(sh(n)if bcj
  else 0)+1+1+4*folders+1)
 if oS=="none":
  name_prop=0;name_bytes=0
 elif oS=="x":
  name_bytes=4;name_prop=1+sh(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sh(1+24*files)+1+24*files
 l5=(1+sh(files)+name_prop+(32 if jW else 0)+1)
 total=1+1+pack+unpack+1+l5+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":l5,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kF(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kM=False,rH=4,coder="lzma2",
 container_mode="primary",oS="identifiers",solid=None,bcj=False,
 jW=False):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 wlit=max(1,nL(v))if v else 0
 n3=chunk_size if coder=="lzma2"else max(1,n)
 lF=[seq[i:i+n3]for i in range(0,n,n3)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eg=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eU=0;iI=0
 packed_bits=0;lM=0;decoded=[];ok=True;gH=[]
 for ci,chunk in enumerate(lF):
  base=ci*n3;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;j9=0;counts["uncompressed_chunk"]+=1
   lM+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lM))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iI+=pad;packed_bits+=payload+pad
   gH.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,j9,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=ld(chunk,i,window,max_len,overlap,kM)
   ih=ell<min_match
   if lazy and not ih and i+1<m:
    qE,_dn=ld(chunk,i+1,window,max_len,overlap,kM)
    if qE>=ell+1:
     ih=True
   if ih:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rH>0 else[];tokens=[];ne=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qY=nL(ell)
    if rH>0 and arg in ring:
     slot=ring.index(arg);charge=4+qY;tkind="rep_match"
    else:
     slot= -1;charge=20+qY;tkind="explicit_match"
    if rH>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rH:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   ne+=charge
  if coder=="lzma1":
   choice="lzma";j9=0;payload=ne+32;pad=(-payload)%8;tE=0
   reset="lzma1"
  else:
   iA=ne+32;ra=(-iA)%8;f4=m*wlit
   nh=(-f4)%8
   if 48+iA+ra<=24+f4+nh:
    choice="lzma"
   else:
    choice="uncompressed"
   tE=(24+f4+nh-(48+iA+ra))
   if choice=="lzma":
    j9=48;payload=iA;pad=ra;reset="dict+state+props"
   else:
    j9=24;payload=f4;pad=nh;reset="uncompressed"
    tE= -tE
  chunk_headers+=j9;iI+=pad;packed_bits+=j9+payload+pad
  gH.append((j9+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   j9,payload,pad,tE))
  if choice=="lzma":
   eg+=ne;eU+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lM+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lM))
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
   uncomp_bits+=payload;lM+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lM))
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
 if solid=="nonsolid"and len(lF)>1:
  end_control=8*len(lF)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hd(packed_bytes,n,coder=coder,oS=oS,bcj=
   bcj,jW=jW,files=files,folders=len(lF)or 1,
   gH=gH or[0],im=[len(c)for c in
   lF]or[0])
 else:
  meta=hd(packed_bytes,n,coder=coder,oS=oS,bcj=
   bcj,jW=jW,files=files)
 signature=256;gR=8*meta["bytes"]
 if container_mode=="encoded_header":
  sS=meta["bytes"];gK=24+8*sS+8
  enc=hd(gK//8,sS);n6=1+enc["pack"]+enc["unpack"]+1
  gR=8*n6+gK
  meta=dict(meta,bytes=n6,encoded_header_packed=gK)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gR=0
 elif container_mode=="no_container":
  signature=0;gR=0
 g5=eg+uncomp_bits
 split={"signature":signature,"metadata":gR,"chunk_headers":
  chunk_headers,"tokens":g5,"end_marker":eU,
  "padding":iI,"end_control":end_control}
 total=sum(split.values());payload=g5+eU;header=total-payload
 fixed=total-g5
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lF),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fc={}
def go(byte,mode):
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
def eE(data,mode):
 return"".join(go(byte,mode)for byte in data).encode("ascii")
def fC(mode):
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
def jk(raw,mode):
 dist=[0]*16;ent=0;first= -1;om=0;dollar=0;quote=0;nF=0;u_count=0
 zero=0;one=0;pat=fC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nF+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    om+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nF-u_count-zero-one-om
 return(dollar,quote,nF,u_count,zero,one,ent,first,om,tuple
  (dist),other)
def c9(data,mode,line_size,eol):
 raw=eE(data,mode)
 (dollar,quote,nF,u_count,zero,one,ent,first,om,dist,other)\
  =jk(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nF,u_count,zero,one,ent,first,oW,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,om,dist,other)
 return body,encoded_chars,stats,lines
def gn(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c9(data,alphabet_mode,line_size,eol)
def cN(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fC(mode)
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
 back=bytes(out);again,_c,_s,_l=c9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m7(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=gn(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oz,u_count,zero_count,one_count,
  kh,jU,oW,k4,max_line_len,mean_line_len
  ,nd,pk,r3)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oz,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nd,"other_body_chars":8*r3,"line_crlfs":8*len(eol)*
  oW,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rm
  else 8*len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=cN(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"shell",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oz)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jU),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nd),(
  "hex_digit_distribution",pk),("other_body_chars",r3),(
  "body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"shell_text":text,"escape_chars":kh,"shell_data":
  payload,"shell_encoded":sK}
hg=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gj(byte,mode):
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
def ev(data,mode):
 return"".join(gj(byte,mode)for byte in data).encode("ascii")
def fx(mode):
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
def jg(raw,mode):
 mU=mode in hg;dist=[0]*(8 if mU else 16);ent=0;first= -1
 dollar=0;quote=0;nF=0;u_count=0;x_count=0;kn=0;om=0
 pat=fx(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nF+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nF-u_count-x_count-kn-om
 return(dollar,quote,nF,u_count,x_count,kn,ent,first,
  om,tuple(dist),other)
def c5(data,mode,line_size,eol):
 raw=ev(data,mode)
 (dollar,quote,nF,u_count,x_count,kn,ent,first,om,
  dist,other)=jg(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gj(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nF,u_count,x_count,kn,ent,first,
  oW,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,om,dist,other)
 return body,encoded_chars,stats,lines
def gi(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c5(data,alphabet_mode,line_size,eol)
def cH(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fx(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hg:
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
 back=bytes(out);again,_c,_s,_l=c5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mT(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=gi(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oz,u_count,x_count,octal_digit_count,
  kh,jU,oW,k4,max_line_len,mean_line_len
  ,nd,pk,r3)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oz,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nd,"other_body_chars":8*r3,"line_crlfs":8*len(eol)*
  oW,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rm
  else 8*len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=cH(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"octal",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oz)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jU),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nd),("digit_distribution",pk),("other_body_chars",
  r3),("body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"octal_text":text,"escape_chars":kh,"octal_data":
  payload,"octal_encoded":sK}
dF=("octalesc",)
def je(byte,mode):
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
def gg(data,mode):
 return"".join(je(byte,mode)for byte in data).encode("ascii")
def ho(mode):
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
def nx(raw,mode):
 mU=mode in dF;dist=[0]*(8 if mU else 16);ent=0
 first= -1;dollar=0;quote=0;nF=0;u_count=0;x_count=0;kn=0;om=0
 pat=ho(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nF+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nF-u_count-x_count-kn-om
 return(dollar,quote,nF,u_count,x_count,kn,ent,first,
  om,tuple(dist),other)
def es(data,mode,line_size,eol):
 raw=gg(data,mode)
 (dollar,quote,nF,u_count,x_count,kn,ent,first,om,
  dist,other)=nx(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=je(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nF,u_count,x_count,kn,ent,first,
  oW,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,om,dist,other)
 return body,encoded_chars,stats,lines
def jd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return es(data,alphabet_mode,line_size,eol)
def dN(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ho(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dF:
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
 back=bytes(out);again,_c,_s,_l=es(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qP(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=jd(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oz,u_count,x_count,octal_digit_count,
  kh,jU,oW,k4,max_line_len,mean_line_len
  ,nd,pk,r3)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oz,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nd,"other_body_chars":8*r3,"line_crlfs":8*len(eol)*
  oW,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rm
  else 8*len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=dN(ij,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"hex",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oz)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jU),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nd),("digit_distribution",pk),("other_body_chars",
  r3),("body_chars",lN))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"hex_text":text,"escape_chars":kh,"hex_data":
  payload,"hex_encoded":sK}
f7=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
ck=("octalesc",)
def ft(byte,mode):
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
def dI(data,mode):
 return"".join(ft(byte,mode)for byte in data).encode("ascii")
def em(mode):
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
def fq(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hj(raw,mode):
 jE=mode in f7;mU=mode in ck
 if jE:
  dist=[0]*2
 elif mU:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nF=0;zero_count=0;x_count=0
 kn=0;om=0;hW=0;pat=em(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fq(m,mode);b_count+=token.count(98)
   nF+=token.count(92);x_count+=token.count(120)
   if jE:
    hW+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nF-zero_count-x_count-kn\
  -om
 return(b_count,one_count,nF,zero_count,x_count,kn,ent,
  first,om,tuple(dist),other,hW)
def cE(data,mode,line_size,eol):
 raw=dI(data,mode)
 (b_count,one_count,nF,zero_count,x_count,kn,ent,first,
  om,dist,other,hW)=hj(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ft(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nF,zero_count,x_count,kn,ent,
  first,oW,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,om,dist,other,hW)
 return body,encoded_chars,stats,lines
def fr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cE(data,alphabet_mode,line_size,eol)
def cl(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=em(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fq(m,mode)
   if mode in f7:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in ck:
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
 back=bytes(out);again,_c,_s,_l=cE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jD(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=fr(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oz,zero_count,x_count,octal_digit_count,
  kh,jU,oW,k4,max_line_len,mean_line_len
  ,nd,pk,r3,binary_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oz,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nd,"other_body_chars":8*r3,
  "line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rm else 8*len(j4),"footer_crlf":0 if
  rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=cl(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"binary",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oz),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jU),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nd),(
  "digit_distribution",pk),("other_body_chars",r3),(
  "body_chars",lN),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"binary_text":text,"escape_chars":kh,"binary_data"
  :payload,"binary_encoded":sK}
e8=("primary","boundary","check","minimal","chrprint")
b1=("primary","boundary","check","minimal","chrprint",
 "dent")
bT=("binesc",)
b2=("octalesc",)
def er(byte,mode):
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
def cY(data,mode):
 return"".join(er(byte,mode)for byte in data).encode("ascii"
  )
def dK(mode):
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
def ep(m,mode):
 return m.group(1)
def gb(raw,mode):
 ib=mode in b1;jE=mode in bT
 mU=mode in b2
 if ib:
  dist=[0]*10
 elif jE:
  dist=[0]*2
 elif mU:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nF=0;binary_digit_count=0
 x_count=0;kn=0;om=0;pat=dK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ep(m,mode);d_count+=token.count(100)
   nF+=token.count(92);x_count+=token.count(120)
   if ib:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jE:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nF-binary_digit_count-x_count\
  -kn-om
 total_digit_count=decimal_digit_count+binary_digit_count+kn+om
 return(d_count,decimal_digit_count,nF,binary_digit_count,x_count,
  kn,ent,first,om,tuple(dist),other,total_digit_count)
def cm(data,mode,line_size,eol):
 raw=cY(data,mode)
 (d_count,decimal_digit_count,nF,binary_digit_count,x_count,
  kn,ent,first,om,dist,other,total_digit_count)=gb(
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nF,binary_digit_count,x_count,
  kn,ent,first,oW,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,om,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cm(data,alphabet_mode,line_size,eol)
def b7(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dK(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ep(m,mode)
   if mode in e8:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bT:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b2:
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
 back=bytes(out);again,_c,_s,_l=cm(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ia(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=eq(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oz,binary_digit_count,x_count,
  octal_digit_count,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,
  total_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oz,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nd,"other_body_chars":8*
  r3,"line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rm else 8*len(j4),
  "footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=b7(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"decimal",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oz),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jU),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nd),("digit_distribution",
  pk),("other_body_chars",r3),("body_chars",lN),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"decimal_text":text,"escape_chars":kh,
  "decimal_data":payload,"decimal_encoded":sK}
ff=("primary","boundary","check","minimal","chrprint")
b5=("primary","boundary","check","minimal","chrprint")
bH=("descesc","dent")
bV=("binesc",)
b6=("octalesc",)
def eF(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dT(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eH(byte,mode):
 if mode=="minimal":
  return"\\t"+dT(byte)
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
  return"\\t"+eF(byte)
 return"\\t"+eF(byte)
def da(data,mode):
 return"".join(eH(byte,mode)for byte in data).encode("ascii"
  )
def dU(mode):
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
def cO(m,mode):
 return m.group(1)
def gq(raw,mode):
 iZ=mode in b5
 ib=mode in bH
 jE=mode in bV;mU=mode in b6
 if iZ:
  dist=[0]*3
 elif ib:
  dist=[0]*10
 elif jE:
  dist=[0]*2
 elif mU:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nF=0;decimal_digit_count=0
 x_count=0;kn=0;om=0;pat=dU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cO(m,mode)
   t_count+=token.count(116);nF+=token.count(92);x_count+=token.count(120)
   if iZ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ib:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jE:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nF-decimal_digit_count\
  -x_count-kn-om
 total_digit_count=ternary_digit_count+decimal_digit_count+kn+om
 return(t_count,ternary_digit_count,nF,decimal_digit_count,x_count
  ,kn,ent,first,om,tuple(dist),other,total_digit_count)
def ct(data,mode,line_size,eol):
 raw=da(data,mode)
 (t_count,ternary_digit_count,nF,decimal_digit_count,x_count,
  kn,ent,first,om,dist,other,total_digit_count)=gq(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eH(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nF,decimal_digit_count,x_count
  ,kn,ent,first,oW,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,om,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ct(data,alphabet_mode,line_size,eol)
def ca(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dU(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cO(m,mode)
   if mode in ff:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bV:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b6:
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
 back=bytes(out);again,_c,_s,_l=ct(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iY(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=eG(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oz,decimal_digit_count,x_count,
  octal_digit_count,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,
  total_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oz,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nd,"other_body_chars":8*
  r3,"line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rm else 8*len(j4),
  "footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=ca(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"ternary",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oz),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jU),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nd),("digit_distribution",
  pk),("other_body_chars",r3),("body_chars",lN),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"ternary_text":text,"escape_chars":kh,
  "ternary_data":payload,"ternary_encoded":sK}
cX=("primary","boundary","check","minimal","chrprint")
bw=("primary","boundary","check","minimal",
 "chrprint")
bq=("ternesc",)
bp=("descesc","dent")
bt=("binesc",)
bx=("octalesc",)
def cI(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def co(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bn(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cK(byte,mode):
 if mode=="minimal":
  return"\\q"+co(byte)
 if mode=="ternesc":
  return"\\t"+bn(byte)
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
  return"\\q"+cI(byte)
 return"\\q"+cI(byte)
def b8(data,mode):
 return"".join(cK(byte,mode)for byte in data).encode(
  "ascii")
def cq(mode):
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
def bX(m,mode):
 return m.group(1)
def dQ(raw,mode):
 e2=mode in bw
 iZ=mode in bq
 ib=mode in bp
 jE=mode in bt
 mU=mode in bx
 if e2:
  dist=[0]*4
 elif iZ:
  dist=[0]*3
 elif ib:
  dist=[0]*10
 elif jE:
  dist=[0]*2
 elif mU:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nF=0;ternary_digit_count=0
 x_count=0;kn=0;om=0;pat=cq(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bX(m,mode)
   q_count+=token.count(113);nF+=token.count(92);x_count+=token.count(120)
   if e2:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ib:
    for c in digits:
     dist[c-48]+=1
   elif jE:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nF-ternary_digit_count\
  -x_count-kn-om
 total_digit_count=quaternary_digit_count+ternary_digit_count+kn\
  +om
 return(q_count,quaternary_digit_count,nF,ternary_digit_count,
  x_count,kn,ent,first,om,tuple(dist),other,
  total_digit_count)
def bQ(data,mode,line_size,eol):
 raw=b8(data,mode)
 (q_count,quaternary_digit_count,nF,ternary_digit_count,x_count,
  kn,ent,first,om,dist,other,total_digit_count)=dQ(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cK(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nF,ternary_digit_count,
  x_count,kn,ent,first,oW,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bQ(data,alphabet_mode,line_size,eol)
def bB(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cq(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bX(m,mode)
   if mode in cX:
    value=int(digits,4)
   elif mode in bq:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bt:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bx:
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
 back=bytes(out);again,_c,_s,_l=bQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def e1(seq,line_size=64,alphabet_mode="primary",iJ
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=cJ(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oz,ternary_digit_count,x_count,
  octal_digit_count,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,
  total_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oz,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nd,
  "other_body_chars":8*r3,"line_crlfs":8*len(eol)*oW,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rm else 8*
  len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=bB(ij,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"quaternary",data_mode,n,8*len(ka),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oz),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jU),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nd),("digit_distribution",
  pk),("other_body_chars",r3),("body_chars",lN),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"quaternary_text":text,"escape_chars":kh,
  "quaternary_data":payload,"quaternary_encoded":sK}
fd=("primary","boundary","check","minimal","chrprint")
b3=("primary","boundary","check","minimal","chrprint")
br=("quatesc",)
bG=("ternesc",)
bF=("descesc","dent")
bU=("binesc",)
b4=("octalesc",)
def ey(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dR(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bo(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bC(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eA(byte,mode):
 if mode=="minimal":
  return"\\5"+dR(byte)
 if mode=="quatesc":
  return"\\q"+bo(byte)
 if mode=="ternesc":
  return"\\t"+bC(byte)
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
  return"\\5"+ey(byte)
 return"\\5"+ey(byte)
def c7(data,mode):
 return"".join(eA(byte,mode)for byte in data).encode("ascii"
  )
def dS(mode):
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
def cL(m,mode):
 return m.group(1)
def gk(raw,mode):
 iO=mode in b3
 e2=mode in br
 iZ=mode in bG
 ib=mode in bF
 jE=mode in bU;mU=mode in b4
 if iO:
  dist=[0]*5
 elif e2:
  dist=[0]*4
 elif iZ:
  dist=[0]*3
 elif ib:
  dist=[0]*10
 elif jE:
  dist=[0]*2
 elif mU:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nF=0
 quaternary_digit_count=0;x_count=0;kn=0;om=0
 pat=dS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cL(m,mode)
   if iO:
    five_count+=token.count(53)
   nF+=token.count(92);x_count+=token.count(120)
   if iO:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif e2:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iZ:
    for c in digits:
     dist[c-48]+=1
   elif ib:
    for c in digits:
     dist[c-48]+=1
   elif jE:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mU:
    kn+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    om+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nF-quaternary_digit_count\
  -x_count-kn-om
 total_digit_count=senary_digit_count+quaternary_digit_count+kn+om
 return(five_count,senary_digit_count,nF,quaternary_digit_count,
  x_count,kn,ent,first,om,tuple(dist),other,
  total_digit_count)
def cr(data,mode,line_size,eol):
 raw=c7(data,mode)
 (five_count,senary_digit_count,nF,quaternary_digit_count,x_count,
  kn,ent,first,om,dist,other,total_digit_count)=gk(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eA(byte,mode).encode("ascii")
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
 oW=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nF,quaternary_digit_count,
  x_count,kn,ent,first,oW,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,om,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def ez(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cr(data,alphabet_mode,line_size,eol)
def b9(body,mode,line_size,eol,ox):
 if not body:
  return b""if not ox else None
 qo=[];pos=0
 for idx,ln in enumerate(ox):
  sy=body[pos:pos+ln]
  if len(sy)!=ln:
   return None
  pos+=ln;qo.append(sy)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qo:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qo)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dS(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cL(m,mode)
   if mode in fd:
    value=int(digits,5)
   elif mode in br:
    value=int(digits,4)
   elif mode in bG:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bU:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b4:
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
def iN(seq,line_size=64,alphabet_mode="primary",iJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=ez(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oz,quaternary_digit_count,x_count,
  octal_digit_count,kh,jU,oW,k4,
  max_line_len,mean_line_len,nd,pk,r3,
  total_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oz,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nd,
  "other_body_chars":8*r3,"line_crlfs":8*len(eol)*oW,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rm else 8*
  len(j4),"footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=b9(ij,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"quinary",data_mode,n,8*len(ka),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oz),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jU),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nd),("digit_distribution",pk),("other_body_chars",
  r3),("body_chars",lN),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"quinary_text":text,"escape_chars":kh,
  "quinary_data":payload,"quinary_encoded":sK}
def ce(seq,line_size=64,alphabet_mode="primary",
 iJ="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hz(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nL(v))if v else 0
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
  pn=(data_bits+7)//8;data_bytes=dict_bytes+pn
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pn*8-data_bits)).to_bytes(pn,"big")if pn else b""
  else:
   sym=bytes(pn)
  payload=dictionary+sym;byte_pad=pn*8-data_bits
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
  kb=(f"-----begin {member_name}-----")
  j4=(f"-----end {member_name}-----")
 else:
  kb=(f"-----BEGIN {member_name}-----")
  j4=(f"-----END {member_name}-----")
 ka=kb.encode()+eol;j3=j4.encode()+eol
 sK,lN,stats,lines=bz(payload,
  alphabet_mode,line_size,eol)
 (marker_count,hexatriacontary_digit_count,oz,
  pentatriacontary_digit_count,x_count,octal_digit_count,kh,
  jU,oW,k4,max_line_len,mean_line_len,nd,
  pk,r3,total_digit_count)=stats
 oU=len(lines)
 rm=container_mode in("no_header_footer","header_footer_excluded")
 ma=b""if rm else ka
 mb=b""if rm else j3;body=sK+(eol if lines else b"")
 text=ma+body+mb
 split={"header":0 if rm else 8*len(kb),"header_crlf":0 if
  rm else 8*len(eol),"marker_chars":8*marker_count,
  "hexatriacontary_digit_chars":8*hexatriacontary_digit_count,
  "backslash_chars":8*oz,"pentatriacontary_digit_chars":8*
  pentatriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nd,"other_body_chars":8*
  r3,"line_crlfs":8*len(eol)*oW,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rm else 8*len(j4),
  "footer_crlf":0 if rm else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iL=data_bits;j9=total-iL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rm:
   if not raw.startswith(ka):
    ok=False
   raw=raw[len(ka):]
   if not raw.endswith(j3):
    ok=False
   raw=raw[:len(raw)-len(j3)]if j3 else raw
  ij=raw
  if ij!=body:
   ok=False
  iK=bk(ij,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iK is None:
   ok=False;iK=b""
  lW=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iK)!=lW:
   ok=False
  if alphabet_mode=="check":
   if len(iK)<4:
    ok=False;iK=b""
   else:
    body,chk=(iK[:-4],iK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iK=body
  if iK!=payload:
   ok=False
  if len(iK)!=data_bytes:
   ok=False
  fork=iK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f0=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f0-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lM=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lM+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lM))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j9/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j9\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oZ=((0,n,"icosididary",data_mode,n,8*len(ka),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kb,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oU,len(ka),lN,oW,byte_pad,len
  (text),lN,oU,kh,len(j3),len(
  j3),len(text),line_size,data_mode,len(ka),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kb.encode()),tuple(j4.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ka)),("data_bytes",data_bytes),("lines",
  oU),("encoded_chars",lN),("line_breaks",oW),(
  "escape_count",kh),("text_bytes",len(text)),("marker_count",
  marker_count),("hexatriacontary_digit_count",
  hexatriacontary_digit_count),("backslase_count",oz),(
  "pentatriacontary_digit_count",pentatriacontary_digit_count),("x_count"
  ,x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jU),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nd),("digit_distribution",
  pk),("other_body_chars",r3),("body_chars",lN),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j9,"preamble":j9,
  "payload":iL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oZ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j9,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oW,"archive_pad_bytes":oW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oU,lN,oW,lN),
  "trailer_hex":(tuple(j3),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ka),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ka),"main_block":len
  (ka),"file_block":len(ka),"archive_block_bytes":len(
  ka)+len(j3),"dir_offset":len(ka),
  "dir_length":oU,"offsets":(len(ka),),"header_bytes":
  ka,"hexatriacontary_text":text,"escape_chars":kh,
  "hexatriacontary_data":payload,"hexatriacontary_encoded":sK}
def bD(ids):
 key=tuple(ids)
 if key in fc:
  return fc[key]
 result=aU(list(ids));fc[key]=result
 return result
def aU(ids):
 freq=j5(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=ed(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=ce(ids)
 bR=float(ce(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 bS=float(ce(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cj=float(ce(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cx=float(ce(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cd=float(ce(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dD=float(ce(ids,alphabet_mode=
  "triacontesc")["total"])
 cS=float(ce(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dy=float(ce(ids,alphabet_mode=
  "octaicosesc")["total"])
 cU=float(ce(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dt=float(ce(ids,alphabet_mode=
  "hexaicosesc")["total"])
 cW=float(ce(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cg=float(ce(ids,alphabet_mode=
  "icositetresc")["total"])
 cV=float(ce(ids,alphabet_mode=
  "icositriesc")["total"])
 du=float(ce(ids,alphabet_mode=
  "icosididesc")["total"])
 dv=float(ce(ids,alphabet_mode=
  "icosihenesc")["total"])
 gL=float(ce(ids,alphabet_mode="icosaesc")[
  "total"])
 di=float(ce(ids,alphabet_mode=
  "enneaesc")["total"])
 eb=float(ce(ids,alphabet_mode="octaesc")
  ["total"])
 dq=float(ce(ids,alphabet_mode=
  "heptaesc")["total"])
 d4=float(ce(ids,alphabet_mode="hexaesc")
  ["total"])
 dz=float(ce(ids,alphabet_mode=
  "pentaesc")["total"])
 dC=float(ce(ids,alphabet_mode=
  "tetraesc")["total"])
 e4=float(ce(ids,alphabet_mode="triesc")[
  "total"])
 eQ=float(ce(ids,alphabet_mode="duoesc")[
  "total"])
 f5=float(ce(ids,alphabet_mode="unesc")[
  "total"])
 iF=float(ce(ids,alphabet_mode="nonesc")[
  "total"])
 fS=float(ce(ids,alphabet_mode="octesc")[
  "total"])
 e3=float(ce(ids,alphabet_mode="septesc")[
  "total"])
 iQ=float(ce(ids,alphabet_mode="senesc")[
  "total"])
 gW=float(iN(ids)["total"])
 ee=float(e1(ids)["total"])
 g4=float(iY(ids)["total"])
 gw=float(ia(ids)["total"])
 hX=float(jD(ids)["total"])
 on=float(qP(ids)["total"]);ko=float(mT(ids)["total"])
 kH=float(m7(ids)["total"])
 kt=float(m0(ids)["total"]);qU=float(sY(ids)["total"])
 nV=float(qu(ids)["total"]);mk=float(ol(ids)["total"])
 ng=float(pv(ids)["total"]);nk=float(px(ids)["total"])
 mY=float(o2(ids)["total"]);oY=float(rz(ids)["total"])
 rD=float(ts(ids)["total"]);hU=float(jA(ids)["total"])
 pD=float(se(ids)["total"])
 hP=float(jv(ids)["total"])
 hR=float(jx(ids)["total"])
 hQ=float(jw(ids)["total"])
 hT=float(jz(ids)["total"])
 hN=float(jt(ids)["total"])
 hO=float(ju(ids)["total"])
 hS=float(jy(ids)["total"])
 no=float(pC(ids)["total"]);pB=float(sc(ids)["total"])
 py=float(r8(ids)["total"]);op=float(qR(ids)["total"])
 oo=float(qQ(ids)["total"]);oi=float(qN(ids)["total"])
 pz=float(r9(ids)["total"]);oX=float(ry(ids)["total"])
 pI=float(sg(ids)["total"]);nD=float(qd(ids)["total"])
 ow=float(q0(ids)["total"]);nE=float(qe(ids)["total"])
 nK=float(qk(ids)["total"]);o6=float(rE(ids)["total"])
 qc=float(so(ids)["total"]);lL=float(nU(ids)["total"])
 pq=float(r1(ids)["total"])
 iR=float(kF(ids)["total"])
 pG=float(sf(ids)["total"]);np=float(pH(ids)["total"])
 md=float(oj(ids)["total"]);sd=float(tY(ids)["total"])
 jJ=float(ly(ids)["total"]);oL=float(rf(ids)["total"])
 fF=float(gr(ids,0.5)[0])if n else 0.0
 kj=float(mD(ids)["total"])
 mE=float(oJ(ids)["total"]);mB=float(oG(ids)["total"])
 oF=float(q9(ids)["total"]);mC=float(oH(ids)["total"])
 oI=float(rb(ids)["total"])
 iU=float(kK(ids)["total"])
 oE=float(q6(ids)["total"]);nq=float(pJ(ids)["total"])
 hZ=float(jI(ids)["total"])
 gx=float(ic(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sI=lQ(ids)
 pm_c=tn(ids);gol=j7(ids);rans_c=o5(ids);tans_c=pp(ids)
 ov,_,_=iq(freq)
 mm=float(sum(f*ov[x]for x,f in freq.items()))
 g1=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sZ=n*h_bits;_,q8=s4(ids);bwt=qj(ids);ppm=rB(ids)
 ctw=qv(ids);rep=fW(ids);dmc=qB(ids)
 mF=float(oK(ids)["total"])
 iH=[("hexatriacontary",b_lz),("pentatriacontary",
  bR),("tetratriacontary",bS),(
  "tritriacontary",cj),("dotriacontary",
  cx),("hentriacontary",cd),(
  "triacontary",dD),("enneaicosary",cS),(
  "octaicosary",dy),("heptaicosary",cU),(
  "hexaicosary",dt),("pentaicosary",cW),(
  "icositetradary",cg),("icositridary",
  cV),("icosididary",du),("icosihenary",
  dv),("icosary",gL),("enneadecary",
  di),("octodecary",eb),("heptadecary",
  dq),("hexadecary",d4),("pentadecary",
  dz),("tetradecary",dC),("tridecary",
  e4),("duodecary",eQ),("undecary",
  f5),("nonary",iF),("octonary",fS),(
  "septenary",e3),("senary",iQ),("quinary",
  gW),("quaternary",ee),("ternary",g4
  ),("decimal",gw),("binary",hX),("hex",on),(
  "octal",ko),("shell",kH),("regex",kt),("js",
  qU),("css",nV),("hent",mk),("uesc",ng),(
  "utf7",nk),("puny",mY),("pct",oY),("qp",rD
  ),("base91",hU),("z85",pD),("base45",hP),(
  "base62",hR),("base58",hQ),("base85",hT),
  ("base16",hN),("base32",hO),("base64",hS)
  ,("yenc",no),("xxe",pB),("uue",py),("hqx",
  op),("hog",oo),("grp",oi),("wad",pz),("pak"
  ,oX),("zoo",pI),("arc",nD),("lha",ow),(
  "arj",nE),("cab",nK),("rar",o6),("ar",qc),(
  "cpio",lL),("tar",pq),("7z",iR),("zip",
  pG),("zlib",np),("gzip",md),("xz",sd),(
  "bzip2",jJ),("lzx",oL),("lznt1",kj),("lzrw",
  mE),("lzjb",mB),("lzf",oF),("lzma",mC),(
  "lzo",oI),("snappy",iU),("lz4",oE),("zstd",
  nq),("brotli",hZ),("deflate",gx),("lzss",
  mF),("lzw",float(rc(ids)["total"])),("lz77",mF),(
  "adaptive_huffman",float(gs(ids))),("elias_delta",float(
  sI["totals"]["delta"])),("elias_gamma",float(sI["totals"][
  "gamma"])),("elias_omega",float(sI["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mm),("shannon_length",g1),("fixed_length",
  float(n*nL(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",sZ),("arithmetic_terminated",sZ+2 if n
  else 0.0),("adaptive_arithmetic",fF),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",q8)]
 jM=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iH)
 elems=core["elements"];counts=core["counts"];oB=counts.get("literal",0)
 rep_n=0;lX=0;tL=oB;iz=core["archive_blocks"]
 f3=core["extra_n"];su=core["chunks"]
 def pm(vals):
  return(r12(tc(vals)),r12(oQ(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(to(vals)))
 def nZ(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lG(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];q2=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 s1=sorted(q2,key=lambda r:(-r[1],repr(r[0])))[:10]
 mv=sorted(q2,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nL(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 m9=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "marker_chars",split["marker_chars"]),("hexatriacontary_digit_chars",
  split["hexatriacontary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("pentatriacontary_digit_chars",split[
  "pentatriacontary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 tE=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jK=[e[6]for e in elems]
 gV=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sZ),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tL,oB,rep_n,lX,su,
  iz,f3,n,r12(ratio(tL,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lX,tL)),pm(ml_vals),pm(of_vals)
  ,pm(jK),nZ(ml_vals),nZ(of_vals),nZ
  (core["rep_slots"]),nZ([e[2]for e in elems]),m9,(core[
  "wlit"],core["chunk_size"],core["window"]),(su,iz,
  f3),(tL,su,n),tuple(s1),tuple(mv),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tE,lG((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lG((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",su,su),("header_block",iz,su),(
  "extra_block",f3,su),("token",tL,tL),(
  "literal",oB,tL),("rep_match",rep_n,tL),(
  "explicit_match",lX,tL),("match",rep_n+lX,tL)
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
 kN=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kq,prev=[],None
 for k in ks:
  pc=ce(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sE=(0.0,)*6
  else:
   sE=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kq.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sE);prev=vals
 bY=(gV,jM,kN,tuple(
  kq))
 primary=per_token
 def kO(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=ce(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lz(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 i0=[kO("line_76",line_size=76),kO("line_72",
  line_size=72),kO("no_wrapping",line_size=0),kO(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),kO
  ("minimal_hexatriacontary",alphabet_mode="minimal"),kO(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),kO
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  kO("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  kO("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  kO("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  kO("triacontary_escape",alphabet_mode="triacontesc"),
  kO("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  kO("octaicosary_escape",alphabet_mode="octaicosesc"),
  kO("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  kO("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  kO("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  kO("icositetradary_escape",alphabet_mode="icositetresc"),
  kO("icositridary_escape",alphabet_mode="icositriesc"),
  kO("icosididary_escape",alphabet_mode="icosididesc"),
  kO("icosihenary_escape",alphabet_mode="icosihenesc"),
  kO("icosary_escape",alphabet_mode="icosaesc"),kO(
  "enneadecary_escape",alphabet_mode="enneaesc"),kO(
  "octodecary_escape",alphabet_mode="octaesc"),kO(
  "heptadecary_escape",alphabet_mode="heptaesc"),kO(
  "hexadecary_escape",alphabet_mode="hexaesc"),kO(
  "pentadecary_escape",alphabet_mode="pentaesc"),kO(
  "tetradecary_escape",alphabet_mode="tetraesc"),kO(
  "tridecary_escape",alphabet_mode="triesc"),kO(
  "duodecary_escape",alphabet_mode="duoesc"),kO(
  "undecary_escape",alphabet_mode="unesc"),kO("nonary_escape",
  alphabet_mode="nonesc"),kO("octonary_escape",alphabet_mode=
  "octesc"),kO("septenary_escape",alphabet_mode="septesc"),
  kO("senary_escape",alphabet_mode="senesc"),kO(
  "quinary_escape",alphabet_mode="quinesc"),kO(
  "quaternary_escape",alphabet_mode="quatesc"),kO(
  "ternary_escape",alphabet_mode="ternesc"),kO("decimal_escape",
  alphabet_mode="descesc"),kO("decimal_entity",alphabet_mode=
  "dent"),kO("binary_escape",alphabet_mode="binesc"),kO
  ("hex_escape",alphabet_mode="hexesc"),kO("octal_escape",
  alphabet_mode="octalesc"),kO("shell_escape",alphabet_mode=
  "shellesc"),kO("regex_escape",alphabet_mode="regexesc"),
  kO("js_escape",alphabet_mode="jsesc"),kO("css_escape"
  ,alphabet_mode="cssesc"),kO("html_entity",alphabet_mode="hent"
  ),kO("chr_printable",alphabet_mode="chrprint"),kO(
  "checksum_double_sha256",alphabet_mode="check"),kO("lf",
  line_mode="lf"),kO("longer_label",label_mode="longer"),
  kO("no_header_footer",container_mode="no_header_footer"),
  kO("header_footer_excluded",container_mode=
  "header_footer_excluded"),kO("crlfs_excluded",container_mode=
  "crlfs_excluded"),kO("container_excluded",container_mode=
  "data_only"),kO("data_8bit",data_mode="byte8"),kO(
  "data_utf8_newline",data_mode="utf8"),kO("data_dictionary",
  data_mode="dictionary"),kO("reversed",list(reversed(ids))),
  kO("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),kO("hapax_removed",[x for x in ids if x not in hapax]),
  kO("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  i0.append(kO(f"cap_{cap_k}_overflow",lz(
   cap_k)))
 half=n//2
 tj=[kO("first_half",ids[:half]),kO("second_half",
  ids[half:]),kO("even_positions",ids[1::2]),kO(
  "odd_positions",ids[0::2])]
 if hapax:
  n2=hz(hapax)[0];qC=[x for x in ids if x!=n2]
 else:
  qC=list(ids)
 sG=[]
 for x in ids:
  sG.append(x)
  if x in hapax:
   sG.append(x)
 kD=[kO("drop_one_hapax_type",qC),kO(
  "duplicate_hapax",sG)]
 variants=(tuple(i0),tuple(tj),tuple(kD))
 sgt=tG(freq)if n else{"h":0.0,"p0":0.0}
 rU=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=m4(freq)[0];katz_h=it(freq)[0];jm_h=lT(jm_qs(freqs))
 kn_h,mkn_h,_=mr(freq);wb_h,pA,_=nm(freq)
 sM,rM,sd_b=eL(ids);huff_l=ratio(mm,n)
 pf=ratio(g1,n);sP=float(nL(v))if v>1 else 0.0
 jn=(gr(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(q8,n)
 lz_c=len(mA(ids)["phrases"]);s6=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tp=ratio(sum(ppm["escape_counts"].values()),n)
 sM=[("hexatriacontary",ratio(b_lz,n)*ln2),("pentatriacontary",ratio
  (bR,n)*ln2),("tetratriacontary",ratio(
  bS,n)*ln2),("tritriacontary",ratio(
  cj,n)*ln2),("dotriacontary",ratio(cx
  ,n)*ln2),("hentriacontary",ratio(cd,n)*ln2),(
  "triacontary",ratio(dD,n)*ln2),("enneaicosary",ratio(
  cS,n)*ln2),("octaicosary",ratio(dy,n)*
  ln2),("heptaicosary",ratio(cU,n)*ln2),("hexaicosary",
  ratio(dt,n)*ln2),("pentaicosary",ratio(
  cW,n)*ln2),("icositetradary",ratio(cg
  ,n)*ln2),("icositridary",ratio(cV,n)*ln2),(
  "icosididary",ratio(du,n)*ln2),("icosihenary",ratio(
  dv,n)*ln2),("icosary",ratio(gL,n)*ln2),(
  "enneadecary",ratio(di,n)*ln2),("octodecary",ratio(
  eb,n)*ln2),("heptadecary",ratio(dq,n)*ln2)
  ,("hexadecary",ratio(d4,n)*ln2),("pentadecary",ratio(
  dz,n)*ln2),("tetradecary",ratio(dC,n)*ln2
  ),("tridecary",ratio(e4,n)*ln2),("duodecary",ratio(
  eQ,n)*ln2),("undecary",ratio(f5,n)*ln2),(
  "nonary",ratio(iF,n)*ln2),("octonary",ratio(fS,n)
  *ln2),("septenary",ratio(e3,n)*ln2),("senary",ratio(
  iQ,n)*ln2),("quinary",ratio(gW,n)*ln2),(
  "quaternary",ratio(ee,n)*ln2),("ternary",ratio(
  g4,n)*ln2),("decimal",ratio(gw,n)*ln2),("binary",
  ratio(hX,n)*ln2),("hex",ratio(on,n)*ln2),("octal",
  ratio(ko,n)*ln2),("shell",ratio(kH,n)*ln2),("regex",
  ratio(kt,n)*ln2),("js",ratio(qU,n)*ln2),("css",ratio(
  nV,n)*ln2),("hent",ratio(mk,n)*ln2),("uesc",ratio(
  ng,n)*ln2),("utf7",ratio(nk,n)*ln2),("puny",ratio(
  mY,n)*ln2),("pct",ratio(oY,n)*ln2),("qp",ratio(rD,
  n)*ln2),("base91",ratio(hU,n)*ln2),("z85",ratio(pD,n)*
  ln2),("base45",ratio(hP,n)*ln2),("base62",ratio(hR,
  n)*ln2),("base58",ratio(hQ,n)*ln2),("base85",ratio(
  hT,n)*ln2),("base16",ratio(hN,n)*ln2),("base32",
  ratio(hO,n)*ln2),("base64",ratio(hS,n)*ln2),("yenc"
  ,ratio(no,n)*ln2),("xxe",ratio(pB,n)*ln2),("uue",ratio(
  py,n)*ln2),("hqx",ratio(op,n)*ln2),("hog",ratio(oo
  ,n)*ln2),("grp",ratio(oi,n)*ln2),("wad",ratio(pz,n)*ln2),
  ("pak",ratio(oX,n)*ln2),("zoo",ratio(pI,n)*ln2),("arc",
  ratio(nD,n)*ln2),("lha",ratio(ow,n)*ln2),("arj",ratio(
  nE,n)*ln2),("cab",ratio(nK,n)*ln2),("rar",ratio(o6
  ,n)*ln2),("ar",ratio(qc,n)*ln2),("cpio",ratio(lL,n)*ln2),
  ("tar",ratio(pq,n)*ln2),("7z",ratio(iR,n)*ln2),("zip",
  ratio(pG,n)*ln2),("zlib",ratio(np,n)*ln2),("gzip",ratio(
  md,n)*ln2),("xz",ratio(sd,n)*ln2),("bzip2",ratio(
  jJ,n)*ln2),("lzx",ratio(oL,n)*ln2),("lznt1",ratio(
  kj,n)*ln2),("lzrw",ratio(mE,n)*ln2),("lzjb",ratio(
  mB,n)*ln2),("lzf",ratio(oF,n)*ln2),("lzma",ratio(
  mC,n)*ln2),("lzo",ratio(oI,n)*ln2),("snappy",ratio(
  iU,n)*ln2),("lz4",ratio(oE,n)*ln2),("zstd",ratio(
  nq,n)*ln2),("brotli",ratio(hZ,n)*ln2),("deflate",
  ratio(gx,n)*ln2),("lzss",ratio(mF,n)*ln2),("lzw",
  ratio(rc(ids)["total"],n)*ln2),("lz77",ratio(mF,n)*ln2),(
  "adaptive_huffman",ratio(gs(ids),n)*ln2),("elias_delta",
  ratio(sI["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sI[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sI["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tp),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",s6),(
  "huffman",huff_l*ln2),("shannon_length",pf*ln2),("fixed_length",
  sP*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sZ+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jn*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rU),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pA),("perks",ie(freqs,ratio(1,v))[0]),("laplace",
  ie(freqs,1.0)[0]),("jeffreys",ie(freqs,0.5)[0]),(
  "wolpert_wolf",ie(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",th(freqs)["primary"])]+sM
 mZ={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tF=sd_b/ln2;entropy_comp=[]
 for label,val in sM:
  val_b=val if label in mZ else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tF)),r12(ratio(val_b-per_token,tF))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rM]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qw=nW=sB=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qw+=ratio(count,v)
  nW+=ratio(k*count,n)
  og=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sB+=og
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  q7=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=q7
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qw),r12(nW),r12(og),r12(sB),r12(q7),r12
   (cum_lz),r12(tc([occ_lengths[i]for i in idx])),r12(tc([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sB+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tc([occ_lengths[i
  ]for i in gt_idx])),r12(tc([first_pos[x]for x in gt]))))
 nT=(h_bits,per_token)
 ig=hz(x for x,f in freq.items()if f>=3);per_id=[]
 tu,tt={},{}
 for ident in ig:
  f=freq[ident];p=ratio(f,n);pd= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tk=list(ids);tk.remove(ident)
  r6=[x for x in ids if x!=ident]
  def leave(seq):
   rS=j5(seq)
   hb=(ed(rS)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(ce(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nT):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rr=leave(tk);typ,r5=leave(r6)
  tu[ident]=r5[1]-nT[1];tt[ident]=rr[1]-nT[1]
  lt=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pd),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lt),r12(ratio(lt,b_lz)))+occ+typ)
 if ig:
  nG=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sp=[hz(x for x in ig if test(tu[x]))for
   test in nG]
  n5=sorted(ig,key=lambda x:(-freq[x],repr(x)))
  qD=sorted(ig,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tu[x]),r12(tt[x])
    )
  eligible=(len(ig),stats4([tu[x]for x in ig]),
   stats4([tt[x]for x in ig]),[(len(bd),bd)for bd in
   sp],[entry(x)for x in n5[:10]],[entry(x)for x in qD[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oQ(vals)),r12(to(vals))]
  bands={"above_mean":hz(x for x,f in freq.items()if f*v>n),
   "at_mean":hz(x for x,f in freq.items()if f*v==n),
   "below_mean":hz(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"hexatriacontary":bY,"primary"
  :r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nf(ids):
 freq=j5(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def n0():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jQ():
 out=[]
 for text in n0():
  out+=re.findall(r"analyze_results identifier-hexatriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def eP():
 return sum(len(re.findall(r"identifier-hexatriacontary-escape",t,flags=
  re.IGNORECASE))for t in n0())
def test_analyze_results_identifier_hexatriacontary_escape_total():
 ids=dx();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexatriacontary_escape_maximum():
 ids=dx()
 assert max(j5(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hM(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_hexatriacontary_escape_minimum():
 ids=dx()
 assert min(j5(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hM(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_hexatriacontary_escape_plugin():
 tr=bD(dx())
 assert tr["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_primary():
 tr=bD(dx())
 assert tr["hexatriacontary"]==EXPECTED_HEXATRIACONTARY
 assert tr["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEXATRIACONTARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","marker_chars",
  "hexatriacontary_digit_chars","backslash_chars",
  "pentatriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==36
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEXATRIACONTARY[1])==115
 assert EXPECTED_HEXATRIACONTARY[1][0][0]=="hexatriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][1][0]=="pentatriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][2][0]=="tetratriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][3][0]=="tritriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][4][0]=="dotriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][5][0]=="hentriacontary"
 assert EXPECTED_HEXATRIACONTARY[1][6][0]=="triacontary"
 assert EXPECTED_HEXATRIACONTARY[1][7][0]=="enneaicosary"
 assert EXPECTED_HEXATRIACONTARY[1][8][0]=="octaicosary"
 assert EXPECTED_HEXATRIACONTARY[1][9][0]=="heptaicosary"
 assert EXPECTED_HEXATRIACONTARY[1][10][0]=="hexaicosary"
 assert EXPECTED_HEXATRIACONTARY[1][11][0]=="pentaicosary"
 assert EXPECTED_HEXATRIACONTARY[1][12][0]=="icositetradary"
 assert EXPECTED_HEXATRIACONTARY[1][13][0]=="icositridary"
 assert EXPECTED_HEXATRIACONTARY[1][14][0]=="icosididary"
 assert EXPECTED_HEXATRIACONTARY[1][15][0]=="icosihenary"
 assert EXPECTED_HEXATRIACONTARY[1][16][0]=="icosary"
 assert EXPECTED_HEXATRIACONTARY[1][17][0]=="enneadecary"
 assert EXPECTED_HEXATRIACONTARY[1][18][0]=="octodecary"
 assert EXPECTED_HEXATRIACONTARY[1][19][0]=="heptadecary"
 assert EXPECTED_HEXATRIACONTARY[1][20][0]=="hexadecary"
 assert EXPECTED_HEXATRIACONTARY[1][21][0]=="pentadecary"
 assert EXPECTED_HEXATRIACONTARY[1][22][0]=="tetradecary"
 assert EXPECTED_HEXATRIACONTARY[1][23][0]=="tridecary"
 assert EXPECTED_HEXATRIACONTARY[1][24][0]=="duodecary"
 assert EXPECTED_HEXATRIACONTARY[1][25][0]=="undecary"
 assert EXPECTED_HEXATRIACONTARY[1][26][0]=="nonary"
 assert EXPECTED_HEXATRIACONTARY[1][27][0]=="octonary"
 assert EXPECTED_HEXATRIACONTARY[1][28][0]=="septenary"
 assert EXPECTED_HEXATRIACONTARY[1][29][0]=="senary"
 assert EXPECTED_HEXATRIACONTARY[1][30][0]=="quinary"
 assert EXPECTED_HEXATRIACONTARY[1][31][0]=="quaternary"
 assert EXPECTED_HEXATRIACONTARY[1][32][0]=="ternary"
 assert EXPECTED_HEXATRIACONTARY[1][33][0]=="decimal"
 assert EXPECTED_HEXATRIACONTARY[1][34][0]=="binary"
 assert EXPECTED_HEXATRIACONTARY[1][35][0]=="hex"
 assert EXPECTED_HEXATRIACONTARY[1][36][0]=="octal"
 assert EXPECTED_HEXATRIACONTARY[1][37][0]=="shell"
 assert EXPECTED_HEXATRIACONTARY[1][38][0]=="regex"
 assert EXPECTED_HEXATRIACONTARY[1][39][0]=="js"
 assert EXPECTED_HEXATRIACONTARY[1][40][0]=="css"
 assert EXPECTED_HEXATRIACONTARY[1][41][0]=="hent"
 assert EXPECTED_HEXATRIACONTARY[1][42][0]=="uesc"
 assert EXPECTED_HEXATRIACONTARY[1][43][0]=="utf7"
 assert EXPECTED_HEXATRIACONTARY[1][44][0]=="puny"
 assert EXPECTED_HEXATRIACONTARY[1][45][0]=="pct"
 assert EXPECTED_HEXATRIACONTARY[1][46][0]=="qp"
 assert EXPECTED_HEXATRIACONTARY[1][47][0]=="base91"
 assert EXPECTED_HEXATRIACONTARY[1][48][0]=="z85"
 assert EXPECTED_HEXATRIACONTARY[1][49][0]=="base45"
 assert EXPECTED_HEXATRIACONTARY[1][50][0]=="base62"
 assert EXPECTED_HEXATRIACONTARY[1][51][0]=="base58"
 assert EXPECTED_HEXATRIACONTARY[1][52][0]=="base85"
 assert EXPECTED_HEXATRIACONTARY[1][53][0]=="base16"
 assert EXPECTED_HEXATRIACONTARY[1][54][0]=="base32"
 assert EXPECTED_HEXATRIACONTARY[1][55][0]=="base64"
 assert EXPECTED_HEXATRIACONTARY[1][56][0]=="yenc"
 assert EXPECTED_HEXATRIACONTARY[1][57][0]=="xxe"
 assert EXPECTED_HEXATRIACONTARY[1][58][0]=="uue"
 assert EXPECTED_HEXATRIACONTARY[1][59][0]=="hqx"
 assert EXPECTED_HEXATRIACONTARY[1][60][0]=="hog"
 assert EXPECTED_HEXATRIACONTARY[1][61][0]=="grp"
 assert EXPECTED_HEXATRIACONTARY[1][62][0]=="wad"
 assert EXPECTED_HEXATRIACONTARY[1][63][0]=="pak"
 assert EXPECTED_HEXATRIACONTARY[1][64][0]=="zoo"
 assert EXPECTED_HEXATRIACONTARY[1][65][0]=="arc"
 assert EXPECTED_HEXATRIACONTARY[1][66][0]=="lha"
 assert EXPECTED_HEXATRIACONTARY[1][67][0]=="arj"
 assert EXPECTED_HEXATRIACONTARY[1][68][0]=="cab"
 assert EXPECTED_HEXATRIACONTARY[1][69][0]=="rar"
 assert EXPECTED_HEXATRIACONTARY[1][70][0]=="ar"
 assert EXPECTED_HEXATRIACONTARY[1][71][0]=="cpio"
 assert EXPECTED_HEXATRIACONTARY[1][72][0]=="tar"
 assert EXPECTED_HEXATRIACONTARY[1][73][0]=="7z"
 assert EXPECTED_HEXATRIACONTARY[1][74][0]=="zip"
 assert EXPECTED_HEXATRIACONTARY[1][75][0]=="zlib"
 assert EXPECTED_HEXATRIACONTARY[1][76][0]=="gzip"
 assert prim[42][22][7][0]=="marker_count"
 assert prim[42][22][8][0]=="hexatriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="pentatriacontary_digit_count"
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
 assert EXPECTED_HEXATRIACONTARY[1][77][0]=="xz"
 for row in EXPECTED_HEXATRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEXATRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_hexatriacontary_escape_prefix():
 rows=EXPECTED_HEXATRIACONTARY[3];prim=EXPECTED_HEXATRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_variants():
 tr=bD(dx())
 assert tr["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==65
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_hexatriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_comp():
 tr=bD(dx())
 assert tr["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==148
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["hexatriacontary",
  "pentatriacontary","tetratriacontary","tritriacontary","dotriacontary",
  "hentriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tr["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tr["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_spectrum():
 tr=bD(dx())
 assert tr["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_hexatriacontary_escape_eligible():
 tr=bD(dx())
 assert tr["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_hexatriacontary_escape_elig_ids():
 qg=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qg+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qg)==EXPECTED_ELIGIBLE[0]
 assert len(set(qg))==len(qg);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qg);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qi=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qi==sorted(qi)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_hexatriacontary_escape_summary():
 tr=bD(dx())
 assert tr["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_hexatriacontary_escape_bands():
 tr=bD(dx())
 assert tr["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexatriacontary_escape_top_shares():
 ids=dx();assert nf(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_hexatriacontary_escape_top10():
 freq=j5(dx())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_hexatriacontary_escape_bottom10():
 freq=j5(dx())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_hexatriacontary_escape_dist():
 freq=j5(dx())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_hexatriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sF(1)+gamma)<1e-9
 assert abs(r4(1)-math.pi**2/6)<1e-9;assert fP(5)=="00101"
 assert fL(5)=="01101";assert fT(4)=="101000"
 assert cG(1)==[0];assert cG(2)==[1]
 assert cG(3)==[0,0];assert cG(4)==[1,0]
 assert eI(0)==8
 assert bz(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,
  0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bz(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bz(b"Hello","primary",64,b"\r\n")[0]==b"\\x20\\x2T\\x30"b"\\x30\\x33"
 assert bz(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x73"
 assert bz(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\x0\\x1\\xA\\x73"
 assert bz(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]\
  ==b"\\a00\\a9C"
 assert bk(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","pentatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x7A"
 assert bk(b"\\x00\\x7A\r\n","pentatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","tetratriacontesc",64,b"\r\n"
  )[0]==b"\\v00\\v7H"
 assert bk(b"\\v00\\v7H\r\n","tetratriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bk(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","dotriacontesc",64,b"\r\n")[0
  ]==b"\\r00\\r7V"
 assert bk(b"\\r00\\r7V\r\n","dotriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bk(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bk(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]\
  ==b"\\l00\\l8N"
 assert bk(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bk(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bk(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]\
  ==b"\\y00\\yA5"
 assert bk(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icositetresc",64,b"\r\n")[0]\
  ==b"\\k00\\kAF"
 assert bk(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bk(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bk(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bk(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bz(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bk(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\iCG\r\n","icosaesc",64,b"\r\n",[
  4])is None
 assert bz(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bk(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\nD9\r\n","enneaesc",64,b"\r\n",[
  4])is None
 assert bz(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bk(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\oE4\r\n","octaesc",64,b"\r\n",[4
  ])is None
 assert bz(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bk(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\eF1\r\n","heptaesc",64,b"\r\n",[
  4])is None
 assert bz(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bk(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bk(b"\\hff\r\n","hexaesc",64,b"\r\n",[4
  ])is None
 assert bz(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bk(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\p121\r\n","pentaesc",64,b"\r\n",
  [5])is None
 assert bz(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bk(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\q144\r\n","tetraesc",64,b"\r\n",
  [5])is None
 assert bz(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bk(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\t169\r\n","triesc",64,b"\r\n",[5
  ])is None
 assert bz(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bz(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bz(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bz(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bz(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bz(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bz(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0
  ]==b"Hi&<>$'\\x2K\\x00"
 assert bk(b"\\x00\r\n","primary",64,b"\r\n",[4
  ])==b"\x00"
 assert bk(b"\\x20\\x2T\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bk(b"\\x73\r\n","primary",64,b"\r\n",[4
  ])==b"\xff"
 assert bk(b"\\x0a\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0b\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0c\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0d\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0e\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0f\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0g\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0h\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0i\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0j\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0k\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0l\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0m\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0n\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0o\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0p\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0q\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0r\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0s\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0t\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0u\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0v\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0w\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0x\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0y\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0z\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x74\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\xZZ\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\x0[\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"\\v00\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bk(b"x00\r\n","primary",64,b"\r\n",[3])is None
 assert bk(b"\\x0\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bk(b"\\x0\\x1\\xA\\x73\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bk(b"\\x00\r\n","minimal",64,b"\r\n",[4
  ])is None
 assert bk(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\d194\r\n","duoesc",64,b"\r\n",[5
  ])is None
 assert bk(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\u213\r\n","unesc",64,b"\r\n",[5]
  )is None
 assert bk(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\9314\r\n","nonesc",64,b"\r\n",[5
  ])is None
 assert bk(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\8400\r\n","octesc",64,b"\r\n",[5
  ])is None
 assert bk(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bk(b"\\7514\r\n","septesc",64,b"\r\n",[
  5])is None
 assert bk(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert bk(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bz(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bk(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bz(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bk(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bk(b"Hi&<>$'\\x2K\\x00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bk(b"\\x00 \r\n","primary",64,b"\r\n",[
  5])is None
 assert bk(b"\\x00\t\r\n","primary",64,b"\r\n",
  [5])is None
 assert bk(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 nM=bz(b"foob","check",64,b"\r\n")
 rF=bk(nM[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nM[3]])
 assert rF[:4]==b"foob";assert len(rF)==8
 single=ce(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexatriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexatriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("marker_count",single["data_bytes"])
 assert single["fields"][8]==("hexatriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("pentatriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=ce(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=ce(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 q4=ce([f"x{i}"for i in range(70)])
 assert q4["chunks"]==1;assert q4["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"pentatriacontesc"},{"alphabet_mode":
  "tetratriacontesc"},{"alphabet_mode":"tritriacontesc"},{"alphabet_mode"
  :"dotriacontesc"},{"alphabet_mode":"hentriacontesc"},{"alphabet_mode":
  "triacontesc"},{"alphabet_mode":"enneaicosesc"},{"alphabet_mode":
  "octaicosesc"},{"alphabet_mode":"heptaicosesc"},{"alphabet_mode":
  "hexaicosesc"},{"alphabet_mode":"pentaicosesc"},{"alphabet_mode":
  "icositetresc"},{"alphabet_mode":"icositriesc"},{"alphabet_mode":
  "icosididesc"},{"alphabet_mode":"icosihenesc"},{"alphabet_mode":
  "icosaesc"},{"alphabet_mode":"enneaesc"},{"alphabet_mode":"octaesc"},{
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
  assert ce(seq,**kw)["decode_ok"]is True,kw
 assert iN(seq)["decode_ok"]is True
 assert e1(seq)["decode_ok"]is True
 assert iY(seq)["decode_ok"]is True
 assert m7(seq)["decode_ok"]is True
 assert m0(seq)["decode_ok"]is True;assert sY(seq)["decode_ok"]is True
 assert qu(seq)["decode_ok"]is True;assert ol(seq)["decode_ok"]is True
 assert o2(seq)["decode_ok"]is True;assert rz(seq)["decode_ok"]is True
 assert jA(seq)["decode_ok"]is True;assert se(seq)["decode_ok"]is True
 assert jv(seq)["decode_ok"]is True
 assert jv(seq)["decode_ok"]is True
 assert jx(seq)["decode_ok"]is True;assert r9(seq)["decode_ok"]is True
 assert ry(seq)["decode_ok"]is True;assert qd(seq)["decode_ok"]is True
 assert qe(seq)["decode_ok"]is True;assert qk(seq)["decode_ok"]is True
 assert rE(seq)["decode_ok"]is True;assert so(seq)["decode_ok"]is True
 assert nU(seq)["decode_ok"]is True
 assert kF(seq)["decode_ok"]is True;assert sf(seq)["decode_ok"]is True
 assert pH(seq)["decode_ok"]is True;assert oj(seq)["decode_ok"]is True
 assert tY(seq)["decode_ok"]is True;assert ly(seq)["decode_ok"]is True
 assert rf(seq)["decode_ok"]is True;assert mD(seq)["decode_ok"]is True
 assert oG(seq)["decode_ok"]is True;assert q9(seq)["decode_ok"]is True
 assert oH(seq)["decode_ok"]is True;assert rb(seq)["decode_ok"]is True
 assert kK(seq)["decode_ok"]is True;assert q6(seq)["decode_ok"]is True
 assert pJ(seq)["decode_ok"]is True
 assert jI(seq)["decode_ok"]is True
 assert ic(seq)["decode_ok"]is True
 assert oK(seq)["decode_ok"]is True;assert sn(seq)["decode_ok"]is True
 assert gs(seq)==sn(seq)["total"];empty=bD([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["hexatriacontary"][3]==()
 rI=bD(["a"]*20);assert rI["eligible"][0]==1
 assert rI["plugin"][0]==0.0;assert rI["primary"]>0.0
 oR=["a","b","a","c","a","b"];mixed=bD(oR)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tn(seq)["decode_ok"]is True
 assert j7(seq)["decode_ok"]is True
 assert pp(seq)["decode_ok"]is True;assert o5(seq)["decode_ok"]is True
 assert lQ(seq)["decode_ok"]is True;assert rc(seq)["decode_ok"]is True
def test_analyze_results_identifier_hexatriacontary_escape_first_last():
 ids=dx();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jQ()==EXPECTED_DOC_ANCHORS
 assert eP()==EXPECTED_DOC_OCCURRENCES
