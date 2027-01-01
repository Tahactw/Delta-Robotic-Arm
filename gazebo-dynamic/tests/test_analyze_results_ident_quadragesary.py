"""Static parity contract (#9734): scripts/analyze_results.py identifier-quadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_quadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_quadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_QUADRAGESARY,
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
    cy,
    bs,
    aA,
    aR,
    az,
    aU,
    ap,
    au,
    ar,
    ae,
    al,
    af,
    ak,
    ag,
    ah,
    aO,
    aC,
    aq,
    aB,
    aP,
    aQ,
    bh,
    aM,
    aZ,
    aN,
    aY,
    aS,
    aT,
    a7,
    a5,
    bb,
    bo,
    ba,
    a6,
    bp,
    bj,
    a0,
    bk,
    bg,
    bn,
    bt,
    cg,
    bZ,
    aa,
    aj,
    ab,
    ai,
    ac,
    aw,
    aI,
    av,
    aL,
    am,
    at,
    ao,
    ad,
    aF,
    ay,
    an,
    ax,
    aG,
    aH,
    bc,
    aD,
    aW,
    aE,
    aV,
    aJ,
    aK,
    a4,
    a1,
    a9,
    bl,
    a8,
    a3,
    bm,
    be,
    aX,
    bf,
    ck,
    bQ,
    b0,
    bC,
    cU,
    bz,
    cj,
    bx,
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
def dL():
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
def km(ids):
 return Counter(ids)
def h4(ids,target):
 return sorted(x for x,f in km(ids).items()if f==target)
def o6(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def ts(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tE(vals):
 if not vals:
  return 0.0
 mu=ts(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(ts(vals)),r12(o6(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eu(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sV(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sl(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tx(freqs,n=None,v=None,js=None,oS=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oS is None:
  oS=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oS):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sV(big_a+1)-sum(((f+a)/big_a)*sV(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);to=rows[0]if rows else None
 for r in rows:
  if to is None or r["w"]>to["w"]:
   to=r
 return{"rows":rows,"primary":primary,"map":to,"n":n,"v":v}
ji=0.5772156649015328606
def ej(k):
 q4=sum(1/j for j in range(1,k));psi_k= -ji+q4
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 q9=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*q9
def en(freq):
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
def e1(ids):
 freq=km(ids);n,v=len(ids),len(freq)
 ma=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kO=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in ma],[(label,0.0)for label in
   kO],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eu(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tB=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+ej(f))for f in freq.
  values())
 qI=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qI*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rn=0.0
  for ident,f in freq.items():
   tM=dict(freq);tM[ident]-=1;rn+=(f/n)*eu(tM)
  oJ=n*h-(n-1)*rn
 else:
  oJ=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 s4=[("miller_madow",h+corr),("panzeri_treves",tB),(
  "grassberger",grassberger),("hausser_strimmer",en(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oJ)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tT=sum(1 for f in freq.values()if f>10)
 sS=sum(1 for f in freq.values()if 2<=f<=10)
 lQ=(tT+sS/theta if theta>0 else float(v))
 if qI>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qI*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qI+v1/qI*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kp=(v/qI if qI>0 else float(v))
 r4=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lQ),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kp),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return s4,r4,sd_b
def ix(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sV(big_a+1)-sum(((f+beta)/big_a)*sV(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def ht(freqs,tN):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tN>=1:
  return 0.0
 return-sum((1-tN)*(f/n)*math.log((1-tN)*(f/n))for f in freqs)
def uc(freqs,tN,split):
 base=ht(freqs,tN)
 if tN>0 and split>0:
  return base+tN*math.log(split/tN)
 return base
def nD(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tN=v1/(n+v1)if n+v1>0 else 0.0
 return(ht(freqs,tN),uc(freqs,tN,v1),tN)
def mb(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def j5(ps,qs):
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
def kn_qs(freqs,qP=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qP*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qP,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def g8(freq):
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
 _,_,_,_,c1,c2,c3=g8(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mK(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mb(qs),mb(qms),lam
def iK(freq):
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
def mJ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mb(jm_qs(freqs)),iK(freq))
def rb(freq,pI=5,qP=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pI for f in freqs];sT=n if n_q is None else n_q
 qs=[(f-qP)/sT if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tN=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tY=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tN/tY if tY else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mb(qs),"alpha":alpha,"r":tN,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iJ(freq):
 raw=rb(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pI=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pI for f in freqs];sT=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sT if s and sT else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mb(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nl(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gf(freq,kmax=10,sr=False,use_z=True,kZ=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rH=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rH):
  q=rH[idx-1]if idx else 0;t=(rH[idx+1]if idx+1<len(rH)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rH if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kZ is not None:
  b=kZ;a=ts([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sr else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=ts(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def px(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tW(freq,kmax=10,sr=False,use_z=True,kZ=None,
 tN=None,qP="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gf(freq,kmax=kmax,sr=
  sr,use_z=use_z,kZ=kZ)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tN is None else tN
 def q1(k):
  if qP=="none":
   return float(k)
  if qP=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return px(k,b)
 fstars=[q1(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mb(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kW(freq):
 raw=tW(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eq(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iH(ud):
 items=sorted(ud.items())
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
def cI(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def i8(freq):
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
def fd(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iH(freq);h_bits=eu(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gI(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def n1(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mQ(seq):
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
def tk(seq,nC=None):
 parse=mQ(seq);v=(len(set(seq))if nC is None else nC)
 literal=n1(max(v,1))
 bits=sum(n1(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=n1(max(parse["dict_size"],1))
 return parse,float(bits)
def tl(seq):
 n=len(seq);freq=km(seq)
 h_bits=(eu(freq)/math.log(2)if n else 0.0);parse,bits=tk(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nr(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kU(seq):
 sent="__sentinel__";tG=set(seq)
 while sent in tG:
  sent+="_"
 return sent
def jd(ranks):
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
def c6(ranks):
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
def m8(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tS(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cK(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qB(seq,hh="first",rB=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nr)
 if hh=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=c6([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kU(seq);ext=seq+[sent]
  if hh=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jd([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tS(last)
 if rB is not None:
  iU=list(rB)
 elif sent is not None:
  iU=[sent]+alphabet
 else:
  iU=alphabet
 mtf=m8(last,iU)
 h_mtf_bits=cK(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cK(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 n7=[];idx=primary_index
 for _ in range(m):
  n7.append(last[idx]);idx=lf[idx]
 tL=n7[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tL==ext,}
def rR(seq,o5=2,method="C",nz=True,rz=None):
 seq=list(seq);n=len(seq);t8=len(set(seq))
 t9=(t8 if rz is None else rz)
 contexts={o:{}for o in range(o5+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kI=None
  for order in range(o5,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sP=contexts[order].get(ctx)
   if not sP:
    escape_counts[order]+=1
    continue
   total=sum(sP.values());distinct=len(sP);c=sP.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kI=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kI is None:
   kI= -1;prob*=(1/t9 if t9>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kI)
  if nz or kI<0:
   top=o5
  else:
   top=kI
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sP=contexts[order].setdefault(ctx,Counter());sP[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oT(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qL(seq,o4=2,alpha=0.5,prior=0.5,lK=None):
 seq=list(seq);n=len(seq);t8=len(set(seq))
 t7=(t8 if lK is None else lK);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tw(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(o4,t)+1)]
  for ctx in path:
   tw(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*t7)if t7>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kP=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if t7>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*t7))
  n4=None;n3=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==o4:
    new_pw=node["log_pe"]
   else:
    if n4 is not None:
     node["sum_child"]+=(n3-n4)
    new_pw=oT(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;n4,n3=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kP;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rE(node,depth,o4=2,prior=0.5):
 if depth==o4:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kM(seq,tie="min_repr",l0="overlap",pI=2,cap=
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
  if l0=="nonoverlap":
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
  if best<pI:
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
def gQ(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gQ(a,rules)+gQ(b,rules)
def gc(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kM(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*n1(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qR(seq,alpha0=0.5,pI=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def o9(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[o9(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  c7=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pI and(not guard or c7>st["tc"][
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
def pm(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hP(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qb(freq,m,alloc="primary"):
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
def po(seq,m=None,alloc="primary",fW="asc",s8=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=km(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fW=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hP(freq)
 q=qb(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pb=(list(range(n))if s8 else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pb:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sX=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sX+math.log2(x_final)
 else:
  total_bits=float(8*(sX+flush))
 stack=list(emitted);dstate=x_final;decoded=[];se=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   se[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=se[slot]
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
 qX=list(reversed(seq))if s8 else list(seq)
 decode_ok=bool(ok and decoded==qX)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sX,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sX-len
  (stack),"decoded":decoded}
def hQ(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pG(seq,table_l=None,alloc="primary",fW="asc",
 s8=False,end_state=None,jb=None,spread=2654435761):
 seq=list(seq);freq=km(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fW=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hP(freq)
 q=qb(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hQ(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pb=(list(range(n))if s8 else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pb:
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
 initial=cur;sX=sum(nb_by_pos)
 if jb is None:
  jb=r_bits
 total_bits=float(jb+sX)if n else 0.0;stack=list(emitted)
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
 qX=list(reversed(seq))if s8 else list(seq)
 decode_ok=bool(ok and decoded==qX and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sX,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sX if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gZ(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gY(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gZ(m)
 return q+1+(b-1 if rem<cutoff else b)
def fb(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gZ(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def he(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hP(freq)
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
def ko(ids,pn="freq_desc",s7=None,unary="zeros_one"):
 ids=list(ids);freq=km(ids);order=he(ids,freq,pn)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if s7 is not None:
  m_star=s7
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gY(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gY(r,m_star)for r in occ_ranks]
 codewords={x:fb(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gZ(m_star);ok=True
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
def e8(v):
 return 2*(v.bit_length()-1)+1
def e7(v):
 fl=v.bit_length()-1
 return e8(fl+1)+fl
def e9(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gU(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def f5(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def f1(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return f5(fl+1)+suffix
def f9(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def da(v):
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
def gi(v):
 return"0"*(v-1)+"1"
jh=(("delta",f1,e7),("gamma",
 f5,e8),("omega",f9,e9)
 ,("fibonacci",da,gU),("unary",gi,
 lambda v:v))
def gu(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gs(bits,pos):
 head,pos=gu(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gv(bits,pos):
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
fm={"delta":gs,"gamma":gu,"omega":
 gv}
def l8(ids,pn="freq_desc",offset=0):
 ids=list(ids);freq=km(ids);order=he(ids,freq,pn)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jh:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fm[label](bits,pos)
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
def ng(freq,limit=10,oK=False,sh=False,
 f6=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else n1(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hP(freq);rank={x:i for i,x in enumerate(asc)}
 def tZ(x):
  return-rank[x]if sh else rank[x]
 t0=[(freq[x],0,tZ(x),x)for x in asc]
 t0.sort(key=lambda t:(t[0],t[1],t[2]))
 if f6:
  queue=sorted(t0,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(t0)
 for _level in range(used,1,-1):
  rM=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rM.append((a[0]+b[0],1,len(rM),(a,b)))
  merged=t0+rM
  merged.sort(key=lambda t:(t[0],-t[1]if oK else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tD(ids,limit=10,**kw):
 ids=list(ids);freq=km(ids)
 lengths,feasible,used=ng(freq,limit,**kw);codewords={}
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
p1="\uffffNYT"
def qa(counts,distinct,na,ku,g3):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or g3 is not None:
   weight=counts.get(x,0)+(g3 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if ku:
  heap.append((na,0,p1,len(distinct),("leaf",p1)))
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
def lj(seq,bitstring,distinct,width,mH,na,
 nk,g3):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  td=(nk or g3 is not None or len(counts)<v)
  root,_paths,sD=qa(counts,distinct,na,td,
   g3)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==p1:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mH):
    return False,pos,len(bitstring)-pos
   symbol=mH[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sF(seq,na=1.0,nk=False,kx="id_asc",
 k5=False,hs=False,g3=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if k5:
  width=n1(v+1)
 else:
  width=n1(v)
 if kx=="first":
  mH=[]
  for x in seq:
   if x not in mH:
    mH.append(x)
 else:
  mH=list(distinct)
 q8={x:i for i,x in enumerate(mH)};counts={};rows=[];nX=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kQ=x in counts;ir=counts.get(x,0)
  if hs:
   counts[x]=ir+1
  td=(nk or g3 is not None or len(counts)<v)
  _root,paths,sD=qa(counts,distinct,na,td,
   g3)
  if kQ:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if g3 is not None or kQ or hs:
   code=paths[x]
   if kQ:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rG=paths[p1];fixed=format(q8[x],"b").zfill(width)if width else""
   code=rG+fixed;split[0]+=len(rG);split[1]+=width
  if not kQ:
   first_bits[x]=len(code)
  cum+=len(code);nX.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kQ,ir,code,len(code),cum))
  if not hs:
   counts[x]=ir+1
 bitstring="".join(nX)
 g2=(nk or g3 is not None or len(counts)<v)
 _root,final_paths,final_depths=qa(counts,distinct,na,
  g2,g3)
 if hs:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lj(seq,bitstring,distinct,width,
   mH,na,nk,g3)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gJ(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=n1(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tb=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,p1,v,nyt))
  tb(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qF=c1 or c2
   if qF:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qF))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lA(seq,i,window,max_len,overlap,k2):
 n=len(seq);qz,best_d=0,0;tq=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tq if overlap else min(tq,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qz or(k2 and ell==qz and ell>0):
   qz,best_d=ell,d
   if qz==tq and not k2:
    break
 return qz,best_d
def o0(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,k2=False,iL=True,m5=True,g6=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=n1(v)if v>1 else 0;mO=(1 if iL else 0)+width
 od=n1(window)if window>1 else 0
 rf=n1(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,sC=lA(seq,i+1,window,max_len,overlap,k2
    )
   if qU>=ell+1:
    iz=True
  if iz:
   charge=mO;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if m5 else 0)+od+rf);cum+=charge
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
def hJ(seq,order):
 freq=km(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hP(freq)
def mW(codes,initial,offset=0,cap=None,qD=None,m6=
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
  out.extend(cur);skip=(m6 is not None and len(prev)>=m6)
  if not skip:
   if cap is not None and qD=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qD=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rv(seq,order="sorted",offset=0,cap=None,qD=None,
 m6=None,nE="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hJ(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if m6 is not None and len(w)>=m6:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qD=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qD=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sE,tv in raw:
  if nE=="fixed_final":
   width=n1(max(2,final_size))
  elif nE=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,n1(vv))
  elif nE=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,n1(tv+1))
  else:
   width=max(1,n1(tv))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tv),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tv))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mW([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qD=qD,m6=m6)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cB(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nA=limit if feasible else n1(m)
 order={x:i for i,x in enumerate(alphabet)}
 t0=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(t0)
 for _level in range(nA,1,-1):
  rM=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rM.append((a[0]+b[0],1,len(rM),(a,b)))
  queue=sorted(t0+rM,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lq(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iw(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,k2=False,header_mode="primary",j8=4,rx=15,
 q0=False,mr=False,qE=False,iN=False,
 dD=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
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
 if qE:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cB(freq,alphabet,rx)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lq(lengths,alphabet)
  rl={x:codes[x]for x in ll_alphabet if x in codes}
  l7={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if q0:
   w_ll=n1(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cB(ll_freq,ll_alphabet,rx)
  if mr:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cB(dist_freq,dist_alphabet,rx)
  rl=lq(ll_lengths,ll_alphabet)
  l7=lq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qE:
  header=3+j8*len(alphabet)
 else:
  mP=(len(ll_alphabet)if dD is None else
   dD)
  header=(3+j8*mP+j8*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lL=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lL.append(rl[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lL.append(rl[("len",ell)])
   lL.append(l7[arg])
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
 lL.append(rl[("eob",)]);bits="".join(lL)
 rev_ll={c:x for x,c in rl.items()}
 r1={c:x for x,c in l7.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in r1),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in r1:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=r1[hit_d]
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
def eD(seq,pos,gV,mode):
 if mode=="single":
  return 0
 if gV:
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
  if gV:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cR(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jY(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,k2=False,iq="primary",pt=4,j8=4
 ,header_mode="primary",rx=15,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ip=[];tC=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tC.append((start,arg))
  else:
   pA=tC[0][0]if tC else start
   ip.append((pA,list(tC),ell,arg));tC=[]
 if tC:
  ip.append((tC[0][0],list(tC),0,0))
 n_ctx=cR(iq);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gV=True
 for _start,lits,_ell,_d in ip:
  for pos1,sym in lits:
   ctx=eD(seq,pos1-1,gV,iq);gV=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cB(lit_freq[c],distinct,64 if rx is
  None else rx)for c in range(n_ctx)]
 oO=[lq(lit_lengths[c],distinct)for c in range(n_ctx)]
 n6=sorted({(len(lits),ell)for _s,lits,ell,_d in ip})
 cmd_alphabet=n6+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in ip:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cB(cmd_freq,cmd_alphabet,64 if rx is
  None else rx)
 n5=lq(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pt)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pt;explicit=0;im=[]
 for _s,_lits,ell,d in ip:
  if not ell:
   im.append(None)
   continue
  if pt and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;im.append(sym)
  if pt:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pt]
 dist_lengths=cB(dist_freq,dist_alphabet,64 if rx
  is None else rx)
 l7=lq(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+j8*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lL=[]
 for idx,(start,lits,ell,d)in enumerate(ip,1):
  pair=(len(lits),ell);sN=cmd_lengths[pair];lL.append(n5[pair])
  rj=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rj.append(ln);lL.append(oO[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qQ=0
  if ell:
   sym_d=im[idx-1];qQ=dist_lengths[sym_d]
   lL.append(l7[sym_d]);lZ=start+len(lits)
   for j in range(ell):
    allocated[lZ-1+j]+=(sN+qQ)/ell
    covered_counts[seq[lZ-1+j]]+=1
  charge=sN+sum(rj)+qQ;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sN,
   qQ,tuple(rj),sum(rj),charge,payload))
  it=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);it+=seq[cs-1:cs-1+ell]
  for x in set(it):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lL.append(n5[("eob",)]);bits="".join(lL)
 tO={c:x for x,c in n5.items()}
 tP=[{c:x for x,c in codes.items()}for codes in oO]
 r1={c:x for x,c in l7.items()}
 tp=max((len(c)for c in tO),default=0)
 tr=[max((len(c)for c in rev),default=0)for rev in tP]
 ry=max((len(c)for c in r1),default=0)
 def rW(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qO=[];dw=True
 while True:
  sym,pos2=rW(tO,pos,tp)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iq=="single":
    ctx=0
   elif dw:
    base=0;ctx=(2*base+(len(decoded)%2)if iq=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iq=="primary":
     ctx=base
    elif iq=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dw=False;lit,pos2=rW(tP[ctx],pos,tr[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rW(r1,pos,ry)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qO):
     ok=False
     break
    d=qO[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pt:
    qO=[d]+[x for x in qO if x!=d];qO=qO[:pt]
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
def lt(ud,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 t3=sum(ud.get(x,0)for x in alphabet)
 if rest<=0 or t3<=0:
  return q
 raw={x:rest*ud.get(x,0)/t3 for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-ud.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pZ(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,k2=False,pt=3,fse_l=4096,iM="fse",
 j8=4,header_mode="primary",rx=15,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sb=[];tC=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tC.append((start,arg))
  else:
   pC=tC[0][0]if tC else start
   sb.append((pC,list(tC),ell,arg));tC=[]
 if tC:
  sb.append((tC[0][0],list(tC),0,0))
 g4=[];kA=[]
 for _s,lits,_ell,_d in sb:
  for pos1,sym in lits:
   g4.append(pos1);kA.append(sym)
 lit_n=len(kA);lit_freq=Counter(kA);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lt(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,64 if rx is
   None else rx)
  for pos1,sym in zip(g4,kA):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kn=list(kA);fse_ok=True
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
   x=kA[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[g4[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kn=[]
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
   kn.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kn==kA and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sb})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sb);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sb if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sb if ell);ring=[]
 ring_hits=[0]*pt;explicit=0;repeat_n=0;nn=[]
 for _s,_lits,ell,d in sb:
  if not ell:
   nn.append(None)
   continue
  if pt and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nn.append(sym)
  if pt:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pt]
 ne={s for s in nn if s}
 of_alphabet=([("R",k+1)for k in range(pt)if("R",k+1)in ne
  ]+sorted((s for s in ne if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nn if s)
 limit=64 if rx is None else rx
 ll_lengths=cB(ll_freq,ll_alphabet,limit)
 ml_lengths=cB(ml_freq,ml_alphabet,limit)
 of_lengths=cB(of_freq,of_alphabet,limit)
 rl=lq(ll_lengths,ll_alphabet)
 rA=lq(ml_lengths,ml_alphabet)
 rJ=lq(of_lengths,of_alphabet)
 dA=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+j8*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dA)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 r8=0;l4=0;lL=[];ke=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sb,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nn[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+ke
  if ell:
   lZ=start+ll
   for j in range(ell):
    allocated[lZ-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lZ-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;l4+=charge
  r8+=ll_len+ml_len+of_len;lL.append(rl[ll])
  if ell:
   lL.append(rA[ell]);lL.append(rJ[of_sym])
  lX=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lX,lit_nb,ll_len,ml_len,
   of_len,charge,l4))
  it=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;it+=seq[cs-1:cs-1+ell]
  for x in set(it):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];r8+=eob_len;lL.append(rl[("eob",)])
 bits="".join(lL);payload=lit_bits+r8
 rev_ll={c:x for x,c in rl.items()};rev_ml={c:x for x,c in rA.items()}
 rev_of={c:x for x,c in rJ.items()}
 def rW(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oQ=list(kn);pos=0;ok=fse_ok;qO=[]
 while ok:
  sym,pos2=rW(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oQ):
   ok=False
   break
  decoded.extend(oQ[:ll]);oQ=oQ[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rW(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rW(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qO):
    ok=False
    break
   d=qO[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pt:
   qO=[d]+[x for x in qO if x!=d];qO=qO[:pt]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oQ and pos==r8==len(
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
def ro(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,k2=False,iW=16,iM="fixed",nu=
 8,header_mode="primary",iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sb=[];tC=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tC.append((start,arg))
  else:
   pC=tC[0][0]if tC else start
   sb.append((pC,list(tC),ell,arg));tC=[]
 if tC:
  sb.append((tC[0][0],list(tC),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sb for _p,sym in lits)
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ou(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l4=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sb,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*ou(ll);ml_ext=8*ou(ell-4)if ell else 0
  rK=iW if ell else 0
  charge=(nu+ll_ext+ml_ext+rK+lit_bits);l4+=charge
  split["token"]+=nu;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rK;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lZ=start+ll;per=(nu+ll_ext+ml_ext+rK)/ell
   for j in range(ell):
    allocated[lZ-1+j]+=per;covered_counts[seq[lZ-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nu,lit_bits,ll_ext,ml_ext,
   rK,charge,l4))
  it=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;it+=seq[cs-1:cs-1+ell]
  for x in set(it):
   covering_counts[x]+=1
 payload=l4;decoded=[]
 oQ=[sym for _s,lits,_e,_d in sb for _p,sym in lits];ok=True
 for _start,lits,ell,d in sb:
  ll=len(lits)
  if ll>len(oQ):
   ok=False
   break
  decoded.extend(oQ[:ll]);oQ=oQ[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oQ)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def k0(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,k2=False,n8="cheapest",iM="fixed",
 ha="primary",si="primary",iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 om=[];tC=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tC.append((start,arg))
  else:
   if tC:
    om.append((tC[0][0],list(tC),0,0));tC=[]
   om.append((start,[],ell,arg))
 if tC:
  om.append((tC[0][0],list(tC),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in om for _p,sym in lits)
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pF(ll):
  if si=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def j3(ell,d):
  if n8=="copy2":
   return 24,"copy_2"
  if n8=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if ha!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l4=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(om,1):
  if lits:
   ll=len(lits);tag=8*pF(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;l4+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    l4))
   it=[sym for _p,sym in lits]
  else:
   charge,label=j3(ell,d);l4+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,l4))
   it=seq[start-1:start-1+ell]
  for x in set(it):
   covering_counts[x]+=1
 payload=l4;decoded=[]
 oQ=[sym for _s,lits,_e,_d in om for _p,sym in lits];ok=True
 for _start,lits,ell,d in om:
  ll=len(lits)
  if ll>len(oQ):
   ok=False
   break
  decoded.extend(oQ[:ll]);oQ=oQ[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oQ)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ru(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,k2=False,n8="cheapest",iM="fixed",
 header_mode="primary",si="primary",iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 om=[];tC=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tC.append((start,arg))
  else:
   if tC:
    om.append((tC[0][0],list(tC),0,0));tC=[]
   om.append((start,[],ell,arg))
 if tC:
  om.append((tC[0][0],list(tC),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in om for _p,sym in lits)
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pF(ll):
  if si=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def j3(ell,d):
  if n8=="medium":
   return 24,"medium_copy"
  if n8=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mB=0
 if header_mode!="excluded":
  mB=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l4=0
 split={"header":mB//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mB//2}
 for idx,(start,lits,ell,d)in enumerate(om,1):
  if lits:
   ll=len(lits);tag=8*pF(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;l4+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    l4))
   it=[sym for _p,sym in lits]
  else:
   charge,label=j3(ell,d);l4+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,l4))
   it=seq[start-1:start-1+ell]
  for x in set(it):
   covering_counts[x]+=1
 payload=l4;decoded=[]
 oQ=[sym for _s,lits,_e,_d in om for _p,sym in lits];ok=True
 for _start,lits,ell,d in om:
  ll=len(lits)
  if ll>len(oQ):
   ok=False
   break
  decoded.extend(oQ[:ll]);oQ=oQ[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mB+payload;ok=bool(ok and decoded==seq and not oQ)
 return{"total":total,"header":mB,"preamble":mB,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oX(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,k2=False,rX=4,iM="fixed",header_mode=
 "primary",iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mA=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l4=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pr= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;it=[arg]
  else:
   d=arg;rg=n1(ell)
   if rX>0 and d in ring:
    pr=ring.index(d);charge=4+rg;split["rep_match"]+=charge
   else:
    pr= -1;charge=20+rg;split["explicit_match"]+=charge
   if rX>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rX:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   it=seq[start-1:start-1+ell]
  l4+=charge
  elements.append((idx,kind,start,ell,d,pr,charge,l4))
  for x in set(it):
   covering_counts[x]+=1
 payload=l4;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mA+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mA,"preamble":mA,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rr(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,k2=False,tQ=32,iM="fixed",header_mode=
 "primary",pI=8,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tQ):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l4=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;i1=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+i1;split["control"]+=8;split["literal_payload"]+=i1
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   it=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,l4+charge))
  else:
   _k,start,d,ell=item
   if ell<=pI:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   it=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,l4+charge))
  l4+=charge
  for x in set(it):
   covering_counts[x]+=1
 payload=l4;decoded=[];ok=True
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
def oW(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,k2=False,block=8,iM="fixed",header_mode=
 "primary",match_charge=16,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;te=len(raw)
 blocks=(te+block-1)//block if te else 0;full_blocks=te//block
 partial_items=te%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();l4=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jW=block if idx<=full_blocks*block else partial_items
  m4=8.0/jW if jW else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+m4
   allocated[start]+=charge;it=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m4;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   it=seq[start:start+ell]
  l4+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),l4 if l4!=int(l4)else int(
   l4)))
  for x in set(it):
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
def oZ(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,k2=False,block=8,iM="fixed",header_mode=
 "primary",match_charge=16,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iN:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lA(seq,i,window,max_len,overlap,k2)
  iz=ell<min_match
  if lazy and not iz and i+1<n:
   qU,_dn=lA(seq,i+1,window,max_len,overlap,k2)
   if qU>=ell+1:
    iz=True
  if iz:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;te=len(raw)
 blocks=(te+block-1)//block if te else 0;full_blocks=te//block
 partial_items=te%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();l4=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jW=block if idx<=full_blocks*block else partial_items
  m4=8.0/jW if jW else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+m4
   allocated[start]+=charge;it=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m4;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   it=seq[start:start+ell]
  l4+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),l4 if l4!=int(l4)else int(
   l4)))
  for x in set(it):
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
def hI(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mT(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,k2=False,block=8,iM="fixed",header_mode=
 "primary",match_charge=16,iN=False,dB=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 width_v=max(1,n1(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iN:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dB if dB else hI(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lA(chunk,i,eff_w,cap,overlap,k2);iz=ell<min_match
   if lazy and not iz and i+1<len(chunk):
    lb2=dB if dB else hI(i+1)
    qU,_dn=lA(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,k2)
    if qU>=ell+1:
     iz=True
   if iz:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iM=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fg=[0]*len(chunks)
 for item in raw:
  fg[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fg)
 full_blocks=sum(c//block for c in fg)
 partial_blocks=sum(1 for c in fg if c%block)
 partial_items=fg[-1]%block if fg else 0;qH=Counter()
 jX=[];mI=[]
 for item in raw:
  ci=item[0];i2=qH[ci];qH[ci]+=1;bi=i2//block
  mI.append((ci,bi))
 jV=Counter(mI);block_starts=[];kR=set()
 for item,key in zip(raw,mI):
  if key not in kR:
   kR.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l4=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gb=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  m4=8.0/jV[mI[idx-1]]
  iG=(16.0/fg[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+m4+iG;allocated[start]+=charge
   it=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m4+iG
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   it=seq[start:start+ell]
  gb[ci]+=base;l4+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),l4 if l4!=int(l4)else
   int(l4)))
  for x in set(it):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sI=(fg[ci]+block-1)//block
  gb[ci]+=8*sI+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fg[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gb[ci])for ci in range(len(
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
def nO(of,ring,kN):
 if kN and of in ring:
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
 if kN:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rw(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,k2=False,kN=True,iM=
 "huffman",header_mode="primary",mh=0,iN=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 q8={x:i for i,x in enumerate(distinct)}
 width_v=max(1,n1(v))if v>1 else 1
 lN=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lN):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iN:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q8[block[i]],None
     ))
    i+=1
    continue
   ell,d=lA(block,i,window,max_len,overlap,k2)
   iz=ell<min_match
   if lazy and not iz and i+1<len(block):
    qU,_dn=lA(block,i+1,window,max_len,overlap,k2)
    if qU>=ell+1:
     iz=True
   if iz:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q8[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nO(d,ring,kN);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 ff=[0]*len(lN)
 for item in raw:
  ff[item[0]]+=1
 iR=[];f7=[];block_headers=[]
 for bi in range(len(lN)):
  items=[r for r in raw if r[0]==bi];o3=Counter(r[9]for r in items)
  rh=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iH(o3);ll,_,_=iH(rh)
  iR.append(ml);f7.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   o3)+4*len(rh))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l4=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 ga=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iM=="fixed":
   o2=width_v
  else:
   o2=iR[bi][sym]
  ky=f7[bi][ls]if ls is not None else 0
  mg=extra+(mh if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=o2;split["length_tree"]+=ky
  split["extra_offset"]+=mg;jR=o2+ky+mg
  element_bases.append(jR)
  iG=(block_headers[bi]/ff[bi]if ff[
   bi]else 0.0)
  charge=jR+iG
  if kind=="literal":
   allocated[start]+=charge;it=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   it=seq[start:start+ell]
  ga[bi]+=jR;l4+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),l4 if l4!=int(
   l4)else int(l4)))
  for x in set(it):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lN):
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
     if kN:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kN:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),ff[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),ga[bi])for bi in range(len(
  lN)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lN),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iR),"length_distinct":sum(
  len(x)for x in f7),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cS(tR):
 bits=bin(tR+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lO(seq,block_size=4096,t4=True,t5=True,t6=True
 ,gd=False,group_size=50,header_mode="primary",kh=
 False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq))
 lN=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tt=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iF=0;l4=0.0;decoded=[];ok=True
 for bi,block in enumerate(lN):
  base=bi*block_size;fY=hP(set(block));sent=kU(block)
  if gd:
   alphabet=[sent]+fY
  else:
   alphabet=fY+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if t4:
   ext=block+[sent];order=c6([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   j4=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   j4=[base+j for j in range(len(block))]
  if t5:
   mtf=m8(last,alphabet)
  else:
   mtf=[]
  tt.extend(mtf)
  e0=([ln for val,ln in tS(mtf)if val==0]if t5
   else[])
  zero_runs.extend(e0);coded=[]
  if t5:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and t6:
     tR=1
     while j+tR<len(mtf)and mtf[j+tR]==0:
      tR+=1
     cover=tuple(range(j,j+tR))
     for sym in cS(tR):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tR
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;j1=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;j1=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kh:
   width=max(1,n1(j1))if j1>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    j1)}
   ns=0
  else:
   lengths=cB(freq,list(range(j1)),20);ns=5
   rS=lengths[0]
   for sym in range(j1):
    ns+=1+2*abs(lengths[sym]-rS);rS=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(j1))
  groups= -(-len(coded)//group_size);iF+=groups;hg=3+15+groups
  kq=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lY=sum(lengths[sym]for sym,_k,_c in coded)
  rL=(kq+hg+ns);block_headers.append(kq)
  block_overheads.append(rL);split["block_header"]+=kq
  split["selector"]+=hg;split["table_header"]+=ns
  split["coded"]+=lY
  per_block.append((bi,len(block),a_size,primary_index,len(
   e0),len(coded),groups,rL+lY))
  spread=(rL+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rL/len(coded);l4+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),l4 if l4!=int(l4)else
    int(l4)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pv=set()
   for j in cover:
    pos=j4[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pv.add(seq[pos])
   for x in pv:
    covering_counts[x]+=1
  if t5:
   for j,v in enumerate(mtf):
    if v==0 and j4[j]is not None:
     covered_counts[seq[j4[j]]]+=1
  t0=[sym for sym,_k,_c in coded]
  if kh:
   bitstr="".join(format(sym,"b").zfill(width)for sym in t0)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lq(lengths,list(range(j1)))
   bitstr="".join(codes[sym]for sym in t0)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=t0 or consumed!=lY:
   ok=False
  if t5:
   tu=[];tC=[]
   for sym in got:
    if sym==eob:
     break
    if t6 and sym in(0,1):
     tC.append(sym)
     continue
    if tC:
     tR=sum((d+1)*(1<<k)for k,d in enumerate(tC))
     tu.extend([0]*tR);tC=[]
    tu.append(0 if sym==0 else sym-1)
   if tC:
    tR=sum((d+1)*(1<<k)for k,d in enumerate(tC))
    tu.extend([0]*tR)
   lst=list(alphabet);rc=[]
   for idx in tu:
    x=lst[idx];rc.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rc=[alphabet[sym]for sym in got if sym!=eob]
  if t4:
   starts={}
   for pos,x in enumerate(sorted(rc,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rc:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   n7=[];idx=primary_index
   for _ in range(len(rc)):
    n7.append(rc[idx]);idx=lf[idx]
   tL=n7[::-1];nY=tL[:-1]
   if tL!=ext:
    ok=False
  else:
   nY=rc
  if nY!=block:
   ok=False
  decoded.extend(nY)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lN),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tt,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iF,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eY(value):
 return 8*(-(-max(1,value.bit_length())//7))
def ue(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,k2=False,rX=4,eg=
 False,dR=True,lT="choice",container_mode=
 "primary",g5=2):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 wlit=max(1,n1(v))if v else 0
 lV=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;l4=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lV):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lA(chunk,i,window,max_len,overlap,k2)
   iz=ell<min_match
   if lazy and not iz and i+1<m:
    qU,_dn=lA(chunk,i+1,window,max_len,overlap,k2)
    if qU>=ell+1:
     iz=True
   if iz:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nu=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=g5+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rg=n1(ell)
    if rX>0 and arg in ring:
     slot=ring.index(arg);charge=4+rg;tkind="rep_match"
    else:
     slot= -1;charge=20+rg;tkind="explicit_match"
    if rX>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rX:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nu+=charge
  props=8 if(dR or ci==0)else 0;kC=40+props
  iQ=nu+32;hp=24;gk=m*wlit
  if lT=="uncompressed":
   choice="uncompressed"
  elif lT=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kC+iQ<=hp+
    gk else"uncompressed")
  if eg or ci==0:
   reset="dict+state+props"
  elif dR:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kq=kC;i1=iQ
  else:
   kq=hp;i1=gk;reset="uncompressed"
  chunk_headers+=kq;chunk_payloads+=i1
  tU=(hp+gk-kq-i1)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kq,i1,tU))
  counts[choice+"_chunk"]+=1;spread=kq/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   l9=32/m
   for t in range(m):
    allocated[base+t]+=l9
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;l4+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,l4))
    element_bases.append(charge);it=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(it):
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
   l4+=i1
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    i1,l4))
   element_bases.append(i1)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lR=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lR)//8
  )
 varints=(eY(1),eY(unpadded),eY(n)
  )
 oI=8+sum(varints);mG=oI+(-oI)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lR,"index":mG,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lV),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fr=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eA=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
ez=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dU=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def d4(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fr)-1):
  if fr[idx]<=ml<fr[idx+1]:
   return(257+idx,fr[idx],eA[idx])
 return 285,258,0
def dh(of):
 of=min(max(of,1),32768)
 for idx in range(len(ez)-1):
  if ez[idx]<=of<ez[idx+1]:
   return(idx,ez[idx],dU[idx])
 return(29,ez[29],dU[29])
def nM(lengths):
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
def oB(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k2=False,lM="dynamic",container_mode="primary",
 kE=None,dC=0):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 wlit=max(1,n1(v))if v else 0
 if kE:
  chunks=[seq[i:i+kE]for i in range(0,n,kE)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 l4=0;decoded=[];ok=True;qZ=tuple(0 for _ in range(286))
 mo=tuple(0 for _ in range(30));qY=tuple(0 for _ in range(19))
 ow=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kE if kE else 0);m=len(chunk)
  f0=hP(set(chunk))
  sym_of={x:i for i,x in enumerate(f0)};raw=[]
  if lM=="stored":
   raw=[]
  elif lM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lA(chunk,i,window,max_len,overlap,k2);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qU,_dn=lA(chunk,i+1,window,max_len,overlap,k2
      )
     if qU>=ell+1:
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
    ll_freq[d4(ell)[0]]+=1;dist_freq[dh(arg)[0]]+=1
  if lM!="stored":
   ll_freq[256]+=1
  if lM in("dynamic","static"):
   iO=cB(ll_freq,list(range(286)),15)
   f2=cB(dist_freq,list(range(30)),15)
  elif lM=="fixed":
   iO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f2={x:5 for x in range(30)}
  else:
   iO={x:0 for x in range(286)};f2={x:0 for x in range(30)}
  tj=[iO[x]for x in range(286)]
  oe=[f2[x]for x in range(30)]
  if lM in("dynamic","static"):
   rle=nM(tj+oe);sM=Counter(sym for sym,_t,_e in rle)
   il=cB(sM,list(range(19)),7)
   table=sum(il[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lM=="fixed":
   rle=[];il={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];il={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qZ=tuple(tj);mo=tuple(oe)
   qY=tuple(il[x]for x in range(19));ow=list(rle)
  nu=0;m7=0;iS=0
  if lM=="stored":
   nu=m*wlit;l4+=nu
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nu,
    l4))
   element_bases.append(nu)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iO[sym_of[arg]];m7+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d4(ell);dsym,_db,dextra=dh(arg)
     charge=(iO[lsym]+lextra+f2[dsym]+dextra);iS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     it=chunk[start:start+ell]
     for x in set(it):
      covering_counts[x]+=1
     for x in it:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nu+=charge;l4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qW=(0 if lM=="stored"else iO[256])
  if lM!="stored":
   l4+=qW
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qW,
    l4))
   element_bases.append(qW);counts["eob"]+=1
  if lM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nu+qW))%8
  gzip_header=80+dC;trailer=64;hl=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hl=0
  iT=(gzip_header+block_header+hl+nu+
   qW+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hl;split["tokens"]+=nu;split["eob"]+=qW
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,m7+iS,m7,iS
   ,gzip_header,block_header,hl,nu,qW,padding,
   trailer,iT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qZ
  ,"dist_lengths":mo,"cl_lengths":qY,"rle":ow,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pX(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k2=False,lM="dynamic",container_mode="primary",
 kE=None,dC=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 wlit=max(1,n1(v))if v else 0
 if kE:
  chunks=[seq[i:i+kE]for i in range(0,n,kE)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 l4=0;decoded=[];ok=True;qZ=tuple(0 for _ in range(286))
 mo=tuple(0 for _ in range(30));qY=tuple(0 for _ in range(19))
 ow=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kE if kE else 0);m=len(chunk)
  f0=hP(set(chunk))
  sym_of={x:i for i,x in enumerate(f0)};raw=[]
  if lM=="stored":
   raw=[]
  elif lM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lA(chunk,i,window,max_len,overlap,k2);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qU,_dn=lA(chunk,i+1,window,max_len,overlap,k2
      )
     if qU>=ell+1:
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
    ll_freq[d4(ell)[0]]+=1;dist_freq[dh(arg)[0]]+=1
  if lM!="stored":
   ll_freq[256]+=1
  if lM in("dynamic","static"):
   iO=cB(ll_freq,list(range(286)),15)
   f2=cB(dist_freq,list(range(30)),15)
  elif lM=="fixed":
   iO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f2={x:5 for x in range(30)}
  else:
   iO={x:0 for x in range(286)};f2={x:0 for x in range(30)}
  tj=[iO[x]for x in range(286)]
  oe=[f2[x]for x in range(30)]
  if lM in("dynamic","static"):
   rle=nM(tj+oe);sM=Counter(sym for sym,_t,_e in rle)
   il=cB(sM,list(range(19)),7)
   table=sum(il[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lM=="fixed":
   rle=[];il={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];il={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qZ=tuple(tj);mo=tuple(oe)
   qY=tuple(il[x]for x in range(19));ow=list(rle)
  nu=0;m7=0;iS=0
  if lM=="stored":
   nu=m*wlit;l4+=nu
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nu,
    l4))
   element_bases.append(nu)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iO[sym_of[arg]];m7+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d4(ell);dsym,_db,dextra=dh(arg)
     charge=(iO[lsym]+lextra+f2[dsym]+dextra);iS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     it=chunk[start:start+ell]
     for x in set(it):
      covering_counts[x]+=1
     for x in it:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nu+=charge;l4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qW=(0 if lM=="stored"else iO[256])
  if lM!="stored":
   l4+=qW
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qW,
    l4))
   element_bases.append(qW);counts["eob"]+=1
  if lM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nu+qW))%8
  zlib_header=16+dC;trailer=32;hl=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hl=0
  iT=(zlib_header+block_header+hl+nu+
   qW+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hl;split["tokens"]+=nu;split["eob"]+=qW
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,m7+iS,m7,iS
   ,zlib_header,block_header,hl,nu,qW,padding,
   trailer,iT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qZ
  ,"dist_lengths":mo,"cl_lengths":qY,"rle":ow,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sx(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k2=False,lM="dynamic",container_mode="primary",
 kE=None,dC=0):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 wlit=max(1,n1(v))if v else 0
 if kE:
  chunks=[seq[i:i+kE]for i in range(0,n,kE)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 l4=0;decoded=[];ok=True;qZ=tuple(0 for _ in range(286))
 mo=tuple(0 for _ in range(30));qY=tuple(0 for _ in range(19))
 ow=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kE if kE else 0);m=len(chunk)
  f0=hP(set(chunk))
  sym_of={x:i for i,x in enumerate(f0)};raw=[]
  if lM=="stored":
   raw=[]
  elif lM=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lA(chunk,i,window,max_len,overlap,k2);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qU,_dn=lA(chunk,i+1,window,max_len,overlap,k2
      )
     if qU>=ell+1:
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
    ll_freq[d4(ell)[0]]+=1;dist_freq[dh(arg)[0]]+=1
  if lM!="stored":
   ll_freq[256]+=1
  if lM in("dynamic","static"):
   iO=cB(ll_freq,list(range(286)),15)
   f2=cB(dist_freq,list(range(30)),15)
  elif lM=="fixed":
   iO={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f2={x:5 for x in range(30)}
  else:
   iO={x:0 for x in range(286)};f2={x:0 for x in range(30)}
  tj=[iO[x]for x in range(286)]
  oe=[f2[x]for x in range(30)]
  if lM in("dynamic","static"):
   rle=nM(tj+oe);sM=Counter(sym for sym,_t,_e in rle)
   il=cB(sM,list(range(19)),7)
   table=sum(il[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lM=="fixed":
   rle=[];il={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];il={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qZ=tuple(tj);mo=tuple(oe)
   qY=tuple(il[x]for x in range(19));ow=list(rle)
  nu=0;m7=0;iS=0
  if lM=="stored":
   nu=m*wlit;l4+=nu
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nu,
    l4))
   element_bases.append(nu)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iO[sym_of[arg]];m7+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d4(ell);dsym,_db,dextra=dh(arg)
     charge=(iO[lsym]+lextra+f2[dsym]+dextra);iS+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     it=chunk[start:start+ell]
     for x in set(it):
      covering_counts[x]+=1
     for x in it:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nu+=charge;l4+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l4))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qW=(0 if lM=="stored"else iO[256])
  if lM!="stored":
   l4+=qW
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qW,
    l4))
   element_bases.append(qW);counts["eob"]+=1
  if lM=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nu+qW))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dC if mi==0 else 0;hl=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hl=0
  iT=(local_header+central_directory+eocd+extra+block_header+
   hl+nu+qW+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hl;split["tokens"]+=nu;split["eob"]+=qW
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,m7+iS,m7,iS
   ,local_header,block_header,hl,nu,qW,padding,
   central_directory,eocd,extra,iT))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qZ
  ,"dist_lengths":mo,"cl_lengths":qY,"rle":ow,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lM=="stored"else 8)}
jp=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jC(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jp,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gG(header):
 return sum(header)
def sj(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",md=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if md:
  chunks=[seq[i:i+md]for i in range(0,n,md)]or[[]]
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
 gS=0;kb=0
 if fmt in("pax","longname"):
  gS=1;kb=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 e3=0;gL=0;fZ=0;kq=0;e4=0
 l4=0;decoded=[];ok=True;iC=None;mp=0;rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sg=m*wlit;data_bytes=dict_bytes+(sg+7)//8;data_bits=sg
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  ii=((data_bytes+511)//512)*512 if data_bytes else 0
  nZ=ii-data_bytes
  hdr=jC(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iC=hdr;mp=data_bytes
  kq+=4096;e4+=8*ii;e3+=data_bits
  gL+=byte_pad;fZ+=nZ;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=ii//512
  pg.append((ei,m,fmt,data_mode,m,4096,8*ii,8*nZ+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   l4+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 qV=8*512*end_blocks
 subtotal_bytes=512*gS+(512 if gS else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pg)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kK=8*record_bytes;mg=8*kb;os=len(chunks)
 split={"header_name":800*os,"header_rest":3296*os,
  "extra_entry":mg,"data_bits":e3,"dictionary":8*
  dict_bytes*os if data_mode=="dictionary"else 0,"byte_padding":
  gL,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pg)),"end_blocks":qV,"record_padding":
  kK}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=e3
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
 checksum=gG(iC)if iC else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":os,
  "chunk_size":md or 0,"window":blocking,"per_chunk":tuple(
  pg),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":e4,"packed_bytes":
  e4//8,"metadata":{"bytes":total_bytes,"pack":os,
  "unpack":end_blocks,"files":os+gS,"name_bytes":len(
  name)},"lit_bits":e3,"rep_bits":gL,"exp_bits":
  split["block_padding"],"uncomp_bits":kK,"files":os+
  gS,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mp,
  "data_blocks_bytes":((mp+511)//512)*512 if mp else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hx=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hB(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nK(fmt,mC,rC):
 total=mC+rC+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fK(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oa(seq,fmt="newc",trailer=True,archive_block=512,o8=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 md=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if md:
  chunks=[seq[i:i+md]for i in range(0,n,md)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  name=b"x"
 elif o8=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 e3=0;gL=0;l4=0;decoded=[];ok=True;rQ=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mq=();mp=0;kf=0;f4=0;subtotal_bytes=0
 def kb(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nR(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kb(kind)
  hdr,_vals=hB(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nK(fmt,len(hdr),len(ename));dpad=fK(fmt,len(edata))
  t2=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*t2
  subtotal_bytes+=t2;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nR(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  hdr,vals=hB(name,data_bytes,fmt=fmt,check=check)
  npad=nK(fmt,len(hdr),len(name));dpad=fK(fmt,data_bytes)
  if ei==0:
   mq=vals;mp=data_bytes;kf=check;f4=dpad
  tn=6 if fmt!="binary"else 2;split["header_magic"]+=8*tn
  split["header_fields"]+=8*(len(hdr)-tn);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  j7=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=j7
  e3+=data_bits;gL+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pg.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 if extra_entry=="hardlink":
  nR("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hB(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nK(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jF=(-subtotal_bytes)%archive_block
 else:
  jF=0
 split["archive_padding"]=8*jF;total=sum(split.values())
 i1=e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);os=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  os,"chunk_size":md or 0,"window":archive_block,
  "per_chunk":tuple(pg),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mp+f4),
  "packed_bytes":mp+f4,"metadata":{"bytes":
  total_bytes,"pack":os,"unpack":1 if trailer else 0,"files":
  os+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":e3,"rep_bits":gL,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  os+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kf,"check_hex":"%08x"%kf,
  "data_bytes":mp,"data_padded_bytes":mp+f4,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jF,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mq,
  "header_hex":tuple("%08x"%x for x in mq),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pg[0][5]//8 if pg else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
k7=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nI=b"!<arch>\n"
fn=b"!<thin>\n"
def lk(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hz(data_bytes):
 return data_bytes%2
def sG(seq,fmt="primary",o8="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",md=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if md:
  chunks=[seq[i:i+md]for i in range(0,n,md)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x/"
 elif o8=="no_slash":
  member_name="identifiers"
 elif o8=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 e3=0;gL=0;l4=0;decoded=[];ok=True;rQ=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mq=();gW=();mp=0;f4=0;mj=()
 gT=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nS(k1):
  nonlocal mj,gT
  hdr,vals,renders=lk("//",len(k1),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hz(len(k1));t2=60+len(k1)+dpad
  split["extra_member"]+=8*t2;counts["extra_member"]+=1;mj=vals
  gT=renders
 if fmt=="gnu"or o8=="long":
  nS((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lk("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mj=vals
  gT=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
   name_field="#1/11";np=data_bytes+11;split["extra_member"]+=88
   dpad=hz(np)
  elif fmt=="gnu"or o8=="long":
   name_field="/0";np=data_bytes;dpad=hz(data_bytes)
  else:
   name_field=member_name;np=data_bytes;dpad=hz(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lk(name_field,np,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mq=vals;gW=renders;mp=data_bytes;f4=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;e3+=data_bits
  gL+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pg.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 total=sum(split.values());i1=0 if fmt=="thin"else e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);os=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  os,"chunk_size":md or 0,"window":68,"per_chunk":tuple(
  pg),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mp)+
  f4),"packed_bytes":(0 if fmt=="thin"else mp)+
  f4,"metadata":{"bytes":total_bytes,"pack":os,
  "unpack":extra_n,"files":os+extra_n,"name_bytes":len(member_name
  )},"lit_bits":e3,"rep_bits":gL,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":os+
  extra_n,"extra_n":extra_n,"archive_blocks":os+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mp,"check_hex":str(
  mp).ljust(10),"data_bytes":mp,"data_padded_bytes":
  mp+f4,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":f4,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mq,
  "header_hex":gW,"trailer_vals":mj,"trailer_hex":
  gT,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fw=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eB=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nQ(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hO(value):
 return len(nQ(value))
def lE(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lD(fields):
 size=len(fields);body=nQ(size)+fields;crc=lE(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eS(solid=False):
 fields=(nQ(1)+nQ(0)+nQ(1 if solid else 0))
 return lD(fields)
def fQ():
 fields=(nQ(5)+nQ(0)+nQ(0))
 return lD(fields)
def eR(name,data_bytes,so=None):
 if so is None:
  so=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,so,32,0,2,len(name_b))
 fields=b"".join(nQ(x)for x in vals)+name_b;block,crc,size=lD(fields)
 renders=tuple(tuple(nQ(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hO(size)),("type",1),(
  "header_flags",1),("data_size",hO(data_bytes)),("file_flags",
  1),("unpacked_size",hO(so)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hO(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rU(seq,rar4=False,solid=False,extra_block=None,o8=
 "primary",container_mode="primary",data_mode="wlit",md=None,
 hk=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if md or hk:
  size=md or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long":
  member_name="a"*101
 elif o8=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 e3=0;gL=0;l4=0;decoded=[];ok=True;rQ=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kd={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kd[extra_block];counts["extra_member"]+=1
 first={};ub=len(chunks)if hk else 1;pz=7 if rar4 else 8
 mZ=13 if rar4 else 8;split["signature"]+=8*pz*ub
 split["main_header"]+=8*mZ*ub;split["end_header"]+=64*ub
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  directory=o8=="directory";stored=0 if directory else data_bytes
  so=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eR(member_name,stored,
   so)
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
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 total=sum(split.values())
 i1=0 if o8=="directory"else e3
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  oi=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in oi)
  for k in oi:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);os=len(chunks);total_bytes=total//8
 main_block,main_crc,m3=eS(solid)
 op,s1,oq=fQ()
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  os,"chunk_size":(md or 4096)if(md or
  hk)else 0,"window":51,"per_chunk":tuple(pg),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":os,"unpack":extra_n,
  "files":os+extra_n,"name_bytes":len(member_name)},"lit_bits":
  e3,"rep_bits":gL,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":os+extra_n,"extra_n"
  :extra_n,"archive_blocks":os+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nQ(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+os+extra_n+(2*(ub-1)if hk else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,m3,s1,oq),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oq,s1),
  "trailer_hex":tuple(tuple(nQ(x))for x in(5,0,0)),"magic":
  eB if rar4 else fw,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fo=tuple(b"MSCF")
def qh(value):
 return int(value).to_bytes(2,"little")
def qi(value):
 return int(value).to_bytes(4,"little")
def qC(seq,ho=0,reserved_area=False,pk=False,
 set_id=0,oH=0,o8="primary",container_mode="primary",
 data_mode="wlit",md=None,ki=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md or ki
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long":
  member_name="a"*101
 elif o8=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=o8=="directory";files=len(chunks)
 folders=files if ki else 1
 kb=12 if reserved_area else 24 if pk else 0
 extra_n=1 if reserved_area else 2 if pk else 0
 flags=0x0004 if reserved_area else 0x0003 if pk else 0
 coff_files=36+kb+8*folders;ik=16+len(member_name)+1
 data_start=coff_files+ik*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pg=[];lU=[];e3=0
 gL=0;l4=0;decoded=[];ok=True;rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"cab",data_mode,m,8*ik,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 total_blocks=sum(r["blocks"]for r in lU)
 jc=sum(r["stored"]for r in lU)
 total_bytes=data_start+jc+8*total_blocks;folder_starts=[]
 cursor=data_start
 if ki:
  for row in lU:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cL=[r["blocks"]for r in lU]if ki else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pk else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else e3,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gL}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i1=0 if directory else e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0]
 kg=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oH,folder_starts[0],total_blocks,ho,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qi(total_bytes)),tuple(qi(
  coff_files)),tuple(qi(folder_starts[0])),tuple(qh(
  total_blocks)),tuple(qh(ho)),tuple(qi(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pg)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qi(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jc,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kg,kg,first["blocks"]),
  "trailer_hex":(tuple(qi(0)),tuple(qh(kg)),tuple(
  qh(kg))),"magic":fo,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":ik,
  "trailer_padded":8,"member_name":member_name,"end_magic":(ho
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cL),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sA=(0x60,0xEA)
def qf(value):
 return int(value).to_bytes(2,"little")
def qg(value):
 return int(value).to_bytes(4,"little")
def qe(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qw(seq,method=0,ox=None,extended=False,eZ=0
 ,file_comment=0,o8="primary",container_mode="primary",data_mode=
 "wlit",md=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long":
  member_name="a"*101
 elif o8=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 h3="identifiers.arj";directory=o8=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);m0={"volume":0x04,"chapter":0x08}.get(ox,0)
 file_flags=0x01 if ox=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eZ else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(h3)+1+eZ+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pg=[];lU=[];e3=0
 gL=0;l4=0;decoded=[];ok=True;rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU)
 total_bytes=main_block+files*file_block+jc+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(h3),"main_name_nul":8
  ,"main_comment":8*eZ,"main_comment_nul":8,"main_crc":32,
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
  directory else e3,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gL,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i1=0 if directory else e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+2
 mY=(qf(0xEA60)+qf(30)+bytes([30,11,1,2,m0,0,
  2,0])+qg(0)+qg(0)+qg(total_bytes)+qg(0)+
  qf(0)+qf(0)+bytes([0,0]))
 assert len(mY)==34
 main_crc=qe(mY+h3.encode()+b"\x00"+b"c"*
  eZ+b"\x00")
 mm=(qf(0xEA60)+qf(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qg(0)+qg(first["stored"])+
  qg(first["stored"])+qg(qe(first["payload"]))+qf
  (0)+qf(0x20)+qf(0))
 assert len(mm)==34
 file_crc=qe(mm+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,m0,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qe(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mY),tuple(h3.encode()),(0,),tuple(
  qg(main_crc)),tuple(mm),tuple(member_name.encode()),(0,),
  tuple(qg(file_crc)),tuple(qf(0xEA60)+qf(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qg(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jc,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,m0,file_flags),"trailer_hex":(
  tuple(qf(0xEA60)),tuple(qf(0)),tuple(qg(main_crc))),
  "magic":sA,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,m0,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jo="-lh0-"
def qm(value):
 return int(value).to_bytes(2,"little")
def qn(value):
 return int(value).to_bytes(4,"little")
def lz(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def gy(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def ri(seq,method="-lh0-",level=1,gR=None,o8=
 "primary",container_mode="primary",data_mode="wlit",md=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long":
  member_name="a"*101
 elif o8=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=o8=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gy(gR)
 extra_n=1 if gR else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dE=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 lU=[];e3=0;gL=0;l4=0;decoded=[];ok=True
 rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU)
 total_bytes=files*header_block+jc+1;ta=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*ta*files,"os_id":8*ta*files,"extended_size":16*ta*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else e3,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gL,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i1=0 if directory else e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 crc16=lz(first["payload"])
 body=(method.encode()+qn(first["stored"])+qn(first["stored"]
  )+qn(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qm(crc16)+b"U"+qm(len(extended_data)))
 assert len(body)==dE;checksum=sum(body)%256
 np=(qm(dE)if level==2 else bytes([
  dE]))
 header_bytes=(np+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dE,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(np),(checksum,),tuple(method.encode()),tuple(
  qn(first["stored"])),tuple(member_name.encode()),tuple(qm(
  crc16)),(0x55,)if level else(),tuple(qm(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qm(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jk=2
jj=0x1A
def qc(value):
 return int(value).to_bytes(2,"little")
def qd(value):
 return int(value).to_bytes(4,"little")
def lm(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qv(seq,method=2,o8="primary",container_mode="primary",
 data_mode="wlit",md=None):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long13":
  member_name="a"*13
 elif o8=="truncated":
  member_name=("a"*101)[:13]
 elif o8=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mk=member_name[:13];ty=13-len(mk)
 directory=o8=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pg=[];lU=[];e3=0
 gL=0;l4=0;decoded=[];ok=True;rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU)
 total_bytes=files*header_block+jc+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mk)*
  files,"nul_padding":8*ty*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else e3,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gL,
  "end_marker":16}
 total=sum(split.values());i1=0 if directory else e3
 if container_mode=="data_only":
  total=i1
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 crc16=lm(first["payload"]);field=mk.encode()+bytes(ty)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qd(first["stored"])+
  qc(0x0021)+qc(0)+qc(crc16)+qd(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mk,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mk),ty,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qd(first["stored"
  ])),tuple(qc(0x0021)),tuple(qc(crc16)),tuple(qd(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,ty,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qc(crc16))),"magic":(
  0x1A,method),"namesize":len(mk),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mk),ty),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jq=0
p9=0xFDC4A7DC
def qr(value):
 return int(value).to_bytes(2,"little")
def qt(value):
 return int(value).to_bytes(4,"little")
def lH(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lI(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sy(seq,method=0,o8="primary",container_mode="primary",
 data_mode="wlit",md=None,eZ=0,gP=0,
 ua=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long13":
  member_name="a"*13
 elif o8=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mk=member_name[:13];ty=13-len(mk);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eZ else 0)+(1 if gP else 0)+(1 if
  ua else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pg=[];lU=[];e3=0
 gL=0;l4=0;decoded=[];ok=True;rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e3+=data_bits;gL+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pg.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU)
 kb=eZ+files*(gP+ua)
 total_bytes=archive_block_bytes+eZ+files*header_block+kb\
  -eZ+jc
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mk)*files,
  "nul_padding":8*ty*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kb,"data_bits":0 if directory else e3,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gL}
 total=sum(split.values());i1=0 if directory else e3
 h0=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mc=tuple(k for k in split if k not in h0 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in h0)
  for k in h0:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mc)
  for k in mc:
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 crc16=lH(first["payload"]);field=mk.encode()+bytes(ty)
 assert len(field)==13;first_offset=archive_block_bytes+eZ;offsets=[]
 pos=first_offset
 for r in lU:
  offsets.append(pos);pos+=header_block+ua+gP+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lH(first["payload"])
 crc32=lI(first["payload"])
 cH=archive_block_bytes if eZ else 0
 dz=(offsets[0]+header_block+ua if gP else
  0)
 next_offset=offsets[1]if files>1 else 0
 gK=(qt(p9)+qt(first_offset)+qt(0)+
  bytes([2,10])+qt(cH)+qr(eZ)+
  bytes(12)+bytes(2))
 assert len(gK)==34
 j7=(qt(p9)+qt(next_offset)+qt(offsets[0
  ])+qr(0x0021)+qr(0)+qr(crc16)+qt(first["stored"
  ])+qt(first["stored"])+bytes([2,10,deleted,0])+qt(
  dz)+qr(gP)+field+bytes([ua,0])+
  qt(crc32)+bytes(1))
 assert len(j7)==header_block;header_bytes=gK+j7
 checksum=crc16
 header_vals=(p9,first_offset,0,2,10,cH,
  eZ,12,p9,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dz,
  gP,mk,ua,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mk),ty,13,method)
 header_hex=(tuple(qt(p9)),tuple(qt(first_offset)),
  tuple(qt(0)),(2,),(10,),tuple(qt(cH)),
  tuple(qr(eZ)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qt(p9)),tuple(qt(next_offset)),tuple(qt(
  offsets[0])),tuple(qr(0x0021)),tuple(qr(0)),tuple(qr(
  crc16)),tuple(qt(first["stored"])),tuple(qt(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qt(dz)),tuple(
  qr(gP)),tuple(field),(ua,),(0,),tuple(qt(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,ty,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qr(crc16))),"magic":(
  p9,),"namesize":len(mk),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mk),ty),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
ld=b"PACK"
def qo(value):
 return int(value).to_bytes(4,"little")
def rO(seq,o8="primary",container_mode="primary",data_mode=
 "wlit",md=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="x"
 elif o8=="long56":
  member_name="a"*56
 elif o8=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mk=member_name[:56];ty=56-len(mk);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 lU=[];e3=0;gL=0;l4=0;decoded=[];ok=True
 rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e3+=data_bits;gL+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pg.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU);kb=0
 total_bytes=archive_block_bytes+jc+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mk)*files,"nul_padding":8*ty*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  e3,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gL}
 total=sum(split.values());i1=e3
 h0=("magic","directory_offset","directory_length")
 mc=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in h0)
  for k in h0:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mc)
  for k in mc:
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
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 field=mk.encode()+bytes(ty);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gK=(ld+qo(dir_offset)+qo(dir_length))
 assert len(gK)==12
 j7=(field+qo(offsets[0])+qo(first["stored"]))
 assert len(j7)==header_block;header_bytes=gK+j7
 header_vals=("PACK",dir_offset,dir_length,mk,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mk),ty,56,0,layout,data_mode)
 header_hex=(tuple(ld),tuple(qo(dir_offset)),tuple(qo
  (dir_length)),tuple(field),tuple(qo(offsets[0])),tuple(qo(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ty,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mk),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mk),ty),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lg=b"PWAD"
def qp(value):
 return int(value).to_bytes(4,"little")
def sq(seq,o8="primary",mX="primary",container_mode=
 "primary",data_mode="wlit",md=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="X"
 elif o8=="lower":
  member_name="identifi"
 elif o8=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mk=member_name[:8];ty=8-len(mk)
 magic=b"IWAD"if mX=="iwad"else lg;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 lU=[];e3=0;gL=0;l4=0;decoded=[];ok=True
 rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e3+=data_bits;gL+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pg.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU);kb=0
 total_bytes=archive_block_bytes+jc+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mk)*files,"nul_padding":8*
  ty*files,"extra_entry":0,"data_bits":e3,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gL}
 total=sum(split.values());i1=e3
 h0=("magic","numlumps","infotableofs")
 mc=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h0)
  for k in h0:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mc)
  for k in mc:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 field=mk.encode()+bytes(ty);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gK=(magic+qp(files)+qp(dir_offset))
 assert len(gK)==12
 j7=(qp(offsets[0])+qp(first["stored"])+field)
 assert len(j7)==header_block;header_bytes=gK+j7
 header_vals=(magic.decode(),files,dir_offset,mk,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mk),ty,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qp(files)),tuple(qp(
  dir_offset)),tuple(qp(offsets[0])),tuple(qp(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ty,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mk),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mk),ty),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fq=b"KenSilverman"
def qj(value):
 return int(value).to_bytes(4,"little")
def q3(seq,o8="primary",sd="primary",container_mode=
 "primary",data_mode="wlit",md=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
  member_name="identifi.dat"
 elif o8=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mk=member_name[:12];ty=12-len(mk)
 signature=b"kensilverman"if sd=="lower_sig"else fq;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 lU=[];e3=0;gL=0;l4=0;decoded=[];ok=True
 rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e3+=data_bits;gL+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pg.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU);kb=0
 total_bytes=archive_block_bytes+jc+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mk)*files
  ,"nul_padding":8*ty*files,"size":32*files,"extra_entry":0,
  "data_bits":e3,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gL}
 total=sum(split.values());i1=e3
 h0=("signature","numfiles");mc=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h0)
  for k in h0:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mc)
  for k in mc:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 field=mk.encode()+bytes(ty);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gK=(signature+qj(files));assert len(gK)==16
 j7=(field+qj(first["stored"]));assert len(j7)==header_block
 header_bytes=gK+j7
 header_vals=(signature.decode(),files,dir_offset,mk,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mk),ty,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qj(files)),tuple(qj(
  dir_offset)),tuple(field),tuple(qj(first["stored"])),tuple(
  qj(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ty,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mk),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mk),ty),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ft=b"DHF"
def qk(value):
 return int(value).to_bytes(4,"little")
def q6(seq,o8="primary",sd="primary",container_mode=
 "primary",data_mode="wlit",md=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 size=md
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
  member_name="identifiers.d"
 elif o8=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mk=member_name[:13];ty=13-len(mk)
 signature=b"dhf"if sd=="lower_sig"else ft;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pg=[]
 lU=[];e3=0;gL=0;l4=0;decoded=[];ok=True
 rQ=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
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
  lU.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e3+=data_bits;gL+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pg.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
   elements.append((len(elements)+1,ei,"literal",rQ+t+1,1,(x,index[
    x]),charge,l4))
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
  rQ+=m
 jc=sum(r["stored"]for r in lU);kb=0
 total_bytes=archive_block_bytes+jc+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mk)*files
  ,"nul_padding":8*ty*files,"size":32*files,"extra_entry":0,
  "data_bits":e3,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gL}
 total=sum(split.values());i1=e3
 h0=("signature","numfiles");mc=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i1
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h0)
  for k in h0:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mc)
  for k in mc:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i1
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lU[0];archive_blocks=files+1
 field=mk.encode()+bytes(ty);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lU:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gK=(signature+qk(files));assert len(gK)==7
 j7=(field+qk(first["stored"]));assert len(j7)==header_block
 header_bytes=gK+j7
 header_vals=(signature.decode(),files,dir_offset,mk,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mk),ty,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qk(files)),tuple(qk(
  dir_offset)),tuple(field),tuple(qk(first["stored"])),tuple(
  qk(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i1,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pg),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jc,"packed_bytes":jc,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e3,"rep_bits":
  gL,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jc,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ty,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mk),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mk),ty),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jn=b"(This file must be converted with BinHex 4.0)"
go=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(go)==64
assert len(jn)==45
def lv(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eJ(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hG(data):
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
def lw(data,r7):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif r7 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def q7(seq,jH="primary",line_mode="lf",wrap=64,o8=
 "primary",pK="primary",hf="empty",r6="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pJ="BINA"if pK=="bina_muse"else"TEXT"
 sQ="MUSE"if pK=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
 rZ=payload if hf=="copy"else b"";name_bytes=member_name.encode()
 mD=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pJ.
  encode()+sQ.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rZ).to_bytes(4,"big"))
 mz=lv(mD);qN=lv(payload)
 i5=lv(rZ);header=mD+mz.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qN.to_bytes(2,"big")+rZ+i5.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mD+payload+rZ
 else:
  binary=(header+payload+qN.to_bytes(2,"big")+rZ+i5
   .to_bytes(2,"big"))
 ie=len(binary)
 if r6=="run":
  rle,escaped=hG(binary)
 else:
  rle,escaped=eJ(binary)
 pu=len(rle);encoded_chars=(8*pu+5)//6
 rN=encoded_chars*6-8*pu
 acc=int.from_bytes(rle,"big")<<rN if pu else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(go[(acc>>shift)&63])
 s0="".join(chars).encode();assert len(s0)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[s0[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mL=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jn
 if jH in("no_banner","banner_excluded"):
  jI=b"";jG=0;fX=0
 elif jH=="banner_no_lf":
  jI=banner;jG=8*len(banner);fX=0
 else:
  jI=banner+eol;jG=8*len(banner);fX=8*len(eol)
 if jH=="colons_lfs_excluded":
  text=banner+s0
  split={"banner":jG,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jI+b":"+body+b":"+eol)
  split={"banner":jG,"banner_lf":fX,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mL,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jH not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jH=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jH=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jH!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=s0:
   ok=False
  rev={c:i for i,c in enumerate(go)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rN and value&((1<<rN)-1):
   ok=False
  r5=(value>>rN).to_bytes(pu,"big")if pu else b""
  if r5!=rle:
   ok=False
  jS=lw(r5,r6=="run")
  if jS!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jS[:data_bytes]if jS else b""
   rest=jS[data_bytes:]if jS else b""
   if len(rest)!=4+len(rZ):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qN:
    ok=False
   elif rest[2:2+len(rZ)]!=rZ:
    ok=False
   elif int.from_bytes(rest[2+len(rZ):],"big")!=i5:
    ok=False
  elif container_mode=="no_crcs":
   fork=jS[len(mD):len(mD)+data_bytes]if jS else b""
   if jS[:len(mD)]!=mD:
    ok=False
  else:
   if jS[:len(header)]!=header:
    ok=False
   fork=jS[len(header):len(header)+data_bytes]if jS else b""
   tail=jS[len(header)+data_bytes:]if jS else b""
   if len(tail)!=4+len(rZ):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qN:
    ok=False
   elif tail[2:2+len(rZ)]!=rZ:
    ok=False
   elif int.from_bytes(tail[2+len(rZ):],"big")!=i5:
    ok=False
   if lv(mD)!=mz:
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
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jn.decode(),member_name,0,pJ,sQ,0,
  data_bytes,len(rZ),mz,qN,i5,ie,
  pu,escaped,encoded_chars,mL,rN,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pJ.encode()),tuple(sQ.
  encode()),tuple(mz.to_bytes(2,"big")),tuple(qN.to_bytes(2
  ,"big")),tuple(i5.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rZ)),("encoded_chars",encoded_chars),("lines"
  ,mL))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pg,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pu,"packed_bytes":pu,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kq,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ie,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ie,"archive_pad_bytes":rN,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mz,qN,
  i5,escaped),"trailer_hex":(tuple(mz.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jn.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mL,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":s0}
def dt(data,pV):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pV=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dr(chars,pV):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pV=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sp(seq,pj="644",o8="primary",line_mode="lf",
 pV="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pj;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
 kt=f"begin {perm} {member_name}";kr=kt.encode()+eol
 pU=b"`"if pV=="backtick"else b" ";zero_line=pU+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 m9=len(chunks);gO=[];oz=0;space_count=0;l6=[]
 for chunk in chunks:
  enc,pad,spaces=dt(chunk,pV);oz+=pad
  space_count+=spaces;gO.append(enc)
  if container_mode=="length_excluded":
   l6.append(enc)
  else:
   l6.append(bytes([32+len(chunk)])+enc)
 s0=b"".join(gO);encoded_chars=len(s0)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rD=container_mode in("no_header_end","header_end_excluded")
 ms=b""if rD else kr;mt=b""if rD else end_line
 body=b"".join(line+eol for line in l6)
 text=ms+body+zero_line+mt
 split={"header":0 if rD else 8*len(kt),"header_lf":0 if
  rD else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*m9,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*m9,"zero_line":8*len(zero_line),
  "end_line":0 if rD else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i0=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pU:
    length=raw[0]-32;sZ=4*((length+2)//3)
    lS=dr(raw[1:1+sZ],pV)
    if lS is None or length<1:
     ok=False
     break
    parts.append(lS[:length]);raw=raw[1+sZ:]
   if raw!=pU:
    ok=False
   i0=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pU:
    ok=False;e2=lines
   else:
    e2=lines[:-1]
   if len(e2)!=m9:
    ok=False
   parts=[]
   for line in e2:
    if container_mode=="length_excluded":
     lS=dr(line,pV)
     if lS is None:
      ok=False;lS=b""
     parts.append(lS)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lS=dr(line[1:],pV)
     if lS is None:
      ok=False;lS=b""
     parts.append(lS[:length])
   i0=b"".join(parts)
   if container_mode=="length_excluded":
    i0=i0[:data_bytes]
  if i0!=payload:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"uue",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,int(perm),pV,chunk_size,
  data_bytes,m9,len(kr),encoded_chars,oz,byte_pad
  ,len(text),m9,m9,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kt.encode()),tuple(pU),tuple(b"end"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("chunks",
  m9),("encoded_chars",encoded_chars),("length_chars",m9)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pg,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oz,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oz,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oz,"archive_pad_bytes":oz,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(m9,encoded_chars,oz,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"crc32":0,
  "archive_block_bytes":len(kr)+len(zero_line)+len(end_line),
  "dir_offset":len(kr),"dir_length":m9,"offsets":(len(
  kr),),"header_bytes":kr,"uue_text":text,"uue_data":
  payload,"uue_encoded":s0}
hu=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dv(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];k6=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    k6+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hu[group])
 return bytes(out),pad,k6
def du(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hu:
    group=hu.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def ss(seq,pj="644",o8="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pj;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
 kt=f"begin {perm} {member_name}";kr=kt.encode()+eol
 pU=b" "if alphabet_mode=="uue"else b"+";zero_line=pU+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 m9=len(chunks);gO=[];oz=0;zero_count=0;l6=[]
 for chunk in chunks:
  enc,pad,zeros=dv(chunk,alphabet_mode);oz+=pad
  zero_count+=zeros;gO.append(enc)
  if container_mode=="length_excluded":
   l6.append(enc)
  else:
   if alphabet_mode=="uue":
    kz=bytes([32+len(chunk)])
   else:
    kz=hu[len(chunk):len(chunk)+1]
   l6.append(kz+enc)
 s0=b"".join(gO);encoded_chars=len(s0)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rD=container_mode in("no_header_end","header_end_excluded")
 ms=b""if rD else kr;mt=b""if rD else end_line
 body=b"".join(line+eol for line in l6)
 text=ms+body+zero_line+mt
 split={"header":0 if rD else 8*len(kt),"header_lf":0 if
  rD else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*m9,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*m9,"zero_line":8*len(zero_line),
  "end_line":0 if rD else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i0=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pU:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hu:
     length=hu.index(raw[0])
    else:
     length= -1
    sZ=4*((length+2)//3)
    lS=du(raw[1:1+sZ],alphabet_mode)
    if lS is None or length<1:
     ok=False
     break
    parts.append(lS[:length]);raw=raw[1+sZ:]
   if raw!=pU:
    ok=False
   i0=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pU:
    ok=False;e2=lines
   else:
    e2=lines[:-1]
   if len(e2)!=m9:
    ok=False
   parts=[]
   for line in e2:
    if container_mode=="length_excluded":
     lS=du(line,alphabet_mode)
     if lS is None:
      ok=False;lS=b""
     parts.append(lS)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hu:
      length=hu.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lS=du(line[1:],alphabet_mode)
     if lS is None:
      ok=False;lS=b""
     parts.append(lS[:length])
   i0=b"".join(parts)
   if container_mode=="length_excluded":
    i0=i0[:data_bytes]
  if i0!=payload:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"xxe",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,m9,len(kr),encoded_chars,oz,byte_pad
  ,len(text),m9,m9,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kt.encode()),tuple(pU),tuple(b"end"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("chunks",
  m9),("encoded_chars",encoded_chars),("length_chars",m9)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pg,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oz,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oz,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oz,"archive_pad_bytes":oz,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(m9,encoded_chars,oz,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"crc32":0,
  "archive_block_bytes":len(kr)+len(zero_line)+len(end_line),
  "dir_offset":len(kr),"dir_length":m9,"offsets":(len(
  kr),),"header_bytes":kr,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":s0,"xxe_alphabet":hu}
def hZ(payload,line_size,j9,container_mode):
 qJ={0,10,13,61}
 if j9=="tab":
  qJ=qJ|{9}
 emitted=bytearray();pM=0;s5=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qx=len(emitted)%line_size==0
  mM=(qx and c in(32,46)and j9!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pM+=1
  elif c in qJ or mM:
   emitted.append(61);emitted.append((c+64)%256);s5+=1
   if mM and c not in qJ:
    line_start_escapes+=1
  else:
   emitted.append(c);pM+=1
 return(bytes(emitted),pM,s5,line_start_escapes)
def co(emitted,container_mode):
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
def pS(seq,line_size=128,o8="primary",line_mode="crlf",
 j9="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hP(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,n1(v))if v else 0
 if o8=="short":
  member_name="X.DAT"
 elif o8=="lower":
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kt=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kl=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kl+=f" pcrc32={crc32:08x}"
 kr=kt.encode()+eol;kj=kl.encode()+eol
 emitted,pM,s5,line_start_escapes=hZ(payload,
  line_size,j9,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"unescaped_bytes":8*pM,
  "escape_introducers":8*(s5-line_start_escapes),"escaped_bytes":8*(
  s5-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pa,"footer":0 if rD else 8
  *len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   if f"size={data_bytes}"not in kt:
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   if f"crc32={crc32:08x}"not in kl:
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pq=len(emitted)
   while pq>0:
    take=min(line_size,pq);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pq-=take
   if pos!=len(raw):
    ok=False
   iA=b"".join(parts)
  elif not eol:
   iA=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iA=b"".join(rows)
  if iA!=emitted:
   ok=False
  i0=co(iA,container_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if binascii.crc32(i0)&0xFFFFFFFF!=crc32:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"yenc",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,j9,line_size,
  data_bytes,pa,len(kr),len(emitted),s5,byte_pad,len
  (text),pM,pa,len(emitted),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("emitted_bytes",len(emitted)),("escape_count",s5),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*s5,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+s5,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+s5,"archive_pad_bytes":s5,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(emitted),s5,
  line_start_escapes),"trailer_hex":(tuple(kj),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kr),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kr),
  "main_block":len(kr),"file_block":len(kr),"crc32":
  crc32,"archive_block_bytes":len(kr)+len(kj),
  "dir_offset":len(kr),"dir_length":pa,"offsets":(len(
  kr),),"header_bytes":kr,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
p6=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
p7=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fD(payload,alphabet_mode,iZ,container_mode):
 alphabet=p7 if alphabet_mode=="urlsafe"else p6;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 l5=len(chars);nf=(-l5)%4
 if iZ=="none"or container_mode=="padding_excluded":
  pd=0
 else:
  pd=nf
 s0=("".join(chars)+"="*pd).encode()
 return s0,l5,pd
def bN(s0,alphabet_mode):
 alphabet=p7 if alphabet_mode=="urlsafe"else p6
 try:
  text=s0.decode("ascii")
 except Exception:
  return None
 sf=text.rstrip("=");pd=len(text)-len(sf)
 if pd>2 or"="in sf:
  return None
 if pd and len(text)%4:
  return None
 if len(sf)%4==1:
  return None
 if any(c not in alphabet for c in sf):
  return None
 padded=sf+"="*((-len(sf))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jO(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fD(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bN(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base64",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base64_text":text,"base64_data":payload,"base64_encoded":
  s0}
p4=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
p2=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nJ={0:0,1:2,2:4,3:5,4:7,5:8}
p3={0:0,2:6,4:4,5:3,7:1}
def fz(payload,alphabet_mode,iZ,container_mode):
 alphabet=p2 if alphabet_mode=="hex"else p4;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nJ[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 l5=len(chars);nf=(-l5)%8
 if iZ=="none"or container_mode=="padding_excluded":
  pd=0
 else:
  pd=nf
 s0=("".join(chars)+"="*pd).encode()
 return s0,l5,pd
def bJ(s0,alphabet_mode):
 alphabet=p2 if alphabet_mode=="hex"else p4
 try:
  text=s0.decode("ascii").upper()
 except Exception:
  return None
 sf=text.rstrip("=");pd=len(text)-len(sf)
 if"="in sf:
  return None
 rem=len(sf)%8
 if rem not in p3:
  return None
 if pd and(len(text)%8 or pd!=p3[rem]):
  return None
 if any(c not in alphabet for c in sf):
  return None
 padded=sf+"="*((-len(sf))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jK(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fz(payload,alphabet_mode,
  iZ,container_mode)
 if label_mode=="lower_encoded":
  s0=s0.lower()
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bJ(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base32",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base32_text":text,"base32_data":payload,"base32_encoded":
  s0}
_B16="0123456789ABCDEF"
k8="0123456789abcdef"
def fy(payload,alphabet_mode,iZ,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  s0="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  s0=" ".join(pairs)
 elif alphabet_mode=="colon":
  s0=":".join(pairs)
 elif alphabet_mode=="0x":
  s0="".join("0x"+p for p in pairs)
 else:
  s0="".join(pairs)
 raw=s0.encode()
 return raw,len(raw),0
def bI(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 alphabet=k8 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jJ(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fy(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bI(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base16",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base16_text":text,"base16_data":payload,"base16_encoded":
  s0}
def fF(payload,alphabet_mode):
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
def fE(payload,alphabet_mode,iZ,container_mode):
 groups=fF(payload,alphabet_mode)
 if alphabet_mode=="space":
  s0=b" ".join(groups)
 else:
  s0=b"".join(groups)
 return s0,len(s0),0
def bO(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
   if fF(raw,"primary")[0].decode()!=group:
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
def jP(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kt="<~";kl="~>"
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fE(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bO(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base85",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base85_text":text,"base85_data":payload,"base85_encoded":
  s0}
p5=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jl=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jm=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dW(alphabet_mode):
 if alphabet_mode=="flickr":
  return jl
 if alphabet_mode=="ripple":
  return jm
 return p5
def fB(payload,alphabet_mode,iZ,container_mode):
 alpha=dW(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kY="".join(reversed(digits));s0=alpha[0]*zeros+kY
 if alphabet_mode=="space":
  groups=[s0[i:i+8]for i in range(0,len(s0),8)];s0=" ".join(groups)
 raw=s0.encode()
 return raw,len(raw)-zeros,zeros
def bL(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 alpha=dW(alphabet_mode)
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
def jM(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fB(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bL(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base58",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base58_text":text,"base58_data":payload,"base58_encoded":
  s0}
hw=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lc=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
la=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dX(alphabet_mode):
 if alphabet_mode=="upper":
  return lc
 if alphabet_mode=="lower":
  return la
 return hw
def fC(payload,alphabet_mode,iZ,container_mode):
 alpha=dX(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kY="".join(reversed(digits));s0=alpha[0]*zeros+kY
 if alphabet_mode=="space":
  groups=[s0[i:i+8]for i in range(0,len(s0),8)];s0=" ".join(groups)
 raw=s0.encode()
 return raw,len(raw)-zeros,zeros
def bM(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 alpha=dX(alphabet_mode)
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
def jN(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fC(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_data_chars":8*l5,
  "padding_chars":8*pd,"encoded_line_crlfs":8*len(eol)*pa,
  "footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bM(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base62",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,len(s0),len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("padding_count",pd),(
  "text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base62_text":text,"base62_data":payload,"base62_encoded":
  s0}
k9=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fA(payload,alphabet_mode,iZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k9[d]for d in digits);i+=2
 mv=len(chars);i9=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k9[d]for d in digits);i9=2
 s0="".join(chars)
 if alphabet_mode=="space":
  groups=[s0[j:j+8]for j in range(0,len(s0),8)];s0=" ".join(groups)
  if groups:
   mv+=len(groups)-1
 raw=s0.encode()
 return raw,mv,i9
def bK(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 if any(c not in k9 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[k9.index(c)for c in text];raw=bytearray()
 q2=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,q2,3):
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
def jL(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=fA(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"full_pair_chars":8*l5,
  "final_single_byte_chars":8*pd,"encoded_line_crlfs":8*len(eol)*
  pa,"footer":0 if rD else 8*len(kl),"footer_crlf":
  0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bK(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base45",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,s0.count(b" "),len(kj),len
  (kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("final_single_byte_chars",
  pd),("space_chars",s0.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base45_text":text,"space_chars":s0.count(b" "),
  "base45_data":payload,"base45_encoded":s0}
li=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jD(payload,alphabet_mode,iZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pd=(-len(data))%4;padded=data+bytes(pd);chars=[]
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
  chars.extend(li[d]for d in digits)
 s0="".join(chars)
 if alphabet_mode=="space":
  groups=[s0[j:j+8]for j in range(0,len(s0),8)];s0=" ".join(groups)
 raw=s0.encode()
 return raw,len(raw),pd
def cG(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 if any(c not in li for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[li.index(c)for c in text];raw=bytearray()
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
def sv(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,pd=jD(payload,alphabet_mode,
  iZ,container_mode)
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_chars":8*l5,
  "encoded_line_crlfs":8*len(eol)*pa,"footer":0 if rD else 8
  *len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=cG(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)<me:
   ok=False
  if any(i0[me:]):
   ok=False
  i0=i0[:me]
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"z85",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,s0.count(b" "),len(kj),len
  (kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("zero_pad_bytes",pd),
  ("space_chars",s0.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"z85_text":text,"space_chars":s0.count(b" "),
  "z85_data":payload,"z85_encoded":s0}
gm=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gp(mode):
 if mode=="rev_alpha":
  return gm[::-1]
 return gm
def cP(data,mode):
 alpha=gp(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fG(payload,alphabet_mode,iZ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 s0,stats=cP(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[s0[j:j+8]for j in range(0,len(s0),8)];s0=" ".join(groups)
 raw=s0.encode()
 return raw,len(raw),stats
def bP(s0,alphabet_mode):
 try:
  text=s0.decode("ascii")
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
 alpha=gp(alphabet_mode)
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
 back=bytes(raw);again,_stats=cP(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jQ(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats=fG(payload,alphabet_mode,
  iZ,container_mode)
 (sJ,sK,pair_count,final_n,final_b,pd)=stats
 if line_size:
  lines=[s0[i:i+line_size]for i in range(0,len(s0),line_size)]
 else:
  lines=[s0]if s0 else[]
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=b"".join(line+eol for line in lines)
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"encoded_chars":8*l5,
  "encoded_line_crlfs":8*len(eol)*pa,"footer":0 if rD else 8
  *len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  if not eol:
   iB=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pa:
    ok=False
   iB=b"".join(rows)
  if iB!=s0:
   ok=False
  i0=bP(iB,alphabet_mode)
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"base91",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),len(s0),pd,byte_pad,
  len(text),l5,pa,s0.count(b" "),len(kj),len
  (kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",len(s0)),("final_flush_chars",
  pd),("space_chars",s0.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sJ),("chunk14_count",sK),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,len(s0),pd,l5)
  ,"trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"base91_text":text,"space_chars":s0.count(b" "),
  "base91_data":payload,"base91_encoded":s0}
def jz(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jz(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nP(data,i,cur,limit,mode):
 b=data[i];ln=jz(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fP(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nP(data,i,len(cur),limit,mode)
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
def lC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fP(data,alphabet_mode,line_size,eol)
def eN(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oN):
   return None
  qG=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sO=row[:-1]
   else:
    sO=row
   if sO[-1:]in(b" ",b"\t"):
    return None
   qG.append(sO)
 else:
  qG=[];pos=0
  for j,ln in enumerate(oN):
   sO=body[pos:pos+ln]
   if len(sO)!=ln:
    return None
   pos+=ln
   if j<len(oN)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sO[-1:]in(b" ",b"\t"):
    return None
   qG.append(sO)
  if pos!=len(body):
   return None
 if[len(c)for c in qG]!=oN:
  return None
 text=b"".join(qG)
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
 back=bytes(out);again,_c,_s,_l=fP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tI(seq,line_size=76,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=lC(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"literal_chars":8*oP,"escaped_triplets"
  :24*ot,"literal_space_tab":8*kB,"escaped_space_tab":24*
  ka,"soft_breaks":8*pd,"soft_break_crlfs":8*len(eol)*
  pd,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rD
  else 8*len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=eN(iB,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"qp",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("soft_breaks",pd),(
  "literal_space_tab",kB),("text_bytes",len(text)),(
  "literal_count",oP),("escaped_count",ot),(
  "escaped_space_tab",ka),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"qp_text":text,"space_chars":kB,"qp_data":payload,
  "qp_encoded":s0}
le=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
p8=set(b"!$&'()*+,;=")
def hK(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in le:
  return True
 if mode=="subdelims"and byte in p8:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lB(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hK(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eM(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lB(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pd=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pd,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eM(data,alphabet_mode,line_size,eol)
def d7(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oN):
   return None
  qG=rows
 else:
  qG=[];pos=0
  for ln in oN:
   sO=body[pos:pos+ln]
   if len(sO)!=ln:
    return None
   pos+=ln;qG.append(sO)
  if pos!=len(body):
   return None
 if[len(c)for c in qG]!=oN:
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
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
  elif hK(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rP(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=jy(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"literal_chars":8*oP,"percent_triplets"
  :24*ot,"line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rD else 8*len(kl),
  "footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=d7(iB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1)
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"pct",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "space_count",kB),("text_bytes",len(text)),("literal_count",
  oP),("escaped_count",ot),("plus_count",ka),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"pct_text":text,"space_chars":kB,"pct_data":
  payload,"pct_encoded":s0}
def hN(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hM(data,mode):
 offset=hN(mode)
 return"".join(chr(offset+byte)for byte in data)
def fO(data,mode):
 mapped=hM(data,mode)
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
def d8(data,mode,line_size,eol):
 raw=fO(data,mode);mapped=hM(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rF=len(mapped)-basic
 tc=raw.count(b"-");iD=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rF,tc,iD,pd,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d8(data,alphabet_mode,line_size,eol)
def dk(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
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
 offset=hN(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=d8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pl(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=hL(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"punycode_body_chars":8*(l5-
  kB),"delimiter_hyphens":8*kB,"line_crlfs":8*len(eol)*
  pd,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rD
  else 8*len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=dk(iB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"puny",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "delimiter_hyphens",kB),("text_bytes",len(text)),(
  "basic_count",oP),("nonbasic_count",ot),(
  "first_hyphen_pos",ka),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"puny_text":text,"hyphen_chars":kB,"puny_data":
  payload,"puny_encoded":s0}
def hY(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hX(data,mode):
 offset=hY(mode)
 return"".join(chr(offset+byte)for byte in data)
sB=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hU(ch,mode):
 if mode=="optional":
  return ch in sB
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hW(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sB:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sB and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fU(data,mode):
 mapped=hX(data,mode)
 if mode=="optional":
  return hW(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lG(raw,mode):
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
def ef(data,mode,line_size,eol):
 raw=fU(data,mode);mapped=hX(data,mode)
 direct=sum(1 for ch in mapped if hU(ch,mode));tX=len(mapped)-direct
 starts,terms=lG(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tX,len(starts),starts[0]if starts else-1,pd,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ef(data,alphabet_mode,line_size,eol)
def dq(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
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
 offset=hY(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ef(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pN(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=hV(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"utf7_body_chars":8*(l5-kB-
  nt),"shift_starts":8*kB,"shift_terminators":8*
  nt,"line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rD else 8*len(kl),
  "footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=dq(iB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"utf7",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "shift_starts",kB),("text_bytes",len(text)),("direct_count",
  oP),("shifted_count",ot),("first_shift_pos",ka),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nt),("shift_start_positions",pB),(
  "shift_terminator_positions",sk))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"utf7_text":text,"shift_chars":kB,"utf7_data":
  payload,"utf7_encoded":s0}
def hT(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hS(byte,mode):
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
def fT(data,mode):
 return"".join(hS(byte,mode)for byte in data).encode("ascii")
def lF(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oD=0;i=0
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
    oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nV=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nV-u_count-oD
 return(nV,u_count,esc,first,oD,tuple(dist),other)
def ee(data,mode,line_size,eol):
 raw=fT(data,mode)
 (nV,u_count,esc,first,oD,dist,other)=lF(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nV,u_count,esc,first,pd,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,
  dist,other)
 return body,encoded_chars,stats,lines
def hR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ee(data,alphabet_mode,line_size,eol)
def dp(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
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
 back=bytes(out);again,_c,_s,_l=ee(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pL(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=hR(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"backslash_chars":8*oP,"u_chars":8*
  ot,"hex_digit_chars":8*nt,"other_body_chars":8*sk,
  "line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=dp(iB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"uesc",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("backslash_count"
  ,oP),("u_count",ot),("first_escape_pos",ka),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nt),("hex_digit_distribution",pB),(
  "other_body_chars",sk))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"uesc_text":text,"escape_chars":kB,"uesc_data":
  payload,"uesc_encoded":s0}
def hE(byte,mode):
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
def fL(data,mode):
 return"".join(hE(byte,mode)for byte in data).encode("ascii")
def gw(mode):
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
def lu(raw,mode):
 dist=[0]*16;ent=0;first= -1;oD=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gw(mode);i=0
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
     oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oD-semi
 return(amp,hash_count,ent,first,oD,tuple(dist),other,x_count,semi
  )
def d5(data,mode,line_size,eol):
 raw=fL(data,mode)
 (amp,hash_count,ent,first,oD,dist,other,x_count,semi)=lu(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pd,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d5(data,alphabet_mode,line_size,eol)
def di(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gw(mode)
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
 back=bytes(out);again,_c,_s,_l=d5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oC(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=hD(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,x_count,
  nm)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"ampersand_chars":8*oP,"hash_chars":8*
  ot,"x_chars":8*x_count,"hex_digit_chars":8*nt,
  "semicolon_chars":8*nm,"other_body_chars":8*sk,
  "line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=di(iB,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"hent",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "entity_count",kB),("text_bytes",len(text)),("ampersand_count"
  ,oP),("hash_count",ot),("first_entity_pos",ka),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nt),("hex_digit_distribution",pB),(
  "other_body_chars",sk),("x_count",x_count),("semicolon_count",
  nm),("body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"hent_text":text,"entity_chars":kB,"hent_data":
  payload,"hent_encoded":s0}
def jt(byte,mode):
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
def gq(data,mode):
 return"".join(jt(byte,mode)for byte in data).encode("ascii")
def hC(mode):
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
def nL(raw,mode):
 dist=[0]*16;ent=0;first= -1;oD=0;nV=0;th=0;space=0
 pat=hC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nV+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));th+=lead
   for c in digits:
    oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nV-oD-space
 return(nV,th,ent,first,oD,tuple(dist),other,space,
  oD-th)
def eE(data,mode,line_size,eol):
 raw=gq(data,mode)
 (nV,th,ent,first,oD,dist,other,space,r0)=nL(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nV,th,ent,first,pd,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,
  dist,other,space,r0)
 return body,encoded_chars,stats,lines
def jr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eE(data,alphabet_mode,line_size,eol)
def dZ(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hC(mode)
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
 back=bytes(out);again,_c,_s,_l=eE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qK(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=jr(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,x_count,
  nm)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"backslash_chars":8*oP,
  "leading_zero_hex_digit_chars":8*ot,"other_hex_digit_chars":8*
  nm,"space_chars":8*x_count,"other_body_chars":8*sk,
  "line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=dZ(iB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"css",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("backslash_count"
  ,oP),("leading_zero_hex_digit_count",ot),(
  "first_escape_pos",ka),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nt),(
  "hex_digit_distribution",pB),("other_body_chars",sk),(
  "space_count",x_count),("other_hex_digit_count",nm),(
  "body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"css_text":text,"escape_chars":kB,"css_data":
  payload,"css_encoded":s0}
def ly(byte,mode):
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
def hH(data,mode):
 return"".join(ly(byte,mode)for byte in data).encode("ascii")
def jw(mode):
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
def ql(raw,mode):
 dist=[0]*16;ent=0;first= -1;oD=0;nV=0;u_count=0;brace=0;ov=0
 pat=jw(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nV+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    ov+=1
   for c in digits:
    oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nV-u_count-brace-oD
 return(nV,u_count,ent,first,oD,tuple(dist),other,brace,
  ov)
def fM(data,mode,line_size,eol):
 raw=hH(data,mode)
 (nV,u_count,ent,first,oD,dist,other,brace,ov)=ql(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nV,u_count,ent,first,pd,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,
  dist,other,brace,ov)
 return body,encoded_chars,stats,lines
def lx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fM(data,alphabet_mode,line_size,eol)
def eK(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jw(mode)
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
 back=bytes(out);again,_c,_s,_l=fM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tf(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=lx(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,x_count,
  nm)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"backslash_chars":8*oP,"u_chars":8*
  ot,"brace_chars":8*x_count,"hex_digit_chars":8*nt,
  "other_body_chars":8*sk,"line_crlfs":8*len(eol)*pd,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rD else 8*
  len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=eK(iB,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"js",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("backslash_count"
  ,oP),("u_count",ot),("first_escape_pos",ka),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nt),("hex_digit_distribution",pB),(
  "other_body_chars",sk),("brace_count",x_count),(
  "first_hex_digit_one_count",nm),("body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"js_text":text,"escape_chars":kB,"js_data":payload
  ,"js_encoded":s0}
def gD(byte,mode):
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
def eT(data,mode):
 return"".join(gD(byte,mode)for byte in data).encode("ascii")
def fR(mode):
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
def jA(raw,mode):
 dist=[0]*16;ent=0;first= -1;oD=0;nV=0;x_count=0;brace=0;ov=0
 pat=fR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nV+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    ov+=1
   for c in digits:
    oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nV-x_count-brace-oD
 return(nV,x_count,ent,first,oD,tuple(dist),other,brace,
  ov)
def dm(data,mode,line_size,eol):
 raw=eT(data,mode)
 (nV,x_count,ent,first,oD,dist,other,brace,ov)=jA(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nV,x_count,ent,first,pd,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,
  dist,other,brace,ov)
 return body,encoded_chars,stats,lines
def gC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dm(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fR(mode)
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
 back=bytes(out);again,_c,_s,_l=dm(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nj(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=gC(payload,alphabet_mode,
  line_size,eol)
 (oP,ot,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,x_count,
  nm)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"backslash_chars":8*oP,"x_chars":8*
  ot,"brace_chars":8*x_count,"hex_digit_chars":8*nt,
  "other_body_chars":8*sk,"line_crlfs":8*len(eol)*pd,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rD else 8*
  len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cZ(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"regex",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("backslash_count"
  ,oP),("x_count",ot),("first_escape_pos",ka),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nt),("hex_digit_distribution",pB),(
  "other_body_chars",sk),("brace_count",x_count),(
  "first_hex_digit_one_count",nm),("body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"regex_text":text,"escape_chars":kB,"regex_data":
  payload,"regex_encoded":s0}
fu={}
def sz(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hv(packed_bytes,n,coder="lzma2",o8="identifiers",bcj
 =False,kc=False,files=1,folders=None,gX=None,
 iE=None):
 if folders is None:
  folders=1;gX=[packed_bytes];iE=[n]
 pack=(1+sz(0)+sz(folders)+1+sum(sz(x)for x in
  gX)+1+1+4*folders+1)
 if coder=="lzma1":
  io=1+3+sz(5)+5
 elif coder=="copy":
  io=1+1
 else:
  io=1+1+sz(1)+1
 if bcj:
  io+=1+4
 unpack=(1+1+sz(folders)+1+folders*(sz(2 if bcj else 1)+
  io)+1+sum(sz(x)for x in iE)+(sz(n)if bcj
  else 0)+1+1+4*folders+1)
 if o8=="none":
  name_prop=0;name_bytes=0
 elif o8=="x":
  name_bytes=4;name_prop=1+sz(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sz(1+24*files)+1+24*files
 mn=(1+sz(files)+name_prop+(32 if kc else 0)+1)
 total=1+1+pack+unpack+1+mn+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mn,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kV(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,k2=False,rX=4,coder="lzma2",
 container_mode="primary",o8="identifiers",solid=None,bcj=False,
 kc=False):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 wlit=max(1,n1(v))if v else 0
 ol=chunk_size if coder=="lzma2"else max(1,n)
 lV=[seq[i:i+ol]for i in range(0,n,ol)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;ex=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fa=0;iY=0
 packed_bits=0;l4=0;decoded=[];ok=True;gX=[]
 for ci,chunk in enumerate(lV):
  base=ci*ol;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kq=0;counts["uncompressed_chunk"]+=1
   l4+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    l4))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iY+=pad;packed_bits+=payload+pad
   gX.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kq,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lA(chunk,i,window,max_len,overlap,k2)
   iz=ell<min_match
   if lazy and not iz and i+1<m:
    qU,_dn=lA(chunk,i+1,window,max_len,overlap,k2)
    if qU>=ell+1:
     iz=True
   if iz:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rX>0 else[];tokens=[];nu=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rg=n1(ell)
    if rX>0 and arg in ring:
     slot=ring.index(arg);charge=4+rg;tkind="rep_match"
    else:
     slot= -1;charge=20+rg;tkind="explicit_match"
    if rX>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rX:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nu+=charge
  if coder=="lzma1":
   choice="lzma";kq=0;payload=nu+32;pad=(-payload)%8;tU=0
   reset="lzma1"
  else:
   iQ=nu+32;rt=(-iQ)%8;gk=m*wlit
   ny=(-gk)%8
   if 48+iQ+rt<=24+gk+ny:
    choice="lzma"
   else:
    choice="uncompressed"
   tU=(24+gk+ny-(48+iQ+rt))
   if choice=="lzma":
    kq=48;payload=iQ;pad=rt;reset="dict+state+props"
   else:
    kq=24;payload=gk;pad=ny;reset="uncompressed"
    tU= -tU
  chunk_headers+=kq;iY+=pad;packed_bits+=kq+payload+pad
  gX.append((kq+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kq,payload,pad,tU))
  if choice=="lzma":
   ex+=nu;fa+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    l4+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,l4))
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
   uncomp_bits+=payload;l4+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    l4))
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
 if solid=="nonsolid"and len(lV)>1:
  end_control=8*len(lV)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hv(packed_bytes,n,coder=coder,o8=o8,bcj=
   bcj,kc=kc,files=files,folders=len(lV)or 1,
   gX=gX or[0],iE=[len(c)for c in
   lV]or[0])
 else:
  meta=hv(packed_bytes,n,coder=coder,o8=o8,bcj=
   bcj,kc=kc,files=files)
 signature=256;g7=8*meta["bytes"]
 if container_mode=="encoded_header":
  s9=meta["bytes"];g0=24+8*s9+8
  enc=hv(g0//8,s9);oo=1+enc["pack"]+enc["unpack"]+1
  g7=8*oo+g0
  meta=dict(meta,bytes=oo,encoded_header_packed=g0)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  g7=0
 elif container_mode=="no_container":
  signature=0;g7=0
 hn=ex+uncomp_bits
 split={"signature":signature,"metadata":g7,"chunk_headers":
  chunk_headers,"tokens":hn,"end_marker":fa,
  "padding":iY,"end_control":end_control}
 total=sum(split.values());payload=hn+fa;header=total-payload
 fixed=total-hn
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lV),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fu={}
def gF(byte,mode):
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
def eU(data,mode):
 return"".join(gF(byte,mode)for byte in data).encode("ascii")
def fS(mode):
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
def jB(raw,mode):
 dist=[0]*16;ent=0;first= -1;oD=0;dollar=0;quote=0;nV=0;u_count=0
 zero=0;one=0;pat=fS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nV+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oD+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nV-u_count-zero-one-oD
 return(dollar,quote,nV,u_count,zero,one,ent,first,oD,tuple
  (dist),other)
def dn(data,mode,line_size,eol):
 raw=eU(data,mode)
 (dollar,quote,nV,u_count,zero,one,ent,first,oD,dist,other)\
  =jB(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nV,u_count,zero,one,ent,first,pd,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oD,dist,other)
 return body,encoded_chars,stats,lines
def gE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dn(data,alphabet_mode,line_size,eol)
def c4(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fS(mode)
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
 back=bytes(out);again,_c,_s,_l=dn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def no(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=gE(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oP,u_count,zero_count,one_count,
  kB,ka,pd,lr,max_line_len,mean_line_len
  ,nt,pB,sk)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oP,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nt,"other_body_chars":8*sk,"line_crlfs":8*len(eol)*
  pd,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rD
  else 8*len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=c4(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"shell",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oP)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ka),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nt),(
  "hex_digit_distribution",pB),("other_body_chars",sk),(
  "body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"shell_text":text,"escape_chars":kB,"shell_data":
  payload,"shell_encoded":s0}
hy=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gA(byte,mode):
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
def eL(data,mode):
 return"".join(gA(byte,mode)for byte in data).encode("ascii")
def fN(mode):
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
def jx(raw,mode):
 nd=mode in hy;dist=[0]*(8 if nd else 16);ent=0;first= -1
 dollar=0;quote=0;nV=0;u_count=0;x_count=0;kG=0;oD=0
 pat=fN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nV+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nV-u_count-x_count-kG-oD
 return(dollar,quote,nV,u_count,x_count,kG,ent,first,
  oD,tuple(dist),other)
def dj(data,mode,line_size,eol):
 raw=eL(data,mode)
 (dollar,quote,nV,u_count,x_count,kG,ent,first,oD,
  dist,other)=jx(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gA(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nV,u_count,x_count,kG,ent,first,
  pd,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oD,dist,other)
 return body,encoded_chars,stats,lines
def gz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dj(data,alphabet_mode,line_size,eol)
def cT(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hy:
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
 back=bytes(out);again,_c,_s,_l=dj(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nc(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=gz(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oP,u_count,x_count,octal_digit_count,
  kB,ka,pd,lr,max_line_len,mean_line_len
  ,nt,pB,sk)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oP,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nt,"other_body_chars":8*sk,"line_crlfs":8*len(eol)*
  pd,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rD
  else 8*len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cT(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"octal",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oP)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ka),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nt),("digit_distribution",pB),("other_body_chars",
  sk),("body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"octal_text":text,"escape_chars":kB,"octal_data":
  payload,"octal_encoded":s0}
dV=("octalesc",)
def jv(byte,mode):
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
def gx(data,mode):
 return"".join(jv(byte,mode)for byte in data).encode("ascii")
def hF(mode):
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
def nN(raw,mode):
 nd=mode in dV;dist=[0]*(8 if nd else 16);ent=0
 first= -1;dollar=0;quote=0;nV=0;u_count=0;x_count=0;kG=0;oD=0
 pat=hF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nV+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nV-u_count-x_count-kG-oD
 return(dollar,quote,nV,u_count,x_count,kG,ent,first,
  oD,tuple(dist),other)
def eI(data,mode,line_size,eol):
 raw=gx(data,mode)
 (dollar,quote,nV,u_count,x_count,kG,ent,first,oD,
  dist,other)=nN(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jv(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nV,u_count,x_count,kG,ent,first,
  pd,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oD,dist,other)
 return body,encoded_chars,stats,lines
def ju(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eI(data,alphabet_mode,line_size,eol)
def d6(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dV:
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
 back=bytes(out);again,_c,_s,_l=eI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q5(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=ju(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oP,u_count,x_count,octal_digit_count,
  kB,ka,pd,lr,max_line_len,mean_line_len
  ,nt,pB,sk)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oP,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nt,"other_body_chars":8*sk,"line_crlfs":8*len(eol)*
  pd,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rD
  else 8*len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=d6(iB,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"hex",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oP)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ka),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nt),("digit_distribution",pB),("other_body_chars",
  sk),("body_chars",l5))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"hex_text":text,"escape_chars":kB,"hex_data":
  payload,"hex_encoded":s0}
gn=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cx=("octalesc",)
def fJ(byte,mode):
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
def dY(data,mode):
 return"".join(fJ(byte,mode)for byte in data).encode("ascii")
def eC(mode):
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
def fH(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hA(raw,mode):
 jU=mode in gn;nd=mode in cx
 if jU:
  dist=[0]*2
 elif nd:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nV=0;zero_count=0;x_count=0
 kG=0;oD=0;ig=0;pat=eC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fH(m,mode);b_count+=token.count(98)
   nV+=token.count(92);x_count+=token.count(120)
   if jU:
    ig+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nV-zero_count-x_count-kG\
  -oD
 return(b_count,one_count,nV,zero_count,x_count,kG,ent,
  first,oD,tuple(dist),other,ig)
def cQ(data,mode,line_size,eol):
 raw=dY(data,mode)
 (b_count,one_count,nV,zero_count,x_count,kG,ent,first,
  oD,dist,other,ig)=hA(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fJ(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nV,zero_count,x_count,kG,ent,
  first,pd,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oD,dist,other,ig)
 return body,encoded_chars,stats,lines
def fI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cQ(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fH(m,mode)
   if mode in gn:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cx:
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
 back=bytes(out);again,_c,_s,_l=cQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jT(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=fI(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oP,zero_count,x_count,octal_digit_count,
  kB,ka,pd,lr,max_line_len,mean_line_len
  ,nt,pB,sk,binary_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oP,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nt,"other_body_chars":8*sk,
  "line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rD else 8*len(kl),"footer_crlf":0 if
  rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cz(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"binary",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oP),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ka),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nt),(
  "digit_distribution",pB),("other_body_chars",sk),(
  "body_chars",l5),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"binary_text":text,"escape_chars":kB,"binary_data"
  :payload,"binary_encoded":s0}
fp=("primary","boundary","check","minimal","chrprint")
b8=("primary","boundary","check","minimal","chrprint",
 "dent")
bW=("binesc",)
b9=("octalesc",)
def eH(byte,mode):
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
def dg(data,mode):
 return"".join(eH(byte,mode)for byte in data).encode("ascii"
  )
def d0(mode):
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
def eF(m,mode):
 return m.group(1)
def gr(raw,mode):
 iv=mode in b8;jU=mode in bW
 nd=mode in b9
 if iv:
  dist=[0]*10
 elif jU:
  dist=[0]*2
 elif nd:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nV=0;binary_digit_count=0
 x_count=0;kG=0;oD=0;pat=d0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eF(m,mode);d_count+=token.count(100)
   nV+=token.count(92);x_count+=token.count(120)
   if iv:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jU:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nV-binary_digit_count-x_count\
  -kG-oD
 total_digit_count=decimal_digit_count+binary_digit_count+kG+oD
 return(d_count,decimal_digit_count,nV,binary_digit_count,x_count,
  kG,ent,first,oD,tuple(dist),other,total_digit_count)
def cA(data,mode,line_size,eol):
 raw=dg(data,mode)
 (d_count,decimal_digit_count,nV,binary_digit_count,x_count,
  kG,ent,first,oD,dist,other,total_digit_count)=gr(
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nV,binary_digit_count,x_count,
  kG,ent,first,pd,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oD,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def cf(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d0(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eF(m,mode)
   if mode in fp:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bW:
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
 back=bytes(out);again,_c,_s,_l=cA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iu(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=eG(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oP,binary_digit_count,x_count,
  octal_digit_count,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,
  total_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oP,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nt,"other_body_chars":8*
  sk,"line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rD else 8*len(kl),
  "footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cf(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"decimal",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oP),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ka),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nt),("digit_distribution",
  pB),("other_body_chars",sk),("body_chars",l5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"decimal_text":text,"escape_chars":kB,
  "decimal_data":payload,"decimal_encoded":s0}
fx=("primary","boundary","check","minimal","chrprint")
cd=("primary","boundary","check","minimal","chrprint")
bH=("descesc","dent")
bY=("binesc",)
ce=("octalesc",)
def eV(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ec(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eX(byte,mode):
 if mode=="minimal":
  return"\\t"+ec(byte)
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
  return"\\t"+eV(byte)
 return"\\t"+eV(byte)
def do(data,mode):
 return"".join(eX(byte,mode)for byte in data).encode("ascii"
  )
def ed(mode):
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
def c5(m,mode):
 return m.group(1)
def gH(raw,mode):
 jf=mode in cd
 iv=mode in bH
 jU=mode in bY;nd=mode in ce
 if jf:
  dist=[0]*3
 elif iv:
  dist=[0]*10
 elif jU:
  dist=[0]*2
 elif nd:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nV=0;decimal_digit_count=0
 x_count=0;kG=0;oD=0;pat=ed(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=c5(m,mode)
   t_count+=token.count(116);nV+=token.count(92);x_count+=token.count(120)
   if jf:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iv:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jU:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nV-decimal_digit_count\
  -x_count-kG-oD
 total_digit_count=ternary_digit_count+decimal_digit_count+kG+oD
 return(t_count,ternary_digit_count,nV,decimal_digit_count,x_count
  ,kG,ent,first,oD,tuple(dist),other,total_digit_count)
def cF(data,mode,line_size,eol):
 raw=do(data,mode)
 (t_count,ternary_digit_count,nV,decimal_digit_count,x_count,
  kG,ent,first,oD,dist,other,total_digit_count)=gH(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eX(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nV,decimal_digit_count,x_count
  ,kG,ent,first,pd,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oD,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cF(data,alphabet_mode,line_size,eol)
def cn(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ed(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=c5(m,mode)
   if mode in fx:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bY:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in ce:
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
 back=bytes(out);again,_c,_s,_l=cF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def je(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=eW(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oP,decimal_digit_count,x_count,
  octal_digit_count,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,
  total_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oP,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nt,"other_body_chars":8*
  sk,"line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rD else 8*len(kl),
  "footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cn(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"ternary",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oP),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ka),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nt),("digit_distribution",
  pB),("other_body_chars",sk),("body_chars",l5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"ternary_text":text,"escape_chars":kB,
  "ternary_data":payload,"ternary_encoded":s0}
df=("primary","boundary","check","minimal","chrprint")
bA=("primary","boundary","check","minimal",
 "chrprint")
bv=("ternesc",)
bu=("descesc","dent")
by=("binesc",)
bB=("octalesc",)
def cV(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cC(byte):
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
def cX(byte,mode):
 if mode=="minimal":
  return"\\q"+cC(byte)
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
  return"\\q"+cV(byte)
 return"\\q"+cV(byte)
def cl(data,mode):
 return"".join(cX(byte,mode)for byte in data).encode(
  "ascii")
def cD(mode):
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
def b1(m,mode):
 return m.group(1)
def d9(raw,mode):
 fi=mode in bA
 jf=mode in bv
 iv=mode in bu
 jU=mode in by
 nd=mode in bB
 if fi:
  dist=[0]*4
 elif jf:
  dist=[0]*3
 elif iv:
  dist=[0]*10
 elif jU:
  dist=[0]*2
 elif nd:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nV=0;ternary_digit_count=0
 x_count=0;kG=0;oD=0;pat=cD(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b1(m,mode)
   q_count+=token.count(113);nV+=token.count(92);x_count+=token.count(120)
   if fi:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jf:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iv:
    for c in digits:
     dist[c-48]+=1
   elif jU:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nV-ternary_digit_count\
  -x_count-kG-oD
 total_digit_count=quaternary_digit_count+ternary_digit_count+kG\
  +oD
 return(q_count,quaternary_digit_count,nV,ternary_digit_count,
  x_count,kG,ent,first,oD,tuple(dist),other,
  total_digit_count)
def bR(data,mode,line_size,eol):
 raw=cl(data,mode)
 (q_count,quaternary_digit_count,nV,ternary_digit_count,x_count,
  kG,ent,first,oD,dist,other,total_digit_count)=d9(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cX(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nV,ternary_digit_count,
  x_count,kG,ent,first,pd,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bD(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cD(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b1(m,mode)
   if mode in df:
    value=int(digits,4)
   elif mode in bv:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in by:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bB:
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
 back=bytes(out);again,_c,_s,_l=bR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def fh(seq,line_size=64,alphabet_mode="primary",iZ
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=cW(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oP,ternary_digit_count,x_count,
  octal_digit_count,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,
  total_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oP,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nt,
  "other_body_chars":8*sk,"line_crlfs":8*len(eol)*pd,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rD else 8*
  len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=bD(iB,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"quaternary",data_mode,n,8*len(kr),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oP),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ka),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nt),("digit_distribution",
  pB),("other_body_chars",sk),("body_chars",l5),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"quaternary_text":text,"escape_chars":kB,
  "quaternary_data":payload,"quaternary_encoded":s0}
fv=("primary","boundary","check","minimal","chrprint")
ca=("primary","boundary","check","minimal","chrprint")
bw=("quatesc",)
bG=("ternesc",)
bF=("descesc","dent")
bX=("binesc",)
cb=("octalesc",)
def eO(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ea(byte):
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
def bE(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eQ(byte,mode):
 if mode=="minimal":
  return"\\5"+ea(byte)
 if mode=="quatesc":
  return"\\q"+br(byte)
 if mode=="ternesc":
  return"\\t"+bE(byte)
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
  return"\\5"+eO(byte)
 return"\\5"+eO(byte)
def dl(data,mode):
 return"".join(eQ(byte,mode)for byte in data).encode("ascii"
  )
def eb(mode):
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
def cY(m,mode):
 return m.group(1)
def gB(raw,mode):
 i4=mode in ca
 fi=mode in bw
 jf=mode in bG
 iv=mode in bF
 jU=mode in bX;nd=mode in cb
 if i4:
  dist=[0]*5
 elif fi:
  dist=[0]*4
 elif jf:
  dist=[0]*3
 elif iv:
  dist=[0]*10
 elif jU:
  dist=[0]*2
 elif nd:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nV=0
 quaternary_digit_count=0;x_count=0;kG=0;oD=0
 pat=eb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cY(m,mode)
   if i4:
    five_count+=token.count(53)
   nV+=token.count(92);x_count+=token.count(120)
   if i4:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fi:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jf:
    for c in digits:
     dist[c-48]+=1
   elif iv:
    for c in digits:
     dist[c-48]+=1
   elif jU:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nd:
    kG+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oD+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nV-quaternary_digit_count\
  -x_count-kG-oD
 total_digit_count=senary_digit_count+quaternary_digit_count+kG+oD
 return(five_count,senary_digit_count,nV,quaternary_digit_count,
  x_count,kG,ent,first,oD,tuple(dist),other,
  total_digit_count)
def cE(data,mode,line_size,eol):
 raw=dl(data,mode)
 (five_count,senary_digit_count,nV,quaternary_digit_count,x_count,
  kG,ent,first,oD,dist,other,total_digit_count)=gB(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eQ(byte,mode).encode("ascii")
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
 pd=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nV,quaternary_digit_count,
  x_count,kG,ent,first,pd,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oD,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cE(data,alphabet_mode,line_size,eol)
def cm(body,mode,line_size,eol,oN):
 if not body:
  return b""if not oN else None
 qG=[];pos=0
 for idx,ln in enumerate(oN):
  sO=body[pos:pos+ln]
  if len(sO)!=ln:
   return None
  pos+=ln;qG.append(sO)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qG:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qG)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eb(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cY(m,mode)
   if mode in fv:
    value=int(digits,5)
   elif mode in bw:
    value=int(digits,4)
   elif mode in bG:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bX:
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
 back=bytes(out);again,_c,_s,_l=cE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def i3(seq,line_size=64,alphabet_mode="primary",iZ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=eP(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oP,quaternary_digit_count,x_count,
  octal_digit_count,kB,ka,pd,lr,
  max_line_len,mean_line_len,nt,pB,sk,
  total_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oP,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nt,
  "other_body_chars":8*sk,"line_crlfs":8*len(eol)*pd,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rD else 8*
  len(kl),"footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=cm(iB,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"quinary",data_mode,n,8*len(kr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oP),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ka),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nt),("digit_distribution",pB),("other_body_chars",
  sk),("body_chars",l5),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"quinary_text":text,"escape_chars":kB,
  "quinary_data":payload,"quinary_encoded":s0}
def dP(seq,line_size=64,alphabet_mode="primary",
 iZ="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hP(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n1(v))if v else 0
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
  pE=(data_bits+7)//8;data_bytes=dict_bytes+pE
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pE*8-data_bits)).to_bytes(pE,"big")if pE else b""
  else:
   sym=bytes(pE)
  payload=dictionary+sym;byte_pad=pE*8-data_bits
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
  kt=(f"-----begin {member_name}-----")
  kl=(f"-----end {member_name}-----")
 else:
  kt=(f"-----BEGIN {member_name}-----")
  kl=(f"-----END {member_name}-----")
 kr=kt.encode()+eol;kj=kl.encode()+eol
 s0,l5,stats,lines=cj(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,quadragesary_digit_count,oP,
  enneatriacontary_digit_count,x_count,octal_digit_count,kB,
  ka,pd,lr,max_line_len,mean_line_len,nt,
  pB,sk,total_digit_count)=stats
 pa=len(lines)
 rD=container_mode in("no_header_footer","header_footer_excluded")
 ms=b""if rD else kr
 mt=b""if rD else kj;body=s0+(eol if lines else b"")
 text=ms+body+mt
 split={"header":0 if rD else 8*len(kt),"header_crlf":0 if
  rD else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "quadragesary_digit_chars":8*quadragesary_digit_count,"backslash_chars"
  :8*oP,"enneatriacontary_digit_chars":8*
  enneatriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nt,"other_body_chars":8*
  sk,"line_crlfs":8*len(eol)*pd,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rD else 8*len(kl),
  "footer_crlf":0 if rD else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i1=data_bits;kq=total-i1;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rD:
   if not raw.startswith(kr):
    ok=False
   raw=raw[len(kr):]
   if not raw.endswith(kj):
    ok=False
   raw=raw[:len(raw)-len(kj)]if kj else raw
  iB=raw
  if iB!=body:
   ok=False
  i0=bx(iB,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i0 is None:
   ok=False;i0=b""
  me=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i0)!=me:
   ok=False
  if alphabet_mode=="check":
   if len(i0)<4:
    ok=False;i0=b""
   else:
    body,chk=(i0[:-4],i0[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i0=body
  if i0!=payload:
   ok=False
  if len(i0)!=data_bytes:
   ok=False
  fork=i0
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l4=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l4+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l4))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pg=((0,n,"icosididary",data_mode,n,8*len(kr),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pa,len(kr),l5,pd,byte_pad,len
  (text),l5,pa,kB,len(kj),len(
  kj),len(text),line_size,data_mode,len(kr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kt.encode()),tuple(kl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kr)),("data_bytes",data_bytes),("lines",
  pa),("encoded_chars",l5),("line_breaks",pd),(
  "escape_count",kB),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("quadragesary_digit_count",quadragesary_digit_count),(
  "backslase_count",oP),("enneatriacontary_digit_count",
  enneatriacontary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ka),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nt),("digit_distribution",pB),("other_body_chars",
  sk),("body_chars",l5),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kq,"preamble":kq,
  "payload":i1,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pg,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pd,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pd,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pd,"archive_pad_bytes":pd,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pa,l5,pd,l5),
  "trailer_hex":(tuple(kj),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kr),"main_block":len
  (kr),"file_block":len(kr),"archive_block_bytes":len(
  kr)+len(kj),"dir_offset":len(kr),
  "dir_length":pa,"offsets":(len(kr),),"header_bytes":
  kr,"quadragesary_text":text,"escape_chars":kB,
  "quadragesary_data":payload,"quadragesary_encoded":s0}
def cv(ids):
 key=tuple(ids)
 if key in fu:
  return fu[key]
 result=a2(list(ids));fu[key]=result
 return result
def a2(ids):
 freq=km(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eu(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=dP(ids)
 bS=float(dP(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 b5=float(dP(ids,alphabet_mode=
  "octatriacontesc")["total"])
 bT=float(dP(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 b4=float(dP(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 bU=float(dP(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 bV=float(dP(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cw=float(dP(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cJ=float(dP(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cq=float(dP(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dT=float(dP(ids,alphabet_mode=
  "triacontesc")["total"])
 c9=float(dP(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dM=float(dP(ids,alphabet_mode=
  "octaicosesc")["total"])
 db=float(dP(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dH=float(dP(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dd=float(dP(ids,alphabet_mode=
  "pentaicosesc")["total"])
 ct=float(dP(ids,alphabet_mode=
  "icositetresc")["total"])
 dc=float(dP(ids,alphabet_mode=
  "icositriesc")["total"])
 dI=float(dP(ids,alphabet_mode=
  "icosididesc")["total"])
 dJ=float(dP(ids,alphabet_mode=
  "icosihenesc")["total"])
 g1=float(dP(ids,alphabet_mode="icosaesc")[
  "total"])
 dx=float(dP(ids,alphabet_mode="enneaesc")[
  "total"])
 es=float(dP(ids,alphabet_mode="octaesc")[
  "total"])
 dF=float(dP(ids,alphabet_mode="heptaesc")[
  "total"])
 el=float(dP(ids,alphabet_mode="hexaesc")[
  "total"])
 dN=float(dP(ids,alphabet_mode="pentaesc")[
  "total"])
 dS=float(dP(ids,alphabet_mode="tetraesc")[
  "total"])
 fk=float(dP(ids,alphabet_mode="triesc")[
  "total"])
 e6=float(dP(ids,alphabet_mode="duoesc")[
  "total"])
 gl=float(dP(ids,alphabet_mode="unesc")[
  "total"])
 iV=float(dP(ids,alphabet_mode="nonesc")["total"
  ])
 f8=float(dP(ids,alphabet_mode="octesc")[
  "total"])
 fj=float(dP(ids,alphabet_mode="septesc")[
  "total"])
 i6=float(dP(ids,alphabet_mode="senesc")["total"
  ])
 hd=float(i3(ids)["total"])
 ev=float(fh(ids)["total"])
 hm=float(je(ids)["total"])
 gM=float(iu(ids)["total"])
 ih=float(jT(ids)["total"])
 oE=float(q5(ids)["total"]);kH=float(nc(ids)["total"])
 kX=float(no(ids)["total"])
 kL=float(nj(ids)["total"]);ra=float(tf(ids)["total"])
 ob=float(qK(ids)["total"]);mE=float(oC(ids)["total"])
 nx=float(pL(ids)["total"]);nB=float(pN(ids)["total"])
 nh=float(pl(ids)["total"]);pf=float(rP(ids)["total"])
 rT=float(tI(ids)["total"]);ic=float(jQ(ids)["total"])
 pT=float(sv(ids)["total"])
 h7=float(jL(ids)["total"])
 h9=float(jN(ids)["total"])
 h8=float(jM(ids)["total"])
 ib=float(jP(ids)["total"])
 h5=float(jJ(ids)["total"])
 h6=float(jK(ids)["total"])
 ia=float(jO(ids)["total"])
 nF=float(pS(ids)["total"]);pR=float(ss(ids)["total"])
 pO=float(sp(ids)["total"]);oG=float(q7(ids)["total"])
 oF=float(q6(ids)["total"]);oA=float(q3(ids)["total"])
 pP=float(sq(ids)["total"]);pe=float(rO(ids)["total"])
 pY=float(sy(ids)["total"]);nT=float(qv(ids)["total"])
 oM=float(ri(ids)["total"]);nU=float(qw(ids)["total"])
 n0=float(qC(ids)["total"]);pp=float(rU(ids)["total"])
 qu=float(sG(ids)["total"]);l3=float(oa(ids)["total"])
 pH=float(sj(ids)["total"])
 i7=float(kV(ids)["total"])
 pW=float(sx(ids)["total"]);nG=float(pX(ids)["total"])
 mw=float(oB(ids)["total"]);su=float(ue(ids)["total"])
 jZ=float(lO(ids)["total"]);o1=float(rw(ids)["total"])
 fV=float(gI(ids,0.5)[0])if n else 0.0
 kD=float(mT(ids)["total"])
 mU=float(oZ(ids)["total"]);mR=float(oW(ids)["total"])
 oV=float(rr(ids)["total"]);mS=float(oX(ids)["total"])
 oY=float(ru(ids)["total"])
 ja=float(k0(ids)["total"])
 oU=float(ro(ids)["total"]);nH=float(pZ(ids)["total"])
 ij=float(jY(ids)["total"])
 gN=float(iw(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sY=l8(ids)
 pm_c=tD(ids);gol=ko(ids);rans_c=po(ids);tans_c=pG(ids)
 oL,_,_=iH(freq)
 mF=float(sum(f*oL[x]for x,f in freq.items()))
 hj=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tg=n*h_bits;_,rq=tk(ids);bwt=qB(ids);ppm=rR(ids)
 ctw=qL(ids);rep=gc(ids);dmc=qR(ids)
 mV=float(o0(ids)["total"])
 iX=[("quadragesary",b_lz),("enneatriacontary",
  bS),("octatriacontary",b5),(
  "heptatriacontary",bT),("hexatriacontary",
  b4),("pentatriacontary",bU),(
  "tetratriacontary",bV),("tritriacontary",
  cw),("dotriacontary",cJ),(
  "hentriacontary",cq),("triacontary",dT
  ),("enneaicosary",c9),("octaicosary",dM)
  ,("heptaicosary",db),("hexaicosary",dH),
  ("pentaicosary",dd),("icositetradary",
  ct),("icositridary",dc),(
  "icosididary",dI),("icosihenary",dJ),(
  "icosary",g1),("enneadecary",dx),(
  "octodecary",es),("heptadecary",dF),(
  "hexadecary",el),("pentadecary",dN),(
  "tetradecary",dS),("tridecary",fk),(
  "duodecary",e6),("undecary",gl),("nonary",
  iV),("octonary",f8),("septenary",fj)
  ,("senary",i6),("quinary",hd),("quaternary",
  ev),("ternary",hm),("decimal",gM),(
  "binary",ih),("hex",oE),("octal",kH),("shell"
  ,kX),("regex",kL),("js",ra),("css",ob),(
  "hent",mE),("uesc",nx),("utf7",nB),("puny",
  nh),("pct",pf),("qp",rT),("base91",ic),(
  "z85",pT),("base45",h7),("base62",h9),(
  "base58",h8),("base85",ib),("base16",h5),
  ("base32",h6),("base64",ia),("yenc",nF),(
  "xxe",pR),("uue",pO),("hqx",oG),("hog",oF),
  ("grp",oA),("wad",pP),("pak",pe),("zoo",pY)
  ,("arc",nT),("lha",oM),("arj",nU),("cab",n0
  ),("rar",pp),("ar",qu),("cpio",l3),("tar",
  pH),("7z",i7),("zip",pW),("zlib",nG),(
  "gzip",mw),("xz",su),("bzip2",jZ),("lzx",
  o1),("lznt1",kD),("lzrw",mU),("lzjb",mR
  ),("lzf",oV),("lzma",mS),("lzo",oY),("snappy",
  ja),("lz4",oU),("zstd",nH),("brotli",
  ij),("deflate",gN),("lzss",mV),("lzw",
  float(rv(ids)["total"])),("lz77",mV),("adaptive_huffman",
  float(gJ(ids))),("elias_delta",float(sY["totals"][
  "delta"])),("elias_gamma",float(sY["totals"]["gamma"])),(
  "elias_omega",float(sY["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",mF),
  ("shannon_length",hj),("fixed_length",float(n*n1(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",tg),(
  "arithmetic_terminated",tg+2 if n else 0.0),("adaptive_arithmetic"
  ,fV),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",rq)]
 j2=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iX)
 elems=core["elements"];counts=core["counts"];oR=counts.get("literal",0)
 rep_n=0;mf=0;t1=oR;iP=core["archive_blocks"]
 gj=core["extra_n"];sL=core["chunks"]
 def pD(vals):
  return(r12(ts(vals)),r12(o6(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tE(vals)))
 def og(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lW(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rk=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 ti=sorted(rk,key=lambda r:(-r[1],repr(r[0])))[:10]
 mN=sorted(rk,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=n1(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nq=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),("quadragesary_digit_chars",
  split["quadragesary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("enneatriacontary_digit_chars",split[
  "enneatriacontary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 tU=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];j0=[e[6]for e in elems]
 hc=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tg),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),t1,oR,rep_n,mf,sL,
  iP,gj,n,r12(ratio(t1,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mf,t1)),pD(ml_vals),pD(of_vals)
  ,pD(j0),og(ml_vals),og(of_vals),og
  (core["rep_slots"]),og([e[2]for e in elems]),nq,(core[
  "wlit"],core["chunk_size"],core["window"]),(sL,iP,
  gj),(t1,sL,n),tuple(ti),tuple(mN),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tU,lW((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lW((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sL,sL),("header_block",iP,sL),(
  "extra_block",gj,sL),("token",t1,t1),(
  "literal",oR,t1),("rep_match",rep_n,t1),(
  "explicit_match",mf,t1),("match",rep_n+mf,t1)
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
 k3=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kJ,prev=[],None
 for k in ks:
  pc=dP(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sU=(0.0,)*6
  else:
   sU=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kJ.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sU);prev=vals
 de=(hc,j2,k3,tuple(
  kJ))
 primary=per_token
 def k4(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=dP(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lP(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jg=[k4("line_76",line_size=76),k4("line_72",
  line_size=72),k4("no_wrapping",line_size=0),k4(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),k4
  ("minimal_quadragesary",alphabet_mode="minimal"),k4(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),k4
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),k4(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),k4
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),k4(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),k4
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  k4("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  k4("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  k4("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  k4("triacontary_escape",alphabet_mode="triacontesc"),
  k4("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  k4("octaicosary_escape",alphabet_mode="octaicosesc"),
  k4("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  k4("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  k4("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  k4("icositetradary_escape",alphabet_mode="icositetresc"),
  k4("icositridary_escape",alphabet_mode="icositriesc"),
  k4("icosididary_escape",alphabet_mode="icosididesc"),
  k4("icosihenary_escape",alphabet_mode="icosihenesc"),
  k4("icosary_escape",alphabet_mode="icosaesc"),k4(
  "enneadecary_escape",alphabet_mode="enneaesc"),k4(
  "octodecary_escape",alphabet_mode="octaesc"),k4(
  "heptadecary_escape",alphabet_mode="heptaesc"),k4(
  "hexadecary_escape",alphabet_mode="hexaesc"),k4(
  "pentadecary_escape",alphabet_mode="pentaesc"),k4(
  "tetradecary_escape",alphabet_mode="tetraesc"),k4(
  "tridecary_escape",alphabet_mode="triesc"),k4(
  "duodecary_escape",alphabet_mode="duoesc"),k4(
  "undecary_escape",alphabet_mode="unesc"),k4("nonary_escape",
  alphabet_mode="nonesc"),k4("octonary_escape",alphabet_mode=
  "octesc"),k4("septenary_escape",alphabet_mode="septesc"),
  k4("senary_escape",alphabet_mode="senesc"),k4(
  "quinary_escape",alphabet_mode="quinesc"),k4(
  "quaternary_escape",alphabet_mode="quatesc"),k4(
  "ternary_escape",alphabet_mode="ternesc"),k4("decimal_escape",
  alphabet_mode="descesc"),k4("decimal_entity",alphabet_mode=
  "dent"),k4("binary_escape",alphabet_mode="binesc"),k4
  ("hex_escape",alphabet_mode="hexesc"),k4("octal_escape",
  alphabet_mode="octalesc"),k4("shell_escape",alphabet_mode=
  "shellesc"),k4("regex_escape",alphabet_mode="regexesc"),
  k4("js_escape",alphabet_mode="jsesc"),k4("css_escape"
  ,alphabet_mode="cssesc"),k4("html_entity",alphabet_mode="hent"
  ),k4("chr_printable",alphabet_mode="chrprint"),k4(
  "checksum_double_sha256",alphabet_mode="check"),k4("lf",
  line_mode="lf"),k4("longer_label",label_mode="longer"),
  k4("no_header_footer",container_mode="no_header_footer"),
  k4("header_footer_excluded",container_mode=
  "header_footer_excluded"),k4("crlfs_excluded",container_mode=
  "crlfs_excluded"),k4("container_excluded",container_mode=
  "data_only"),k4("data_8bit",data_mode="byte8"),k4(
  "data_utf8_newline",data_mode="utf8"),k4("data_dictionary",
  data_mode="dictionary"),k4("reversed",list(reversed(ids))),
  k4("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),k4("hapax_removed",[x for x in ids if x not in hapax]),
  k4("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jg.append(k4(f"cap_{cap_k}_overflow",lP(
   cap_k)))
 half=n//2
 tz=[k4("first_half",ids[:half]),k4("second_half",
  ids[half:]),k4("even_positions",ids[1::2]),k4(
  "odd_positions",ids[0::2])]
 if hapax:
  oj=hP(hapax)[0];qS=[x for x in ids if x!=oj]
 else:
  qS=list(ids)
 sW=[]
 for x in ids:
  sW.append(x)
  if x in hapax:
   sW.append(x)
 kT=[k4("drop_one_hapax_type",qS),k4(
  "duplicate_hapax",sW)]
 variants=(tuple(jg),tuple(tz),tuple(kT))
 sgt=tW(freq)if n else{"h":0.0,"p0":0.0}
 sc=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nl(freq)[0];katz_h=iJ(freq)[0];jm_h=mb(jm_qs(freqs))
 kn_h,mkn_h,_=mK(freq);wb_h,pQ,_=nD(freq)
 s3,r3,sd_b=e1(ids);huff_l=ratio(mF,n)
 py=ratio(hj,n);s6=float(n1(v))if v>1 else 0.0
 jE=(gI(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rq,n)
 lz_c=len(mQ(ids)["phrases"]);tm=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tF=ratio(sum(ppm["escape_counts"].values()),n)
 s3=[("quadragesary",ratio(b_lz,n)*ln2),("enneatriacontary",ratio(
  bS,n)*ln2),("octatriacontary",ratio(
  b5,n)*ln2),("heptatriacontary",ratio(
  bT,n)*ln2),("hexatriacontary",ratio(
  b4,n)*ln2),("pentatriacontary",ratio(
  bU,n)*ln2),("tetratriacontary",ratio(
  bV,n)*ln2),("tritriacontary",ratio(
  cw,n)*ln2),("dotriacontary",ratio(cJ
  ,n)*ln2),("hentriacontary",ratio(cq,n)*ln2),(
  "triacontary",ratio(dT,n)*ln2),("enneaicosary",ratio(
  c9,n)*ln2),("octaicosary",ratio(dM,n)*
  ln2),("heptaicosary",ratio(db,n)*ln2),("hexaicosary",
  ratio(dH,n)*ln2),("pentaicosary",ratio(
  dd,n)*ln2),("icositetradary",ratio(ct
  ,n)*ln2),("icositridary",ratio(dc,n)*ln2),(
  "icosididary",ratio(dI,n)*ln2),("icosihenary",ratio(
  dJ,n)*ln2),("icosary",ratio(g1,n)*ln2),(
  "enneadecary",ratio(dx,n)*ln2),("octodecary",ratio(
  es,n)*ln2),("heptadecary",ratio(dF,n)*ln2)
  ,("hexadecary",ratio(el,n)*ln2),("pentadecary",ratio(
  dN,n)*ln2),("tetradecary",ratio(dS,n)*ln2
  ),("tridecary",ratio(fk,n)*ln2),("duodecary",ratio(
  e6,n)*ln2),("undecary",ratio(gl,n)*ln2),(
  "nonary",ratio(iV,n)*ln2),("octonary",ratio(f8,n)
  *ln2),("septenary",ratio(fj,n)*ln2),("senary",ratio(
  i6,n)*ln2),("quinary",ratio(hd,n)*ln2),(
  "quaternary",ratio(ev,n)*ln2),("ternary",ratio(
  hm,n)*ln2),("decimal",ratio(gM,n)*ln2),("binary",
  ratio(ih,n)*ln2),("hex",ratio(oE,n)*ln2),("octal",
  ratio(kH,n)*ln2),("shell",ratio(kX,n)*ln2),("regex",
  ratio(kL,n)*ln2),("js",ratio(ra,n)*ln2),("css",ratio(
  ob,n)*ln2),("hent",ratio(mE,n)*ln2),("uesc",ratio(
  nx,n)*ln2),("utf7",ratio(nB,n)*ln2),("puny",ratio(
  nh,n)*ln2),("pct",ratio(pf,n)*ln2),("qp",ratio(rT,
  n)*ln2),("base91",ratio(ic,n)*ln2),("z85",ratio(pT,n)*
  ln2),("base45",ratio(h7,n)*ln2),("base62",ratio(h9,
  n)*ln2),("base58",ratio(h8,n)*ln2),("base85",ratio(
  ib,n)*ln2),("base16",ratio(h5,n)*ln2),("base32",
  ratio(h6,n)*ln2),("base64",ratio(ia,n)*ln2),("yenc"
  ,ratio(nF,n)*ln2),("xxe",ratio(pR,n)*ln2),("uue",ratio(
  pO,n)*ln2),("hqx",ratio(oG,n)*ln2),("hog",ratio(oF
  ,n)*ln2),("grp",ratio(oA,n)*ln2),("wad",ratio(pP,n)*ln2),
  ("pak",ratio(pe,n)*ln2),("zoo",ratio(pY,n)*ln2),("arc",
  ratio(nT,n)*ln2),("lha",ratio(oM,n)*ln2),("arj",ratio(
  nU,n)*ln2),("cab",ratio(n0,n)*ln2),("rar",ratio(pp
  ,n)*ln2),("ar",ratio(qu,n)*ln2),("cpio",ratio(l3,n)*ln2),
  ("tar",ratio(pH,n)*ln2),("7z",ratio(i7,n)*ln2),("zip",
  ratio(pW,n)*ln2),("zlib",ratio(nG,n)*ln2),("gzip",ratio(
  mw,n)*ln2),("xz",ratio(su,n)*ln2),("bzip2",ratio(
  jZ,n)*ln2),("lzx",ratio(o1,n)*ln2),("lznt1",ratio(
  kD,n)*ln2),("lzrw",ratio(mU,n)*ln2),("lzjb",ratio(
  mR,n)*ln2),("lzf",ratio(oV,n)*ln2),("lzma",ratio(
  mS,n)*ln2),("lzo",ratio(oY,n)*ln2),("snappy",ratio(
  ja,n)*ln2),("lz4",ratio(oU,n)*ln2),("zstd",ratio(
  nH,n)*ln2),("brotli",ratio(ij,n)*ln2),("deflate",
  ratio(gN,n)*ln2),("lzss",ratio(mV,n)*ln2),("lzw",
  ratio(rv(ids)["total"],n)*ln2),("lz77",ratio(mV,n)*ln2),(
  "adaptive_huffman",ratio(gJ(ids),n)*ln2),("elias_delta",
  ratio(sY["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sY[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sY["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tF),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tm),(
  "huffman",huff_l*ln2),("shannon_length",py*ln2),("fixed_length",
  s6*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tg+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jE*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sc),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pQ),("perks",ix(freqs,ratio(1,v))[0]),("laplace",
  ix(freqs,1.0)[0]),("jeffreys",ix(freqs,0.5)[0]),(
  "wolpert_wolf",ix(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tx(freqs)["primary"])]+s3
 ni={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tV=sd_b/ln2;entropy_comp=[]
 for label,val in s3:
  val_b=val if label in ni else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tV)),r12(ratio(val_b-per_token,tV))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in r3]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qM=oc=sR=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qM+=ratio(count,v)
  oc+=ratio(k*count,n)
  oy=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sR+=oy
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rp=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rp
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qM),r12(oc),r12(oy),r12(sR),r12(rp),r12
   (cum_lz),r12(ts([occ_lengths[i]for i in idx])),r12(ts([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sR+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(ts([occ_lengths[i
  ]for i in gt_idx])),r12(ts([first_pos[x]for x in gt]))))
 n9=(h_bits,per_token)
 iy=hP(x for x,f in freq.items()if f>=3);per_id=[]
 tK,tJ={},{}
 for ident in iy:
  f=freq[ident];p=ratio(f,n);pw= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tA=list(ids);tA.remove(ident)
  sn=[x for x in ids if x!=ident]
  def leave(seq):
   r9=km(seq)
   hb=(eu(r9)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(dP(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,n9):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rI=leave(tA);typ,sm=leave(sn)
  tK[ident]=sm[1]-n9[1];tJ[ident]=rI[1]-n9[1]
  lJ=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pw),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lJ),r12(ratio(lJ,b_lz)))+occ+typ)
 if iy:
  nW=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sH=[hP(x for x in iy if test(tK[x]))for
   test in nW]
  on=sorted(iy,key=lambda x:(-freq[x],repr(x)))
  qT=sorted(iy,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tK[x]),r12(tJ[x])
    )
  eligible=(len(iy),stats4([tK[x]for x in iy]),
   stats4([tJ[x]for x in iy]),[(len(bd),bd)for bd in
   sH],[entry(x)for x in on[:10]],[entry(x)for x in qT[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(o6(vals)),r12(tE(vals))]
  bands={"above_mean":hP(x for x,f in freq.items()if f*v>n),
   "at_mean":hP(x for x,f in freq.items()if f*v==n),
   "below_mean":hP(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"quadragesary":de,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nw(ids):
 freq=km(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oh():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def j6():
 out=[]
 for text in oh():
  out+=re.findall(r"analyze_results identifier-quadragesary-escape",text,
   flags=re.IGNORECASE)
 return out
def e5():
 return sum(len(re.findall(r"identifier-quadragesary-escape",t,flags=re.
  IGNORECASE))for t in oh())
def test_analyze_results_identifier_quadragesary_escape_total():
 ids=dL();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_quadragesary_escape_maximum():
 ids=dL()
 assert max(km(ids).values())==EXPECTED_MAX_FREQUENCY
 assert h4(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_quadragesary_escape_minimum():
 ids=dL()
 assert min(km(ids).values())==EXPECTED_MIN_FREQUENCY
 assert h4(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_quadragesary_escape_plugin():
 tH=cv(dL())
 assert tH["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_quadragesary_escape_primary():
 tH=cv(dL())
 assert tH["quadragesary"]==EXPECTED_QUADRAGESARY
 assert tH["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_QUADRAGESARY[0]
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
  "quadragesary_digit_chars","backslash_chars",
  "enneatriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==40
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_QUADRAGESARY[1])==119
 assert EXPECTED_QUADRAGESARY[1][0][0]=="quadragesary"
 assert EXPECTED_QUADRAGESARY[1][1][0]=="enneatriacontary"
 assert EXPECTED_QUADRAGESARY[1][2][0]=="octatriacontary"
 assert EXPECTED_QUADRAGESARY[1][3][0]=="heptatriacontary"
 assert EXPECTED_QUADRAGESARY[1][4][0]=="hexatriacontary"
 assert EXPECTED_QUADRAGESARY[1][5][0]=="pentatriacontary"
 assert EXPECTED_QUADRAGESARY[1][6][0]=="tetratriacontary"
 assert EXPECTED_QUADRAGESARY[1][7][0]=="tritriacontary"
 assert EXPECTED_QUADRAGESARY[1][8][0]=="dotriacontary"
 assert EXPECTED_QUADRAGESARY[1][9][0]=="hentriacontary"
 assert EXPECTED_QUADRAGESARY[1][10][0]=="triacontary"
 assert EXPECTED_QUADRAGESARY[1][11][0]=="enneaicosary"
 assert EXPECTED_QUADRAGESARY[1][12][0]=="octaicosary"
 assert EXPECTED_QUADRAGESARY[1][13][0]=="heptaicosary"
 assert EXPECTED_QUADRAGESARY[1][14][0]=="hexaicosary"
 assert EXPECTED_QUADRAGESARY[1][15][0]=="pentaicosary"
 assert EXPECTED_QUADRAGESARY[1][16][0]=="icositetradary"
 assert EXPECTED_QUADRAGESARY[1][17][0]=="icositridary"
 assert EXPECTED_QUADRAGESARY[1][18][0]=="icosididary"
 assert EXPECTED_QUADRAGESARY[1][19][0]=="icosihenary"
 assert EXPECTED_QUADRAGESARY[1][20][0]=="icosary"
 assert EXPECTED_QUADRAGESARY[1][21][0]=="enneadecary"
 assert EXPECTED_QUADRAGESARY[1][22][0]=="octodecary"
 assert EXPECTED_QUADRAGESARY[1][23][0]=="heptadecary"
 assert EXPECTED_QUADRAGESARY[1][24][0]=="hexadecary"
 assert EXPECTED_QUADRAGESARY[1][25][0]=="pentadecary"
 assert EXPECTED_QUADRAGESARY[1][26][0]=="tetradecary"
 assert EXPECTED_QUADRAGESARY[1][27][0]=="tridecary"
 assert EXPECTED_QUADRAGESARY[1][28][0]=="duodecary"
 assert EXPECTED_QUADRAGESARY[1][29][0]=="undecary"
 assert EXPECTED_QUADRAGESARY[1][30][0]=="nonary"
 assert EXPECTED_QUADRAGESARY[1][31][0]=="octonary"
 assert EXPECTED_QUADRAGESARY[1][32][0]=="septenary"
 assert EXPECTED_QUADRAGESARY[1][33][0]=="senary"
 assert EXPECTED_QUADRAGESARY[1][34][0]=="quinary"
 assert EXPECTED_QUADRAGESARY[1][35][0]=="quaternary"
 assert EXPECTED_QUADRAGESARY[1][36][0]=="ternary"
 assert EXPECTED_QUADRAGESARY[1][37][0]=="decimal"
 assert EXPECTED_QUADRAGESARY[1][38][0]=="binary"
 assert EXPECTED_QUADRAGESARY[1][39][0]=="hex"
 assert EXPECTED_QUADRAGESARY[1][40][0]=="octal"
 assert EXPECTED_QUADRAGESARY[1][41][0]=="shell"
 assert EXPECTED_QUADRAGESARY[1][42][0]=="regex"
 assert EXPECTED_QUADRAGESARY[1][43][0]=="js"
 assert EXPECTED_QUADRAGESARY[1][44][0]=="css"
 assert EXPECTED_QUADRAGESARY[1][45][0]=="hent"
 assert EXPECTED_QUADRAGESARY[1][46][0]=="uesc"
 assert EXPECTED_QUADRAGESARY[1][47][0]=="utf7"
 assert EXPECTED_QUADRAGESARY[1][48][0]=="puny"
 assert EXPECTED_QUADRAGESARY[1][49][0]=="pct"
 assert EXPECTED_QUADRAGESARY[1][50][0]=="qp"
 assert EXPECTED_QUADRAGESARY[1][51][0]=="base91"
 assert EXPECTED_QUADRAGESARY[1][52][0]=="z85"
 assert EXPECTED_QUADRAGESARY[1][53][0]=="base45"
 assert EXPECTED_QUADRAGESARY[1][54][0]=="base62"
 assert EXPECTED_QUADRAGESARY[1][55][0]=="base58"
 assert EXPECTED_QUADRAGESARY[1][56][0]=="base85"
 assert EXPECTED_QUADRAGESARY[1][57][0]=="base16"
 assert EXPECTED_QUADRAGESARY[1][58][0]=="base32"
 assert EXPECTED_QUADRAGESARY[1][59][0]=="base64"
 assert EXPECTED_QUADRAGESARY[1][60][0]=="yenc"
 assert EXPECTED_QUADRAGESARY[1][61][0]=="xxe"
 assert EXPECTED_QUADRAGESARY[1][62][0]=="uue"
 assert EXPECTED_QUADRAGESARY[1][63][0]=="hqx"
 assert EXPECTED_QUADRAGESARY[1][64][0]=="hog"
 assert EXPECTED_QUADRAGESARY[1][65][0]=="grp"
 assert EXPECTED_QUADRAGESARY[1][66][0]=="wad"
 assert EXPECTED_QUADRAGESARY[1][67][0]=="pak"
 assert EXPECTED_QUADRAGESARY[1][68][0]=="zoo"
 assert EXPECTED_QUADRAGESARY[1][69][0]=="arc"
 assert EXPECTED_QUADRAGESARY[1][70][0]=="lha"
 assert EXPECTED_QUADRAGESARY[1][71][0]=="arj"
 assert EXPECTED_QUADRAGESARY[1][72][0]=="cab"
 assert EXPECTED_QUADRAGESARY[1][73][0]=="rar"
 assert EXPECTED_QUADRAGESARY[1][74][0]=="ar"
 assert EXPECTED_QUADRAGESARY[1][75][0]=="cpio"
 assert EXPECTED_QUADRAGESARY[1][76][0]=="tar"
 assert EXPECTED_QUADRAGESARY[1][77][0]=="7z"
 assert EXPECTED_QUADRAGESARY[1][78][0]=="zip"
 assert EXPECTED_QUADRAGESARY[1][79][0]=="zlib"
 assert EXPECTED_QUADRAGESARY[1][80][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="quadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="enneatriacontary_digit_count"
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
 assert EXPECTED_QUADRAGESARY[1][81][0]=="xz"
 for row in EXPECTED_QUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_QUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_quadragesary_escape_prefix():
 rows=EXPECTED_QUADRAGESARY[3];prim=EXPECTED_QUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_quadragesary_escape_variants():
 tH=cv(dL())
 assert tH["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==69
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_quadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_quadragesary_escape_comp():
 tH=cv(dL())
 assert tH["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==152
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["quadragesary",
  "enneatriacontary","octatriacontary","heptatriacontary",
  "hexatriacontary","pentatriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tH["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tH["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_quadragesary_escape_spectrum():
 tH=cv(dL())
 assert tH["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_quadragesary_escape_eligible():
 tH=cv(dL())
 assert tH["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_quadragesary_escape_elig_ids():
 qy=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qy+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qy)==EXPECTED_ELIGIBLE[0]
 assert len(set(qy))==len(qy);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qy);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_quadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qA=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qA==sorted(qA)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_quadragesary_escape_summary():
 tH=cv(dL())
 assert tH["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_quadragesary_escape_bands():
 tH=cv(dL())
 assert tH["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_quadragesary_escape_top_shares():
 ids=dL();assert nw(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_quadragesary_escape_top10():
 freq=km(dL())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_quadragesary_escape_bottom10():
 freq=km(dL())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_quadragesary_escape_dist():
 freq=km(dL())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_quadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sV(1)+gamma)<1e-9
 assert abs(sl(1)-math.pi**2/6)<1e-9;assert f5(5)=="00101"
 assert f1(5)=="01101";assert f9(4)=="101000"
 assert cS(1)==[0];assert cS(2)==[1]
 assert cS(3)==[0,0];assert cS(4)==[1,0]
 assert eY(0)==8
 assert cj(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0
  ,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert cj(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert cj(b"Hello","primary",64,b"\r\n")[0]==b"\\x1W\\x2L\\x2S"b"\\x2S\\x2V"
 assert cj(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x6F"
 assert cj(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\x0\\x1\\xA\\x6F"
 assert cj(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]==b"\\a00\\a9C"
 assert bx(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\a9D\r\n","heptaicosesc",64,b"\r\n",
  [4])is None
 assert cj(b"\x00\xff","enneatriacontesc",64,b"\r\n")[0
  ]==b"\\x00\\x6L"
 assert bx(b"\\x00\\x6L\r\n","enneatriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\x6M\r\n","enneatriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","octatriacontesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6R"
 assert bx(b"\\x00\\x6R\r\n","octatriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","heptatriacontesc",64,b"\r\n")[0
  ]==b"\\x00\\x6X"
 assert bx(b"\\x00\\x6X\r\n","heptatriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","hexatriacontesc",64,b"\r\n")[0]\
  ==b"\\x00\\x73"
 assert bx(b"\\x00\\x73\r\n","hexatriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","pentatriacontesc",64,b"\r\n")[0
  ]==b"\\x00\\x7A"
 assert bx(b"\\x00\\x7A\r\n","pentatriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","tetratriacontesc",64,b"\r\n")[0
  ]==b"\\v00\\v7H"
 assert bx(b"\\v00\\v7H\r\n","tetratriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","tritriacontesc",64,b"\r\n")[0]\
  ==b"\\b00\\b7O"
 assert bx(b"\\b00\\b7O\r\n","tritriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","dotriacontesc",64,b"\r\n")[0]==b"\\r00\\r7V"
 assert bx(b"\\r00\\r7V\r\n","dotriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\r80\r\n","dotriacontesc",64,b"\r\n"
  ,[4])is None
 assert cj(b"\x00\xff","hentriacontesc",64,b"\r\n")[0]\
  ==b"\\f00\\f87"
 assert bx(b"\\f00\\f87\r\n","hentriacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert cj(b"\x00\xff","triacontesc",64,b"\r\n")[0]==b"\\m00\\m8F"
 assert bx(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\m8G\r\n","triacontesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]==b"\\l00\\l8N"
 assert bx(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\l8O\r\n","enneaicosesc",64,b"\r\n",
  [4])is None
 assert cj(b"\x00\xff","octaicosesc",64,b"\r\n")[0]==b"\\j00\\j93"
 assert bx(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\j94\r\n","octaicosesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert bx(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\z9M\r\n","hexaicosesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert bx(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\yA6\r\n","pentaicosesc",64,b"\r\n",
  [4])is None
 assert cj(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert bx(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\kB0\r\n","icositetresc",64,b"\r\n",
  [4])is None
 assert cj(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert bx(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\gB3\r\n","icositriesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert bx(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\vBE\r\n","icosididesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert bx(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bx(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[
  4])is None
 assert cj(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bx(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert bx(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert cj(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bx(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert bx(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert cj(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bx(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert bx(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert cj(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bx(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert bx(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert cj(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bx(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert bx(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert cj(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bx(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bx(b"\\p121\r\n","pentaesc",64,b"\r\n",[5]
  )is None
 assert cj(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bx(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bx(b"\\q144\r\n","tetraesc",64,b"\r\n",[5]
  )is None
 assert cj(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bx(b"\\t000\\t168\r\n","triesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert bx(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert cj(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert cj(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert cj(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert cj(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert cj(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert cj(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert cj(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\x2C\\x00"
 assert bx(b"\\x00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert bx(b"\\x1W\\x2L\r\n","primary",64,b"\r\n",
  [8])==b"He"
 assert bx(b"\\x6F\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert bx(b"\\x0a\r\n","primary",64,b"\r\n",[4])\
  ==b"$"
 assert bx(b"\\x0b\r\n","primary",64,b"\r\n",[4])\
  ==b"%"
 assert bx(b"\\x0c\r\n","primary",64,b"\r\n",[4])\
  ==b"&"
 assert bx(b"\\x0d\r\n","primary",64,b"\r\n",[4])\
  ==b"'"
 assert bx(b"\\x0e\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0f\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0g\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0h\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0i\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0j\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0k\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0l\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0m\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0n\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0o\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0p\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0q\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0r\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0s\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0t\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0u\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0v\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0w\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0x\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0y\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0z\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x6G\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\xdd\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"\\x0Z\r\n","primary",64,b"\r\n",[4])\
  ==b"#"
 assert bx(b"\\v00\r\n","primary",64,b"\r\n",[4])is None
 assert bx(b"x00\r\n","primary",64,b"\r\n",[3])is None
 assert bx(b"\\x0\r\n","primary",64,b"\r\n",[3])is None
 assert bx(b"\\x0\\x1\\xA\\x6F\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bx(b"\\x00\r\n","minimal",64,b"\r\n",[4])is None
 assert bx(b"\\d000\\d193\r\n","duoesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert bx(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert bx(b"\\u000\\u212\r\n","unesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert bx(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert bx(b"\\9000\\9313\r\n","nonesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert bx(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert bx(b"\\8000\\8377\r\n","octesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert bx(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert bx(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bx(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert bx(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert bx(b"\\t100111\r\n","ternesc",64,b"\r\n",[
  8])is None
 assert cj(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bx(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert cj(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bx(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bx(b"Hi&<>$'\\x2C\\x00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bx(b"\\x00 \r\n","primary",64,b"\r\n",[5])is None
 assert bx(b"\\x00\t\r\n","primary",64,b"\r\n",[5]
  )is None
 assert bx(b"\xff\\n00\r\n","primary",64,b"\r\n",[
  5])is None
 n2=cj(b"foob","check",64,b"\r\n")
 rV=bx(n2[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in n2[3]])
 assert rV[:4]==b"foob";assert len(rV)==8
 single=dP(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["quadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["quadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("quadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("enneatriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=dP(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=dP(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 rm=dP([f"x{i}"for i in range(70)]);assert rm["chunks"]==1
 assert rm["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"enneatriacontesc"},{"alphabet_mode":"octatriacontesc"
  },{"alphabet_mode":"heptatriacontesc"},{"alphabet_mode":
  "hexatriacontesc"},{"alphabet_mode":"pentatriacontesc"},{
  "alphabet_mode":"tetratriacontesc"},{"alphabet_mode":"tritriacontesc"},
  {"alphabet_mode":"dotriacontesc"},{"alphabet_mode":"hentriacontesc"},{
  "alphabet_mode":"triacontesc"},{"alphabet_mode":"enneaicosesc"},{
  "alphabet_mode":"octaicosesc"},{"alphabet_mode":"heptaicosesc"},{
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
  assert dP(seq,**kw)["decode_ok"]is True,kw
 assert i3(seq)["decode_ok"]is True
 assert fh(seq)["decode_ok"]is True
 assert je(seq)["decode_ok"]is True
 assert no(seq)["decode_ok"]is True
 assert nj(seq)["decode_ok"]is True;assert tf(seq)["decode_ok"]is True
 assert qK(seq)["decode_ok"]is True;assert oC(seq)["decode_ok"]is True
 assert pl(seq)["decode_ok"]is True;assert rP(seq)["decode_ok"]is True
 assert jQ(seq)["decode_ok"]is True;assert sv(seq)["decode_ok"]is True
 assert jL(seq)["decode_ok"]is True
 assert jL(seq)["decode_ok"]is True
 assert jN(seq)["decode_ok"]is True;assert sq(seq)["decode_ok"]is True
 assert rO(seq)["decode_ok"]is True;assert qv(seq)["decode_ok"]is True
 assert qw(seq)["decode_ok"]is True;assert qC(seq)["decode_ok"]is True
 assert rU(seq)["decode_ok"]is True;assert sG(seq)["decode_ok"]is True
 assert oa(seq)["decode_ok"]is True
 assert kV(seq)["decode_ok"]is True;assert sx(seq)["decode_ok"]is True
 assert pX(seq)["decode_ok"]is True;assert oB(seq)["decode_ok"]is True
 assert ue(seq)["decode_ok"]is True;assert lO(seq)["decode_ok"]is True
 assert rw(seq)["decode_ok"]is True;assert mT(seq)["decode_ok"]is True
 assert oW(seq)["decode_ok"]is True;assert rr(seq)["decode_ok"]is True
 assert oX(seq)["decode_ok"]is True;assert ru(seq)["decode_ok"]is True
 assert k0(seq)["decode_ok"]is True;assert ro(seq)["decode_ok"]is True
 assert pZ(seq)["decode_ok"]is True
 assert jY(seq)["decode_ok"]is True
 assert iw(seq)["decode_ok"]is True
 assert o0(seq)["decode_ok"]is True;assert sF(seq)["decode_ok"]is True
 assert gJ(seq)==sF(seq)["total"];empty=cv([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["quadragesary"][3]==()
 rY=cv(["a"]*20);assert rY["eligible"][0]==1
 assert rY["plugin"][0]==0.0;assert rY["primary"]>0.0
 o7=["a","b","a","c","a","b"];mixed=cv(o7)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tD(seq)["decode_ok"]is True
 assert ko(seq)["decode_ok"]is True
 assert pG(seq)["decode_ok"]is True;assert po(seq)["decode_ok"]is True
 assert l8(seq)["decode_ok"]is True;assert rv(seq)["decode_ok"]is True
def test_analyze_results_identifier_quadragesary_escape_first_last():
 ids=dL();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert j6()==EXPECTED_DOC_ANCHORS
 assert e5()==EXPECTED_DOC_OCCURRENCES
